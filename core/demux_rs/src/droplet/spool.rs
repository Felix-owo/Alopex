//! Serialize the shared staging format and validate it during replay and molecule evidence scans.
use crate::*;
use libdeflate_sys as native;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::os::unix::fs::FileExt;

pub(super) const SPOOL_VERSION: u32 = 6;

#[derive(Serialize, serde::Deserialize, Clone)]
pub(super) struct Segment {
    pub(super) offset: u64,
    pub(super) bytes: u64,
    pub(super) raw_bytes: u64,
}
#[derive(Serialize, serde::Deserialize, Clone)]
pub(super) struct Block {
    pub(super) id: u64,
    pub(super) pairs: u64,
    pub(super) source: usize,
    pub(super) first_pair: u64,
    pub(super) base_ambiguous: u64,
    pub(super) base_unmatched: u64,
    pub(super) base_short: u64,
    pub(super) segments: Vec<Segment>,
}
#[derive(Serialize, serde::Deserialize)]
pub(super) struct Manifest {
    pub(super) version: u32,
    pub(super) mode: String,
    pub(super) shards: usize,
    pub(super) blocks: u64,
    pub(super) pairs: u64,
    pub(super) input_fastq_pairs: usize,
    pub(super) source_read_pairs: Vec<u64>,
    pub(super) sources: Vec<(FastqSource, FastqSource)>,
}
pub(super) fn shard(barcode: &[u8], n: usize) -> usize {
    let mut h = 0xcbf29ce484222325u64;
    for base in barcode {
        h = (h ^ u64::from(*base)).wrapping_mul(0x100000001b3);
    }
    (h as usize) % n
}
pub(super) fn append_u32(out: &mut Vec<u8>, n: usize) -> Result<()> {
    out.extend_from_slice(&u32::try_from(n)?.to_le_bytes());
    Ok(())
}
pub(super) struct RawRecord<'a> {
    pub(super) ordinal: u32,
    pub(super) barcode: &'a [u8],
    pub(super) short_r2: bool,
    pub(super) key: Option<u128>,
    pub(super) r1: &'a [u8],
    pub(super) r2: &'a [u8],
}

// The gzip CRC covers decompressed bytes. Both spool consumers also check FASTQ structure and read identity.
pub(super) fn spool_fastq(data: &[u8]) -> Result<(&[u8], &[u8])> {
    let mut lines = data.split(|b| *b == b'\n');
    let id = lines.next().context("missing spool FASTQ header")?;
    let seq = lines.next().context("missing spool FASTQ sequence")?;
    let plus = lines.next().context("missing spool FASTQ separator")?;
    let qual = lines.next().context("missing spool FASTQ quality")?;
    anyhow::ensure!(
        id.starts_with(b"@")
            && id.len() > 1
            && !id.iter().any(is_read_id_whitespace)
            && plus == b"+"
            && lines.next() == Some(b"".as_slice())
            && lines.next().is_none(),
        "invalid spool FASTQ structure"
    );
    validate_fastq_quality(seq, qual)?;
    Ok((&id[1..], seq))
}

pub(super) fn walk(
    data: &[u8],
    mode: DemuxMode,
    shard_id: usize,
    block: &Block,
    mut consume: impl FnMut(RawRecord<'_>) -> Result<()>,
) -> Result<()> {
    let mut at = 0usize;
    let mut previous = None;
    while at < data.len() {
        anyhow::ensure!(data.len() - at >= 46, "truncated record header");
        let ordinal = u32::from_le_bytes(data[at..at + 4].try_into()?);
        anyhow::ensure!(
            u64::from(ordinal) < block.pairs && previous.is_none_or(|p| p < ordinal),
            "invalid record order within spool shard"
        );
        previous = Some(ordinal);
        let barcode = &data[at + 4..at + 21];
        anyhow::ensure!(
            barcode.iter().all(|b| b"ACGT".contains(b)) && shard(barcode, block.segments.len() - 1) == shard_id,
            "invalid spool barcode or shard"
        );
        anyhow::ensure!(
            data[at + 21] <= 1,
            "invalid spool boolean flag"
        );
        let encoded = u128::from_le_bytes(data[at + 22..at + 38].try_into()?);
        let key = (data[at + 21] != 0).then_some(encoded);
        anyhow::ensure!(
            key.is_some() || encoded == 0,
            "invalid absent spool molecule key"
        );
        let n1 = u32::from_le_bytes(data[at + 38..at + 42].try_into()?) as usize;
        let n2 = u32::from_le_bytes(data[at + 42..at + 46].try_into()?) as usize;
        at += 46;
        let end = at
            .checked_add(n1)
            .and_then(|x| x.checked_add(n2))
            .context("record length overflow")?;
        anyhow::ensure!(end <= data.len(), "truncated record body");
        let r1 = &data[at..at + n1];
        let r2 = &data[at + n1..end];
        let (id1, seq1) = spool_fastq(r1)?;
        let (id2, seq2) = spool_fastq(r2)?;
        anyhow::ensure!(!seq1.is_empty(), "missing spool R1 insert");
        anyhow::ensure!(id1 == id2, "spool mate QNAME mismatch");
        let umi_start = id1
            .iter()
            .rposition(|b| *b == b':')
            .context("missing spool UMI")?;
        let umi = &id1[umi_start + 1..];
        anyhow::ensure!(
            umi_start > 0 && umi.len() == 12 && umi.iter().all(|b| b"ACGTN".contains(b)),
            "invalid spool UMI"
        );
        let expected = if mode == DemuxMode::DdMet3 {
            anyhow::ensure!(seq1.get(..12) == Some(umi), "spool fragment tag disagrees with R1");
            None
        } else {
            seq1.get(..32).and_then(|insert| droplet::encode_molecule(umi, insert))
        };
        anyhow::ensure!(key == expected, "spool molecule key disagrees with FASTQ");
        consume(RawRecord {
            ordinal,
            barcode,
            short_r2: seq2.is_empty(),
            key,
            r1,
            r2,
        })?;
        at = end;
    }
    Ok(())
}
pub(super) fn blocks(spool: &Path) -> Result<(Manifest, Vec<Block>)> {
    let manifest: Manifest = serde_json::from_slice(&std::fs::read(spool.join("manifest.json"))?)
        .context("invalid spool manifest; restage the original paired FASTQs")?;
    anyhow::ensure!(manifest.version == SPOOL_VERSION, "unsupported spool format; restage the original paired FASTQs");
    anyhow::ensure!(manifest.shards > 0 && manifest.shards < usize::MAX, "spool has no shards");
    anyhow::ensure!(
        manifest.sources.len() == manifest.input_fastq_pairs
            && manifest.source_read_pairs.len() == manifest.sources.len(),
        "invalid spool sources"
    );
    let mut last_source = 0;
    let mut source_counts = vec![0u64; manifest.sources.len()];
    let mut out = Vec::new();
    let mut total = 0u64;
    for line in BufReader::new(File::open(spool.join("index.jsonl"))?).lines() {
        let block: Block = serde_json::from_str(&line?)?;
        anyhow::ensure!(
            block.id == out.len() as u64 && block.segments.len() == manifest.shards + 1,
            "invalid block sequence"
        );
        anyhow::ensure!(
            block.pairs > 0
                && block.source > 0
                && block.source >= last_source
                && block.source <= manifest.sources.len(),
            "invalid spool source lane"
        );
        last_source = block.source;
        let seen = &mut source_counts[block.source - 1];
        anyhow::ensure!(
            block.first_pair.checked_sub(1) == Some(*seen),
            "nonconsecutive spool source ordinals"
        );
        *seen = seen.checked_add(block.pairs).context("source pair overflow")?;
        total = total.checked_add(block.pairs).context("spool pair count overflow")?;
        let rejected = block.base_short.checked_add(block.base_unmatched)
            .and_then(|n| n.checked_add(block.base_ambiguous));
        anyhow::ensure!(
            block.pairs <= u64::from(u32::MAX) + 1 && rejected.is_some_and(|n| n <= block.pairs),
            "invalid spool block pair counts"
        );
        out.push(block);
    }
    anyhow::ensure!(
        out.len() as u64 == manifest.blocks && total == manifest.pairs,
        "invalid spool totals"
    );
    anyhow::ensure!(source_counts == manifest.source_read_pairs, "spool source pair counts disagree with staging");
    for shard in 0..=manifest.shards {
        let mut offset = 0u64;
        for block in &out {
            let segment = &block.segments[shard];
            anyhow::ensure!(
                segment.offset == offset,
                "noncontiguous shard"
            );
            anyhow::ensure!(
                (segment.bytes == 0) == (segment.raw_bytes == 0)
                    && segment.bytes <= 1 << 30 && segment.raw_bytes <= 1 << 30,
                "invalid spool segment length"
            );
            offset = offset.checked_add(segment.bytes).context("spool offset overflow")?;
        }
        anyhow::ensure!(
            std::fs::metadata(spool.join(format!("{shard:04}.pack")))?.len() == offset,
            "shard size mismatch"
        );
    }
    Ok((manifest, out))
}
pub(super) fn decode(file: &File, segment: &Segment) -> Result<Vec<u8>> {
    if segment.bytes == 0 {
        return Ok(Vec::new());
    }
    let mut gz = vec![0u8; segment.bytes as usize];
    file.read_exact_at(&mut gz, segment.offset)?;
    let mut raw = vec![0u8; segment.raw_bytes as usize];
    let (mut consumed, mut written) = (0, 0);
    // SAFETY: the decoder belongs to this call. Both buffers live through the native
    // call, have the supplied lengths, and do not overlap. Free it before checking the result.
    let status = unsafe {
        let decoder = native::libdeflate_alloc_decompressor();
        anyhow::ensure!(!decoder.is_null(), "cannot allocate spool gzip decoder");
        let status = native::libdeflate_gzip_decompress_ex(
            decoder, gz.as_ptr().cast(), gz.len(), raw.as_mut_ptr().cast(), raw.len(),
            &mut consumed, &mut written,
        );
        native::libdeflate_free_decompressor(decoder);
        status
    };
    anyhow::ensure!(
        status == native::libdeflate_result_LIBDEFLATE_SUCCESS && consumed == gz.len() && written == raw.len(),
        "gzip member does not match the indexed spool segment"
    );
    Ok(raw)
}
