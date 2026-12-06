use super::*;
use flate2::read::MultiGzDecoder;
use needletail::{parser::FastqReader, FastxReader};
use std::io::{BufRead, BufReader, Read};
use std::os::unix::fs::MetadataExt;
use std::time::Instant;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, serde::Deserialize)]
pub(super) struct FastqSource {
    pub path: PathBuf,
    size_bytes: u64,
    mtime_ns: i64,
}

impl FastqSource {
    fn read(path: &Path) -> Result<Self> {
        let path = path.canonicalize()?;
        let stat = path.metadata()?;
        let time = i128::from(stat.mtime()) * 1_000_000_000 + i128::from(stat.mtime_nsec());
        Ok(Self { path, size_bytes: stat.len(), mtime_ns: time.try_into()? })
    }
}

pub(super) fn fastq_sources(r1: &[PathBuf], r2: &[PathBuf]) -> Result<Vec<(FastqSource, FastqSource)>> {
    r1.iter().zip(r2).map(|(a, b)| Ok((FastqSource::read(a)?, FastqSource::read(b)?))).collect()
}

pub(super) fn write_fastq_record(
    output: &mut Vec<u8>,
    id: &[u8],
    seq: &[u8],
    qual: &[u8],
    trim_start: usize,
    umi: Option<&[u8]>,
) -> Result<()> {
    output.push(b'@');
    if let Some(umi_seq) = umi {
        let id = parse_read_id(id)?;
        output.extend_from_slice(id.name);
        if let Some(barcode) = id.barcode {
            output.push(b':');
            output.extend_from_slice(barcode);
        }
        output.push(b':');
        output.extend_from_slice(umi_seq);
    } else {
        output.extend_from_slice(id);
    }
    output.push(b'\n');

    let start = trim_start.min(seq.len());
    output.extend_from_slice(&seq[start..]);
    output.extend_from_slice(b"\n+\n");
    output.extend_from_slice(&qual[start..]);
    output.push(b'\n');
    Ok(())
}

struct ReadId<'a> {
    name: &'a [u8],
    mate: Option<u8>,
    barcode: Option<&'a [u8]>,
    sample_index: Option<&'a [u8]>,
}

pub(super) fn is_read_id_whitespace(&byte: &u8) -> bool {
    matches!(byte, b' ' | b'\t'..=b'\r')
}

fn sequence_index(index: &[u8], sam_tag: bool) -> Option<&[u8]> {
    let valid = |part: &[u8]| !part.is_empty() && part.iter().all(|b| b"ACGTN".contains(b));
    index.splitn(2, |&b| b == b'+' || (sam_tag && b == b'-')).all(valid).then_some(index)
}

fn same_sample_index(left: &[u8], right: &[u8]) -> bool {
    let separator = |b: &u8| matches!(b, b'+' | b'-');
    left == right || left.split(separator).eq(right.split(separator))
}

fn illumina_read_field(field: &[u8]) -> Option<(u8, Option<&[u8]>)> {
    let [side @ (b'1' | b'2'), b':', b'Y' | b'N', b':', rest @ ..] = field else {
        return None;
    };
    let colon = rest.iter().position(|&b| b == b':')?;
    let control = &rest[..colon];
    let index = &rest[colon + 1..];
    if control.is_empty() || !control.iter().all(u8::is_ascii_digit) {
        return None;
    }
    // A sample number (including a regenerated 0) or an empty field supplies only the mate number.
    if index.iter().all(u8::is_ascii_digit) {
        return Some((*side, None));
    }
    sequence_index(index, false).map(|seq| (*side, Some(seq)))
}

fn parse_read_id(id: &[u8]) -> Result<ReadId<'_>> {
    // needletail's id() removes the FASTQ marker. Preserve any at-sign inside the read ID
    // so different molecules stay distinct. An initial blank means the read has no ID.
    let mut fields = id.splitn(2, is_read_id_whitespace);
    let mut name = fields.next().unwrap_or_default();
    let mut description = fields.next().unwrap_or_default();
    while description.first().is_some_and(is_read_id_whitespace) {
        description = &description[1..];
    }
    let mut mate = None;
    let mut barcode = None;
    if name.ends_with(b"/1") || name.ends_with(b"/2") {
        mate = name.last().copied();
        name = &name[..name.len() - 2];
    } else if let Some(offset) = name.len().checked_sub(3 + 17) {
        // SeekGene places the mate marker before the CB17 annotation, which remains part of the pair identity.
        let (stem, suffix) = name.split_at(offset);
        if let [b'/', side @ (b'1' | b'2'), b':', cb @ ..] = suffix {
            if cb.iter().all(|base| b"ACGTN".contains(base)) {
                name = stem;
                mate = Some(*side);
                barcode = Some(cb);
            }
        }
    }
    if name.is_empty() {
        anyhow::bail!("FASTQ read identifier is empty after normalization");
    }
    let mut sample_index = None;
    let first = description.split(is_read_id_whitespace).next().unwrap_or_default();
    if let Some((side, index)) = illumina_read_field(first) {
        anyhow::ensure!(
            mate.is_none_or(|suffix| suffix == side),
            "Conflicting FASTQ mate markers in '{}'", String::from_utf8_lossy(id)
        );
        mate = Some(side);
        sample_index = index;
    }
    // SAMtools separates auxiliary fields with tabs. Spaces inside CO or QT belong to that field.
    if first.starts_with(b"BC:Z:") || first.len() < description.len() {
        for field in description.split(|&b| b == b'\t') {
            if let Some(index) = field.strip_prefix(b"BC:Z:").and_then(|s| sequence_index(s, true)) {
                anyhow::ensure!(
                    sample_index.is_none_or(|known| same_sample_index(known, index)),
                    "Conflicting FASTQ sample indexes on the same read: '{}'", String::from_utf8_lossy(id)
                );
                sample_index = Some(index);
            }
        }
    }
    Ok(ReadId { name, mate, barcode, sample_index })
}

pub(super) fn validate_paired_read_ids(r1_id: &[u8], r2_id: &[u8], droplet: bool) -> Result<()> {
    let r1 = parse_read_id(r1_id)?;
    let r2 = parse_read_id(r2_id)?;
    // Droplet replay emits stem:CB17 for either position of the optional mate marker.
    let same_annotation = |stem: &[u8], cb: &[u8], name: &[u8]| {
        name.strip_prefix(stem).and_then(|suffix| suffix.strip_prefix(b":")) == Some(cb)
    };
    let same_name = match (r1.barcode, r2.barcode) {
        (Some(cb), None) if droplet => same_annotation(r1.name, cb, r2.name),
        (None, Some(cb)) if droplet => same_annotation(r2.name, cb, r1.name),
        (a, b) => r1.name == r2.name && a == b,
    };
    if !same_name || r1.mate == Some(b'2') || r2.mate == Some(b'1') {
        anyhow::bail!(
            "Paired-end read-ID mismatch: R1 '{}' does not match R2 '{}' after normalization",
            String::from_utf8_lossy(r1_id),
            String::from_utf8_lossy(r2_id)
        );
    }
    if let (Some(left), Some(right)) = (r1.sample_index, r2.sample_index) {
        anyhow::ensure!(
            same_sample_index(left, right),
            "Conflicting FASTQ sample indexes for '{}': R1 '{}' and R2 '{}'",
            String::from_utf8_lossy(r1.name), String::from_utf8_lossy(left), String::from_utf8_lossy(right)
        );
    }
    Ok(())
}

pub(super) fn validate_fastq_quality(seq: &[u8], qual: &[u8]) -> Result<()> {
    anyhow::ensure!(
        seq.len() == qual.len(),
        "FASTQ sequence/quality length mismatch"
    );
    anyhow::ensure!(
        qual.iter().all(|q| (33..=126).contains(q)),
        "Invalid FASTQ Phred+33 quality"
    );
    Ok(())
}

pub(super) fn fastq_records<R: Read + Send>(decoded: R) -> Result<impl FastxReader> {
    let mut input = BufReader::new(decoded);
    match input.fill_buf()?.first() {
        None | Some(b'@') => (),
        Some(b'>') => anyhow::bail!("FASTA input is missing quality scores; expected FASTQ"),
        _ => anyhow::bail!("Expected a FASTQ header beginning with @"),
    }
    Ok(FastqReader::new(input))
}

pub(super) fn open_gzip_fastq(path: &Path) -> Result<impl FastxReader> {
    fastq_records(MultiGzDecoder::new(std::fs::File::open(path)?))
}

pub(super) fn read_fastq_pairs(
    r1_paths: &[PathBuf],
    r2_paths: &[PathBuf],
    chunk_size: usize,
    rx_input_recycle: &Receiver<InputChunk>,
    rx_acc_recycle: &Receiver<AccumulationBuffer>,
    tx_work: &Sender<WorkChunk>,
) -> Result<Vec<u64>> {
    if r1_paths.is_empty() || r1_paths.len() != r2_paths.len() {
        anyhow::bail!(
            "FASTQ lane list mismatch: R1={} R2={}",
            r1_paths.len(),
            r2_paths.len()
        );
    }

    let mut current_chunk = rx_input_recycle
        .recv()
        .context("Input chunk pool closed before reading started")?;
    let mut current_acc = rx_acc_recycle
        .recv()
        .context("Accumulation buffer pool closed before reading started")?;
    let mut total = 0u64;
    let mut source_read_pairs = Vec::with_capacity(r1_paths.len());
    let mut chunk_id = 0u64;
    let start_time = Instant::now();

    for (lane_index, (r1_path, r2_path)) in r1_paths.iter().zip(r2_paths.iter()).enumerate() {
        log::info!(
            "Reading FASTQ pair {}/{}: R1={} R2={}",
            lane_index + 1,
            r1_paths.len(),
            r1_path.display(),
            r2_path.display()
        );
        let mut ordinal = 0u64;
        let mut reader1 = open_gzip_fastq(r1_path)
            .with_context(|| format!("R1 open failed: {}", r1_path.display()))?;
        let mut reader2 = open_gzip_fastq(r2_path)
            .with_context(|| format!("R2 open failed: {}", r2_path.display()))?;

        loop {
            match (reader1.next(), reader2.next()) {
                (Some(r1_result), Some(r2_result)) => {
                    let r1 = r1_result.with_context(|| {
                        format!("Error reading R1 record from {}", r1_path.display())
                    })?;
                    let r2 = r2_result.with_context(|| {
                        format!("Error reading R2 record from {}", r2_path.display())
                    })?;
                    validate_paired_read_ids(r1.id(), r2.id(), false)?;
                    let r1_seq = r1.seq();
                    let is_usable = r1_seq.as_ref().len() >= MIN_R1_LEN;
                    let r2_seq = r2.seq();
                    let r1_qual = r1.qual().context("R1 record is missing quality scores")?;
                    let r2_qual = r2.qual().context("R2 record is missing quality scores")?;
                    validate_fastq_quality(r1_seq.as_ref(), r1_qual)?;
                    validate_fastq_quality(r2_seq.as_ref(), r2_qual)?;

                    ordinal += 1;
                    if ordinal == 1 || current_chunk.count == 0 {
                        current_chunk.sources.push((current_chunk.count, lane_index + 1, ordinal));
                    }
                    current_chunk.push_pair(
                        r1.id(),
                        r1_seq.as_ref(),
                        r1_qual,
                        r2.id(),
                        r2_seq.as_ref(),
                        r2_qual,
                    );
                    if is_usable {
                        total += 1;
                    }

                    if current_chunk.count >= chunk_size {
                        tx_work
                            .send((chunk_id, current_chunk, current_acc))
                            .context("Worker channel closed while sending a full chunk")?;
                        chunk_id = chunk_id.checked_add(1).context("Input chunk id overflow")?;
                        current_chunk = rx_input_recycle
                            .recv()
                            .context("Input chunk recycle channel closed while reading")?;
                        current_acc = rx_acc_recycle
                            .recv()
                            .context("Accumulation buffer recycle channel closed while reading")?;
                    }

                    if is_usable && total % PROGRESS_EVERY_READS == 0 {
                        log::info!(
                            "Processed {:.1}M read pairs in {:.2}s",
                            total as f64 / 1e6,
                            start_time.elapsed().as_secs_f64()
                        );
                    }
                }
                (None, None) => break,
                (Some(extra), None) => {
                    let rec = extra.context("Error reading extra R1 record")?;
                    anyhow::bail!(
                        "Paired-end mismatch in FASTQ pair {}: R1 has extra record beyond R2; first extra id: {}",
                        lane_index + 1,
                        String::from_utf8_lossy(rec.id())
                    );
                }
                (None, Some(extra)) => {
                    let rec = extra.context("Error reading extra R2 record")?;
                    anyhow::bail!(
                        "Paired-end mismatch in FASTQ pair {}: R2 has extra record beyond R1; first extra id: {}",
                        lane_index + 1,
                        String::from_utf8_lossy(rec.id())
                    );
                }
            }
        }
        source_read_pairs.push(ordinal);
    }

    if current_chunk.count > 0 {
        tx_work
            .send((chunk_id, current_chunk, current_acc))
            .context("Worker channel closed while sending the final chunk")?;
    }

    log::info!(
        "Finished reading {} usable read pairs across {} FASTQ pair(s)",
        total,
        r1_paths.len()
    );
    Ok(source_read_pairs)
}
