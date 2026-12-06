pub(crate) mod evidence;
pub(crate) mod replay;
mod spool;
pub(crate) mod stage;

use super::*;
use std::io::{BufRead, BufReader};

static DESIGN_BARCODES: OnceLock<AHashSet<Vec<u8>>> = OnceLock::new();
const DESIGN_BYTES: &[u8] =
    include_bytes!("../../../resources/droplet_ME5_U3CB_methylation.txt.gz");

pub(super) fn design_barcodes() -> Result<&'static AHashSet<Vec<u8>>> {
    if let Some(design) = DESIGN_BARCODES.get() {
        return Ok(design);
    }
    let mut design = AHashSet::with_capacity(829_440);
    for line in BufReader::new(flate2::read::GzDecoder::new(DESIGN_BYTES)).lines() {
        let barcode = line?.into_bytes();
        anyhow::ensure!(
            barcode.len() == 17 && barcode.iter().all(|b| b"AGT".contains(b)),
            "Invalid DD-MET5 design barcode"
        );
        anyhow::ensure!(design.insert(barcode), "Duplicate DD-MET5 design barcode");
    }
    anyhow::ensure!(
        design.len() == 829_440,
        "Incomplete DD-MET5 design barcode resource"
    );
    let _ = DESIGN_BARCODES.set(design);
    Ok(DESIGN_BARCODES.get().unwrap())
}

pub(super) fn protect_design(index: &mut BarcodeIndex) -> Result<()> {
    let design = design_barcodes()?;
    index.candidates.retain(|barcode, candidate| {
        matches!(candidate, MatchCandidate::Unique { distance: 0, .. })
            || !design.contains(barcode.as_slice())
    });
    Ok(())
}

const ANCHOR: &[u8] = b"TTTCTTATATGGGCGTCCGTCGTTGCTCGTAGATGTGTATAAGAGACAG";

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Layout<'a> {
    pub barcode: &'a [u8],
    pub umi: &'a [u8],
    pub barcode_start: usize,
    pub trim_start: usize,
}

fn mismatch(expected: u8, observed: u8, ct: bool) -> usize {
    let observed = observed.to_ascii_uppercase();
    usize::from(
        !(expected == observed
            || (ct && expected == b'C' && observed == b'T')
            || (!ct && expected == b'G' && observed == b'A')),
    )
}

fn distance(anchor: &[u8], observed: &[u8], ct: bool) -> usize {
    let n = anchor.len();
    if observed.len() == n {
        return anchor
            .iter()
            .zip(observed)
            .map(|(&a, &b)| mismatch(a, b, ct))
            .sum();
    }
    let (short, long, deletion) = if observed.len() < n {
        (observed, anchor, true)
    } else {
        (anchor, observed, false)
    };
    let cost = |i: usize, j: usize| {
        if deletion {
            mismatch(long[j], short[i], ct)
        } else {
            mismatch(short[i], long[j], ct)
        }
    };
    let mut suffix: usize = (0..short.len()).map(|i| cost(i, i + 1)).sum();
    let mut prefix = 0;
    let mut best = 1 + suffix;
    for i in 0..short.len() {
        suffix -= cost(i, i + 1);
        prefix += cost(i, i);
        best = best.min(1 + prefix + suffix);
    }
    best
}

struct BestLayouts {
    score: usize,
    positions: [(usize, usize); 9],
    count: usize,
}

fn best_layouts(seq: &[u8], mode: DemuxMode) -> std::result::Result<BestLayouts, TerminalFate> {
    // DD-MET3 has a fixed B17 followed by 7F, 17L, ME and the 9-base gap.
    // Its fragment tag is part of the insert and must stay in the emitted R1.
    let met3 = mode == DemuxMode::DdMet3;
    let (anchor, starts) = if met3 {
        (
            b"TTGCTGTCGTCCGTCGTTGCTCGTAGATGTGTATAAGAGACAG".as_slice(),
            17..=17,
        )
    } else {
        (ANCHOR, 28..=30)
    };
    if seq.len() < starts.start() + anchor.len() - 1 {
        return Err(TerminalFate::Short);
    }
    let mut best = BestLayouts {
        score: 3,
        positions: [(0, 0); 9],
        count: 0,
    };
    for start in starts {
        for length in anchor.len() - 1..=anchor.len() + 1 {
            let end = start + length;
            let Some(observed) = seq.get(start..end) else {
                continue;
            };
            let score = distance(anchor, observed, true).min(distance(anchor, observed, false));
            if score > 2 || score > best.score {
                continue;
            }
            if score < best.score {
                best.score = score;
                best.count = 0;
            }
            best.positions[best.count] = (start, end);
            best.count += 1;
        }
    }
    if best.count == 0 {
        return Err(TerminalFate::Unmatched);
    }
    Ok(best)
}

pub(super) fn extract(
    seq: &[u8],
    mode: DemuxMode,
) -> std::result::Result<Layout<'_>, TerminalFate> {
    let best = best_layouts(seq, mode)?;
    if best.count > 1 {
        return Err(TerminalFate::Ambiguous);
    }
    let (start, end) = best.positions[0];
    layout_at(seq, mode, start, end)
}

fn layout_at(
    seq: &[u8],
    mode: DemuxMode,
    start: usize,
    end: usize,
) -> std::result::Result<Layout<'_>, TerminalFate> {
    let met3 = mode == DemuxMode::DdMet3;
    let trim_start = end + 9;
    let (barcode_start, umi) = if met3 {
        (
            0,
            seq.get(trim_start..trim_start + 12)
                .ok_or(TerminalFate::Short)?,
        )
    } else {
        if start < 29 || trim_start >= seq.len() {
            return Err(TerminalFate::Short);
        }
        (start - 29, &seq[start - 12..start])
    };
    let barcode = &seq[barcode_start..barcode_start + 17];
    if !barcode.iter().all(|b| b"ACGT".contains(b)) || !umi.iter().all(|b| b"ACGTN".contains(b)) {
        return Err(TerminalFate::Unmatched);
    }
    Ok(Layout {
        barcode,
        umi,
        barcode_start,
        trim_start,
    })
}

// A bounded original prefix is sufficient for every supported anchor, CB, tag and first insert base.
pub(super) const EVIDENCE_PREFIX: usize = 96;

#[test]
fn tied_endpoints_keep_library_umi_and_distinguish_fragment_tag_positions() {
    let cb = "AAAAAAAAAAAAAAAAA";
    let umi = b"TGCATGCATGCA";
    let gap_and_insert = b"NNNNNNNNNTCGATCGATCGATCGATCGA";
    for (mode, prefix, anchor) in [
        (DemuxMode::DdMet3, cb.as_bytes().to_vec(), b"TTGCTGTCGTCCGTCGTTGCTCGTAGATGTGTATAAGAGACAG".as_slice()),
        (DemuxMode::DdMet5, [cb.as_bytes(), umi].concat(), ANCHOR),
    ] {
        let seq = [prefix.as_slice(), &anchor[..anchor.len()-1], gap_and_insert].concat();
        assert_eq!(extract(&seq, mode), Err(TerminalFate::Ambiguous));
        let index = BarcodeIndex::from_barcodes([cb], 17, mode);
        let evidence = diagnose(&seq, mode, &index).unwrap();
        assert_eq!(evidence.barcode.as_deref(), Some(cb));
        assert!(evidence.candidates.windows(2).any(|w| w[0].insert_start != w[1].insert_start));
        for hit in evidence.candidates {
            assert_eq!(hit.barcode_start, Some(0));
            if mode == DemuxMode::DdMet3 {
                assert_eq!(hit.tag_start, Some(hit.insert_start));
                assert_eq!(evidence.reason, "fragment_tag_tie");
            } else {
                assert_eq!(hit.tag_start, Some(17));
                assert_eq!(hit.tag.as_deref().map(str::as_bytes), Some(umi.as_slice()));
                assert_eq!(evidence.reason, "insert_start_tie");
            }
        }
    }
}

pub(super) fn diagnose(
    seq: &[u8],
    mode: DemuxMode,
    index: &BarcodeIndex,
) -> Result<boundaries::Observation> {
    let best =
        best_layouts(seq, mode).map_err(|_| anyhow::anyhow!("invalid ambiguous spool prefix"))?;
    anyhow::ensure!(
        best.count > 1,
        "spooled candidate no longer has tied best layouts"
    );
    let met3 = mode == DemuxMode::DdMet3;
    let mut candidates = Vec::with_capacity(best.count);
    for &(start, end) in &best.positions[..best.count] {
        let trim = end + 9;
        let cb_start = if met3 { Some(0) } else { start.checked_sub(29) };
        let tag_start = if met3 { trim } else { start - 12 };
        let field = |offset: usize, length, alphabet: &[u8]| {
            seq.get(offset..offset + length)
                .filter(|v| v.iter().all(|b| alphabet.contains(b)))
                .map(|v| std::str::from_utf8(v).unwrap().to_owned())
        };
        candidates.push(boundaries::Candidate {
            edits: best.score as u32,
            anchor_start: start,
            insert_start: trim,
            complete: layout_at(seq, mode, start, end).is_ok(),
            barcode_start: cb_start,
            barcode: cb_start.and_then(|i| field(i, 17, b"ACGT")),
            tag_start: Some(tag_start),
            tag: field(tag_start, 12, b"ACGTN"),
            barcode_match: None,
        });
    }
    let first = &candidates[0];
    let same_cb = first.barcode.is_some()
        && candidates
            .iter()
            .all(|c| (c.barcode_start, &c.barcode) == (first.barcode_start, &first.barcode));
    let complete = candidates.iter().all(|c| c.complete);
    let reason = if !complete {
        "incomplete_layout"
    } else if met3 {
        // B17 has a fixed origin. Distinct tied ends move the insert-derived fragment tag.
        "fragment_tag_tie"
    } else if !same_cb {
        "cb_position_tie"
    } else {
        // With the same complete MET5 prefix, both the CB and adjacent UMI coordinates agree.
        "insert_start_tie"
    };
    let mut barcode = None;
    if same_cb && (met3 || complete) {
        let observed = first.barcode.as_ref().unwrap();
        let status = match index.lookup(observed.as_bytes()) {
            BarcodeMatch::Unique { id } => {
                barcode = Some(id.to_owned());
                if id == observed {
                    "exact"
                } else {
                    "unique_h1"
                }
            }
            BarcodeMatch::Ambiguous => "multiple_called",
            BarcodeMatch::None => "uncalled",
        };
        for c in &mut candidates {
            c.barcode_match = Some(status);
        }
    }
    Ok(boundaries::Observation {
        reason,
        barcode,
        candidates,
        exact_priority: false,
        low_q: false,
        r2_conflict: None,
    })
}

#[derive(Default, Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct CountMetrics {
    pub(super) input_reads: u64,
    pub(super) structured_reads: u64,
    pub(super) ambiguous: u64,
    pub(super) unmatched: u64,
    pub(super) short: u64,
    pub(super) barcode_with_c: u64,
    pub(super) umi_with_n: u64,
    pub(super) unique_barcodes: usize,
}

#[derive(Default)]
pub(super) struct BarcodeCount {
    pub(super) count: u64,
    pub(super) below_q20: [u64; 17],
    pub(super) q30: [u64; 17],
}

pub(super) fn write_count_row<W: std::io::Write>(
    out: &mut W,
    barcode: &[u8],
    count: &BarcodeCount,
) -> Result<()> {
    let list = |values: &[u64; 17]| {
        values
            .iter()
            .map(u64::to_string)
            .collect::<Vec<_>>()
            .join(",")
    };
    writeln!(
        out,
        "{}\t{}\t{}\t{}",
        std::str::from_utf8(barcode)?,
        count.count,
        list(&count.below_q20),
        list(&count.q30)
    )?;
    Ok(())
}

const MOLECULE_CAP: usize = 4096;

pub(super) fn molecule_key(layout: &Layout<'_>, seq: &[u8]) -> Option<u128> {
    let insert = seq.get(layout.trim_start..layout.trim_start + 32)?;
    encode_molecule(layout.umi, insert)
}

pub(super) fn encode_molecule(umi: &[u8], insert: &[u8]) -> Option<u128> {
    umi.iter().chain(insert).try_fold(0u128, |key, base| {
        let digit = match base {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        Some((key << 2) | digit)
    })
}

pub(super) fn molecule_rank(key: u128) -> (u64, u128) {
    let mix = |mut x: u64| {
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        x ^ (x >> 31)
    };
    (mix((key as u64) ^ mix((key >> 64) as u64)), key)
}

#[derive(Default)]
pub(super) struct Molecules {
    pub(super) reads: u64,
    pub(super) saturated: bool,
    pub(super) keys: std::collections::BTreeSet<(u64, u128)>,
}

impl Molecules {
    pub(super) fn add(&mut self, key: u128) {
        self.reads += 1;
        let ranked = molecule_rank(key);
        if self.keys.len() < MOLECULE_CAP || self.keys.last().is_some_and(|last| ranked <= *last) {
            self.keys.insert(ranked);
            if self.keys.len() > MOLECULE_CAP {
                self.keys.pop_last();
                self.saturated = true;
            }
        } else {
            self.saturated = true;
        }
    }
}

#[test]
fn molecule_sample_is_bounded_order_independent_and_duplicate_safe() {
    let mut forward = Molecules::default();
    let mut reverse = Molecules::default();
    for key in 0..10000u128 {
        forward.add(key);
        forward.add(key);
    }
    for key in (0..10000u128).rev() {
        reverse.add(key);
    }
    assert_eq!(forward.keys, reverse.keys);
    assert_eq!(forward.keys.len(), MOLECULE_CAP);
    assert!(forward.saturated && reverse.saturated);
    assert_eq!(forward.reads, 20000);
    let mut small = Molecules::default();
    for _ in 0..10000 {
        small.add(123);
    }
    assert_eq!(small.keys.len(), 1);
    assert!(!small.saturated);
}

#[test]
fn molecule_signature_uses_complete_umi_and_insert_without_ambiguous_bases() {
    let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
    let mut layout = Layout {
        barcode: b"AAAAAAAAAAAAAAAAA",
        umi: b"ACGTACGTACGT",
        barcode_start: 0,
        trim_start: 0,
    };
    let key = molecule_key(&layout, seq).unwrap();
    layout.umi = b"TCGTACGTACGT";
    assert_ne!(molecule_key(&layout, seq).unwrap(), key);
    layout.umi = b"NCGTACGTACGT";
    assert!(molecule_key(&layout, seq).is_none());
    layout.umi = b"ACGTACGTACGT";
    assert!(molecule_key(&layout, &seq[..31]).is_none());
    assert!(molecule_key(&layout, b"NCGTACGTACGTACGTACGTACGTACGTACGT").is_none());
}
