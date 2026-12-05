//! Resolve same-well plate boundary ties using the opposite mate or low-quality ME differences.
use super::*;

#[derive(Debug, Default, Clone, Copy, Serialize)]
pub(super) struct Counts {
    pub paired: u64,
    pub r1_quality: u64,
}

#[derive(Serialize)]
pub(super) struct Report {
    pub policy: PlateRescue,
    #[serde(flatten)]
    pub counts: Counts,
}

pub(super) enum Mechanism { Paired, R1Quality }
impl Counts {
    pub fn record(&mut self, mechanism: Mechanism) {
        match mechanism {
            Mechanism::Paired => self.paired += 1,
            Mechanism::R1Quality => self.r1_quality += 1,
        }
    }
}

fn complement(base: u8) -> Option<u8> {
    match base {
        b'A' => Some(b'T'), b'T' => Some(b'A'),
        b'C' => Some(b'G'), b'G' => Some(b'C'), _ => None,
    }
}

enum Witness<'a> { OtherWell, Cut(&'a str, usize) }

fn junction<'a>(
    indices: &'a [BarcodeIndex], expected: &str, spacer: usize,
    (s, q): (&[u8], &[u8]), (t, u): (&[u8], &[u8]),
) -> Option<Witness<'a>> {
    const WINDOW: usize = 44; // Nine gap bases and the first 35 insert bases.
    const REVERSE_ME: &[u8] = b"CTGTCTCTTATACACATCT";
    let mut motifs = t.get(WINDOW..)?.windows(REVERSE_ME.len())
        .enumerate().filter(|(_, word)| *word == REVERSE_ME);
    let j = WINDOW + motifs.next()?.0;
    if motifs.next().is_some() || u[j..j + REVERSE_ME.len()].iter().any(|&v| v < 53) {
        return None;
    }
    let start = j + REVERSE_ME.len() + spacer;
    let visible = t.get(start..)?.iter().zip(u.get(start..)?)
        .take(10).take_while(|(b, v)| **v >= 63 && complement(**b).is_some()).count();
    if visible < 8 { return None; }
    // A partially visible longer design barcode can compete with a complete shorter one.
    let mut barcodes = indices.iter().flat_map(|index| &index.plate_barcodes)
        .filter(|code| code.bytes().rev().zip(&t[start..start + visible])
            .all(|(b, &r)| complement(r) == Some(b)));
    let id = barcodes.next()?;
    if barcodes.next().is_some() || id.len() > visible { return None; }

    // A complete foreign barcode vetoes supplementation even when the overlap cannot place R1.
    if id != expected { return Some(Witness::OtherWell); }

    let mut cuts = (26 + spacer..55 + spacer).filter(|&cut| {
        let begin = cut - LEN_GAP_AFTER_ME;
        s.get(begin..begin + WINDOW).is_some_and(|window| window.iter().enumerate().all(|(i, &b)| {
            complement(t[j - 1 - i]) == Some(b) && q[begin + i].max(u[j - 1 - i]) >= 53
        }))
    });
    let cut = cuts.next()?;
    cuts.next().is_none().then_some(Witness::Cut(id, cut))
}

pub(super) fn resolve<'a>(
    obs: &boundaries::Observation, policy: PlateRescue, indices: &'a [BarcodeIndex],
    lut: &[u8; 256], spacer: usize, r1: (&[u8], &[u8]), r2: (&[u8], &[u8]),
) -> Option<(&'a str, usize, Mechanism)> {
    if policy == PlateRescue::Off || obs.reason != "all_layouts_one_well" { return None; }
    let cb = obs.barcode.as_deref()?;
    let (s, q) = r1;
    if !s.starts_with(cb.as_bytes()) || q[..cb.len()].iter().any(|&v| v < 53) { return None; }
    // plate_boundary sorts candidates in ascending edit distance.
    let score = obs.candidates.first()?.edits;
    let best = obs.candidates.iter().take_while(|h| h.edits == score);
    if !best.clone().all(|h| h.complete) { return None; }
    match junction(indices, cb, spacer, r1, r2) {
        Some(Witness::OtherWell) => return None,
        Some(Witness::Cut(id, cut)) => return best.clone().any(|h| h.insert_start == cut)
            .then_some((id, cut, Mechanism::Paired)),
        None => {}
    }
    let start = cb.len() + spacer;
    let cut = start + ME_SEQ.len() + LEN_GAP_AFTER_ME;
    if policy != PlateRescue::Balanced
        || !best.clone().any(|h| h.anchor_start == start && h.insert_start == cut)
        || !best.clone().any(|h| h.insert_start != cut) {
        return None;
    }
    let mut substitutions = 0;
    for (i, &base) in ME_SEQ.iter().enumerate() {
        if lut[base as usize] != lut[s[start + i] as usize] {
            if q[start + i] >= 53 { return None; }
            substitutions += 1;
        }
    }
    if substitutions == 0 || substitutions != score { return None; }
    let index = indices.iter().find(|index| index.barcode_len == cb.len())?;
    match index.lookup(cb.as_bytes()) {
        BarcodeMatch::Unique { id } => Some((id, cut, Mechanism::R1Quality)),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_well_rescue_checks_both_quality_thresholds_and_spacer() {
        let cb = "TTACCGAC";
        let other = "ACGGTTAC";
        let indices = [BarcodeIndex::from_barcodes([cb, other], 8, DemuxMode::DnaOnlyTaps)];
        let table = std::array::from_fn(|i| i as u8);
        let spacer = 3;
        let start = cb.len() + spacer;
        let cut = start + ME_SEQ.len() + LEN_GAP_AFTER_ME;
        let mut s = [cb.as_bytes(), b"AAA", ME_SEQ, b"ACGTACGTT", b"GCGATCTTTGAGTCCAATGTCAGCTTGATACCCGTAAAT"].concat();
        s[start + 18] = b'T';
        let mut q = vec![53; s.len()];
        q[start + 18] = 52;
        let obs = plate_boundary(&s, &q, &indices, &table, spacer).unwrap();
        assert_eq!(obs.reason, "all_layouts_one_well");
        let witness = |barcode: &str| {
            let mut t: Vec<_> = s[cut - 9..cut + 35].iter().rev().map(|&b| complement(b).unwrap()).collect();
            t.extend_from_slice(b"CTGTCTCTTATACACATCTTTT");
            t.extend(barcode.bytes().rev().map(|b| complement(b).unwrap()));
            t
        };
        let t = witness(cb);
        let mut u = vec![63; t.len()];
        let select = |policy, obs: &boundaries::Observation, q: &[u8], t: &[u8], u: &[u8]| {
            resolve(obs, policy, &indices, &table, spacer, (&s, q), (t, u))
                .map(|(_, c, how)| (c, matches!(how, Mechanism::Paired)))
        };
        assert_eq!(select(PlateRescue::Off, &obs, &q, &t, &u), None);
        assert_eq!(select(PlateRescue::Paired, &obs, &q, &t, &u), Some((cut, true)));
        assert_eq!(select(PlateRescue::Balanced, &obs, &q, &witness(other), &u), None);
        let mut incomplete_overlap = witness(other);
        incomplete_overlap[0] = b'N';
        assert_eq!(select(PlateRescue::Balanced, &obs, &q, &incomplete_overlap, &u), None);
        let last = u.len() - 1;
        u[last] = 62;
        assert_eq!(select(PlateRescue::Paired, &obs, &q, &t, &u), None);
        assert_eq!(select(PlateRescue::Balanced, &obs, &q, &t, &u), Some((cut, false)));
        q[start + 18] = 53;
        assert_eq!(select(PlateRescue::Balanced, &obs, &q, &t, &u), None);
        u[last] = 63;
        q[0] = 52;
        assert_eq!(select(PlateRescue::Paired, &obs, &q, &t, &u), None);
        q[0] = 53;
        let longer = format!("AA{cb}");
        let mixed = [BarcodeIndex::from_barcodes([cb], 8, DemuxMode::DnaOnlyTaps),
                     BarcodeIndex::from_barcodes([longer.as_str()], 10, DemuxMode::DnaOnlyTaps)];
        assert!(junction(&mixed, cb, spacer, (&s, &q), (&t, &u)).is_none());
        let mut blocked = obs;
        blocked.candidates[0].complete = false;
        assert_eq!(select(PlateRescue::Balanced, &blocked, &q, &t, &u), None);
        blocked.candidates[0].complete = true;
        blocked.reason = "best_layouts_one_well";
        assert_eq!(select(PlateRescue::Balanced, &blocked, &q, &t, &u), None);
    }
}
