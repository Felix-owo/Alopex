//! Resolve same-well plate boundary ties using the opposite mate or low-quality ME differences.
use super::*;

#[derive(Debug, Default, Clone, Copy, Serialize)]
pub(super) struct Counts {
    pub paired: u64,
    pub r1_quality: u64,
    pub primary_retrimmed: u64,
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

fn mate_agreement(r1: u8, r2: u8) -> Option<bool> {
    let left = r1.to_ascii_uppercase();
    if !matches!(left, b'A' | b'C' | b'G' | b'T') { return None; }
    complement(r2.to_ascii_uppercase()).map(|base| base == left)
}

const WINDOW: usize = 44; // gap9 and the first 35 insert bases.

enum Placement {
    Absent,
    Unique(usize),
    Repetitive { compatible: Vec<usize>, excluded: Vec<usize> },
}

impl Placement {
    fn cut(&self) -> Option<usize> {
        match self { Self::Unique(cut) => Some(*cut), _ => None }
    }

    fn alternatives_excluding(&self, cut: usize) -> Option<&[usize]> {
        match self {
            Self::Repetitive { compatible, excluded } if excluded.contains(&cut) => Some(compatible),
            _ => None,
        }
    }
}

pub(super) struct Junction<'a> {
    pub barcode: Option<&'a str>,
    pub me_start: usize,
    placement: Placement,
    standalone_literal: bool,
}

impl Junction<'_> {
    pub fn cut(&self) -> Option<usize> { self.placement.cut() }

    // A unique exact seed can occur at the wrong offset in a repetitive insert.
    // Only reconsider it when the common extension favors an allowed R1 cut.
    pub fn supported_r1_extension(&self, cut: usize, spacer: usize,
        (s, q): (&[u8], &[u8]), (t, u): (&[u8], &[u8])) -> Option<usize> {
        let placed = self.cut()?;
        let j = self.me_start;
        if !self.standalone_literal || placed == cut || j < WINDOW + 2 { return None; }
        let start = cut.checked_sub(LEN_GAP_AFTER_ME)?;
        let claimed = placed - LEN_GAP_AFTER_ME;
        let span = j.min(s.len().checked_sub(start)?);
        if span < WINDOW + 2 || !(0..WINDOW).all(|i| mate_agreement(s[claimed + i], t[j - 1 - i]) == Some(true))
            || !uncertain_seed(j, start, (s, q), (t, u)) { return None; }

        let mut extension = 0;
        let mut opposing = 0;
        for i in WINDOW..span {
            let b = j - 1 - i;
            if q[start + i].min(u[b]) < 53 { continue; }
            match mate_agreement(s[start + i], t[b]) {
                None => continue,
                Some(false) => return None,
                Some(true) => extension += 1,
            }
            if claimed + i < s.len() && q[claimed + i] >= 53
                && mate_agreement(s[claimed + i], t[b]) == Some(false) { opposing += 1; }
        }
        if opposing < 2 { return None; }
        // Compare only positions called at Q20 on the mate and both R1 placements.
        // A shorter or partly uncalled alternative must also be distinguishable.
        for other in (26 + spacer..55 + spacer).filter(|&c| c != cut && c != placed) {
            let a = other - LEN_GAP_AFTER_ME;
            if a + WINDOW > s.len() { continue; }
            let differences = (0..span.min(s.len() - a)).filter(|&i| {
                let b = j - 1 - i;
                q[a + i].min(q[start + i]).min(u[b]) >= 53
                    && mate_agreement(s[start + i], t[b]) == Some(true)
                    && mate_agreement(s[a + i], t[b]) == Some(false)
            });
            if differences.take(2).count() < 2 { return None; }
        }
        Some(extension)
    }

    pub fn conflict(&self, insert_start: Option<usize>) -> boundaries::MateConflict {
        boundaries::MateConflict { barcode: self.barcode.map(str::to_owned), me_start: self.me_start,
            insert_start, alternative_insert_starts: None }
    }

    fn repetitive_conflict(&self, primary: usize) -> Option<boundaries::MateConflict> {
        let alternatives = self.placement.alternatives_excluding(primary)?;
        Some(boundaries::MateConflict {
            alternative_insert_starts: Some(alternatives.to_vec()), ..self.conflict(None)
        })
    }
}

pub(super) enum MateEvidence<'a> {
    Absent,
    Single(Junction<'a>),
    Repeated(Vec<Junction<'a>>),
}

impl<'a> MateEvidence<'a> {
    pub fn single(&self) -> Option<&Junction<'a>> {
        match self { Self::Single(j) => Some(j), _ => None }
    }

    // An unplaced repeat can exclude the R1 well only if every informative
    // junction excludes it. A physically placed junction takes precedence.
    pub fn conflict(&self, barcode: &str, primary: Option<usize>) -> Option<boundaries::MateConflict> {
        if let Self::Single(j) = self {
            if j.barcode.is_some_and(|cb| cb != barcode) { return Some(j.conflict(None)); }
            return primary.and_then(|cut| j.repetitive_conflict(cut));
        }
        let Self::Repeated(anchors) = self else { return None; };
        let mut placed = anchors.iter().filter(|j| j.cut().is_some());
        if placed.clone().next().is_none() {
            let first = anchors.first()?;
            if anchors.iter().all(|j| j.barcode.is_some_and(|cb| cb != barcode)) {
                return Some(first.conflict(None));
            }
            let cut = primary?;
            if anchors.iter().all(|j| j.barcode == Some(barcode)
                && j.placement.alternatives_excluding(cut).is_some()) {
                return first.repetitive_conflict(cut);
            }
            return None;
        }
        if let Some(j) = placed.clone().find(|j| j.barcode.is_some_and(|cb| cb != barcode)) {
            return Some(j.conflict(None));
        }
        let cut = primary?;
        if let Some(j) = placed.find(|j| j.cut() != Some(cut)) {
            return Some(j.conflict(j.cut()));
        }
        anchors.iter().filter(|j| j.barcode == Some(barcode)).find_map(|j| j.repetitive_conflict(cut))
    }
}

pub(super) fn junction<'a>(
    indices: &'a [BarcodeIndex], spacer: usize, cabernet: bool,
    r1: (&[u8], &[u8]), (t, u): (&[u8], &[u8]),
) -> MateEvidence<'a> {
    const REVERSE_ME: &[u8] = b"CTGTCTCTTATACACATCT";
    let mut anchors = t.windows(REVERSE_ME.len()).enumerate().filter_map(|(j, word)| {
        // TTATA is invariant on the reverse ME in both plate protocols.
        if !word[7..12].eq_ignore_ascii_case(b"TTATA") { return None; }
        let literal = word.eq_ignore_ascii_case(REVERSE_ME);
        if !literal && !(cabernet && REVERSE_ME.iter().zip(word).all(|(&expected, base)| {
            let b = base.to_ascii_uppercase();
            b == expected || (expected == b'C' && b == b'T')
        })) { return None; }
        if u[j..j + word.len()].iter().any(|&v| v < 53) { return None; }
        let barcode = barcode_at(indices, j + word.len() + spacer, t, u);
        // A converted anchor needs independent support from both the raw barcode and the insert.
        if !literal && barcode.is_none() { return None; }
        let placement = match overlap(j, spacer, r1, (t, u)) {
            // Establish the physical cut before comparing junctions or deciding the R1 fate.
            Placement::Absent if literal && barcode.is_some_and(|id| {
                r1.0.starts_with(id.as_bytes()) && r1.1[..id.len()].iter().all(|&v| v >= 53)
            }) => corroborated_cut(j, spacer, r1, (t, u)).map_or(Placement::Absent, Placement::Unique),
            other => other,
        };
        if placement.cut().is_none() && (!literal || barcode.is_none()) { return None; }
        Some(Junction { barcode, me_start: j, placement, standalone_literal: literal })
    });
    let Some(first) = anchors.next() else { return MateEvidence::Absent; };
    let Some(second) = anchors.next() else { return MateEvidence::Single(first); };
    let mut all: Vec<_> = [first, second].into_iter().chain(anchors).collect();
    if let Some(index) = all.iter().position(|j| j.cut().is_some()) {
        let chosen = &all[index];
        // An unplaced motif cannot overrule a placed junction. Repeated copies
        // of the same independently placed barcode and boundary give one answer.
        if chosen.barcode.is_some() && all.iter().all(|j| match j.placement {
            Placement::Absent => true,
            Placement::Unique(_) => (j.barcode, j.cut()) == (chosen.barcode, chosen.cut()),
            Placement::Repetitive { .. } => false,
        }) {
            let mut agreed = all.swap_remove(index);
            agreed.standalone_literal = false;
            return MateEvidence::Single(agreed);
        }
    }
    MateEvidence::Repeated(all)
}

fn barcode_at<'a>(indices: &'a [BarcodeIndex], start: usize, t: &[u8], u: &[u8]) -> Option<&'a str> {
    let visible = t.get(start..)?.iter().zip(u.get(start..)?)
        .take(10).take_while(|(b, v)| **v >= 63 && complement(**b).is_some()).count();
    if visible < 8 { return None; }
    // A partially visible longer design barcode can compete with a complete shorter one.
    let matches = |code: &str| code.bytes().rev().zip(&t[start..start + visible])
        .all(|(b, &r)| complement(r) == Some(b));
    let mut barcodes = indices.iter().flat_map(|index| &index.plate_barcodes).filter(|c| matches(c));
    let id = barcodes.next()?;
    if barcodes.next().is_some() || id.len() > visible { return None; }
    Some(id)
}

fn overlap(j: usize, spacer: usize, (s, q): (&[u8], &[u8]), (t, u): (&[u8], &[u8])) -> Placement {
    if j < WINDOW { return Placement::Absent; }
    let search = 26 + spacer..55 + spacer;
    let mut cuts = search.clone().filter(|&cut| {
        let begin = cut - LEN_GAP_AFTER_ME;
        s.get(begin..begin + WINDOW).is_some_and(|window| window.iter().enumerate().all(|(i, &b)| {
            complement(t[j - 1 - i].to_ascii_uppercase()) == Some(b.to_ascii_uppercase())
                && q[begin + i].max(u[j - 1 - i]) >= 53
        }))
    });
    let Some(first) = cuts.next() else { return Placement::Absent; };
    let Some(second) = cuts.next() else { return Placement::Unique(first); };
    // A repetitive 44-mer can fit several offsets. Compare only positions
    // observed at Q20 on both mates in every placement over the common span.
    let mut placements: Vec<_> = [first, second].into_iter().chain(cuts)
        .map(|cut| (cut, 0u8)).collect();
    let last_start = placements[placements.len() - 1].0 - LEN_GAP_AFTER_ME;
    for offset in WINDOW..j.min(s.len() - last_start) {
        let r2 = j - 1 - offset;
        let Some(base) = complement(t[r2].to_ascii_uppercase()) else { continue; };
        if u[r2] < 53 || !placements.iter().all(|&(cut, _)| {
            let i = cut - LEN_GAP_AFTER_ME + offset;
            q[i] >= 53 && matches!(s[i].to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
        }) { continue; }
        for (cut, mismatches) in &mut placements {
            if !s[*cut - LEN_GAP_AFTER_ME + offset].eq_ignore_ascii_case(&base) {
                *mismatches = mismatches.saturating_add(1);
            }
        }
    }
    // One high-quality difference could itself be a sequencing error.
    // Require a perfect placement and at least two differences at every other cut.
    let mut possible = placements.iter().filter(|(_, mismatches)| *mismatches < 2);
    if let Some(&(cut, 0)) = possible.next() {
        if possible.next().is_none() { return Placement::Unique(cut); }
    }
    let mut excluded = Vec::new();
    if placements.iter().any(|&(_, differences)| differences == 0) {
        excluded.extend(placements.iter().filter_map(|&(cut, differences)| (differences >= 2).then_some(cut)));
        placements.retain(|&(_, differences)| differences < 2);
        for cut in search {
            let begin = cut - LEN_GAP_AFTER_ME;
            let Some(window) = s.get(begin..begin + WINDOW) else { continue; };
            let disagreements = window.iter().enumerate().filter(|&(i, &base)| {
                let r = j - 1 - i;
                q[begin + i].min(u[r]) >= 53 && mate_agreement(base, t[r]) == Some(false)
            });
            if disagreements.take(2).count() == 2 { excluded.push(cut); }
        }
    }
    Placement::Repetitive { compatible: placements.into_iter().map(|(cut, _)| cut).collect(), excluded }
}

fn uncertain_seed(j: usize, start: usize, (s, q): (&[u8], &[u8]), (t, u): (&[u8], &[u8])) -> bool {
    let mut discordant = 0;
    for i in 0..WINDOW {
        let a = start + i;
        let b = j - 1 - i;
        let high = q[a].max(u[b]);
        if high < 53 { return false; }
        match mate_agreement(s[a], t[b]) {
            Some(true) => (),
            Some(false) if discordant == 0 && q[a].min(u[b]) < 53 && high >= 63 => discordant += 1,
            _ => return false,
        }
    }
    discordant == 1
}

// A complete agreeing barcode can accompany one poor base in the seed.
// Demand a second window's worth of independent, concordant observations.
fn corroborated_cut(j: usize, spacer: usize, (s, q): (&[u8], &[u8]), (t, u): (&[u8], &[u8])) -> Option<usize> {
    if j < 2 * WINDOW { return None; }
    let mut possible = (26 + spacer..55 + spacer).filter(|&cut| {
        let start = cut - LEN_GAP_AFTER_ME;
        s.get(start..start + WINDOW).is_some_and(|seed| {
            seed.iter().enumerate().filter(|&(i, &b)| mate_agreement(b, t[j-1-i]) == Some(false))
                .take(2).count() <= 1
        })
    });
    let cut = possible.next()?;
    if possible.next().is_some() { return None; }
    let begin = cut - LEN_GAP_AFTER_ME;
    if !uncertain_seed(j, begin, (s, q), (t, u)) { return None; }
    let mut confirmed = 0;
    for i in WINDOW..j.min(s.len() - begin) {
        let a = begin + i;
        let b = j - 1 - i;
        if q[a].min(u[b]) >= 53 {
            match mate_agreement(s[a], t[b]) {
                Some(false) => return None,
                Some(true) => confirmed += 1,
                None => (),
            }
        }
    }
    (confirmed >= WINDOW).then_some(cut)
}

pub(super) fn supports_primary_cut(obs: &boundaries::Observation, cb: &str, q: &[u8], cut: usize) -> bool {
    obs.reason == "all_layouts_one_well" && q[..cb.len()].iter().all(|&v| v >= 53)
        && obs.candidates.iter().any(|c| c.complete && c.insert_start == cut
            && c.barcode_start == Some(0) && c.barcode_match == Some("exact"))
}

pub(super) fn resolve<'a>(
    obs: &boundaries::Observation, policy: PlateRescue, indices: &'a [BarcodeIndex],
    lut: &[u8; 256], spacer: usize, r1: (&[u8], &[u8]), r2: (&[u8], &[u8]), evidence: &MateEvidence<'a>,
) -> Option<(&'a str, usize, Mechanism)> {
    if policy == PlateRescue::Off || obs.reason != "all_layouts_one_well"
        || matches!(evidence, MateEvidence::Repeated(_)) { return None; }
    let witness = evidence.single();
    let cb = obs.barcode.as_deref()?;
    let (s, q) = r1;
    if !s.starts_with(cb.as_bytes()) || q[..cb.len()].iter().any(|&v| v < 53) { return None; }
    // plate_boundary sorts candidates in ascending edit distance.
    let score = obs.candidates.first()?.edits;
    let best = obs.candidates.iter().take_while(|h| h.edits == score);
    if !best.clone().all(|h| h.complete) { return None; }
    if let Some(j) = witness {
        if let Some(id) = j.barcode {
            if id != cb { return None; }
            if let Some(cut) = j.cut() {
                for h in best.clone().filter(|h| h.barcode_start == Some(0) && h.barcode_match == Some("exact")) {
                    if let Some(matches) = j.supported_r1_extension(h.insert_start, spacer, (s, q), r2) {
                        return (matches >= WINDOW).then_some((id, h.insert_start, Mechanism::Paired));
                    }
                }
                return best.clone().any(|h| h.insert_start == cut).then_some((id, cut, Mechanism::Paired));
            }
        }
    }
    let start = cb.len() + spacer;
    let cut = start + ME_SEQ.len() + LEN_GAP_AFTER_ME;
    if policy != PlateRescue::Balanced
        || witness.is_some_and(|j| j.cut().is_some_and(|physical| physical != cut)
            || j.placement.alternatives_excluding(cut).is_some())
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
    fn full_overlap_can_disprove_a_unique_exact_seed_in_a_repeat() {
        let cb = "TTACCGAC";
        let indices = [BarcodeIndex::from_barcodes([cb], 8, DemuxMode::DnaOnlyTaps)];
        let mut s = [cb.as_bytes(), ME_SEQ].concat();
        s.extend_from_slice(&b"AC".repeat(23));
        s[27] = b'T';
        s.extend_from_slice(b"GGTCCGACTTAGGACCTTTGACGTAGCAATCCGGTAAGAGGTACTTACGTCTACC");
        let q = vec![73; s.len()];
        let j = 67;
        let mut t: Vec<_> = s[27..27+j].iter().rev().map(|&x| complement(x).unwrap()).collect();
        t[j - 1] = b'T'; // One R2 error makes the 44-mer fit two bases downstream.
        t.extend_from_slice(b"CTGTCTCTTATACACATCT");
        t.extend(cb.bytes().rev().map(|x| complement(x).unwrap()));
        let mut u = vec![73; t.len()];
        u[j - 1] = 52;
        let assess = |u: &[u8]| {
            let evidence = junction(&indices, 0, false, (&s, &q), (&t, u));
            let placed = evidence.single().unwrap();
            assert_eq!(placed.cut(), Some(38));
            placed.supported_r1_extension(36, 0, (&s, &q), (&t, u))
        };
        assert_eq!(assess(&u), Some(j - WINDOW));
        u[j - 1] = 53;
        assert_eq!(assess(&u), None);
        u[j - 1] = 52;
        let mut kept = false;
        for i in WINDOW..j {
            if s[27 + i] != s[29 + i] {
                if kept { u[j - 1 - i] = 52; }
                kept = true;
            }
        }
        assert!(kept);
        assert_eq!(assess(&u), None);
    }

    #[test]
    fn repetitive_overlap_requires_two_shared_high_quality_differences() {
        let mut s = vec![b'C'; 27];
        s.extend_from_slice(&[b'A'; 45]);
        s.extend_from_slice(b"GTCAGTC");
        let q = vec![63; s.len()];
        let place = |span, s: &[u8], q: &[u8], mate_quality: u8| {
            let t: Vec<_> = s[27..27 + span].iter().rev().map(|&b| complement(b).unwrap()).collect();
            let mut u = vec![63; span];
            u[0] = mate_quality;
            overlap(span, 0, (s, q), (&t, &u)).cut()
        };
        assert_eq!(place(44, &s, &q, 63), None);
        assert_eq!(place(45, &s, &q, 63), None);
        assert_eq!(place(46, &s, &q, 52), None);
        assert_eq!(place(46, &s, &q, 53), Some(36));
        assert_eq!(place(46, &s[..73], &q[..73], 63), None);
        let mut low = q.clone();
        low[73] = 52; // A competing placement lacks one shared Q20 observation.
        assert_eq!(place(46, &s, &low, 63), None);
    }

    #[test]
    fn repetitive_cut_alternatives_respect_the_shared_extension() {
        let s = [[b'N'; 27].as_slice(), &[b'A'; 51], &[b'C'; 20]].concat();
        let q = vec![63; s.len()];
        let mut t = [b'T'; 48];
        let u = [63; 48];
        let placed = overlap(t.len(), 0, (&s, &q), (&t, &u));
        // Cuts 36–43 match the seed. Cut 40 has one disagreement outside it.
        assert_eq!(placed.alternatives_excluding(41), Some([36, 37, 38, 39, 40].as_slice()));
        assert_eq!(placed.alternatives_excluding(40), None);
        t[0] = b'C'; // Every placement now disagrees somewhere in the extension.
        assert_eq!(overlap(t.len(), 0, (&s, &q), (&t, &u)).alternatives_excluding(41), None);
    }

    #[test]
    fn one_uncertain_seed_base_requires_an_independent_concordant_window() {
        let mut s = vec![b'C'; 27];
        s.extend_from_slice(b"ACGTACCTAGGCTTAAGAGGCTTCCGTAATGTACATGATCGGCCCTATCGGTGACTGACCTTCAAGTCGCCTCGACTGGGTTAGTCATAGCC");
        let j = 88;
        let mut t: Vec<_> = s[27..27+j].iter().rev().map(|&base| complement(base).unwrap()).collect();
        let mut q = vec![63; s.len()];
        let mut u = vec![53; t.len()];
        let evaluate = |q: &[u8], t: &[u8], u: &[u8]| corroborated_cut(t.len(), 0, (&s, q), (t, u));
        let i = j-1-7;
        t[i] = if t[i] == b'C' { b'T' } else { b'C' };
        u[i] = 52;
        assert_eq!(evaluate(&q, &t, &u), Some(36));
        q[27+7] = 62;
        assert_eq!(evaluate(&q, &t, &u), None);
        q[27+7] = 52;
        u[i] = 63;
        assert_eq!(evaluate(&q, &t, &u), Some(36));
        q[27+7] = 53;
        assert_eq!(evaluate(&q, &t, &u), None);
        q[27+7] = 52;
        u[0] = 52;
        assert_eq!(evaluate(&q, &t, &u), None);
        u[0] = 53;
        assert_eq!(evaluate(&q, &t[1..], &u[1..]), None);
        t[0] = if t[0] == b'C' { b'T' } else { b'C' };
        assert_eq!(evaluate(&q, &t, &u), None);
    }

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
            let evidence = junction(&indices, spacer, false, (&s, q), (t, u));
            resolve(obs, policy, &indices, &table, spacer, (&s, q), (t, u), &evidence)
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
        let mut shifted = t.clone();
        for (r, &b) in shifted[..44].iter_mut().zip(s[cut-10..cut+34].iter().rev()) {
            *r = complement(b).unwrap();
        }
        assert_eq!(junction(&indices, spacer, false, (&s, &q), (&shifted, &u)).single().unwrap().cut(), Some(cut - 1));
        assert_eq!(select(PlateRescue::Balanced, &obs, &q, &shifted, &u), None);
        q[start + 18] = 53;
        assert_eq!(select(PlateRescue::Balanced, &obs, &q, &t, &u), None);
        u[last] = 63;
        q[0] = 52;
        assert_eq!(select(PlateRescue::Paired, &obs, &q, &t, &u), None);
        q[0] = 53;
        let longer = format!("AA{cb}");
        let mixed = [BarcodeIndex::from_barcodes([cb], 8, DemuxMode::DnaOnlyTaps),
                     BarcodeIndex::from_barcodes([longer.as_str()], 10, DemuxMode::DnaOnlyTaps)];
        let evidence = junction(&mixed, spacer, false, (&s, &q), (&t, &u));
        let partial = evidence.single().unwrap();
        assert_eq!((partial.barcode, partial.cut()), (None, Some(cut)));
        let mut blocked = obs;
        blocked.candidates[0].complete = false;
        assert_eq!(select(PlateRescue::Balanced, &blocked, &q, &t, &u), None);
        blocked.candidates[0].complete = true;
        blocked.reason = "best_layouts_one_well";
        assert_eq!(select(PlateRescue::Balanced, &blocked, &q, &t, &u), None);
    }

    #[test]
    fn converted_reverse_me_needs_physical_overlap_and_a_complete_raw_barcode() {
        let cb = "TTACCGAC";
        let indices = [BarcodeIndex::from_barcodes([cb], 8, DemuxMode::DnaOnly)];
        let s = [cb.as_bytes(), ME_SEQ, b"ACGTACGTT", b"GCGATCTTTGAGTCCAATGTCAGCTTGATACCCGTAAAT"].concat();
        let q = vec![63; s.len()];
        let mut t: Vec<_> = s[27..71].iter().rev().map(|&b| complement(b).unwrap()).collect();
        t.extend_from_slice(b"TTGTCTCTTATACACATCT");
        t.extend(cb.bytes().rev().map(|b| complement(b).unwrap()));
        let mut u = vec![63; t.len()];
        let check = |cabernet, t: &[u8], u: &[u8]| junction(&indices, 0, cabernet, (&s, &q), (t, u)).single()
            .map(|j| (j.barcode, j.cut()));
        assert_eq!(check(true, &t, &u), Some((Some(cb), Some(36))));
        assert_eq!(check(false, &t, &u), None);
        u[44] = 52;
        assert_eq!(check(true, &t, &u), None);
        u[44] = 53;
        t[..63].make_ascii_lowercase();
        assert_eq!(check(true, &t, &u), Some((Some(cb), Some(36))));
        assert_eq!(check(true, &t[..70], &u[..70]), None);
        t[45] = b'C'; // T to C is not a conversion of the reverse ME.
        assert_eq!(check(true, &t, &u), None);
        t[45] = b'T';
        t[0] = b'N';
        assert_eq!(check(true, &t, &u), None);
    }
}
