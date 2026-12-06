use super::*;
use triple_accel::levenshtein::{levenshtein_search_simd_with_opts, LEVENSHTEIN_COSTS};
use triple_accel::SearchType;

const MAX_EDITS: u32 = 3;

fn visit_matches<'a>(
    r1: &[u8],
    indices: &'a [BarcodeIndex],
    lut: &[u8; 256],
    spacer: usize,
    best_only: bool,
    mut visit: impl FnMut(u32, &'a BarcodeIndex, &[u8], BarcodeMatch<'a>, usize, usize),
) {
    let pattern = ME_SEQ.map(|b| lut[b as usize]);
    for index in indices {
        let n = index.barcode_len;
        for barcode_end in [n, n - 1, n + 1] {
            let start = barcode_end + spacer;
            let Some(tail) = r1.get(start..) else {
                continue;
            };
            let observed = &r1[barcode_end.saturating_sub(n)..barcode_end];
            let barcode = index.lookup(observed);
            if barcode == BarcodeMatch::None {
                continue;
            }
            if best_only
                && tail.len() >= pattern.len()
                && pattern
                    .iter()
                    .zip(tail)
                    .all(|(&p, &b)| p == lut[b as usize])
            {
                visit(0, index, observed, barcode, start, pattern.len());
                continue;
            }
            let mut target = [0; ME_SEQ.len() + MAX_EDITS as usize];
            let len = tail.len().min(target.len());
            for (base, &raw) in target.iter_mut().zip(tail) {
                *base = lut[raw as usize];
            }
            for hit in levenshtein_search_simd_with_opts(
                &pattern,
                &target[..len],
                MAX_EDITS,
                SearchType::All,
                LEVENSHTEIN_COSTS,
                true,
            ) {
                visit(hit.k, index, observed, barcode, start, hit.end);
            }
        }
    }
}

pub(super) fn process_read<'a>(
    r1: &[u8],
    indices: &'a [BarcodeIndex],
    lut: &[u8; 256],
    spacer: usize,
) -> ProcResult<'a> {
    let mut best_score = MAX_EDITS + 1;
    let mut permitted_well = BarcodeMatch::None;
    let mut best = ProcResult::unmatched();
    visit_matches(
        r1,
        indices,
        lut,
        spacer,
        true,
        |score, _, _, barcode, start, length| {
            let trim = start + length + LEN_GAP_AFTER_ME;
            // Keep the well across all permitted scores, including a competing shifted barcode.
            permitted_well = match permitted_well {
                BarcodeMatch::None => barcode,
                prior if prior == barcode => prior,
                _ => BarcodeMatch::Ambiguous,
            };
            let result = match barcode {
                BarcodeMatch::Unique { id } if trim < r1.len() => ProcResult::assigned(id, trim),
                BarcodeMatch::Ambiguous if trim < r1.len() => {
                    ProcResult::rejected(TerminalFate::Ambiguous)
                }
                _ => ProcResult::unmatched(),
            };
            if score < best_score {
                best_score = score;
                best = result;
            } else if score == best_score && best != result {
                best = ProcResult::rejected(TerminalFate::Ambiguous);
            }
        },
    );
    best.all_wells_agree = matches!(permitted_well, BarcodeMatch::Unique { .. });
    best
}

pub(super) fn plate_boundary(
    r1: &[u8],
    quality: &[u8],
    indices: &[BarcodeIndex],
    lut: &[u8; 256],
    spacer: usize,
) -> Result<boundaries::Observation> {
    use boundaries::Candidate;
    let mut hits = Vec::new();
    visit_matches(
        r1,
        indices,
        lut,
        spacer,
        false,
        |score, index, observed, barcode, start, length| {
            let mut add = |id: &str| {
                let trim = start + length + LEN_GAP_AFTER_ME;
                hits.push(Candidate {
                    edits: score,
                    anchor_start: start,
                    insert_start: trim,
                    complete: trim < r1.len(),
                    barcode: Some(id.to_owned()),
                    barcode_start: Some(start - spacer - observed.len()),
                    barcode_match: Some(if observed.len() < id.len() {
                        "suffix"
                    } else if observed == id.as_bytes() {
                        "exact"
                    } else {
                        "substitution"
                    }),
                    tag: None,
                    tag_start: None,
                });
            };
            match barcode {
                BarcodeMatch::Unique { id } => add(id),
                BarcodeMatch::Ambiguous => {
                    for id in &index.plate_barcodes {
                        let key = id.as_bytes();
                        if (observed.len() < key.len() && observed == &key[1..])
                            || (observed.len() == key.len()
                                && key.iter().zip(observed).filter(|(a, b)| a != b).count() == 1)
                        {
                            add(id);
                        }
                    }
                }
                BarcodeMatch::None => {}
            }
        },
    );
    hits.sort();
    hits.dedup();
    let min = hits
        .first()
        .context("ambiguous plate read has no candidate")?
        .edits;
    let best: Vec<_> = hits.iter().take_while(|c| c.edits == min).collect();
    let id = &best[0].barcode;
    let same = best.iter().all(|c| c.barcode == *id);
    let reason = if !same {
        "best_layouts_multiple_wells"
    } else if hits.iter().all(|c| c.barcode == *id) {
        "all_layouts_one_well"
    } else {
        "best_layouts_one_well"
    };
    let complete = best.iter().all(|c| c.complete);
    let exact: Vec<_> = best
        .iter()
        .filter(|c| c.barcode_match == Some("exact"))
        .collect();
    let exact_priority = !same
        && complete
        && !exact.is_empty()
        && best.iter().all(|c| c.barcode_match != Some("suffix"))
        && exact.iter().all(|c| {
            (c.barcode.as_ref(), c.insert_start)
                == (exact[0].barcode.as_ref(), exact[0].insert_start)
        });
    let full: Vec<_> = best
        .iter()
        .filter(|c| c.insert_start == c.anchor_start + ME_SEQ.len() + LEN_GAP_AFTER_ME)
        .collect();
    let low_q = same
        && complete
        && full.len() == 1
        && best.iter().any(|c| c.insert_start != full[0].insert_start)
        && {
            let start = full[0].anchor_start;
            let differences: Vec<_> = ME_SEQ
                .iter()
                .enumerate()
                .filter(|(j, b)| lut[**b as usize] != lut[r1[start + j] as usize])
                .collect();
            !differences.is_empty()
                && differences.len() == min as usize
                && differences.iter().all(|(j, _)| quality[start + j] < 53)
        };
    Ok(boundaries::Observation {
        reason,
        barcode: if same { id.clone() } else { None },
        exact_priority,
        low_q,
        r2_conflict: None,
        candidates: hits,
    })
}
