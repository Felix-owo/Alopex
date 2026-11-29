use super::*;
use triple_accel::levenshtein::{levenshtein_search_simd_with_opts, LEVENSHTEIN_COSTS};
use triple_accel::SearchType;

pub(super) fn process_read<'a>(
    r1: &[u8],
    dna_indices: &'a [BarcodeIndex],
    lut: &[u8; 256],
    spacer_len: usize,
) -> ProcResult<'a> {
    const MAX_EDITS: usize = 3;
    let pattern = ME_SEQ.map(|b| lut[b as usize]);
    let mut best_score = (MAX_EDITS + 1) as u32;
    let mut best = ProcResult::unmatched();
    let mut consider = |score, result| {
        if score < best_score {
            best_score = score;
            best = result;
        } else if score == best_score && best != result {
            best = ProcResult::rejected(TerminalFate::Ambiguous);
        }
    };

    for index in dna_indices {
        let n = index.len();
        for barcode_end in [n, n - 1, n + 1] {
            let start = barcode_end + spacer_len;
            let Some(tail) = r1.get(start..) else {
                continue;
            };
            let barcode = index.match_cascade(&r1[barcode_end.saturating_sub(n)..barcode_end]);
            if barcode == BarcodeMatch::None {
                continue;
            }
            let outcome = |length| {
                let trim = start + length + LEN_GAP_AFTER_ME;
                match barcode {
                    BarcodeMatch::Unique { id } if trim < r1.len() => {
                        ProcResult::assigned(id, trim)
                    }
                    BarcodeMatch::Ambiguous if trim < r1.len() => {
                        ProcResult::rejected(TerminalFate::Ambiguous)
                    }
                    _ => ProcResult::unmatched(),
                }
            };
            // An exact ME cannot recur one or two bases away. Other barcode lengths can share this start.
            if tail.len() >= pattern.len()
                && pattern
                    .iter()
                    .zip(tail)
                    .all(|(&p, &b)| p == lut[b as usize])
            {
                consider(0, outcome(pattern.len()));
                break;
            }

            // Anchor the full ME at this barcode's boundary. Keep every equally good endpoint.
            let mut target = [0; ME_SEQ.len() + MAX_EDITS];
            let len = tail.len().min(target.len());
            for (base, &raw) in target.iter_mut().zip(tail) {
                *base = lut[raw as usize];
            }
            for hit in levenshtein_search_simd_with_opts(
                &pattern,
                &target[..len],
                MAX_EDITS as u32,
                SearchType::All,
                LEVENSHTEIN_COSTS,
                true,
            ) {
                consider(hit.k, outcome(hit.end));
            }
        }
    }
    best
}
