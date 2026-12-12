"""Conversion-aware single-cell SNV memberships from read-only Bismark BAMs."""

from __future__ import annotations

import sys

_LOADED_MODULE_CODE = sys._getframe().f_code

from bisect import bisect_left
from collections import Counter, defaultdict
from .science import _require_sam_qname, _sam_tags


_BASES = "ACGT"
_BASE_BITS = {base: 1 << i for i, base in enumerate(_BASES)}
_SOURCE_BITS = {"CT": 16, "GA": 32}
_SAFE_ALTS = {"CT": frozenset("AG"), "GA": frozenset("CT")}
_MATCH = (0, 7, 8)
_QUERY = (1, 4)
_REFERENCE = (2, 3)
_NO_ADVANCE = (5, 6)


def _state_table(ref, alt):
    """For single, internally consistent template observations, encode REF/ALT."""
    table = [0] * 64
    for tag, source_bit in _SOURCE_BITS.items():
        converted_from, converted_to = tuple(tag)
        ref_bases = (ref, converted_to) if ref == converted_from else (ref,)
        alt_bases = (alt, converted_to) if alt == converted_from else (alt,)
        for base in _BASES:
            matches_ref = base in ref_bases
            matches_alt = base in alt_bases
            if matches_ref != matches_alt:
                table[source_bit | _BASE_BITS[base]] = 1 if matches_ref else 2
    return tuple(table)


_STATES = {(r, a): _state_table(r, a) for r in _BASES for a in _BASES if r != a}


def _library_map(bam):
    libraries = {}
    for row in bam.header.to_dict().get("RG", ()):
        rg = row.get("ID")
        if not isinstance(rg, str) or not rg or rg in libraries:
            raise ValueError("BAM header has a missing or duplicate RG ID")
        lib = row.get("LB")
        libraries[rg] = ("LB", lib) if lib else ("RG", rg)
    return libraries


def _read_identity(read, libraries):
    """Require a valid conversion source; never infer source from FLAG or SEQ."""
    tags = _sam_tags(read)
    tag, kind = tags.get("XG", (None, None))
    if kind != "Z" or tag not in _SOURCE_BITS:
        raise ValueError("Eligible Bismark alignment requires XG:Z:CT or XG:Z:GA")
    rg, kind = tags.get("RG", (None, None))
    if kind != "Z" or rg not in libraries:
        raise ValueError(f"Bismark record {read.query_name!r} requires a declared cell read group")
    return tag, (libraries[rg], _require_sam_qname(read.query_name, "retained Bismark BAM"))


def _reads(bam, chrom, start, end, libraries, *, sequential=False):
    previous = -1
    if sequential:
        # The retained Bismark BAM is pair-adjacent and intentionally lacks
        # an index. Auditing its original bytes uses a linear record pass.
        tid = bam.get_tid(chrom)
        if tid < 0:
            raise ValueError(f"Original audit BAM has no contig {chrom!r}")
        bam.reset()
        records = bam.fetch(until_eof=True)
    else:
        records = bam.fetch(chrom, start, end)
    for read in records:
        if read.is_unmapped:
            continue
        position = read.reference_start
        if sequential and (read.reference_id != tid or position >= end or
                           read.reference_end is None or read.reference_end <= start):
            continue
        if not sequential and position < previous:
            raise ValueError("Indexed BAM contains out-of-order aligned records")
        previous = position
        if read.is_secondary or read.is_supplementary:
            continue
        tag, key = _read_identity(read, libraries)
        seq = read.query_sequence
        if not seq or not read.cigartuples:
            raise ValueError("Eligible mapped Bismark alignment has missing SEQ or CIGAR")
        # BAM SEQ is already oriented to the reference. Under BQ0/MAPQ0/mask0
        # missing qualities, MAPQ 255, duplicates and QC-fail flags are not filters.
        yield read, seq.upper(), tag, key


def _match_blocks(read, query_length):
    """Yield reference start, query start, and size for aligned query blocks."""
    rpos, qpos = read.reference_start, 0
    for op, n in read.cigartuples:
        if n <= 0:
            raise ValueError("BAM CIGAR operation has a nonpositive length")
        if op in _MATCH:
            if qpos + n > query_length:
                raise ValueError("BAM CIGAR aligned block exceeds SEQ")
            yield rpos, qpos, n
            rpos += n
            qpos += n
        elif op in _QUERY:
            qpos += n
        elif op in _REFERENCE:
            rpos += n
        elif op not in _NO_ADVANCE:
            raise ValueError(f"Unsupported BAM CIGAR operation {op}")
    if qpos != query_length:
        raise ValueError("BAM CIGAR query span disagrees with SEQ")


def _aligned_pairs(read, seq):
    """Independent audit coordinates, ignoring padding on either axis."""
    if any(op == 6 for op, _ in read.cigartuples):
        # pysam 0.24.1 advances the query index at P. Drop P from
        # a scratch AlignedSegment used solely for this aligned-pair audit.
        # The source record, its CIGAR and the BAM are untouched.
        import pysam

        audit_read = pysam.AlignedSegment()
        # Reference ID 0 is sufficient for aligned-pair computation; only
        # reference_start and CIGAR determine positions.
        audit_read.reference_id = 0
        audit_read.reference_start = read.reference_start
        audit_read.query_sequence = seq
        audit_read.cigartuples = [(op, n) for op, n in read.cigartuples if op != 6]
        read = audit_read
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None or not 0 <= qpos < len(seq):
            raise ValueError("BAM aligned pair exceeds the query sequence")
        yield rpos, seq[qpos]


def _seeds(bam, libraries, chrom, start, end, reference, audit):
    """Find exact-safe seed alleles observed in this cell before template reduction."""
    fast, slow = set(), set()
    for read, seq, tag, _ in _reads(bam, chrom, start, end, libraries):
        allowed = _SAFE_ALTS[tag]
        for rpos, qpos, n in _match_blocks(read, len(seq)):
            left = max(rpos, start)
            right = min(rpos + n, end)
            if left >= right:
                continue
            r0, q0, width = left - start, qpos + left - rpos, right - left
            refs, calls = reference[r0:r0 + width], seq[q0:q0 + width]
            if refs == calls:
                continue
            fast.update(
                (left + i + 1, ref, base)
                for i, (ref, base) in enumerate(zip(refs, calls))
                if base != ref and base in allowed and ref in _BASE_BITS
            )
        if audit:
            for rpos, base in _aligned_pairs(read, seq):
                if start <= rpos < end:
                    ref = reference[rpos - start]
                    safe = (tag == "CT" and base in ("A", "G")) or (tag == "GA" and base in ("C", "T"))
                    if safe and ref in "ACGT" and ref != base:
                        slow.add((rpos + 1, ref, base))
    if audit and fast != slow:
        raise ValueError(f"Independent seed scan disagrees for {chrom}:{start}-{end}")
    return fast


def _template_states(bam, libraries, chrom, start, end, positions):
    """Collapse an overlapping template to a base and source mask at each site."""
    observed = defaultdict(dict)
    for read, seq, tag, key in _reads(bam, chrom, start, end, libraries):
        source = _SOURCE_BITS[tag]
        for rpos, qpos, n in _match_blocks(read, len(seq)):
            begin = bisect_left(positions, rpos)
            stop = bisect_left(positions, rpos + n, begin)
            for i in range(begin, stop):
                pos = positions[i]
                bits = _BASE_BITS.get(seq[qpos + pos - rpos])
                if bits is not None:
                    states = observed[pos]
                    states[key] = states.get(key, 0) | source | bits
    return observed


def _membership(template_masks, allele_tables):
    flags = 0
    for mask in template_masks:
        # Masks with contradictory base or source observations have table value 0.
        flags |= allele_tables[mask]
        if flags == 3:
            break
    return flags


def _audit_membership(bam, libraries, chrom, start, end, alleles_by_pos, *, reference=None):
    """Scalar cell/locus recount from aligned pairs, without using production bit tables."""
    sites = defaultdict(lambda: defaultdict(set))
    seeds = set()
    for read, seq, tag, key in _reads(bam, chrom, start, end, libraries, sequential=reference is not None):
        for pos, base in _aligned_pairs(read, seq):
            if base in "ACGT":
                if pos in alleles_by_pos:
                    sites[pos][key].add((tag, base))
                if reference is not None and start <= pos < end:
                    ref = reference[pos - start]
                    safe = (tag == "CT" and base in ("A", "G")) or (tag == "GA" and base in ("C", "T"))
                    if safe and ref in "ACGT" and ref != base:
                        seeds.add((pos + 1, ref, base))
    result = {}
    for pos, templates in sites.items():
        consistent = [next(iter(obs)) for obs in templates.values() if len(obs) == 1]
        for allele in alleles_by_pos[pos]:
            _, ref, alt = allele
            seen_ref, seen_alt = False, False
            for tag, base in consistent:
                matches_ref = base == ref or (
                    (tag == "CT" and ref == "C" and base == "T")
                    or (tag == "GA" and ref == "G" and base == "A")
                )
                matches_alt = base == alt or (
                    (tag == "CT" and alt == "C" and base == "T")
                    or (tag == "GA" and alt == "G" and base == "A")
                )
                seen_ref |= matches_ref and not matches_alt
                seen_alt |= matches_alt and not matches_ref
            if seen_ref or seen_alt:
                result[allele] = int(seen_ref) + 2 * int(seen_alt)
    return result, seeds


def scan_tile(bams, reference, chrom, start, end, *, forced=(), audit=False, audit_bams=None):
    """Return sorted (pos1, REF, ALT, seed_count, covered, ALT+, mixed) rows.

    bams is an ordered iterable of open coordinate-sorted, indexed pysam
    AlignmentFiles, each representing one distinct cell. reference is an open
    FastaFile. start/end are zero-based half-open; forced sites and returned
    positions are one-based. Forced candidates with zero evidence are retained.
    To audit a scratch BAM sort, pass the original open BAMs in the same cell
    order as audit_bams. This mode scans the original BAMs linearly per tile,
    independently comparing each cell's seeds and all REF/ALT memberships.
    """
    bams = tuple(bams)
    if not bams:
        raise ValueError("At least one indexed cell BAM is required")
    if audit_bams is not None:
        audit_bams = tuple(audit_bams)
        if not audit or len(audit_bams) != len(bams):
            raise ValueError("audit_bams requires audit=True and the same number of ordered cells")
    if type(start) is not int or type(end) is not int or not 0 <= start < end <= reference.get_reference_length(chrom):
        raise ValueError("Invalid zero-based half-open archive interval")
    seq = reference.fetch(chrom, start, end).upper()
    if len(seq) != end - start:
        raise ValueError("Reference returned an incomplete archive tile")
    seed_counts = Counter()
    for pos, ref, alt in forced:
        if (type(pos) is not int or not start < pos <= end or
                (ref, alt) not in _STATES or seq[pos - 1 - start] != ref):
            raise ValueError("Forced SNV is outside the tile or violates the reference allele contract")
        seed_counts[(pos, ref, alt)] = 0
    libraries = tuple(_library_map(bam) for bam in bams)
    ordered_seed_sets = []
    for bam, names in zip(bams, libraries):
        hits = _seeds(bam, names, chrom, start, end, seq, audit and audit_bams is None)
        seed_counts.update(hits)
        if audit_bams is not None:
            ordered_seed_sets.append(hits)

    ordered = sorted(seed_counts)
    if not ordered and audit_bams is None:
        return []
    alleles_by_pos = defaultdict(list)
    for allele in ordered:
        alleles_by_pos[allele[0] - 1].append(allele)
    positions = sorted(alleles_by_pos)
    cells = {allele: ([], [], []) for allele in ordered}
    for i, (bam, names) in enumerate(zip(bams, libraries)):
        observed = _template_states(bam, names, chrom, start, end, positions) if positions else {}
        expected = None
        if audit_bams is not None:
            original = audit_bams[i]
            expected, original_seeds = _audit_membership(
                original, _library_map(original), chrom, start, end, alleles_by_pos, reference=seq
            )
            if original_seeds != ordered_seed_sets[i]:
                raise ValueError(f"Original BAM seed audit disagrees for cell ordinal {i}, {chrom}:{start}-{end}")
        elif audit:
            expected, _ = _audit_membership(bam, names, chrom, start, end, alleles_by_pos)
        for pos, templates in observed.items():
            for allele in alleles_by_pos[pos]:
                _, ref, alt = allele
                flags = _membership(templates.values(), _STATES[(ref, alt)])
                if expected is not None and flags != expected.pop(allele, 0):
                    raise ValueError(f"Independent membership recount disagrees for cell ordinal {i}, {chrom}:{pos + 1}")
                if flags:
                    informative, supporting_alt, mixed = cells[allele]
                    informative.append(i)
                    if flags & 2:
                        supporting_alt.append(i)
                    if flags == 3:
                        mixed.append(i)
        if expected:
            raise ValueError(f"Independent membership recount found missing observations for cell ordinal {i}, {chrom}")
    return [
        (*allele, seed_counts[allele], *(tuple(ids) for ids in cells[allele]))
        for allele in ordered
    ]
