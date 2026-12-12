"""Backend scientific processing, native reports, and integer counts."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import sys

_LOADED_MODULE_CODE = sys._getframe().f_code
import tempfile
from collections import OrderedDict
from collections.abc import Iterator, Mapping, Sequence
from contextlib import ExitStack, closing, contextmanager, suppress
from dataclasses import dataclass
from functools import lru_cache
from io import UnsupportedOperation
from itertools import compress
from pathlib import Path
from typing import Any, BinaryIO, TextIO

from .config import (
    DD_CONSENSUS,
    DD_PROTOCOLS,
    FILTER_SUMMARY_FIELDS,
    FILTER_SUMMARY_SCHEMA_VERSION,
    SAMPLE_ID_RE,
    get_protocol,
    primary_analysis_contigs,
    read_fasta_index,
    _integer,
)
from .io import (
    project_temporary_parent,
    publication_locks,
    require_distinct_paths,
    staged_native_outputs,
    sha256_file,
    stable_file_identity,
    stat_if_present,
    _close_native_stream,
    _read_json,
    atomic_write_json,
)


# Shared scientific statistics

def _native_count(token: str, *, grouped: bool = False) -> int:
    """Parse an unsigned ASCII count, optionally accepting grouped thousands."""
    if grouped and "," in token and re.fullmatch(r"[0-9]{1,3}(?:,[0-9]{3})+", token):
        token = token.replace(",", "")
    if not token.isascii() or not token.isdecimal():
        raise ValueError(f"Invalid native count: {token!r}")
    return int(token)


def _bismark_field(text: str, field: str, path: Path) -> str:
    values = {v.strip(" \t") for v in re.findall(rf"^{re.escape(field)}:([^\r\n]*)", text, re.MULTILINE)}
    if len(values) != 1 or "" in values:
        raise ValueError(f"Missing or conflicting Bismark {field} in {path}")
    return values.pop()


def _bismark_report_count(text: str, field: str, path: Path) -> int:
    try:
        return _native_count(_bismark_field(text, field, path))
    except ValueError as exc:
        raise ValueError(f"Invalid Bismark count for {field} in {path}") from exc


def _count_bam_pairs(bam: Path, samtools: str) -> int:
    result = subprocess.run(
        [samtools, "view", "-c", str(bam)],
        check=True, text=True, stdout=subprocess.PIPE,
    )
    records = int(result.stdout.strip())
    if records < 0 or records % 2:
        raise ValueError("Bismark processed BAM contains an odd or negative alignment count")
    return records // 2


def _parse_cutadapt_metrics(path: Path, mates: tuple[str, str], payload: Mapping[str, Any]) -> dict[str, int | float]:
    """Match native reports to the paired paths used for this demux. Delivery may occur after FASTQ cleanup."""
    inputs = payload.get("input")
    if (not isinstance(inputs, dict) or inputs.get("paired") is not True
            or (inputs.get("path1"), inputs.get("path2")) != mates):
        raise ValueError(f"Cutadapt report does not match the committed R1/R2 inputs: {path}")
    counts = payload.get("read_counts")
    if not isinstance(counts, dict):
        raise ValueError(f"Cutadapt JSON lacks read_counts: {path}")
    values: dict[str, int] = {}
    for key in ("input", "output", "read1_with_adapter", "read2_with_adapter"):
        value = counts.get(key)
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError(f"Cutadapt JSON has invalid read_counts.{key}: {path}")
        values[key] = value
    if values["input"] <= 0:
        raise ValueError(f"Cutadapt JSON has zero input read pairs: {path}")
    if values["read1_with_adapter"] > values["input"] or values["read2_with_adapter"] > values["input"]:
        raise ValueError(f"Cutadapt adapter count exceeds input read pairs: {path}")
    if values["output"] > values["input"]:
        raise ValueError(f"Cutadapt output exceeds input read pairs: {path}")
    filtered = counts.get("filtered")
    if not isinstance(filtered, dict) or "too_short" not in filtered:
        raise ValueError(f"Cutadapt JSON lacks read_counts.filtered: {path}")
    too_short = filtered["too_short"]
    if (type(too_short) is not int or too_short < 0 or too_short + values["output"] != values["input"]
            or any(value is not None for key, value in filtered.items() if key != "too_short")):
        raise ValueError(f"Cutadapt filtered and retained pairs disagree with input: {path}")
    # Pass one adapter per end and trim each read at most once for every protocol.
    for mate in (1, 2):
        adapters = payload.get(f"adapters_read{mate}")
        if (not isinstance(adapters, list) or len(adapters) != 1 or not isinstance(adapters[0], dict)
                or type(adapters[0].get("total_matches")) is not int
                or adapters[0]["total_matches"] != values[f"read{mate}_with_adapter"]):
            raise ValueError(f"Cutadapt R{mate} adapter matches disagree with its read count: {path}")
    return {
        "cutadapt_input_pairs": values["input"],
        "trimmed_pairs": values["output"],
        "r1_adapter_pct": 100.0 * values["read1_with_adapter"] / values["input"],
        "r2_adapter_pct": 100.0 * values["read2_with_adapter"] / values["input"],
    }


def _validate_high_cph_route(backend: str, protocol: str, role: str) -> None:
    protocols = {"biscuit": ("cabernet",), "bismark": ("cabernet", *DD_PROTOCOLS)}
    if protocol not in protocols.get(backend, ()) or role != get_protocol(protocol).high_cph_role:
        raise ValueError(f"Invalid high-CpH protocol/role identity: {backend=}, {protocol=}, {role=}")


def _check_biscuit_record_proof(payload: Mapping, sample: str, report: Path) -> None:
    if payload.get("record_read_group") != sample:
        raise ValueError(f"BISCUIT report lacks the record read group check for {sample!r}: {report}. Rerun the producing rule.")
    outside = payload.get("mapped_mapq_above_60")
    if type(outside) is not int or outside != 0:
        raise ValueError(f"BISCUIT report lacks a valid mapped MAPQ check: {report}. Rerun the producing rule.")
    if payload.get("pileup_read_fields_verified") is not True:
        raise ValueError(f"BISCUIT report lacks the AS, QUAL and MC checks: {report}. Rerun the producing rule.")
    if payload.get("physical_mates_verified") is not True:
        raise ValueError(f"BISCUIT report lacks the physical mate CIGAR and flag checks: {report}. Rerun the producing rule.")


def _read_high_cph_summary(path: Path, sample: str, backend: str) -> dict[str, object]:
    if backend == "bismark":
        return _read_filter_summary(path, sample)
    payload = _read_json(path, "high-CpH summary")
    common = {
        "schema_version",
        "backend",
        "sample",
        "metric_unit",
        "candidate_read_pairs",
        "flagged_read_pairs",
        "high_cph_fraction",
        "excluded_read_pairs",
        "filter_applied",
        "threshold",
        "protocol",
        "high_cph_role",
    }
    backend_fields = {
        "missing_metric_rows", "observed_metric_rows", "flagged_metric_rows",
        "observed_rows", "excluded_rows", "metric", "comparison",
    }
    expected = common | backend_fields
    # The filtered BAM producer adds its binding after the standalone classification step.
    if "indexed_bam_sha256" in payload:
        expected.update(("indexed_bam_sha256", "mapped_mapq_above_60", "record_read_group",
                         "pileup_read_fields_verified", "physical_mates_verified"))
    if set(payload) != expected:
        raise ValueError(
            f"High-CpH summary schema mismatch for {sample!r}: "
            f"expected={sorted(expected)}, observed={sorted(payload)}"
        )
    if "indexed_bam_sha256" in payload:
        _check_biscuit_record_proof(payload, sample, path)
    if (
        type(payload["schema_version"]) is not int
        or payload["schema_version"] != 2
        or payload["backend"] != backend
        or payload["sample"] != sample
        or payload["metric_unit"] != "read_pairs"
    ):
        raise ValueError(f"High-CpH summary identity is invalid: {path}")
    _validate_high_cph_route(backend, payload["protocol"], payload["high_cph_role"])
    candidate = _integer(payload["candidate_read_pairs"], "candidate_read_pairs", path)
    flagged = _integer(payload["flagged_read_pairs"], "flagged_read_pairs", path)
    excluded = _integer(payload["excluded_read_pairs"], "excluded_read_pairs", path)
    if flagged > candidate:
        raise ValueError(f"High-CpH flagged pairs exceed candidate pairs: {path}")
    if payload["filter_applied"] is not True:
        raise ValueError(f"High-CpH summary must record the fixed filter action: {path}")
    fraction = payload["high_cph_fraction"]
    if isinstance(fraction, bool) or not isinstance(fraction, (int, float)):
        raise ValueError(f"High-CpH summary fraction is invalid: {path}")
    expected_fraction = flagged / candidate if candidate else 0.0
    # Both backends write ratios of integer counts to JSON. Recompute the same floating-point values from those counts on load.
    if fraction != expected_fraction:
        raise ValueError(f"High-CpH summary fraction is inconsistent: {path}")
    threshold = payload["threshold"]
    if (
        isinstance(threshold, bool)
        or not isinstance(threshold, (int, float))
        or not 0 <= threshold <= 1
    ):
        raise ValueError(f"High-CpH summary threshold is invalid: {path}")
    metric_rows = _integer(payload["observed_metric_rows"], "observed_metric_rows", path)
    high_rows = _integer(payload["flagged_metric_rows"], "flagged_metric_rows", path)
    excluded_rows = _integer(payload["excluded_rows"], "excluded_rows", path)
    missing = _integer(payload["missing_metric_rows"], "missing_metric_rows", path)
    total = _integer(payload["observed_rows"], "observed_rows", path)
    # Deduplicate QNAMEs within each class. Each unflagged template has at least one row at or below the threshold.
    for pairs, rows in ((candidate, metric_rows), (flagged, high_rows), (excluded, excluded_rows)):
        if pairs > rows or bool(pairs) != bool(rows):
            raise ValueError(f"BISCUIT High-CpH row accounting is inconsistent: {path}")
    if (
        missing + metric_rows + excluded_rows != total
        or candidate - flagged > metric_rows - high_rows
        or (threshold == 1 and flagged)
        or payload["metric"] != "CpH_retention"
        or payload["comparison"] != ">"
    ):
        raise ValueError(f"BISCUIT High-CpH row accounting is inconsistent: {path}")
    return payload


# BISCUIT scientific processing

BSCONV_P_COLUMNS = 9
BISCUIT_PILEUP_STATS_SCHEMA = 2


def _read_biscuit_pileup_stats(path: str | Path, sample: str) -> dict:
    """Read the cell and VCF identity recorded by the pileup producer."""
    value = json.loads(Path(path).read_text(encoding="utf-8"))
    if (not isinstance(value, dict) or type(value.get("schema_version")) is not int
            or value["schema_version"] != BISCUIT_PILEUP_STATS_SCHEMA or value.get("sample") != sample):
        raise ValueError(f"BISCUIT pileup stats schema/sample mismatch: {path}. Rerun the pileup rule.")
    digest = value.get("vcf_text_sha256")
    if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ValueError(f"BISCUIT pileup stats requires the VCF SHA-256: {path}")
    for field in ("mapped_reads", "variant_records"):
        if type(value.get(field)) is not int or value[field] < 0:
            raise ValueError(f"BISCUIT pileup stats requires a nonnegative integer {field}: {path}")
    if (type(value.get("empty")) is not bool
            or value["empty"] != (value["variant_records"] == 0)
            or (value["mapped_reads"] == 0 and value["variant_records"] != 0)):
        raise ValueError(f"BISCUIT pileup stats empty/count accounting mismatch: {path}")
    return value


_BISCUIT_CONTEXT_TAGS = re.compile(rb"(?:^|;)(CX|N5)(?:=([^;]*))?(?=;|$)")
_BISCUIT_FIVE_BASES = re.compile(rb"[ACGTRYSWKMBDHVN]{2}C[ACGTRYSWKMBDHVN]{2}")


# BISCUIT uppercases forward contexts. Its native reverse-complement table maps ambiguous flanks to N.
_BISCUIT_COMPLEMENT = bytes.maketrans(b"ACGTRYSWKMBDHV", b"TGCA" + b"N" * 10)


def _biscuit_is_cpg(ref: bytes, info: bytes, genomic: bytes, path: Path, line_no: int) -> bool:
    """Verify CX against native fivenuc_context. Reverse-strand N5 is already reverse complemented, and a boundary N corresponds to CN."""
    if ref != genomic[2:3]:
        raise ValueError(f"BISCUIT VCF {path} line {line_no}: REF={ref!r} disagrees with reference FASTA {genomic!r}")
    tags = _BISCUIT_CONTEXT_TAGS.findall(info)
    if ref not in (b"C", b"G"):
        if tags:
            raise ValueError(f"BISCUIT VCF {path} line {line_no}: context on a non-cytosine reference")
        return False
    context = dict(tags)
    window = context.get(b"N5", b"")
    if len(tags) != 2 or b"CX" not in context or not _BISCUIT_FIVE_BASES.fullmatch(window):
        raise ValueError(f"BISCUIT VCF {path} line {line_no}: expected one CX and one cytosine-centred N5")
    oriented = genomic if ref == b"C" else genomic[::-1].translate(_BISCUIT_COMPLEMENT)
    if window != oriented:
        raise ValueError(f"BISCUIT VCF {path} line {line_no}: N5={window!r} disagrees with reference FASTA {oriented!r}")
    if b"N" in window:
        expected = b"CN"
    elif window[3:4] == b"G":
        expected = b"CG"
    elif window[4:5] == b"G":
        expected = b"CHG"
    else:
        expected = b"CHH"
    if context[b"CX"] != expected:
        raise ValueError(f"BISCUIT VCF {path} line {line_no}: CX={context[b'CX']!r} disagrees with N5={window!r}")
    # Native CX describes the entire window. An N outside the central CG leaves the dyad known.
    return window[3:4] == b"G"


def _biscuit_vcf_header(handle: BinaryIO, sample: str, path: Path, lengths: Mapping[bytes, int],
                        mapped_reads: int) -> Iterator[bytes]:
    # Pileup derives the sample column from the input BAM basename. Production uses <Sample_ID>.dna.bam.
    header = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + f"{sample}.dna".encode()
    chemistry_seen = False
    declared = set()
    for line_no, line in enumerate(handle, 1):
        if line.startswith(b"##"):
            if re.match(rb"##contig(?:[=\s]|$)", line):
                entry = re.fullmatch(rb"##contig=<ID=(.+),length=([0-9]+)>", line.rstrip(b"\r\n"))
                if not entry or entry[1] in declared or lengths.get(entry[1]) != int(entry[2]):
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: duplicate or invalid contig for the active reference: {line!r}")
                declared.add(entry[1])
            elif re.match(rb"##chemistry(?:[=\s]|$)", line):
                chemistry = line.rstrip(b"\r\n").removeprefix(b"##chemistry=")
                if chemistry_seen or chemistry not in (b"bisulfite", b"em-seq"):
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: duplicate or incompatible chemistry {chemistry!r}")
                chemistry_seen = True
            yield line
            continue
        if line.rstrip(b"\r\n") != header:
            raise ValueError(f"BISCUIT VCF {path} line {line_no}: expected one native sample {sample}.dna")
        # The zero-mapped shortcut writes only fileformat and #CHROM. Native pileup declares every target.
        if (mapped_reads or declared) and declared != lengths.keys():
            raise ValueError(f"BISCUIT VCF {path}: incomplete contig dictionary for the active reference")
        yield line
        return
    raise ValueError(f"BISCUIT VCF {path}: missing native sample header")


def _biscuit_reference_block(fasta: BinaryIO, geometry: tuple[int, ...], start: int) -> bytes:
    """Read ahead for sorted pileup loci, padding the native five-base window at contig ends."""
    length, offset, bases, width = geometry
    first = max(0, start)
    stop = min(length, first + 8192)
    begin = offset + first // bases * width + first % bases
    last = offset + (stop - 1) // bases * width + (stop - 1) % bases
    fasta.seek(begin)
    seq = fasta.read(last - begin + 1).translate(None, b"\r\n").upper()
    if len(seq) != stop - first:
        raise ValueError(f"BISCUIT reference FASTA disagrees with its FAI: {fasta.name}")
    return b"N" * (first - start) + seq + (b"NN" if stop == length else b"")


def _biscuit_alt_matches(counts: dict[bytes, int], ref: bytes, alt: bytes | None,
                         coverage: int, fraction: bytes) -> bool:
    """Match the native top alternate, its coverage and its reported fraction to single-sample SP."""
    ignored = {ref, b"N"}
    if ref in (b"C", b"T"):
        ignored.add(b"Y")
    elif ref in (b"G", b"A"):
        ignored.add(b"R")
    # Redistribution cannot remove the only evidence for a nonreference parent.
    if alt is None:
        return not any(n and base not in ignored for base, n in counts.items())
    resolved = counts.copy()
    for code, parents in ((b"Y", (b"C", b"T")), (b"R", (b"G", b"A"))):
        if code in counts:
            supported = [base for base in parents if base == ref or counts.get(base, 0)]
            if len(supported) == 1:
                base = supported[0]
                resolved[base] = resolved.get(base, 0) + resolved.pop(code)
    alternate = resolved.get(alt, 0)
    highest = max((n for base, n in resolved.items() if base not in ignored), default=0)
    # Native qsort compares support only. Any tied top allele can be emitted.
    return (alternate > 0 and alternate == highest and coverage == resolved.get(ref, 0) + alternate
            and fraction == f"{alternate / coverage:.2f}".encode())


def _biscuit_snp_genotype(gt: bytes, gl: bytes, gq: bytes, qual: bytes, site_filter: bytes) -> None:
    """Check the single-sample site's quality and the called GT against the rounded likelihoods."""
    # A single-sample ALT has positive support. Pileup calls a genotype and uses its GQ for both site columns.
    if not gq.isdigit() or not 1 <= (quality := int(gq)) <= 255 or qual != gq:
        raise ValueError("native SNP QUAL must equal the positive sample GQ (1 to 255)")
    if site_filter != (b"PASS" if quality > 5 else b"LowQual"):
        raise ValueError("native SNP FILTER disagrees with single-sample GQ")
    genotypes = (b"0/0", b"0/1", b"1/1")
    scores = gl.split(b",")
    if (gt not in genotypes or len(scores) != 3
            or any(re.fullmatch(rb"-?[0-9]+", score) is None for score in scores)):
        raise ValueError("invalid native SNP GT, GL1 or GQ")
    likelihoods = [int(score) for score in scores]
    if min(likelihoods) < -1000:
        raise ValueError("native SNP GL1 is below its reported floor of -1000")
    if likelihoods[genotypes.index(gt)] != max(likelihoods):
        raise ValueError("native SNP GT disagrees with the most likely genotype in GL1")


# Low-depth cells repeat the same count fields at thousands of independent loci.
@lru_cache(maxsize=64)
def _biscuit_sample_counts(ref: bytes, depth: bytes, support: bytes, cv: bytes, beta: bytes,
                           snp: tuple[bytes, bytes, bytes, bytes] | None) -> tuple[int, int] | None:
    """Reconcile strand calls and native SNP fields with the same filtered base observations."""
    if not depth.isdigit():
        raise ValueError("expected a nonnegative integer DP (raw depth)")
    counts = {}
    ambiguous_prefix = 0
    if support != b".":
        # Native SP lists the reference allele first when supported, then non-N alleles.
        tokens = re.findall(rb"([A-Z])([0-9]+)", support)
        if not tokens or b"".join(base + count for base, count in tokens) != support:
            raise ValueError("malformed integer SP support")
        # At an IUPAC R/Y reference the native writer can print the same letter for the
        # reference (N bin, printed first) and for a conversion-ambiguous observation.
        if ref in (b"R", b"Y") and tokens[0][0] == ref:
            ambiguous_prefix = int(tokens.pop(0)[1])
        for base, count in tokens:
            if base in counts or (base != ref and base not in b"ACGTYR"):
                raise ValueError("invalid or duplicate SP allele")
            counts[base] = int(count)
    if ambiguous_prefix + sum(counts.values()) > int(depth):
        raise ValueError("filtered SP allele support exceeds raw depth DP")
    alt, snp_coverage, fraction = None, 0, b"."
    if snp is not None:
        alt, info, ac, fraction = snp
        ambiguity = [tag for tag in info.split(b";") if tag.partition(b"=")[0] == b"AB"]
        if alt == b"N" and ambiguity in ([b"AB=Y"], [b"AB=R"]):
            alt = ambiguity[0][-1:]
            if (alt == b"Y" and ref in (b"C", b"T")) or (alt == b"R" and ref in (b"G", b"A")):
                raise ValueError("ambiguous SNP ALT overlaps the reference allele")
        elif ambiguity or alt not in (b"A", b"C", b"G", b"T") or alt == ref:
            raise ValueError("invalid native SNP ALT or INFO/AB")
        if not ac.isdigit():
            raise ValueError("invalid native SNP AC")
        snp_coverage = int(ac)
    reference_bin = b"N" if ref in (b"Y", b"R") else ref
    candidates = [counts]
    if ambiguous_prefix:
        candidates = [{**counts, b"N": ambiguous_prefix}]
        if ref not in counts:
            candidates.append({**counts, ref: ambiguous_prefix})
    if not any(_biscuit_alt_matches(candidate, reference_bin, alt, snp_coverage, fraction) for candidate in candidates):
        raise ValueError("native SNP ALT or AC/AF1 disagrees with SP")
    if cv != b"." and not cv.isdigit():
        raise ValueError("invalid integer CV")
    coverage = 0 if cv == b"." else int(cv)
    if not coverage and beta != b".":
        raise ValueError("expected missing BT at zero or missing CV")
    if ref not in (b"C", b"G"):
        if coverage:
            raise ValueError("inconsistent SP/CV counts")
        return None
    conversion = counts.get(b"Y" if ref == b"C" else b"R", 0)
    reference_support = counts.get(ref, 0)
    opposite = counts.get(b"T" if ref == b"C" else b"A", 0)
    snp_interference = opposite > 0 and 20 * opposite >= reference_support
    if not coverage:
        # A conversion proves strand support. The nonverbose writer also omits reference-only
        # rows without a methylation observation. At a variant, SP.C/G can come from either strand.
        if not snp_interference and (conversion or (snp is None and reference_support)):
            raise ValueError("missing positive CV for a callable cytosine")
        return None
    retention = coverage - conversion
    # Opposite-strand observations also enter SP.C/G. Only the callable strand enters CV.
    if not 0 <= retention <= reference_support:
        raise ValueError("inconsistent SP/CV counts")
    if snp_interference:
        raise ValueError("positive CV at a site excluded by BISCUIT SNP interference")
    # Native vcf2bed reads BT directly. Round only the forward ratio, keeping both integer counts exact.
    if beta != f"{retention / coverage:.3f}".encode():
        raise ValueError("native BT disagrees with the retained fraction from SP and CV")
    return retention, conversion


def _biscuit_vcf_rows(
    stream: BinaryIO, path: Path, sample: str, mapped_reads: int, fai: Path,
) -> Iterator[tuple[bytes, tuple[bytes, int, int, int] | None]]:
    """Read the native header and one complete sample record per in-reference locus."""
    geometry = {name.encode(): (length, offset, bases, width) for name, length, offset, bases, width in read_fasta_index(fai)}
    lengths = {name: row[0] for name, row in geometry.items()}
    for header_lines, line in enumerate(_biscuit_vcf_header(stream, sample, path, lengths, mapped_reads), 1):
        yield line, None
    previous_format = None
    names = []
    seen_contigs = set()
    contig = None
    previous_pos = 0
    block_start = 0
    with fai.with_suffix("").open("rb") as raw, ExitStack() as stack:
        # FAI offsets refer to decompressed FASTA bytes, including for custom BGZF references.
        fasta = stack.enter_context(gzip.GzipFile(fileobj=raw)) if raw.peek(2)[:2] == b"\x1f\x8b" else raw
        for line_no, line in enumerate(stream, header_lines + 1):
            if not line.endswith(b"\n"):
                raise ValueError(f"Incomplete final BISCUIT VCF record in {path} at line {line_no}")
            fields = line.rstrip(b"\r\n").split(b"\t")
            if line.startswith(b"#") or len(fields) != 10:
                raise ValueError(f"BISCUIT VCF {path} line {line_no}: malformed single-sample record")
            if fields[8] != previous_format:
                names = fields[8].split(b":")
                if b"" in names or len(set(names)) != len(names):
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: empty or duplicate FORMAT key")
                if b"GT" in names[1:]:
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: GT must be the first FORMAT key")
                if b"DP" not in names or b"SP" not in names:
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: expected native DP and SP FORMAT keys")
                depth_index, support_index = names.index(b"DP"), names.index(b"SP")
                cv_index = names.index(b"CV") if b"CV" in names else None
                bt_index = names.index(b"BT") if b"BT" in names else None
                snp_indices = tuple(names.index(key) for key in (b"AC", b"AF1") if key in names)
                if len(snp_indices) == 1:
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: native SNP FORMAT requires both AC and AF1")
                if snp_indices:
                    if names[0] != b"GT" or b"GL1" not in names or b"GQ" not in names:
                        raise ValueError(f"BISCUIT VCF {path} line {line_no}: native SNP FORMAT requires GT, GL1 and GQ")
                    gl_index, gq_index = names.index(b"GL1"), names.index(b"GQ")
                previous_format = fields[8]
            values = fields[9].split(b":")
            if len(names) != len(values) or b"" in values:
                raise ValueError(f"BISCUIT VCF {path} line {line_no}: expected one nonempty sample value per native FORMAT key")
            if fields[0] != contig:
                contig = fields[0]
                if contig not in lengths or contig in seen_contigs:
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: unknown or repeated contig block {contig!r}")
                record_geometry = geometry[contig]
                contig_length = record_geometry[0]
                block = b""
                seen_contigs.add(contig)
                previous_pos = 0
            if not fields[1].isdigit() or (pos := int(fields[1])) <= previous_pos:
                raise ValueError(f"BISCUIT VCF {path} line {line_no}: native positions must be positive and strictly "
                                 f"increasing on {contig!r}, got {fields[1]!r} after {previous_pos}")
            previous_pos = pos
            if pos > contig_length:
                raise ValueError(f"BISCUIT VCF {path} line {line_no}: position {pos} exceeds {contig!r} length {contig_length}")
            start = pos - 3  # zero-based start of the five-base genomic window
            at = start - block_start
            if at < 0 or at + 5 > len(block):
                block_start = start
                block = _biscuit_reference_block(fasta, record_geometry, start)
                at = 0
            is_cpg = _biscuit_is_cpg(fields[3], fields[7], block[at:at + 5], path, line_no)
            snp = None
            if fields[4] != b".":
                if not snp_indices:
                    raise ValueError(f"BISCUIT VCF {path} line {line_no}: native SNP FORMAT requires GT, AC and AF1")
                snp = fields[4], fields[7], values[snp_indices[0]], values[snp_indices[1]]
            elif snp_indices:
                raise ValueError(f"BISCUIT VCF {path} line {line_no}: SNP FORMAT fields require an alternate allele")
            try:
                if snp is not None:
                    _biscuit_snp_genotype(values[0], values[gl_index], values[gq_index], fields[5], fields[6])
                counts = _biscuit_sample_counts(fields[3], values[depth_index], values[support_index],
                                                values[cv_index] if cv_index is not None else b".",
                                                values[bt_index] if bt_index is not None else b".", snp)
            except ValueError as exc:
                raise ValueError(f"BISCUIT VCF {path} line {line_no}: {exc}") from exc
            yield line, (contig, pos - 1, *counts) if is_cpg and counts is not None else None


def write_biscuit_pileup_stats(stream: BinaryIO, output: Path, sample: str, mapped_reads: int, fai: Path) -> None:
    """Count records and hash the exact VCF text during native BGZF verification."""
    digest = hashlib.sha256()
    count = 0
    for line, _ in _biscuit_vcf_rows(stream, output, sample, mapped_reads, fai):
        digest.update(line)
        count += not line.startswith(b"#")
    if mapped_reads < 0 or (mapped_reads == 0 and count):
        raise ValueError(f"BISCUIT pileup mapped reads and VCF records disagree for {sample}")
    atomic_write_json(output, {"schema_version": BISCUIT_PILEUP_STATS_SCHEMA, "sample": sample, "mapped_reads": mapped_reads,
                               "variant_records": count, "empty": count == 0, "vcf_text_sha256": digest.hexdigest()})


def _biscuit_pileup_records(
    vcf: str | Path, stats: str | Path, sample: str, fai: Path,
) -> Iterator[tuple[bytes, tuple[bytes, int, int, int] | None]]:
    """Validate the cell, chemistry, contexts and producer's VCF identity in the same traversal."""
    receipt = _read_biscuit_pileup_stats(stats, sample)
    expected = receipt["variant_records"]
    digest = hashlib.sha256()
    path = Path(vcf)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        count = 0
        for line, cpg in _biscuit_vcf_rows(handle, path, sample, receipt["mapped_reads"], fai):
            digest.update(line)
            count += not line.startswith(b"#")
            if count > expected:
                raise ValueError(f"BISCUIT VCF {path}: more than {expected} records declared for {sample}")
            yield line, cpg
        if count != expected:
            raise ValueError(f"BISCUIT VCF {path}: expected {expected} records for {sample}, observed {count}")
        if digest.hexdigest() != receipt["vcf_text_sha256"]:
            raise ValueError(f"BISCUIT VCF {path}: SHA-256 differs from pileup stats for {sample}. Rerun the pileup rule.")


def biscuit_pileup_lines(vcf: str | Path, stats: str | Path, sample: str, fai: Path) -> Iterator[bytes]:
    """Yield validated original records line by line to the native SNP and QC consumers."""
    for line, _ in _biscuit_pileup_records(vcf, stats, sample, fai):
        yield line


def emit_biscuit_cpg(vcf: str | Path, stream: TextIO, *, stats: str | Path, sample: str, fai: Path) -> None:
    """Extract integer CpG counts from SP and CV in the native single-sample VCF. BT carries a rounded fraction.

    In one BISCUIT filtering pass, reference-C BSW conversions enter SP.Y and reference-G BSC conversions enter SP.R.
    CV is retention plus conversion for the callable strand. Uninformative observations on the opposite strand
    also enter SP.C/G, making support for the reference base an upper bound for retention.
    Preserve native callability, SNP, quality, and overlap filters, as well as per-strand positions and record order. Keep both dyad rows.
    """
    for _, cpg in _biscuit_pileup_records(vcf, stats, sample, fai):
        if cpg is not None:
            chrom, start, retention, conversion = cpg
            stream.write(f"{chrom.decode()}\t{start}\t{start + 1}\t.\t{retention}\t{conversion}\n")


_SAM_QNAME = re.compile(r"[!-?A-~]{1,254}")


def _require_sam_qname(name: str | None, source: str | Path, line: int | None = None) -> str:
    """Match template identity by the full SAM QNAME. A single asterisk denotes a missing name."""
    if not name or name == "*" or _SAM_QNAME.fullmatch(name) is None:
        location = f"{source}:{line}" if line is not None else str(source)
        raise ValueError(f"Invalid or unavailable SAM QNAME in {location}: {name!r}")
    return name


def indexed_excluded_contigs(bam_path: Path, samtools: str, excluded: set[str]) -> list[tuple[str, int]]:
    """Read exact contig names and full lengths from the native index for BED queries."""
    proc = subprocess.run(
        [samtools, "idxstats", str(bam_path)],
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or f"samtools idxstats failed for {bam_path}")
    contigs = []
    for line in proc.stdout.splitlines():
        fields = line.split("\t")
        if fields and fields[0] in excluded:
            if len(fields) != 4 or not re.fullmatch(r"[0-9]+", fields[1]) or int(fields[1]) < 1:
                raise ValueError(f"Invalid samtools idxstats contig length for {fields[0]!r}: {bam_path}")
            contigs.append((fields[0], int(fields[1])))
    return contigs


def excluded_reads_from_bam(bam_path: Path, samtools: str, excluded: set[str]) -> set[str]:
    """Collect QNAMEs on excluded contigs through streamed samtools idxstats and view output."""
    contigs = indexed_excluded_contigs(bam_path, samtools, excluded)
    if not contigs:
        return set()

    # CLI regions interpret strings such as -h as an option and chr1:10-20 as an interval. Braces cannot escape every legal contig name.
    # The first BED column matches exact names while permitting indexed whole-contig queries.
    # A valid contig may start with #, which BED interprets as a comment. Use a streaming exact SAM RNAME match in that case.
    # Stream stdout and redirect stderr to a temporary file to prevent a two-pipe deadlock.
    with ExitStack() as temporary, tempfile.TemporaryFile(mode="w+t", errors="replace", dir=project_temporary_parent(bam_path)) as diagnostics:
        # An unmapped record may carry an arbitrary RNAME and POS for sorting.
        command = [samtools, "view", "-F", "4"]
        if not any(name.startswith('#') for name, _ in contigs):
            regions = temporary.enter_context(tempfile.NamedTemporaryFile(mode="w+t", encoding="utf-8", suffix=".bed", dir=project_temporary_parent(bam_path)))
            for name, length in contigs:
                regions.write(f"{name}\t0\t{length}\n")
            regions.flush()
            command.extend(["-M", "-L", regions.name])
        command.extend(["--", str(bam_path)])
        proc = subprocess.Popen(
            command,
            text=True,
            stdout=subprocess.PIPE,
            stderr=diagnostics,
            bufsize=1,
        )
        assert proc.stdout is not None
        names = set()
        try:
            for line in proc.stdout:
                if not line:
                    continue
                fields = line.rstrip("\r\n").split("\t", 3)
                if len(fields) < 3:
                    raise ValueError(f"Invalid samtools view record for {bam_path}: {line!r}")
                if fields[2] in excluded:
                    names.add(_require_sam_qname(fields[0], bam_path))
            returncode = proc.wait()
            if returncode != 0:
                diagnostics.seek(0)
                raise RuntimeError(
                    f"samtools view failed for {bam_path} (exit {returncode}): "
                    f"{diagnostics.read().strip()}"
                )
        finally:
            _close_native_stream(proc)
    return names


def _high_cph_multiqc_payload(
    sample_name: str,
    summary: Mapping[str, object],
) -> dict[str, object]:
    if summary.get("backend") == "bismark":
        return {
            "id": "dna_pipeline_bismark_nonconversion",
            "section_name": "Bismark non-conversion filtering",
            "plot_type": "table", "data": {sample_name: dict(summary)},
        }
    fraction = float(summary["high_cph_fraction"])
    row = {
        "Candidate_Read_Pairs": int(summary["candidate_read_pairs"]),
        "Flagged_Read_Pairs": int(summary["flagged_read_pairs"]),
        "High_CpH_Fraction": fraction,
        "Excluded_Read_Pairs": int(summary["excluded_read_pairs"]),
        "Threshold": float(summary["threshold"]),
    }
    return {
        "id": "bsconv_filter",
        "section_name": "High-CpH Read Assessment",
        "description": (
            f"Protocol={summary['protocol']}; high-CpH reads are interpreted as candidate cDNA contamination. "
            "They are excluded from DNA methylation pileup."
        ),
        "plot_type": "table",
        "pconfig": {
            "id": "bsconv_filter_table",
            "title": "High-CpH Read Assessment",
            "col1_header": "Sample",
        },
        "data": {sample_name: row},
    }


def _parse_excluded_contigs_json(value: str) -> set[str]:
    try:
        raw = json.loads(value)
    except json.JSONDecodeError as exc:
        raise ValueError(f"--excluded-contigs-json is invalid JSON: {exc}") from exc
    if not isinstance(raw, list) or any(
        not isinstance(value, str) or re.fullmatch(r"\S+", value) is None or "\x00" in value
        for value in raw
    ):
        raise ValueError("--excluded-contigs-json must be a JSON array of non-empty literal strings without whitespace or NUL")
    if len(set(raw)) != len(raw):
        raise ValueError("--excluded-contigs-json must not repeat a contig")
    return set(raw)


def _sort_unique_count(source: Path, destination: Path) -> int:
    """Sort into a private classification output and count validated, nonempty QNAMEs."""
    proc = subprocess.run(
        ["sort", "-u", "-o", str(destination), str(source)],
        text=True, capture_output=True,
        env={**os.environ, "LC_ALL": "C", "TMPDIR": str(source.parent)},
    )
    if proc.returncode:
        raise ValueError(proc.stderr.strip() or f"sort -u failed for {source}")
    with destination.open("rb") as handle:
        return sum(1 for _ in handle)


def _reciprocal_mates(left, right) -> bool:
    """Check each mate against the other primary record. SAM leaves unmapped coordinates unspecified."""
    return all(
        read.mate_is_unmapped == mate.is_unmapped
        and (mate.is_unmapped or (
            read.next_reference_id == mate.reference_id
            and read.next_reference_start == mate.reference_start
            and read.mate_is_reverse == mate.is_reverse
        ))
        for read, mate in ((left, right), (right, left))
    )


def _alignment_within_reference(read, lengths: Sequence[int]) -> bool:
    tid, end = read.reference_id, read.reference_end
    return (0 <= tid < len(lengths) and end is not None
            and 0 <= read.reference_start < end <= lengths[tid])


def _require_bam_base_qualities(read):
    """BAM stores Phred 0–93. A missing QUAL field cannot supply a base or mate score."""
    qualities = read.query_qualities
    if qualities is None or max(qualities, default=0) > 93:
        raise ValueError(f"BAM base qualities must be present and within Phred 0–93: {read.query_name!r}")
    return qualities


# Physical FASTQ R1, R2 order. CTOT and CTOB reverse the SAM 0x40/0x80 roles.
_BISMARK_PE_CONVERSIONS = {
    (99, 147): ("CT", ("CT", "GA")),  # OT
    (83, 163): ("GA", ("CT", "GA")),  # OB
    (147, 99): ("CT", ("GA", "CT")),  # CTOT
    (163, 83): ("GA", ("GA", "CT")),  # CTOB
}
_BISMARK_XM_BASES = {
    "CT": bytes.maketrans(b"ZXHUzxhu", b"CCCCTTTT"),
    "GA": bytes.maketrans(b"ZXHUzxhu", b"GGGGAAAA"),
}


def _require_bismark_cell(header, sample: str) -> None:
    groups = header.to_dict().get("RG", [])
    if (not SAMPLE_ID_RE.fullmatch(sample) or len(groups) != 1
            or groups[0].get("ID") != sample or groups[0].get("SM") != sample):
        raise ValueError(f"Bismark BAM requires one read group with ID and SM equal to {sample!r}")


def _sam_tags(read) -> dict:
    """Read typed SAM tags once. A repeated key has no defined interpretation."""
    tags = {}
    for key, value, kind in read.get_tags(with_value_type=True):
        if key in tags:
            raise ValueError(f"Duplicate BAM tag {key} on record {read.query_name!r}")
        tags[key] = (value, kind)
    return tags


@contextmanager
def _bismark_reference(reference: Path, reader):
    import pysam

    # An explicit index opens the reference read-only, including on standalone CLI calls.
    with pysam.FastaFile(str(reference), filepath_index=f"{reference}.fai") as fasta:
        available = dict(zip(fasta.references, fasta.lengths))
        for chrom, length in zip(reader.references, reader.lengths):
            if available.get(chrom) != length:
                raise ValueError(f"Bismark BAM/reference contig mismatch: {chrom}")
        yield fasta


def _check_bismark_xm_context(read, xm: str, xg: str, fasta) -> None:
    """Bismark calls on its CIGAR-projected reference in stored BAM query order."""
    chrom, start, end = read.reference_name, read.reference_start, read.reference_end
    forward = xg == "CT"
    ops = read.cigartuples
    flank_start = start if forward else max(0, start - 2)
    flank_end = end + 2 if forward else end
    if len(ops) == 1 and ops[0][0] in (0, 7, 8):
        genome = fasta.fetch(chrom, flank_start, flank_end)
    else:
        # Never materialize a deleted or skipped reference span. I and S contribute
        # unknown positions to the context of neighboring query bases.
        pieces = [fasta.fetch(chrom, flank_start, start)] if not forward else []
        pos = start
        for op, size in ops:
            if op in (0, 7, 8):
                pieces.append(fasta.fetch(chrom, pos, pos + size))
                pos += size
            elif op in (1, 4):
                pieces.append("X" * size)
            elif op in (2, 3):
                pos += size
        if forward:
            pieces.append(fasta.fetch(chrom, end, flank_end))
        genome = "".join(pieces)
    # A missing flanking base supplies no context. An immediate G (CT) or C (GA)
    # still determines CpG without the second neighbor.
    length = len(xm) + 2
    genome = (genome.ljust(length, "N") if forward else genome.rjust(length, "N")).upper()
    center, neighbor = ("C", "G") if forward else ("G", "C")
    for call in re.finditer("[^.]", xm):
        i = call.start()
        triplet = genome[i:i + 3]
        base, near, far = triplet if forward else triplet[::-1]
        if near == neighbor:
            kind = "z"
        elif near in "NX":
            kind = "u"
        elif far == neighbor:
            kind = "x"
        else:
            kind = "u" if far in "NX" else "h"
        if base != center or call[0].lower() != kind:
            raise ValueError(f"Bismark XM disagrees with reference context: {read.query_name!r} "
                             f"{chrom}:{start + 1} CIGAR={read.cigarstring} XG={xg} "
                             f"query offset {i}, XM={call[0]}, reference={triplet}")


def _bismark_pair_conversion(first, second, lengths: Sequence[int], sample: str, fasta) -> str:
    """Validate native paired bisulfite evidence before filtering or counting it."""
    name = first.query_name
    conversions = _BISMARK_PE_CONVERSIONS.get((first.flag, second.flag))
    if conversions is None:
        raise ValueError(f"Unexpected Bismark paired flags for {name!r}: {first.flag}, {second.flag}")
    if first.reference_id != second.reference_id or not _reciprocal_mates(first, second):
        raise ValueError(f"Bismark mate fields require a reciprocal pair on the same contig: {name!r}")
    xg, read_conversions = conversions
    for read, xr in zip((first, second), read_conversions):
        tags = _sam_tags(read)
        if tags.get("RG") != (sample, "Z"):
            raise ValueError(f"Bismark record {name!r} requires read group {sample!r}")
        if not _alignment_within_reference(read, lengths):
            raise ValueError(f"Bismark primary alignment exceeds reference bounds: {name!r}")
        try:
            xm, tag_type = tags["XM"]
            read_xr = tags["XR"]
            read_xg = tags["XG"]
        except KeyError as error:
            raise ValueError(f"Missing Bismark methylation tag for {name!r}: {error}") from error
        if read_xr != (xr, "Z") or read_xg != (xg, "Z"):
            raise ValueError(f"Bismark XR/XG disagree with paired FLAG orientation: {name!r}")
        sequence = read.query_sequence
        if tag_type != "Z" or not sequence or len(xm) != len(sequence) or xm.strip(".ZXHUzxhu"):
            raise ValueError(f"Invalid Bismark XM type, length or call symbol: {name!r}")
        offset = 0
        for op, length in read.cigartuples:
            if op in (1, 4) and xm.count(".", offset, offset + length) != length:
                raise ValueError(f"Bismark XM calls an inserted or soft-clipped base: {name!r}")
            if op in (0, 1, 4, 7, 8):  # M, I, S, = and X consume query bases.
                offset += length
        calls = xm.encode("ascii")
        expected = calls.translate(_BISMARK_XM_BASES[xg], delete=b".")
        # Dots make no claim about SEQ. Compare called bases in stored BAM query order.
        observed = bytes(compress(sequence.encode("ascii"), calls.replace(b".", b"\0")))
        if observed != expected:
            raise ValueError(f"Bismark XM disagrees with SEQ and XG: {name!r}")
        if expected:
            _check_bismark_xm_context(read, xm, xg, fasta)
    return xg


def split_pairs(
    source: Path, bio: Path, excluded: Path, excluded_contigs: set[str], sample: str, reference: Path
) -> tuple[int, int]:
    """Split paired BAM in record order, validate adjacent R1/R2 mates, and count pairs in both destinations."""
    import pysam

    counts = [0, 0]
    inputs = [source, reference, Path(f"{reference}.fai"), Path(f"{reference}.gzi")]
    with staged_native_outputs(inputs, [bio, excluded], protected=_bam_index_paths(source)) as (host_bam, exempt_bam), \
         pysam.AlignmentFile(str(source), "rb") as reader, \
         _bismark_reference(reference, reader) as fasta, \
         pysam.AlignmentFile(str(host_bam), "wb", template=reader, format_options=[b"level=1"]) as bio_out, \
         pysam.AlignmentFile(str(exempt_bam), "wb", template=reader, format_options=[b"level=1"]) as excluded_out:
        _require_bismark_cell(reader.header, sample)
        excluded_ids = {reader.get_tid(name) for name in excluded_contigs} - {-1}
        contig_lengths = reader.lengths
        records = reader.fetch(until_eof=True)
        for left in records:
            right = next(records, None)
            if right is None:
                raise ValueError("Odd number of alignment records in paired Bismark BAM")
            if left.query_name != right.query_name:
                raise ValueError("paired Bismark BAM is not mate-adjacent")
            _require_sam_qname(left.query_name, source)
            _bismark_pair_conversion(left, right, contig_lengths, sample, fasta)
            route = int(left.reference_id in excluded_ids)
            destination = excluded_out if route else bio_out
            destination.write(left)
            destination.write(right)
            counts[route] += 1
    return counts[0], counts[1]


def mask_bismark_extraction_overlap(source: Path, output: Path, sample: str, reference: Path) -> None:
    """Give physical R1 precedence where both mates have an aligned query base."""
    import pysam

    inputs = [source, reference, Path(f"{reference}.fai"), Path(f"{reference}.gzi")]
    with staged_native_outputs(inputs, [output], protected=_bam_index_paths(source)) as (staged,), \
         pysam.AlignmentFile(source, "rb") as reader, \
         _bismark_reference(reference, reader) as fasta, \
         pysam.AlignmentFile(staged, "wb", template=reader, format_options=[b"level=1"]) as writer:
        _require_bismark_cell(reader.header, sample)
        lengths = reader.lengths
        for first, second in zip(reader, reader, strict=True):
            if _require_sam_qname(first.query_name, source) != second.query_name:
                raise ValueError("paired Bismark BAM is not mate-adjacent")
            _bismark_pair_conversion(first, second, lengths, sample, fasta)
            start = max(first.reference_start, second.reference_start)
            end = min(first.reference_end, second.reference_end)
            if start < end:
                # Walk the two CIGARs in reference order. D and N leave no R1 base to count.
                blocks = iter(first.get_blocks())
                block = next(blocks, None)
                calls = bytearray(second.get_tag("XM"), "ascii")
                ref = second.reference_start
                query = 0
                for op, length in second.cigartuples:
                    if block is None or ref >= end:
                        break
                    if op in (0, 7, 8):  # M, =, X
                        while block is not None and block[0] < ref + length:
                            lo, hi = max(block[0], ref), min(block[1], ref + length)
                            if lo < hi:
                                calls[query + lo - ref:query + hi - ref] = b"." * (hi - lo)
                            if block[1] > ref + length:
                                break
                            block = next(blocks, None)
                        ref += length
                        query += length
                    elif op in (1, 4):  # I, S
                        query += length
                    elif op in (2, 3):  # D, N
                        ref += length
                second.set_tag("XM", calls.decode("ascii"), value_type="Z")
            writer.write(first)
            writer.write(second)


def run_bsconv_extraction(args) -> None:
    """Stream bsconv TSV, exclude the configured contigs, and classify high-retention QNAMEs by threshold.
    Deduplicate by pair using external sort -u and write the high-read names, summary, and MultiQC JSON."""
    _validate_high_cph_route("biscuit", args.protocol, args.high_cph_role)
    if isinstance(args.threshold, bool) or not isinstance(args.threshold, (int, float)) or not 0 <= args.threshold <= 1:
        raise ValueError("--threshold must be between 0 and 1")

    excluded = _parse_excluded_contigs_json(args.excluded_contigs_json)
    excluded_read_names: set[str] | None = None
    total = excluded_rows = metric_rows = missing_metric = 0
    high_metric_rows = 0
    bam = Path(args.alignment_bam)
    outputs = [args.high_read_names, args.summary_json]
    if args.multiqc_json is not None:
        outputs.insert(1, args.multiqc_json)

    with ExitStack() as stack:
        protected: list[Path | int] = list(_bam_index_paths(bam))
        handle = sys.stdin
        if str(args.bsconv_tsv) != "-":
            protected.append(args.bsconv_tsv)
            handle = stack.enter_context(args.bsconv_tsv.open(encoding="utf-8"))
        # A redirected stream can be the same file as an output, including through a hard link.
        try:
            protected.append(handle.fileno())
        except UnsupportedOperation:
            pass  # An in-memory stream has no filesystem identity.

        staged = stack.enter_context(staged_native_outputs([bam], outputs, protected=protected))
        scratch = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="bsconv_", dir=staged[0].parent)))
        raw_high, raw_candidate, raw_excluded = (scratch / key for key in ("high", "candidate", "excluded"))
        with (
            raw_high.open("w") as raw_high_handle,
            raw_candidate.open("w") as raw_candidate_handle,
            raw_excluded.open("w") as raw_excluded_handle,
        ):
            # Native bsconv leaves QNAMEs unescaped. A literal double quote belongs to the read identity.
            reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
            for row in reader:
                if len(row) != BSCONV_P_COLUMNS or not all(
                    re.fullmatch(r"[0-9]+", value) for value in row[:8]
                ):
                    raise ValueError(
                        f"Unexpected biscuit bsconv -p row at {args.bsconv_tsv}:{reader.line_num} "
                        f"(expect 8 nonnegative integer cytosine counts + QNAME): {row!r}"
                    )

                read_name = _require_sam_qname(row[8], args.bsconv_tsv, reader.line_num)
                if excluded_read_names is None:
                    excluded_read_names = (
                        excluded_reads_from_bam(
                            args.alignment_bam, args.samtools, excluded
                        )
                        if excluded
                        else set()
                    )
                total += 1
                if read_name in excluded_read_names:
                    excluded_rows += 1
                    raw_excluded_handle.write(read_name + "\n")
                    continue

                retained = int(row[0]) + int(row[2]) + int(row[6])
                converted = int(row[1]) + int(row[3]) + int(row[7])
                sites = retained + converted
                if sites == 0:
                    missing_metric += 1
                    continue
                metric_rows += 1
                raw_candidate_handle.write(read_name + "\n")
                if retained / sites > args.threshold:
                    high_metric_rows += 1
                    raw_high_handle.write(read_name + "\n")

        unique = scratch / "unique"
        candidate_read_pairs = _sort_unique_count(raw_candidate, unique)
        excluded_read_pairs = _sort_unique_count(raw_excluded, unique)
        flagged_read_pairs = _sort_unique_count(raw_high, staged[0])
        summary = {
            "schema_version": 2,
            "backend": "biscuit",
            "sample": args.sample_name,
            "metric_unit": "read_pairs",
            "candidate_read_pairs": candidate_read_pairs,
            "flagged_read_pairs": flagged_read_pairs,
            "high_cph_fraction": (
                flagged_read_pairs / candidate_read_pairs if candidate_read_pairs else 0.0
            ),
            "excluded_read_pairs": excluded_read_pairs,
            "filter_applied": True,
            "missing_metric_rows": missing_metric,
            "observed_metric_rows": metric_rows,
            "flagged_metric_rows": high_metric_rows,
            "observed_rows": total,
            "excluded_rows": excluded_rows,
            "threshold": args.threshold,
            "metric": "CpH_retention",
            "comparison": ">",
            "protocol": args.protocol,
            "high_cph_role": args.high_cph_role,
        }
        if args.multiqc_json is not None:
            atomic_write_json(staged[1], _high_cph_multiqc_payload(args.sample_name, summary))
        staged[-1].write_text(json.dumps(summary, indent=2) + "\n")


DUPSIFTER_STAT_FIELDS: tuple[tuple[str, str], ...] = (
    ("number of individual reads processed", "Reads_Processed"),
    ("number of reads with both reads mapped", "Both_Mapped"),
    ("number of reads with only one read mapped to the forward strand", "One_Mapped_Forward"),
    ("number of reads with only one read mapped to the reverse strand", "One_Mapped_Reverse"),
    ("number of reads with both reads marked as duplicates", "Dup_Both"),
    ("number of reads on the forward strand marked as duplicates", "Dup_Forward"),
    ("number of reads on the reverse strand marked as duplicates", "Dup_Reverse"),
    ("number of individual primary-alignment reads", "Primary_Reads"),
    ("number of individual secondary- and supplementary-alignment reads", "Secondary_Supplementary"),
    ("number of reads with no reads mapped", "No_Mapped"),
    ("number of reads with no primary reads", "No_Primary"),
)


DUPSIFTER_MQC_FIELDS = tuple(field for _label, field in DUPSIFTER_STAT_FIELDS)


def write_dupsifter_mqc(
    stat_path: str,
    out_json: str,
    demux_sample: str,
    *,
    metadata: Mapping[str, str],
    cutadapt_report: Path,
) -> None:
    """Write Dupsifter custom content from a committed DAG manifest row."""
    row = {str(key): str(value or "") for key, value in metadata.items()}
    if row.get("demux_sample") != demux_sample:
        raise ValueError(
            f"Dupsifter metadata sample mismatch: {row.get('demux_sample')!r} "
            f"!= {demux_sample!r}"
        )
    if str(row.get("downstream_dna", "")).strip().lower() != "true":
        raise ValueError(
            f"Dupsifter sample {demux_sample!r} belongs to non-DNA route "
            f"{row.get('route_id')!r}; refusing downstream DNA QC."
        )
    if row.get("dna_status") != "Pass":
        raise ValueError(
            f"Dupsifter sample {demux_sample!r} has dna_status={row.get('dna_status')!r}; "
            "refusing downstream DNA QC."
        )

    plate_id = row.get("plate_id", "")
    cell_order = row.get("cell_order", "")
    dna_bc = row.get("dna_barcode", "")
    raw_sample = row.get("raw_sample", "")
    pipeline_mode = row.get("pipeline_mode", "")
    route_id = row.get("route_id", "")

    metrics = {}
    mapping = dict(DUPSIFTER_STAT_FIELDS)
    stat = Path(stat_path)
    for line_no, line in enumerate(stat.read_text().splitlines(), start=1):
        prefix, _, content = line.partition("]")
        key, _, value = content.strip().partition(":")
        field = mapping.get(key.strip())
        if prefix != "[dupsifter" or field is None:
            continue
        try:
            count = _native_count(value.strip(), grouped=True)
        except ValueError as exc:
            raise ValueError(f"Invalid Dupsifter count at {stat}:{line_no}: {key}={value!r}") from exc
        if field in metrics and metrics[field] != count:
            raise ValueError(f"Conflicting Dupsifter count at {stat}:{line_no}: {key}={value!r}")
        metrics[field] = count
    cutadapt = _parse_cutadapt_metrics(cutadapt_report, (row["dna_r1"], row["dna_r2"]),
                                      _read_json(cutadapt_report, "Cutadapt report"))
    _dupsifter_pair_counts(metrics, stat, cutadapt["trimmed_pairs"])
    output_row = {
        "Protocol": pipeline_mode,
        "Route": route_id,
        "PlateID": plate_id,
        "Cell_Order": cell_order,
        "DNA_Barcode": dna_bc,
    }
    output_row.update(metrics)
    obj = {
        "id": "dupsifter",
        "section_name": "Dupsifter Stats",
        "description": f"Duplicate marking statistics for {demux_sample}; raw source={raw_sample}",
        "plot_type": "table",
        "pconfig": {"id": "dupsifter_table", "title": "Dupsifter Statistics", "col1_header": "Sample Name"},
        "data": {demux_sample: output_row},
    }
    atomic_write_json(out_json, obj)


def _parse_cph_methylation_pct(path: Path) -> float:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0].strip() != "BISCUITqc CpH Retention by Read Position Table":
        raise ValueError(f"Malformed BISCUIT CpH retention title: {path}")
    if len(lines) < 2:
        raise ValueError(f"BISCUIT CpH retention table lacks a header: {path}")
    reader = csv.DictReader(lines[1:], delimiter="\t", quoting=csv.QUOTE_NONE)
    required = {"ReadInPair", "Position", "Conversion/Retention", "Count"}
    fields = reader.fieldnames or []
    if len(fields) != len(set(fields)) or not required.issubset(fields):
        raise ValueError(f"Malformed BISCUIT CpH retention header: {path}")
    seen: set[tuple[str, int, str]] = set()
    retained = total = 0
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"Malformed BISCUIT CpH retention row width at {path}:{reader.line_num + 1}")
        read = row["ReadInPair"].strip()
        state = row["Conversion/Retention"].strip()
        if read not in {"1", "2"} or state not in {"C", "R"}:
            raise ValueError(f"Malformed BISCUIT CpH retention row: {path}: {row}")
        try:
            position = _native_count(row["Position"].strip())
            count = _native_count(row["Count"].strip())
        except ValueError as exc:
            raise ValueError(f"Invalid BISCUIT CpH count/position: {path}: {row}") from exc
        identity = (read, position, state)
        if identity in seen:
            raise ValueError(f"Duplicate BISCUIT CpH state: {path}: {row}")
        seen.add(identity)
        total += count
        if state == "R":
            retained += count
    return 100.0 * retained / total if total else math.nan


def _read_dupsifter_metrics(
    path: Path, sample: str, trimmed_pairs: int
) -> tuple[dict[str, int], dict[str, int]]:
    payload = _read_json(path, "Dupsifter QC")
    data = payload.get("data")
    if not isinstance(data, dict) or set(data) != {sample}:
        raise ValueError(f"Dupsifter QC must contain exactly sample {sample!r}: {path}")
    row = data[sample]
    if not isinstance(row, dict):
        raise ValueError(f"Dupsifter QC sample row is invalid: {path}")
    return row, _dupsifter_pair_counts(row, path, trimmed_pairs)


def _dupsifter_pair_counts(row: Mapping[str, object], path: Path, trimmed_pairs: int) -> dict[str, int]:
    for field in DUPSIFTER_MQC_FIELDS:
        value = row.get(field)
        if type(value) is not int or value < 0:
            raise ValueError(f"Dupsifter QC has invalid {field}: {path}")
    if row["Reads_Processed"] != row["Primary_Reads"] + row["Secondary_Supplementary"]:
        raise ValueError(f"Dupsifter alignment record counts disagree: {path}")
    for dup, mapped in (("Dup_Both", "Both_Mapped"), ("Dup_Forward", "One_Mapped_Forward"),
                        ("Dup_Reverse", "One_Mapped_Reverse")):
        if row[dup] > row[mapped]:
            raise ValueError(f"Dupsifter {dup} exceeds {mapped}: {path}")
    both = row["Both_Mapped"]
    one = row["One_Mapped_Forward"] + row["One_Mapped_Reverse"]
    unmapped = row["No_Mapped"]
    no_primary = row["No_Primary"]
    accepted = both + one
    rejected = unmapped + no_primary
    # Two mapped or two unmapped mates contribute two primary records. A one-end alignment can also retain its unmapped mate.
    min_primary = 2 * (both + unmapped) + one
    if not min_primary <= row["Primary_Reads"] <= min_primary + one or no_primary > row["Secondary_Supplementary"]:
        raise ValueError(f"Dupsifter pair categories disagree with alignment records: {path}")
    duplicate = row["Dup_Both"] + row["Dup_Forward"] + row["Dup_Reverse"]
    if accepted + rejected != trimmed_pairs:
        raise ValueError(
            "Dupsifter pair categories disagree with Cutadapt output: "
            f"accepted({accepted}) + rejected({rejected}) != trimmed({trimmed_pairs})"
        )
    return {
        "both_primary_mapped_pairs": both,
        "one_primary_mapped_pairs": one,
        "backend_accepted_pairs": accepted,
        "backend_rejected_pairs": rejected,
        "unmapped_pairs": unmapped,
        "no_primary_pairs": no_primary,
        "duplicate_pairs": duplicate,
        "postdedup_pairs": accepted - duplicate,
    }


def _biscuit_mapq_counts(path: Path, text: str) -> dict[str, int]:
    """Managed biscuit qc writes one row for unmapped reads and every MAPQ bin from 0 to 60, including zero counts."""
    lines = text.splitlines()
    if lines[:2] != ["BISCUITqc Mapping Quality Table", "MapQ\tCount"]:
        raise ValueError(f"Malformed BISCUIT MAPQ table header: {path}")
    counts: dict[str, int] = {}
    for line in lines[2:]:
        fields = line.split()
        if len(fields) != 2:
            raise ValueError(f"Malformed BISCUIT MAPQ row in {path}: {line!r}")
        label, raw_count = fields
        try:
            count = _native_count(raw_count, grouped=True)
        except ValueError as exc:
            raise ValueError(f"Invalid BISCUIT MAPQ count in {path}: {line!r}") from exc
        if label != "unmapped":
            try:
                label = str(_native_count(label))
            except ValueError as exc:
                raise ValueError(f"Invalid BISCUIT MAPQ label in {path}: {label!r}") from exc
        if label in counts:
            raise ValueError(f"Duplicate BISCUIT MAPQ category in {path}: {label!r}")
        counts[label] = count
    if counts.keys() != {"unmapped", *map(str, range(61))}:
        raise ValueError(f"BISCUIT MAPQ table requires unmapped and all bins 0–60: {path}")
    return counts


def _read_biscuit_native_mapping(path: Path) -> dict[str, object]:
    counts = _biscuit_mapq_counts(path, path.read_text(encoding="utf-8"))
    total = sum(counts.values())
    unaligned = counts["unmapped"]
    optimal = sum(counts[str(q)] for q in range(40, 61))
    return {
        "optimally_aligned_reads": optimal,
        "suboptimally_aligned_reads": total - unaligned - optimal,
        "unaligned_native_reads": unaligned,
        "native_mapping_policy": "biscuit_nonsecondary_mapq_ge_40",
        "native_mapping_unit": "nonsecondary_alignment_records_postdedup",
        "native_mapping_pct": 100.0 * optimal / total if total else 0.0,
    }


# Bismark and Droplet UMI scientific processing

def _bismark_trimmed_mates(cutadapt: Mapping[str, Any], path: Path) -> tuple[str, str]:
    """Cutadapt records both output paths verbatim even after job scratch is reclaimed."""
    argv = cutadapt.get("command_line_arguments")
    if not isinstance(argv, list) or not all(isinstance(arg, str) for arg in argv):
        raise ValueError(f"Missing Cutadapt command line for Bismark: {path}")
    if argv[-2:] != [cutadapt["input"]["path1"], cutadapt["input"]["path2"]]:
        raise ValueError(f"Cutadapt command line disagrees with its paired inputs: {path}")
    mates = []
    for flag in ("-o", "-p"):
        if argv.count(flag) != 1:
            raise ValueError(f"Missing or repeated Cutadapt output option {flag}: {path}")
        index = argv.index(flag) + 1
        if index >= len(argv) or not Path(argv[index]).is_absolute():
            raise ValueError(f"Invalid Cutadapt output path for {flag}: {path}")
        mates.append(argv[index])
    if mates[0] == mates[1]:
        raise ValueError(f"Cutadapt paired outputs coincide: {path}")
    return mates[0], mates[1]


def _bismark_cytosine_counts(text: str, path: Path, *, unmethylated_field: str,
                            pairs: int) -> dict[str, tuple[int, int]]:
    """Validate the displayed report values and retain modified and unmodified observations per context."""
    total_calls = _bismark_report_count(text, "Total number of C's analysed", path)
    lines = set(text.split("\n"))
    counts = {}
    for context in ("CpG", "CHG", "CHH"):
        label = f"{context} context"
        m = _bismark_report_count(text, f"Total methylated C's in {label}", path)
        u = _bismark_report_count(text, f"{unmethylated_field} in {label}", path)
        counts[context] = (m, u)
        n = m + u
        field = f"C methylated in {label}"
        missing = f"Can't determine percentage of methylated Cs in {label} if value was 0" in lines
        if n:
            valid = not missing and _bismark_field(text, field, path) == f"{m * 100.0 / n:.1f}%"
        else:
            valid = missing and not re.search(rf"^{re.escape(field)}:", text, re.MULTILINE)
        if not valid:
            raise ValueError(f"Bismark {context} percentage disagrees with its counts: {path}")
    if sum(m + u for m, u in counts.values()) != total_calls or (pairs == 0 and total_calls):
        raise ValueError(f"Bismark cytosine total disagrees with its counts: {path}")
    return counts


def parse_alignment_report(path: Path, trimmed_mates: tuple[str, str]) -> dict[str, int | float]:
    text = path.read_bytes().decode("utf-8")
    prefix = f"Bismark report for: {trimmed_mates[0]} and {trimmed_mates[1]} (version: "
    if not text.startswith(prefix):
        raise ValueError(f"Bismark alignment report does not match the Cutadapt outputs: {path}")
    # Paths may themselves contain newlines or option-like text. Only parse the report body.
    text = text[len(prefix):].partition("\n")[2]
    if re.search(r"^Bismark report for: ", text, re.MULTILINE):
        raise ValueError(f"Multiple Bismark alignment reports in {path}")
    total = _bismark_report_count(text, "Sequence pairs analysed in total", path)
    unique = _bismark_report_count(text, "Number of paired-end alignments with a unique best hit", path)
    no_alignment = _bismark_report_count(text, "Sequence pairs with no alignments under any condition", path)
    non_unique = _bismark_report_count(text, "Sequence pairs did not map uniquely", path)
    discarded = _bismark_report_count(
        text, "Sequence pairs which were discarded because genomic sequence could not be extracted", path,
    )
    if unique + no_alignment + non_unique != total or discarded > unique:
        raise ValueError(f"Inconsistent Bismark alignment counts in {path}")
    efficiency = f"{unique * 100.0 / total:.1f}" if total else "0"
    if _bismark_field(text, "Mapping efficiency", path) != efficiency + "%":
        raise ValueError(f"Bismark mapping efficiency disagrees with the exact report counts: {path}")
    _bismark_cytosine_counts(text, path, unmethylated_field="Total unmethylated C's", pairs=unique - discarded)
    return {
        "total": total, "unique": unique, "no_alignment": no_alignment, "non_unique": non_unique,
        "discarded": discarded, "mapping_efficiency": float(efficiency),
    }


def parse_dedup_report(path: Path, input_bam: Path) -> dict[str, int]:
    text = path.read_bytes().decode("utf-8")
    header = f"Total number of alignments analysed in {input_bam}:"
    text = text.lstrip("\n")
    if not text.startswith(header):
        raise ValueError(f"Bismark deduplication report names a different input BAM: {path}")
    value, _, text = text[len(header):].partition("\n")
    if re.search(r"^Total number of alignments analysed in ", text, re.MULTILINE):
        raise ValueError(f"Multiple Bismark deduplication reports in {path}")
    try:
        total = _native_count(value.strip(" \t"))
    except ValueError as exc:
        raise ValueError(f"Invalid Bismark deduplication total in {path}") from exc
    counts = {"total": total}
    for key, field, suffix in (
        ("removed", "Total number duplicated alignments removed", "%)"),
        ("leftover", "Total count of deduplicated leftover sequences", "% of total)"),
    ):
        value = _bismark_field(text, field, path)
        token, _, annotation = value.partition(" ")
        try:
            count = _native_count(token)
        except ValueError as exc:
            raise ValueError(f"Invalid Bismark {field} in {path}") from exc
        percent = count / total * 100.0 if total else 0.0
        if annotation != f"({percent:.2f}{suffix}":
            raise ValueError(f"Bismark deduplication percentage disagrees with {field}: {path}")
        counts[key] = count
    if counts["removed"] + counts["leftover"] != total:
        raise ValueError(f"Inconsistent Bismark deduplication counts in {path}")
    return counts


@dataclass(frozen=True)
class BismarkExtractionReport:
    pairs: int
    counts: dict[str, tuple[int, int]]

    @property
    def non_cpg_pct(self) -> float:
        """Combine original CHG and CHH observations and use their total coverage as the denominator."""
        chg_m, chg_u = self.counts["CHG"]
        chh_m, chh_u = self.counts["CHH"]
        total = chg_m + chh_m + chg_u + chh_u
        return 100.0 * (chg_m + chh_m) / total if total else math.nan


def parse_bismark_extraction_report(path: Path, sample: str) -> BismarkExtractionReport:
    text = path.read_text(encoding="utf-8")
    bam, _, text = text.partition("\n")
    if bam != f"cell_{sample}.processed.bam":
        raise ValueError(f"Bismark extraction report names a different cell BAM: {path}")
    if _bismark_field(text, "Bismark result file", path) != "paired-end (SAM format)":
        raise ValueError(f"Bismark extraction report is not paired-end: {path}")
    processed = re.findall(r"^Processed ([^\r\n]*) lines in total$", text, re.MULTILINE)
    if len(processed) != 1 or not processed[0].isascii() or not processed[0].isdecimal():
        raise ValueError(f"Invalid Bismark processed pair count in {path}")
    pairs = int(processed[0])
    if _bismark_report_count(text, "Total number of methylation call strings processed", path) != 2 * pairs:
        raise ValueError(f"Bismark methylation call strings disagree with the pair count: {path}")
    counts = _bismark_cytosine_counts(text, path, unmethylated_field="Total C to T conversions", pairs=pairs)
    return BismarkExtractionReport(pairs, counts)


def write_bismark_coverage_identity(stream: BinaryIO, identity: Path, report: Path, sample: str, protocol: str) -> None:
    """Bind observed coverage to the cell after reconciling the native CpG counts."""
    expected_sites = None
    if protocol == "cabernet":
        expected = parse_bismark_extraction_report(report, sample).counts["CpG"]
    else:
        cpg = read_droplet_umi_qc(report, sample, protocol)["contexts"]["CpG"]
        expected = cpg["methyl"], cpg["unmethyl"]
        expected_sites = cpg["strand_sites"]
    digest = hashlib.sha256()
    methyl = unmethyl = sites = 0
    for line_no, line in enumerate(stream, 1):
        fields = line.rstrip(b"\r\n").rsplit(b"\t", 2)
        if len(fields) != 3 or not fields[1].isdigit() or not fields[2].isdigit():
            raise ValueError(f"Invalid CpG coverage counts for {sample} on line {line_no}")
        m, u = int(fields[1]), int(fields[2])
        methyl += m
        unmethyl += u
        sites += m + u > 0
        digest.update(line)
    if (methyl, unmethyl) != expected or (expected_sites is not None and sites != expected_sites):
        raise ValueError(f"CpG coverage for {sample} has {methyl}/{unmethyl} at {sites} sites; "
                         f"{report} expects {expected[0]}/{expected[1]}"
                         + (f" at {expected_sites} sites" if expected_sites is not None else ""))
    atomic_write_json(identity, {"sample": sample, "protocol": protocol, "report_sha256": sha256_file(report),
                                 "coverage_text_sha256": digest.hexdigest()})


def verified_bismark_coverage(stream: BinaryIO, identity: Path, report: Path, sample: str, protocol: str) -> Iterator[bytes]:
    """Forward the exact native stream being verified. The caller publishes only after EOF."""
    record = _read_json(identity, "Bismark coverage identity")
    if (record.get("sample") != sample or record.get("protocol") != protocol
            or record.get("report_sha256") != sha256_file(report)):
        raise ValueError(f"CpG coverage identity disagrees with {sample}, {protocol} or {report}. Rerun extraction.")
    digest = hashlib.sha256()
    while block := stream.read(1024 * 1024):
        digest.update(block)
        yield block
    if record.get("coverage_text_sha256") != digest.hexdigest():
        raise ValueError(f"CpG coverage SHA-256 disagrees with extraction for {sample}. Rerun extraction.")


def _bismark_pair_reports(alignment_report: Path, dedup_report: Path | None, sample: str,
                          trimmed_mates: tuple[str, str]) -> tuple[dict[str, int | float], dict[str, int]]:
    alignment = parse_alignment_report(alignment_report, trimmed_mates)
    accepted = int(alignment["unique"]) - int(alignment["discarded"])
    if dedup_report is None:
        return alignment, {"total": accepted, "removed": 0, "leftover": accepted}
    input_bam = Path(trimmed_mates[0]).parent / "bismark" / f"{sample}_pe.bam"
    dedup = parse_dedup_report(dedup_report, input_bam)
    if dedup["total"] != accepted:
        raise ValueError(f"Bismark deduplication input disagrees with usable uniquely aligned pairs: {dedup_report}")
    return alignment, dedup


def _valid_bismark_minimum_count(value: object) -> bool:
    # The native CLI parses signed i64 before converting its validated value to u64.
    return type(value) is int and 1 <= value < 2**63


def _read_filter_summary(path: Path, sample: str) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("Bismark non-conversion summary must be an object")
    expected_fields = FILTER_SUMMARY_FIELDS
    if "retained_bam_sha256" in payload:
        expected_fields = expected_fields | {"retained_bam_sha256"}
        digest = payload["retained_bam_sha256"]
        if payload.get("protocol") != "cabernet" or not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ValueError("Invalid retained Cabernet BAM SHA-256 in Bismark filter summary")
    if set(payload) != expected_fields:
        raise ValueError(
            "Bismark non-conversion summary schema mismatch: "
            f"expected={sorted(expected_fields)}, observed={sorted(payload)}"
        )
    if (
        type(payload["schema_version"]) is not int
        or payload["schema_version"] != FILTER_SUMMARY_SCHEMA_VERSION
        or payload["backend"] != "bismark"
        or payload["metric_unit"] != "read_pairs"
    ):
        raise ValueError("Invalid Bismark non-conversion summary identity")
    if payload["sample"] != sample:
        raise ValueError(
            f"Bismark non-conversion summary sample mismatch: {payload['sample']!r}"
        )
    for field in (
        "candidate_read_pairs",
        "flagged_read_pairs",
        "excluded_read_pairs",
        "final_retained_pairs",
    ):
        if isinstance(payload[field], bool) or not isinstance(payload[field], int):
            raise ValueError(f"Bismark non-conversion summary {field} must be an integer")
    for field in ("high_cph_fraction", "threshold"):
        if isinstance(payload[field], bool) or not isinstance(
            payload[field], (int, float)
        ):
            raise ValueError(f"Bismark non-conversion summary {field} must be numeric")
    candidate = payload["candidate_read_pairs"]
    high_cph = payload["flagged_read_pairs"]
    excluded = payload["excluded_read_pairs"]
    retained = payload["final_retained_pairs"]
    fraction = payload["high_cph_fraction"]
    threshold = payload["threshold"]
    minimum_count = payload["minimum_count"]
    filter_applied = payload["filter_applied"]
    if candidate < 0 or excluded < 0 or not 0 <= high_cph <= candidate:
        raise ValueError("Invalid Bismark non-conversion summary counts")
    if retained != candidate - high_cph + excluded:
        raise ValueError(
            "Bismark non-conversion retained pairs disagree with the filter funnel: "
            f"retained={retained}, expected={candidate - high_cph + excluded} "
            f"(candidate={candidate}, flagged={high_cph}, excluded={excluded})"
        )
    expected_fraction = 0.0 if candidate == 0 else high_cph / candidate
    if fraction != expected_fraction:
        raise ValueError("Bismark non-conversion summary fraction is inconsistent")
    if not 0 <= threshold <= 1 or threshold != round(threshold * 100) / 100:
        raise ValueError("Bismark non-conversion threshold must represent a whole percentage from 0 to 100")
    if not _valid_bismark_minimum_count(minimum_count):
        raise ValueError("Bismark non-conversion minimum_count must be a positive signed 64-bit integer")
    if not isinstance(filter_applied, bool):
        raise ValueError("Bismark non-conversion filter_applied must be boolean")
    _validate_high_cph_route("bismark", payload["protocol"], payload["high_cph_role"])
    if not filter_applied:
        raise ValueError("Bismark non-conversion summary must record the fixed filter action")
    return payload




DROPLET_MIN_MAPQ = 10


DROPLET_MIN_BASEQ = 20


def droplet_umi_consensus(groups: Mapping[str, Sequence[int]]) -> tuple[int, int, int, int]:
    """Merge Hamming-1 UMIs by original abundance at each site. Prefer the majority base, break ties by mean quality, and leave remaining ties uncalled."""
    counts = {umi: int(v[0]) + int(v[1]) for umi, v in groups.items()}
    remaining = {umi: list(v) for umi, v in groups.items()}
    merged = ambiguous = methyl = unmethyl = 0
    for umi in sorted(counts, key=lambda key: (-counts[key], key)):
        if umi not in remaining:
            continue
        value = remaining[umi]
        if counts[umi] > 1 and len(remaining) > 1:
            if len(remaining) < 48:
                neighbors = [key for key in remaining if counts[key] < counts[umi]
                             and sum(a != b for a, b in zip(umi, key)) == 1]
            else:
                neighbors = [umi[:i] + alternate + umi[i + 1:] for i, base in enumerate(umi)
                             for alternate in "ACGTN" if alternate != base]
            for neighbor in neighbors:
                if neighbor in remaining and counts[neighbor] < counts[umi]:
                    other = remaining.pop(neighbor)
                    value = [a + b for a, b in zip(value, other)]
                    merged += 1
        remaining.pop(umi)
        m, u, qm, qu = value
        if m > u or (m == u and qm > qu):
            methyl += 1
        elif u > m or (m == u and qu > qm):
            unmethyl += 1
        else:
            ambiguous += 1
    return methyl, unmethyl, merged, ambiguous


def _droplet_consensus_table(sample: str, protocol: str, cpg: Mapping[str, int]) -> dict[str, Any]:
    """Generate MultiQC data from the current protocol and the same integer CpG counts."""
    policy = DD_CONSENSUS[protocol]
    return {
        "id": f"alopex_droplet_{policy.tag}_consensus",
        "section_name": f"{protocol} {policy.unit}",
        "description": f"逐胞嘧啶标签共识，标签来源 {policy.source}。M-bias 按共识前的 read-base 统计。",
        "plot_type": "table",
        "data": {sample: {
            "CpG_read_observations": cpg["read_observations"],
            policy.count_field: cpg["methyl"] + cpg["unmethyl"],
            policy.ambiguous_field: cpg[f"ambiguous_{policy.tag}s"],
            "CpG_strand_sites": cpg["strand_sites"],
        }},
    }


def call_droplet_cpg(bam: str | Path, reference: str | Path, coverage: str | Path,
                     qc: str | Path, mbias: str | Path, *, sample: str,
                     scratch: str | Path, samtools: str, threads: int = 1, protocol: str = "DD-MET5") -> None:
    """Retain all pairs in the filtered BAM and derive molecule consensus coverage per reference cytosine and UMI, QC, and read-level M-bias."""
    import pysam

    if SAMPLE_ID_RE.fullmatch(sample) is None:
        raise ValueError("Invalid Droplet sample identity")
    policy = DD_CONSENSUS[protocol]
    bam_tag = "UR" if protocol == "DD-MET5" else "ZF"
    inputs = [Path(bam), Path(reference), Path(f"{reference}.fai"), Path(f"{reference}.gzi")]
    outputs = [Path(coverage), Path(mbias), Path(qc)]
    with staged_native_outputs(inputs, outputs, protected=_bam_index_paths(Path(bam))) as (cov_file, mbias_file, qc_file), ExitStack() as stack:
        root = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="droplet_consensus_", dir=scratch)))
        converted = root / "conversion.bam"
        ordered = root / "coordinate.bam"
        pairs = umi_n = 0
        seen = set()
        with pysam.AlignmentFile(str(bam), "rb") as source, _bismark_reference(Path(reference), source) as fasta, \
             pysam.AlignmentFile(str(converted), "wb", template=source) as target:
            _require_bismark_cell(source.header, sample)
            lengths = source.lengths
            reference_lengths = dict(zip(source.references, lengths))
            iterator = iter(source)
            for first in iterator:
                second = next(iterator, None)
                name = _require_sam_qname(first.query_name, bam)
                if second is None or name != second.query_name or name in seen:
                    raise ValueError("Droplet calling requires unique, adjacent complete read pairs")
                seen.add(name)
                conversion = _bismark_pair_conversion(first, second, lengths, sample, fasta)
                read_id, _, umi = name.rpartition(":")
                if not read_id or not re.fullmatch(r"[ACGTN]{12}", umi):
                    raise ValueError(
                        f"{protocol} QNAME requires a read identifier followed by a colon and a 12 bp {policy.tag}"
                    )
                for mate, record in enumerate((first, second), 1):
                    _require_bam_base_qualities(record)
                    if record.has_tag(bam_tag) and record.get_tag(bam_tag) != umi:
                        raise ValueError(f"{bam_tag} disagrees with the {protocol} QNAME tag")
                    record.set_tag(bam_tag, umi, value_type="Z")
                    record.set_tag("YI", f"{mate}{'R' if record.is_reverse else 'F'}", value_type="Z")
                    record.is_reverse = conversion == "GA"
                    record.mate_is_reverse = conversion == "GA"
                    # mpileup treats SAM's unavailable MAPQ (255) as a numerical score.
                    if record.mapping_quality != 255:
                        target.write(record)
                pairs += 1
                umi_n += int("N" in umi)
        del seen
        subprocess.run([samtools, "sort", "-@", str(max(0, min(threads, 4) - 1)),
                        "-m", "512M", "-T", str(root / "sort"), "-o", str(ordered), str(converted)], check=True)
        converted.unlink()
        contexts = {key: {"methyl": 0, "unmethyl": 0, "read_observations": 0,
                          f"{policy.tag}_groups": 0, f"merged_{policy.tag}s": 0, f"ambiguous_{policy.tag}s": 0,
                          "strand_sites": 0} for key in ("CpG", "CHG", "CHH")}
        cycles: dict[tuple[str, str, int], list[int]] = {}
        command = [samtools, "mpileup", "-Q", str(DROPLET_MIN_BASEQ), "-q", str(DROPLET_MIN_MAPQ),
                   "-B", "-d", "0", "-f", str(reference), "--output-BP", "--output-extra", f"RLEN,{bam_tag},YI",
                   "--no-output-ins-mods", "--no-output-ins", "--no-output-ins",
                   "--no-output-del", "--no-output-del", "--no-output-ends", str(ordered)]
        with pysam.FastaFile(str(reference)) as fa, gzip.open(cov_file, "wt") as handle:
            proc = subprocess.Popen(command, stdout=subprocess.PIPE, text=True, bufsize=1024 * 1024)
            stack.callback(_close_native_stream, proc)
            reference_bases = _TapsReferenceWindow(fa)
            complement = str.maketrans("ACGT", "TGCA")
            for line in proc.stdout:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 10:
                    raise ValueError("Unexpected samtools mpileup columns")
                if int(fields[3]) == 0:
                    continue
                base = fields[2].upper()
                if base not in {"C", "G"}:
                    continue
                chrom, pos = fields[0], int(fields[1]) - 1
                if not 0 <= pos < reference_lengths.get(chrom, 0):
                    raise ValueError("Droplet pileup coordinate disagrees with reference")
                if base == "C":
                    context_seq = reference_bases.fetch(chrom, pos, min(pos + 3, reference_lengths[chrom])).upper()
                else:
                    triplet = reference_bases.fetch(chrom, max(0, pos - 2), pos + 1)
                    context_seq = triplet.upper()[::-1].translate(complement)
                if not context_seq.startswith("C"):
                    raise ValueError("Droplet pileup coordinate disagrees with reference")
                if context_seq.startswith("CG"):
                    context = "CpG"
                elif len(context_seq) == 3 and context_seq[1] in "ACT" and context_seq[2] in "ACGT":
                    context = "CHG" if context_seq[2] == "G" else "CHH"
                else:
                    continue
                bases, qualities = fields[4:6]
                positions, lengths, umis, mates = (value.split(",") for value in fields[6:10])
                if len({len(bases), len(qualities), len(positions), len(lengths), len(umis), len(mates), int(fields[3])}) != 1:
                    raise ValueError(f"Unpaired mpileup observations at {chrom}:{pos + 1}")
                methyl_base, unmethyl_base = (".", "T") if base == "C" else (",", "a")
                groups: dict[str, list[int]] = {}
                for observed, quality, position, length, umi, mate in zip(bases, qualities, positions, lengths, umis, mates):
                    if observed not in (methyl_base, unmethyl_base):
                        continue
                    if not re.fullmatch(r"[ACGTN]{12}", umi) or mate not in {"1F", "1R", "2F", "2R"}:
                        raise ValueError("Invalid Droplet pileup molecule identity")
                    state = int(observed == unmethyl_base)
                    values = groups.setdefault(umi, [0, 0, 0, 0])
                    values[state] += 1
                    values[state + 2] += ord(quality) - 33
                    cycle = int(position) if mate[1] == "F" else int(length) - int(position) + 1
                    if not 1 <= cycle <= int(length):
                        raise ValueError("Invalid Droplet pileup read position")
                    cycles.setdefault((context, mate[0], cycle), [0, 0])[state] += 1
                if not groups:
                    continue
                m, u, merged, ambiguous = droplet_umi_consensus(groups)
                stats = contexts[context]
                stats["read_observations"] += sum(v[0] + v[1] for v in groups.values())
                stats[f"{policy.tag}_groups"] += len(groups)
                stats[f"merged_{policy.tag}s"] += merged
                stats[f"ambiguous_{policy.tag}s"] += ambiguous
                stats["methyl"] += m
                stats["unmethyl"] += u
                stats["strand_sites"] += int(m + u > 0)
                if context == "CpG" and m + u:
                    handle.write(f"{chrom}\t{pos + 1}\t{pos + 1}\t{100 * m / (m + u):.8f}\t{m}\t{u}\n")
            proc.stdout.close()
            if proc.wait() != 0:
                raise RuntimeError("Droplet samtools mpileup failed")
        with mbias_file.open("w") as handle:
            handle.write(f"Alopex {protocol} read-level M-bias; MAPQ>=10, baseQ>=20, before {policy.unit}\n\n")
            for context in contexts:
                for mate in ("1", "2"):
                    handle.write(f"{context} context (R{mate})\n====================\nposition\tcount_methylated\tcount_unmethylated\t% methylation\tcoverage\n")
                    for ctx, read, cycle in sorted(cycles):
                        if ctx == context and read == mate:
                            m, u = cycles[(ctx, read, cycle)]
                            handle.write(f"{cycle}\t{m}\t{u}\t{100 * m / (m + u):.8f}\t{m + u}\n")
                    handle.write("\n")
        payload = {"schema_version": 1, "sample": sample, "dedup_policy": policy.dedup_policy,
                   "min_mapq": DROPLET_MIN_MAPQ, "min_baseq": DROPLET_MIN_BASEQ,
                   "metric_unit": policy.unit, "protocol": protocol, "tag_source": policy.source, "processed_pairs": pairs,
                   f"{policy.tag}_with_n_pairs": umi_n, "contexts": contexts,
                   **_droplet_consensus_table(sample, protocol, contexts["CpG"])}
        qc_file.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
        read_droplet_umi_qc(qc_file, sample, protocol)


def read_droplet_umi_qc(path: str | Path, sample: str, protocol: str = "DD-MET5") -> dict[str, Any]:
    """Validate per-cytosine UMI consensus counts, units, and actual options. Keep these units distinct from read-pair deduplication rates."""
    policy = DD_CONSENSUS[protocol]
    data = _read_json(Path(path), "Droplet tag consensus QC")
    for key, value in {"schema_version": 1, "sample": sample, "dedup_policy": policy.dedup_policy,
                       "min_mapq": DROPLET_MIN_MAPQ, "min_baseq": DROPLET_MIN_BASEQ,
                       "metric_unit": policy.unit, "tag_source": policy.source, "protocol": protocol}.items():
        if type(data.get(key)) is not type(value) or data.get(key) != value:
            raise ValueError(f"Invalid Droplet UMI QC {key}: {path}")
    for key in ("processed_pairs", f"{policy.tag}_with_n_pairs"):
        data[key] = _integer(data.get(key), key, Path(path))
    if not 0 <= data[f"{policy.tag}_with_n_pairs"] <= data["processed_pairs"]:
        raise ValueError("Invalid Droplet UMI pair counts")
    contexts = data.get("contexts")
    if not isinstance(contexts, dict) or contexts.keys() != {"CpG", "CHG", "CHH"}:
        raise ValueError(f"Invalid Droplet consensus contexts: {path}")
    for context, values in contexts.items():
        if not isinstance(values, dict):
            raise ValueError(f"Invalid Droplet {context} counts: {path}")
        for key in ("methyl", "unmethyl", "read_observations", f"{policy.tag}_groups", f"merged_{policy.tag}s", f"ambiguous_{policy.tag}s", "strand_sites"):
            _integer(values.get(key), key, Path(path))
        called = values["methyl"] + values["unmethyl"]
        observations = values["read_observations"]
        groups = values[f"{policy.tag}_groups"]
        merged = values[f"merged_{policy.tag}s"]
        ambiguous = values[f"ambiguous_{policy.tag}s"]
        if ((not data["processed_pairs"] and observations) or bool(called) != bool(values["strand_sites"])
                or bool(observations) != bool(groups) or bool(groups) != bool(called + ambiguous)):
            raise ValueError(f"Droplet {context} observations disagree with input pairs, groups or called sites: {path}")
        # An unresolved representative has at least two original observations. A merge also requires its representative to be strictly more abundant than its neighbor.
        if (values["strand_sites"] > called or groups + ambiguous > observations
                or (merged and observations == groups) or groups != called + merged + ambiguous):
            raise ValueError(f"Droplet {context} consensus accounting does not close: {path}")
    table = _droplet_consensus_table(sample, protocol, contexts["CpG"])
    # Python True and 1.0 compare equal to 1, but observed counts require integer values.
    if (any(data.get(key) != expected for key, expected in table.items())
            or any(type(count) is not int for count in data["data"][sample].values())):
        raise ValueError(f"Droplet MultiQC table disagrees with {sample} {protocol} CpG counts or units: {path}")
    return data


def build_metrics(
    *,
    sample: str,
    version: str,
    alignment_report: Path,
    trimmed_mates: tuple[str, str],
    dedup_report: Path,
    filter_summary: Mapping[str, Any],
    protocol: str = "cabernet",
) -> dict[str, Any]:
    """Reconcile all pair-level sources, including alignment and dedup reports and the required nonconversion filter summary.
    Validated fields must conserve counts, including retained pairs measured in the processed BAM."""
    version_lines = [line.strip() for line in version.splitlines() if line.strip()]
    if not sample or not version_lines:
        raise ValueError("sample and Bismark version are required")
    version_label = next(
        (
            line
            for line in version_lines
            if re.search(
                r"\bbismark\b.*?(?<![A-Za-z0-9])v?3(?:\.[0-9]+)+\b",
                line,
                flags=re.IGNORECASE,
            )
        ),
        "",
    )
    if not version_label:
        raise ValueError(f"Expected a Bismark 3.x version string, observed: {version!r}")
    umi_qc = read_droplet_umi_qc(dedup_report, sample, protocol) if protocol in DD_PROTOCOLS else None
    alignment, dedup = _bismark_pair_reports(
        alignment_report, None if umi_qc is not None else dedup_report, sample, trimmed_mates,
    )
    discarded_pairs = int(alignment["discarded"])
    accepted_pairs = dedup["total"]
    duplicate_pairs = dedup["removed"]
    postdedup_pairs = dedup["leftover"]

    filtered = filter_summary
    candidate_pairs = int(filtered["candidate_read_pairs"])
    excluded_pairs = int(filtered["excluded_read_pairs"])
    flagged_pairs = int(filtered["flagged_read_pairs"])
    if candidate_pairs + excluded_pairs != postdedup_pairs:
        raise ValueError(
            "Bismark filtering summary disagrees with post-dedup pairs: "
            f"candidate({candidate_pairs}) + excluded({excluded_pairs}) "
            f"!= postdedup({postdedup_pairs})"
        )
    removed_pairs = flagged_pairs

    final_retained_pairs = int(filtered["final_retained_pairs"])
    if final_retained_pairs != postdedup_pairs - removed_pairs:
        raise ValueError(
            "Bismark processed-BAM retained pairs disagree with the pair funnel: "
            f"retained={final_retained_pairs}, "
            f"expected={postdedup_pairs - removed_pairs}"
        )

    if umi_qc is not None and umi_qc["processed_pairs"] != final_retained_pairs:
        raise ValueError("Droplet caller input disagrees with non-conversion retained pairs")
    return {
        "umi_qc": umi_qc,
        "total_pairs": int(alignment["total"]),
        "accepted_pairs": accepted_pairs,
        "unmapped_pairs": int(alignment["no_alignment"]) + discarded_pairs,
        "ambiguous_pairs": int(alignment["non_unique"]),
        "duplicate_pairs": duplicate_pairs,
        "postdedup_pairs": postdedup_pairs,
        "final_retained_pairs": final_retained_pairs,
    }


def write_filter_summary(
    *,
    sample: str,
    candidate_pairs: int,
    removed_pairs: int,
    excluded_pairs: int,
    retained_pairs: int,
    percentage: float,
    minimum_count: int,
    protocol: str,
    high_cph_role: str,
    summary: Path,
    multiqc: Path,
    protected: Sequence[Path] = (),
    retained_bam: Path | None = None,
) -> None:
    """Write the schema v3 filter summary and MultiQC table JSON from counts measured by the rule.

    The retained count measured in the processed BAM must equal candidate minus removed plus excluded.
    Reject inconsistent counts before writing.
    """
    if not _valid_bismark_minimum_count(minimum_count):
        raise SystemExit("filter summary minimum_count must be a positive signed 64-bit integer")
    if (
        isinstance(percentage, bool)
        or not isinstance(percentage, (int, float))
        or percentage not in range(101)
    ):
        raise SystemExit("filter summary percentage must be a whole percentage from 0 to 100")
    _validate_high_cph_route("bismark", protocol, high_cph_role)
    pairs = (candidate_pairs, removed_pairs, excluded_pairs, retained_pairs)
    if any(isinstance(n, bool) or not isinstance(n, int) or n < 0 for n in pairs):
        raise SystemExit("filter summary counts must be non-negative integers")
    if removed_pairs > candidate_pairs:
        raise SystemExit("flagged pairs exceed candidate pairs")
    if retained_pairs != candidate_pairs - removed_pairs + excluded_pairs:
        raise SystemExit(
            "retained pairs disagree with the filter funnel: "
            f"retained={retained_pairs}, "
            f"expected={candidate_pairs - removed_pairs + excluded_pairs}"
        )
    payload = {
        "schema_version": FILTER_SUMMARY_SCHEMA_VERSION,
        "backend": "bismark",
        "sample": sample,
        "metric_unit": "read_pairs",
        "candidate_read_pairs": candidate_pairs,
        "flagged_read_pairs": removed_pairs,
        "high_cph_fraction": (
            removed_pairs / candidate_pairs if candidate_pairs else 0.0
        ),
        "excluded_read_pairs": excluded_pairs,
        "final_retained_pairs": retained_pairs,
        "threshold": percentage / 100.0,
        "minimum_count": minimum_count,
        "filter_applied": True,
        "protocol": protocol,
        "high_cph_role": high_cph_role,
    }
    if retained_bam is not None:
        if protocol != "cabernet":
            raise ValueError("Retained SNV archive BAM requires Cabernet/Bismark")
        payload["retained_bam_sha256"] = stable_file_identity(retained_bam)["sha256"]
        protected = (*protected, retained_bam)
    with staged_native_outputs([], [multiqc, summary], protected=protected) as (table, receipt):
        for path, data in ((table, _high_cph_multiqc_payload(sample, payload)), (receipt, payload)):
            path.write_text(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")


def run_bismark_pair_split(args) -> int:
    """Route BAM pairs to bio and excluded targets and return their two counts on stdout for the calling rule."""
    excluded_contigs = _parse_excluded_contigs_json(args.excluded_contigs_json)
    print(*split_pairs(args.input_bam, args.bio, args.excluded, excluded_contigs, args.sample, args.reference))
    return 0


def run_bismark_filter_summary(args) -> None:
    """Bind the published summary and its workflow identity to the measured BAM pair count."""
    bam = args.processed_bam
    write_filter_summary(
        sample=args.sample, candidate_pairs=args.candidate_pairs, removed_pairs=args.removed_pairs,
        excluded_pairs=args.excluded_pairs, retained_pairs=_count_bam_pairs(bam, args.samtools),
        percentage=args.percentage, minimum_count=args.minimum_count, protocol=args.protocol,
        high_cph_role=args.high_cph_role, summary=args.summary_path, multiqc=args.multiqc_path,
        protected=(bam, *_bam_index_paths(bam)),
        retained_bam=bam if args.protocol == "cabernet" else None,
    )


def _bismark_version_text(bismark: str | None) -> str:
    if not bismark:
        return ""
    version = subprocess.run(
        [bismark, "--version"], capture_output=True, text=True, check=True
    )
    return (version.stdout + version.stderr).strip()


# TAPS scientific processing

TAPS_BWA_INSERT_UPPER_FLOOR = 1000


TAPS_BWA_INSERT_PROBE_PAIRS = 10000


TAPS_BWA_BATCH_BASES = 150000000


def _bwa_fr_insert_prior(native: str) -> str:
    """BWA -I enables only FR. Preserve the final orientation decisions from one native batch."""
    if native.count("[M::mem_pestat] # candidate unique pairs") != 1:
        return ""
    reports = re.split(
        r"^\[M::mem_pestat\] (analyzing insert size distribution for|skip) orientation (FF|FR|RF|RR)\b[^\n]*$",
        native, flags=re.MULTILINE,
    )
    # Each decision opens its own statistics block. BWA may later reject a direction it fitted.
    models = {direction: block if action != "skip" else ""
              for action, direction, block in zip(reports[1::3], reports[2::3], reports[3::3], strict=True)}
    if len(models) != 4 or {d for d, block in models.items() if block} != {"FR"}:
        return ""
    location = re.search(r"\] mean and std\.dev: \(([0-9]+\.[0-9]+), ([0-9]+\.[0-9]+)\)", models["FR"])
    bounds = re.search(r"\] low and high boundaries for proper pairs: \(([0-9]+), ([0-9]+)\)", models["FR"])
    if not location or not bounds:
        return ""
    mean, deviation = map(float, location.groups())
    lower, upper = map(int, bounds.groups())
    if not (math.isfinite(mean) and math.isfinite(deviation) and mean > 0 and deviation > 0 and 1 <= lower <= upper):
        return ""
    return f"{location[1]},{location[2]},{max(TAPS_BWA_INSERT_UPPER_FLOOR, upper)},{lower}"


def taps_bwa_insert_model(r1: str, r2: str, bwa: str, prefix: str, scratch: str, threads: int) -> str:
    """Allow long FR inserts when the cell's probe supports a single FR model."""
    import pysam

    sampled = 0
    with tempfile.TemporaryDirectory(prefix=".taps_insert.", dir=scratch) as directory:
        root = Path(directory)
        paths = (root / "R1.fastq", root / "R2.fastq")
        with pysam.FastxFile(r1) as left, pysam.FastxFile(r2) as right, paths[0].open("w") as one, paths[1].open("w") as two:
            for a, b in zip(left, right, strict=True):
                if a.name.removesuffix("/1") != b.name.removesuffix("/2"):
                    raise ValueError("TAPS insert probe requires matching paired FASTQ names")
                one.write(str(a) + "\n")
                two.write(str(b) + "\n")
                sampled += 1
                if sampled == TAPS_BWA_INSERT_PROBE_PAIRS:
                    break
        model = ""
        if sampled:
            with (root / "bwa.log").open("w+") as log:
                try:
                    subprocess.run([bwa, "mem", "-Y", "-t", str(max(1, min(4, threads))), prefix, *map(str, paths)],
                                   stdout=subprocess.DEVNULL, stderr=log, check=True)
                finally:
                    log.seek(0)
                    native = log.read()
                    print(native, file=sys.stderr, end="")
            model = _bwa_fr_insert_prior(native)
        print(f"TAPS insert probe: pairs={sampled} FR model={model or 'native automatic'}", file=sys.stderr)
        return model


TAPS_MIN_MAPQ = 20


TAPS_MIN_BASEQ = 30


TAPS_INCLUDE_FLAGS = 3


TAPS_EXCLUDE_FLAGS = 3852

# SAMtools fixmate -m sums raw qualities of at least Q15, including soft-clipped bases.
_MARKDUP_QUALITY_SCORES = bytes(15) + bytes(range(15, 256))


@contextmanager
def _taps_collate(bam, samtools, scratch, *, primary_only=False):
    """Isolate temporary samtools outputs. On parsing failure, reap the child before cleaning this run's directory."""
    with tempfile.TemporaryDirectory(prefix=".taps_collate.", dir=scratch) as directory:
        command = [samtools, "collate"]
        if primary_only:
            command.append("-f")
        command.extend(["-O", "-u", "-T", str(Path(directory) / "reads"), bam])
        process = subprocess.Popen(command, stdout=subprocess.PIPE)
        try:
            yield process.stdout
            if process.wait() != 0:
                raise RuntimeError(f"samtools collate failed for TAPS BAM: {bam}")
        finally:
            _close_native_stream(process)


def _taps_read_groups(groups, sample):
    by_id = {group.get("ID"): group for group in groups}
    if (not groups or len(by_id) != len(groups) or not all(by_id)
            or any(group.get("SM") != sample for group in groups)):
        raise ValueError(f"TAPS BAM requires unique read groups bound to sample {sample}")
    return by_id


def _taps_primary_pair(records, name, bam, groups, contig_lengths):
    _require_sam_qname(name, bam)
    primary = []
    template_group = None
    for read in records:
        tags = _sam_tags(read)
        group, kind = tags.get("RG", (None, None))
        if kind != "Z" or group not in groups:
            raise ValueError(f"TAPS record has an unbound read group: {name}")
        if template_group is not None and group != template_group:
            raise ValueError(f"TAPS template spans different read groups: {name}")
        template_group = group
        if not read.is_secondary and not read.is_supplementary:
            if not read.is_unmapped and read.mapping_quality == 255:
                raise ValueError(f"TAPS mapped primary has unavailable MAPQ: {name}. Rebuild the BWA alignment from FASTQ.")
            if not read.is_unmapped and not _alignment_within_reference(read, contig_lengths):
                raise ValueError(f"TAPS primary alignment exceeds reference bounds: {name}")
            primary.append((read, tags))
    if (len(primary) != 2 or primary[0][0].is_read1 == primary[1][0].is_read1
            or any(not r.is_paired or r.is_read1 == r.is_read2 for r, _ in primary)):
        raise ValueError(f"TAPS primary pair is incomplete or duplicated: {name}")
    (left, left_tags), (right, right_tags) = primary
    if not _reciprocal_mates(left, right) or left.is_proper_pair != right.is_proper_pair:
        raise ValueError(f"TAPS mate fields disagree with the actual pair: {name}")
    if left.is_proper_pair and (left.is_unmapped or right.is_unmapped or left.reference_id != right.reference_id):
        raise ValueError(f"TAPS proper pair requires two mapped mates on the same contig: {name}")
    for read, tags, mate in ((left, left_tags, right), (right, right_tags, left)):
        if mate.is_unmapped:
            continue
        # fixmate records the mapped mate's MAPQ even when this read is unmapped.
        mate_mapq, _ = tags.get("MQ", (None, None))
        if type(mate_mapq) is not int or mate_mapq != mate.mapping_quality:
            raise ValueError(f"TAPS requires integer MQ matching the mapped mate's MAPQ: {name}")
        if read.is_unmapped:
            continue
        try:
            cigar = tags["MC"]
            score, _ = tags["ms"]
        except KeyError as exc:
            raise ValueError(f"TAPS mapped pair lacks a fixmate tag for duplicate marking: {name}: {exc}") from exc
        if cigar != (mate.cigarstring, "Z"):
            raise ValueError(f"TAPS MC disagrees with the mapped mate's CIGAR: {name}")
        qualities = _require_bam_base_qualities(mate)
        if type(score) is not int or score != sum(qualities.tobytes().translate(_MARKDUP_QUALITY_SCORES)):
            raise ValueError(f"TAPS ms disagrees with the mapped mate's base qualities: {name}")
    return [left, right]


def _bam_csi_paths(bam: Path) -> tuple[Path, ...]:
    return tuple(dict.fromkeys((Path(f"{bam}.csi"), bam.with_suffix(".csi"))))


def _bam_index_paths(bam: Path) -> tuple[Path, ...]:
    return (Path(f"{bam}.bai"), bam.with_suffix(".bai"), *_bam_csi_paths(bam))


def _managed_bai(bam: Path) -> Path:
    # HTSlib may select a CSI in preference to the BAI declared in the DAG.
    for alternative in _bam_csi_paths(bam):
        if stat_if_present(alternative) is not None:
            raise ValueError(f"Competing CSI beside the managed BAI for {bam}: {alternative}")
    return Path(f"{bam}.bai")


def _indexed_bam_identity(bam: Path) -> dict:
    return {key: stable_file_identity(path)["sha256"]
            for key, path in (("bam", bam), ("bai", _managed_bai(bam)))}


_BISCUIT_MATE_CIGAR = re.compile(rb"MC:Z:(?=.*[M=X])(?:[1-9][0-9]*[MIDNSHP=X])+")
_SAM_QUALITIES = re.compile(rb"[!-~]+")


def _write_biscuit_mate_evidence(fields, flag: int, mc: bytes, evidence: BinaryIO, bam: Path) -> None:
    """Check the mate span used for R2 overlap and the primary flags used for pileup filtering."""
    if (flag & 0xC0) not in (0x40, 0x80):
        raise ValueError(f"{bam}: {fields[0]!r} requires one physical mate ordinal for MC")
    name = fields[0]
    _require_sam_qname(name.decode("ascii"), bam)
    own, other = (b"1", b"2") if flag & 0x40 else (b"2", b"1")
    # Split alignments can have different pairing classifications from the primary.
    # Compare proper-pair and duplicate flags only between the two physical primaries.
    filters = b"" if flag & (0x100 | 0x800) else str(flag & (0x2 | 0x400)).encode()
    if filters:
        strand = b"-" if flag & 0x10 else b"+"
        evidence.write(b"\t".join((name, own, b"0", filters, strand, fields[2], fields[3], fields[5])) + b"\n")
    if flag & 8:
        if flag & 2 or mc not in (b"", b"MC:Z:*"):
            raise ValueError(f"{bam}: {name!r} reports an unmapped mate with a proper pair flag or mapped MC")
        # A missing mate is legal only when there is no opposite mapped primary.
        evidence.write(b"\t".join((name, other, b"1", b"", b"*")) + b"\n")
        return
    if not _BISCUIT_MATE_CIGAR.fullmatch(mc):
        raise ValueError(f"{bam}: {name!r} requires a mapped mate CIGAR (MC:Z). Rebuild the alignment from FASTQ.")
    mate_chrom = fields[2] if fields[6] == b"=" else fields[6]
    if flag & 2 and mate_chrom != fields[2]:
        raise ValueError(f"{bam}: {name!r} reports a proper pair across different contigs")
    mate_strand = b"-" if flag & 0x20 else b"+"
    evidence.write(b"\t".join((name, other, b"1", filters, mate_strand, mate_chrom, fields[7], mc[5:])) + b"\n")


def _check_biscuit_mate_evidence(path: Path, bam: Path) -> None:
    # Coordinate order can separate mates by a chromosome. Spill only the join
    # fields in job scratch; sorting 0 before 1 puts the primary before every claim.
    command = ["sort", "--parallel=1", "-S", "32M", "-T", str(path.parent), str(path)]
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, env={**os.environ, "LC_ALL": "C"})
    previous = actual = actual_filters = None
    try:
        for line in proc.stdout:
            name, side, kind, filters, placement = line.rstrip(b"\n").split(b"\t", 4)
            if (name, side) != previous:
                previous, actual, actual_filters = (name, side), None, None
            if kind == b"0":
                if actual is not None:
                    raise ValueError(f"{bam}: ambiguous physical R{side.decode()} for MC on {name!r}")
                actual, actual_filters = placement, filters
            elif (None if placement == b"*" else placement) != actual:
                raise ValueError(f"{bam}: MC disagrees with physical R{side.decode()} for {name!r}: "
                                 f"claimed {placement!r}, observed {actual!r}")
            elif filters and filters != actual_filters:
                raise ValueError(f"{bam}: proper-pair or duplicate flags disagree with physical R{side.decode()} "
                                 f"for {name!r}: claimed {filters!r}, observed {actual_filters!r}")
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, command)
    finally:
        _close_native_stream(proc)


def _check_biscuit_bam_records(bam: Path, samtools: str, sample: str, threads: int) -> None:
    with tempfile.TemporaryDirectory(prefix=".mate_evidence.", dir=bam.parent) as directory:
        path = Path(directory) / "mates.tsv"
        with path.open("wb") as evidence:
            _scan_biscuit_bam_records(bam, samtools, sample, threads, evidence)
        if path.stat().st_size:
            _check_biscuit_mate_evidence(path, bam)


def _scan_biscuit_bam_records(bam: Path, samtools: str, sample: str, threads: int, evidence: BinaryIO) -> None:
    expected_group = f"RG:Z:{sample}".encode()
    command = [samtools, "view", "-@", str(threads), "--keep-tag", "RG,AS,MC", bam]
    process = subprocess.Popen(command, stdout=subprocess.PIPE)
    try:
        for line in process.stdout:
            fields = line.rstrip(b"\n").split(b"\t")
            tags = {}
            for tag in fields[11:]:
                key = tag[:2]
                if key in tags:
                    label = "one read group" if key == b"RG" else f"one {key.decode()} tag"
                    raise ValueError(f"{bam}: {fields[0]!r} requires exactly {label}. Rebuild the alignment from FASTQ.")
                tags[key] = tag
            if tags.get(b"RG") != expected_group:
                raise ValueError(f"{bam}: {fields[0]!r} requires exactly one read group RG:Z:{sample}. Rebuild the alignment from FASTQ.")
            flag = int(fields[1])
            if not flag & 1 and flag & (0x2 | 0x8 | 0x20 | 0x40 | 0x80):
                raise ValueError(f"{bam}: {fields[0]!r} has mate flags on an unpaired record")
            if flag & 4:
                continue
            if int(fields[4]) > 60:
                raise ValueError(f"{bam}: mapped record {fields[0]!r} exceeds native MAPQ 60. Rebuild the alignment from FASTQ.")
            score = tags.get(b"AS", b"")
            if not score.startswith(b"AS:i:") or not score[5:].isdigit():
                raise ValueError(f"{bam}: mapped record {fields[0]!r} requires a nonnegative integer AS. Rebuild the alignment from FASTQ.")
            # Native secondary alignments may omit SEQ and QUAL. A one-base Q9 is also written as '*'.
            seq, qual = fields[9], fields[10]
            if (seq == b"*" and not flag & 256) or len(seq) != len(qual) or not _SAM_QUALITIES.fullmatch(qual):
                raise ValueError(f"{bam}: mapped record {fields[0]!r} has missing or invalid SEQ/QUAL. Rebuild the alignment from FASTQ.")
            if flag & 1:
                _write_biscuit_mate_evidence(fields, flag, tags.get(b"MC", b""), evidence, bam)
        if process.wait():
            raise subprocess.CalledProcessError(process.returncode, command)
    finally:
        _close_native_stream(process)


def bind_bam_index(bam: Path, samtools: str, scratch: Path, *, build_threads: int | None = None,
                   initial_bam_stat: os.stat_result | None = None) -> dict:
    """Build a BAI for a staged BAM, or verify a supplied BAI against a fresh native index."""
    index = _managed_bai(bam)
    if build_threads is not None and build_threads < 0:
        raise ValueError("Additional BAM indexing threads must be nonnegative")
    before = initial_bam_stat if initial_bam_stat is not None else bam.stat()
    with tempfile.TemporaryDirectory(prefix=".bam_index.", dir=scratch if build_threads is None else index.parent) as directory:
        candidate = Path(directory) / "expected.bai"
        subprocess.run([samtools, "index", "-b", "-@", str(build_threads or 0), "-o", candidate, bam], check=True)
        binding = {"bam": stable_file_identity(bam)["sha256"], "bai": sha256_file(candidate)}
        if build_threads is None and binding["bai"] != stable_file_identity(index)["sha256"]:
            raise ValueError(f"BAM index does not match {bam}. Rebuild {index} with samtools index.")
        after = bam.stat()
        if (not os.path.samestat(before, after) or before.st_ctime_ns != after.st_ctime_ns
                or before.st_size != after.st_size or before.st_mtime_ns != after.st_mtime_ns):
            raise ValueError(f"BAM changed while validating its records or binding its index: {bam}")
        _managed_bai(bam)
        if build_threads is not None:
            os.replace(candidate, index)
    return binding


def _biscuit_bam_report(bam: Path, samtools: str, report: Path, sample: str, producer: str) -> dict:
    if producer == "bsconv":
        payload = _read_high_cph_summary(report, sample, "biscuit")
    elif producer == "dupsifter":
        payload = _read_json(report, "Dupsifter QC")
        data = payload.get("data")
        if payload.get("id") != "dupsifter" or not isinstance(data, dict) or set(data) != {sample}:
            raise ValueError(f"Expected a Dupsifter report for exactly sample {sample!r}: {report}")
    else:
        raise ValueError(f"Unknown BISCUIT BAM producer {producer!r}")
    # Native pileup labels the VCF from the BAM filename. Bind that label to the aligner's single @RG.
    header = subprocess.check_output([samtools, "view", "--no-PG", "-H", bam], text=True)
    groups = [line.split("\t")[1:] for line in header.splitlines() if line.startswith("@RG\t")]
    if (len(groups) != 1 or sorted(tag for tag in groups[0] if tag.startswith(("ID:", "SM:")))
            != [f"ID:{sample}", f"SM:{sample}"]):
        raise ValueError(f"BISCUIT BAM requires one read group with ID and SM equal to {sample!r}: {bam}")
    if producer == "dupsifter" and "indexed_bam_sha256" in payload:
        _check_biscuit_record_proof(payload, sample, report)
    return payload


def index_bam_for_report(bam: Path, samtools: str, threads: int, report: Path, sample: str, producer: str) -> None:
    """Index the staged BISCUIT BAM and record both file identities with its native job report."""
    require_distinct_paths([bam, report], label="BAM, index and job report", protected=_bam_index_paths(bam))
    initial_bam_stat = bam.stat()
    payload = _biscuit_bam_report(bam, samtools, report, sample, producer)
    _check_biscuit_bam_records(bam, samtools, sample, threads)
    payload["indexed_bam_sha256"] = bind_bam_index(bam, samtools, bam.parent, build_threads=threads,
                                                  initial_bam_stat=initial_bam_stat)
    payload["mapped_mapq_above_60"] = 0
    payload["record_read_group"] = sample
    payload["pileup_read_fields_verified"] = True
    payload["physical_mates_verified"] = True
    atomic_write_json(report, payload)


def check_indexed_bam(bam: Path, report: Mapping) -> None:
    """Verify both compressed files against the report from the job that indexed this BAM."""
    if _indexed_bam_identity(bam) != report.get("indexed_bam_sha256"):
        raise ValueError(f"BAM or index disagrees with its producer report: {bam}. Rerun the producing rule.")


def check_biscuit_indexed_bam(bam: Path, samtools: str, report: Path, sample: str, producer: str) -> None:
    payload = _biscuit_bam_report(bam, samtools, report, sample, producer)
    check_indexed_bam(bam, payload)


def write_taps_alignment_qc(bam: str, samtools: str, scratch: str, sample: str, output: str,
                            *, index_threads: int | None = None) -> None:
    """Count complete BAM pairs and those usable by Rastair by QNAME. A pair enters calling if either mate qualifies."""
    import itertools
    import pysam

    counts = dict.fromkeys(("bam_records", "bam_primary_records", "bam_duplicate_records",
                           "bam_unmapped_records", "bam_supplementary_records", "bam_secondary_records",
                           "trimmed_pairs", "backend_accepted_pairs", "backend_rejected_pairs",
                           "unmapped_pairs", "discordant_pairs", "quality_rejected_pairs",
                           "duplicate_pairs", "postdedup_pairs"), 0)
    require_distinct_paths([Path(bam), Path(output)], label="TAPS BAM, index and alignment QC",
                           protected=_bam_index_paths(Path(bam)))
    initial_bam_stat = Path(bam).stat()
    with pysam.AlignmentFile(bam, "rb") as source:
        header = source.header.to_dict()
        if header.get("HD", {}).get("SO") != "coordinate":
            raise ValueError("TAPS BAM must be coordinate sorted")
    with _taps_collate(bam, samtools, scratch) as stream:
        with pysam.AlignmentFile(stream, "rb") as source:
            collated = source.header.to_dict()
            groups = _taps_read_groups(collated.get("RG", []), sample)
            if groups != _taps_read_groups(header.get("RG", []), sample) or collated["SQ"] != header["SQ"]:
                raise ValueError("TAPS BAM header changed during alignment QC")
            contig_lengths = source.lengths
            for name, group in itertools.groupby(source, key=lambda r: r.query_name):
                records = list(group)
                primary = _taps_primary_pair(records, name, bam, groups, contig_lengths)
                for r in records:
                    counts["bam_records"] += 1
                    counts["bam_primary_records"] += int(not r.is_secondary and not r.is_supplementary)
                    for key, flag in (("duplicate", r.is_duplicate), ("unmapped", r.is_unmapped),
                                      ("supplementary", r.is_supplementary), ("secondary", r.is_secondary)):
                        counts[f"bam_{key}_records"] += int(flag)
                counts["trimmed_pairs"] += 1
                accepted = [r for r in primary if r.flag & TAPS_INCLUDE_FLAGS == TAPS_INCLUDE_FLAGS
                            and not r.flag & (TAPS_EXCLUDE_FLAGS & ~1024) and r.mapping_quality >= TAPS_MIN_MAPQ]
                if accepted:
                    counts["backend_accepted_pairs"] += 1
                    if any(not r.is_duplicate for r in accepted):
                        counts["postdedup_pairs"] += 1
                    else:
                        counts["duplicate_pairs"] += 1
                else:
                    counts["backend_rejected_pairs"] += 1
                    if all(r.is_unmapped for r in primary):
                        counts["unmapped_pairs"] += 1
                    elif not all(r.is_proper_pair and not r.is_unmapped and not r.mate_is_unmapped for r in primary):
                        counts["discordant_pairs"] += 1
                    else:
                        counts["quality_rejected_pairs"] += 1
    binding = bind_bam_index(Path(bam), samtools, Path(scratch), build_threads=index_threads,
                             initial_bam_stat=initial_bam_stat)
    atomic_write_json(output, {"sample": sample, "backend": "rastair", "schema_version": 1,
                               "indexed_bam_sha256": binding,
                               "read_groups": header.get("RG", []), "programs": header.get("PG", []),
                               "reference_sequences": header["SQ"], **counts})


def _taps_pair_bases(reads: list, reference) -> tuple[str, dict[int, tuple[str, int]], str, int, str]:
    eligible = [r for r in reads if r.flag & TAPS_INCLUDE_FLAGS == TAPS_INCLUDE_FLAGS and (not r.flag & TAPS_EXCLUDE_FLAGS) and (r.mapping_quality >= TAPS_MIN_MAPQ)]
    if not eligible:
        return ('', {}, '', 0, '')
    chroms = {r.reference_name for r in eligible}
    if len(chroms) != 1:
        raise ValueError('TAPS proper pair spans different reference contigs')
    chrom = eligible[0].reference_name
    start = max(0, min((r.reference_start for r in eligible)) - 2)
    end = min(reference.get_reference_length(chrom), max((r.reference_end for r in eligible)) + 2)
    seq = reference.fetch(chrom, start, end).upper()
    bases = {}
    evidence = 0
    aligned_reads = []
    candidate = False
    for read in eligible:
        observed = read.query_sequence
        qualities = read.query_qualities
        if observed is None or qualities is None:
            raise ValueError('TAPS QC requires BAM sequence and base qualities')
        observed = observed.upper()
        cigar = read.cigartuples or []
        body = [(i, op, n) for i, (op, n) in enumerate(cigar) if op not in (4, 5)]
        linear = len(body) == 1 and body[0][1] in (0, 7, 8) and all((i in (0, len(cigar) - 1) for i, (op, _) in enumerate(cigar) if op in (4, 5)))
        if linear:
            qstart, qend = (read.query_alignment_start, read.query_alignment_end)
            rstart, rend = (read.reference_start, read.reference_end)
            positions = None
            if not candidate:
                candidate = any((q >= TAPS_MIN_BASEQ for q in qualities[qstart:qend]))
        else:
            positions = read.get_reference_positions(full_length=True)
            qstart = qend = rstart = rend = 0
            if not candidate:
                candidate = any((pos is not None and quality >= TAPS_MIN_BASEQ for pos, quality in zip(positions, qualities)))
        aligned_reads.append((observed, qualities, positions, qstart, qend, rstart, rend))
        for motif, flag in (('TG', 1), ('CA', 2)):
            if evidence & flag:
                continue
            qpos = observed.find(motif)
            while qpos >= 0:
                if linear:
                    contiguous = qstart <= qpos and qpos + 1 < qend
                    pos = rstart + qpos - qstart
                else:
                    pos = positions[qpos]
                    contiguous = pos is not None and positions[qpos + 1] == pos + 1
                if contiguous and qualities[qpos] >= TAPS_MIN_BASEQ and (qualities[qpos + 1] >= TAPS_MIN_BASEQ) and (seq[pos - start:pos - start + 2] == 'CG'):
                    evidence |= flag
                    break
                qpos = observed.find(motif, qpos + 1)
    orientation = 'OT' if evidence == 1 else 'OB' if evidence == 2 else ''
    if not candidate:
        return ('', {}, '', 0, '')
    if orientation:
        target = 'C' if orientation == 'OT' else 'G'
        context_positions = set()
        offset = seq.find(target)
        while offset >= 0:
            if orientation == 'OT':
                valid = offset + 2 < len(seq) and seq[offset + 1] in 'ACT' and (seq[offset + 2] in 'ACGT')
            else:
                valid = offset >= 2 and seq[offset - 1] in 'AGT' and (seq[offset - 2] in 'ACGT')
            if valid:
                context_positions.add(start + offset)
            offset = seq.find(target, offset + 1)
        for observed, qualities, positions, qstart, qend, rstart, rend in aligned_reads:
            if positions is None:
                selected = ((qstart + pos - rstart, pos) for pos in context_positions if rstart <= pos < rend)
            else:
                selected = ((qpos, pos) for qpos, pos in enumerate(positions) if pos in context_positions)
            for qpos, pos in selected:
                quality = qualities[qpos]
                if quality < TAPS_MIN_BASEQ:
                    continue
                base = observed[qpos]
                previous = bases.get(pos)
                if previous is None or quality > previous[1]:
                    bases[pos] = (base, quality)
                elif quality == previous[1] and base != previous[0]:
                    bases[pos] = ('N', quality)
    return (chrom, bases, orientation, start, seq)


class _TapsReferenceWindow:
    def __init__(self, reference):
        self.reference = reference
        self.blocks = OrderedDict()

    def get_reference_length(self, chrom):
        return self.reference.get_reference_length(chrom)

    def fetch(self, chrom, start, end):
        block = start // 262144 * 262144
        bound = min(self.reference.get_reference_length(chrom), block + 262144)
        if end > bound:
            return self.reference.fetch(chrom, start, end)
        key = chrom, block
        if key not in self.blocks:
            self.blocks[key] = self.reference.fetch(chrom, block, bound)
            if len(self.blocks) > 16:
                self.blocks.popitem(last=False)
        else:
            self.blocks.move_to_end(key)
        return self.blocks[key][start - block:end - block]


def taps_non_cpg_metrics(bam: str, reference: str, samtools: str, scratch: str, *, alignment_qc: Mapping, species: str) -> dict[str, object]:
    """Measure host CHG and CHH conversion in oriented molecules. Exclude unknown or conflicting strands and count overlapping mates once per position.

    This QC uses original modification signals before SNP or sequencing-error correction, and high-quality CpG evidence for orientation.
    Interpret the result only within the orientable subset, where it does not estimate genome-wide mCH or cDNA contamination directly.
    """
    import itertools
    import pysam

    counts = dict.fromkeys(("non_cpg_candidate_pairs", "non_cpg_oriented_pairs", "non_cpg_ambiguous_pairs",
                           "non_cpg_chg_mod", "non_cpg_chg_unmod", "non_cpg_chh_mod", "non_cpg_chh_unmod"), 0)
    expected_pairs = alignment_qc["trimmed_pairs"]
    if type(expected_pairs) is not int or expected_pairs < 0:
        raise ValueError("TAPS non-CpG QC requires a nonnegative complete pair count")
    host_contigs = set(primary_analysis_contigs(species))
    primary_pairs = 0
    with _taps_collate(bam, samtools, scratch, primary_only=True) as stream:
        with pysam.FastaFile(reference) as fasta, pysam.AlignmentFile(stream, "rb") as source:
            header = source.header.to_dict()
            sample = alignment_qc["sample"]
            groups = _taps_read_groups(header.get("RG", []), sample)
            if (groups != _taps_read_groups(alignment_qc["read_groups"], sample)
                    or header["SQ"] != alignment_qc["reference_sequences"]):
                raise ValueError(f"TAPS BAM header disagrees with alignment QC for {sample}")
            lengths = dict(zip(fasta.references, fasta.lengths))
            if any(lengths.get(entry["SN"]) != entry["LN"] for entry in header["SQ"]):
                raise ValueError(f"TAPS BAM reference dictionary disagrees with the calling FASTA for {sample}")
            ref = _TapsReferenceWindow(fasta)
            contig_lengths = source.lengths
            for name, group in itertools.groupby(source, key=lambda r: r.query_name):
                primary = _taps_primary_pair(group, name, bam, groups, contig_lengths)
                primary_pairs += 1
                chrom, bases, orientation, start, seq = _taps_pair_bases(primary, ref)
                if chrom not in host_contigs:
                    continue
                counts["non_cpg_candidate_pairs"] += 1
                if not orientation:
                    counts["non_cpg_ambiguous_pairs"] += 1
                    continue
                counts["non_cpg_oriented_pairs"] += 1
                chg_mod = chg_unmod = chh_mod = chh_unmod = 0
                if orientation == "OT":
                    limit = len(seq) - 2
                    for pos, (base, _) in bases.items():
                        if base not in "CT":
                            continue
                        offset = pos - start
                        if offset >= limit or seq[offset] != "C" or seq[offset + 1] not in "ACT":
                            continue
                        third = seq[offset + 2]
                        if third == "G":
                            if base == "T":
                                chg_mod += 1
                            else:
                                chg_unmod += 1
                        elif third in "ACT":
                            if base == "T":
                                chh_mod += 1
                            else:
                                chh_unmod += 1
                else:
                    for pos, (base, _) in bases.items():
                        if base not in "GA":
                            continue
                        offset = pos - start
                        if offset < 2 or seq[offset] != "G" or seq[offset - 1] not in "AGT":
                            continue
                        third = seq[offset - 2]
                        if third == "C":
                            if base == "A":
                                chg_mod += 1
                            else:
                                chg_unmod += 1
                        elif third in "AGT":
                            if base == "A":
                                chh_mod += 1
                            else:
                                chh_unmod += 1
                counts["non_cpg_chg_mod"] += chg_mod
                counts["non_cpg_chg_unmod"] += chg_unmod
                counts["non_cpg_chh_mod"] += chh_mod
                counts["non_cpg_chh_unmod"] += chh_unmod
    if primary_pairs != expected_pairs:
        raise ValueError("TAPS non-CpG primary pair count disagrees with alignment QC")
    modified = counts["non_cpg_chg_mod"] + counts["non_cpg_chh_mod"]
    total = modified + counts["non_cpg_chg_unmod"] + counts["non_cpg_chh_unmod"]
    return {**counts, "non_cpg_observations": total,
            "non_cpg_methylation_pct": 100.0 * modified / total if total else float("nan"),
            "non_cpg_metric_source": "taps_oriented_host_chg_chh_conversion"}


def emit_taps_snps(vcf: str, output: str, sample: str, *, reference: str) -> int:
    """Validate the native placeholder sample and candidate reference, preserve PASS SNP annotations, and bind and index the current cell."""
    import pysam
    import pysam.bcftools

    count = 0
    with tempfile.TemporaryDirectory(prefix=".taps_select.", dir=project_temporary_parent(output)) as selected:
        selected_vcf = str(Path(selected) / "variants.vcf")
        pysam.bcftools.view("--no-version", "--no-update", "--include", 'FILTER="PASS" && (GT="alt" || GT="mis")',
                            "--output-type", "v", "--output", selected_vcf, vcf, catch_stdout=False)
        with pysam.VariantFile(selected_vcf) as source, pysam.FastaFile(reference) as ref:
            if list(source.header.samples) != ["sample"]:
                raise ValueError("TAPS SNP VCF requires the native Rastair placeholder sample")
            reference_lengths = dict(zip(ref.references, ref.lengths))
            reference_bases = _TapsReferenceWindow(ref)
            header_text = str(source.header).rsplit("\t", 1)[0] + "\t" + sample + "\n"
            raw = str(Path(selected) / "selected.vcf.gz")
            previous_locus = None
            called_alts = set()
            with pysam.BGZFile(raw, "w") as target:
                target.write(header_text.encode())
                for row in source:
                    alleles = row.alleles or ()
                    if (len(alleles) < 2 or any(a not in {"A", "C", "G", "T"} for a in alleles)
                            or "GT" not in row.format):
                        continue
                    # pysam decodes both invalid GT indices and genuinely missing alleles as None. Validate the numeric alleles in the VCF text.
                    record = str(row)
                    sample_data = record.rstrip("\n").rsplit("\t", 1)[1]
                    gt = sample_data.split(":")[row.format.keys().index("GT")]
                    called = [int(a) for a in re.split(r"[/|]", gt.lstrip("/|")) if a != "."]
                    if any(a < 0 or a >= len(alleles) for a in called):
                        raise ValueError(f"TAPS SNP GT refers to an undeclared allele: {row.contig}:{row.pos} {gt}")
                    if not any(called):
                        continue
                    if len(set(alleles)) != len(alleles):
                        raise ValueError(f"TAPS SNP has repeated REF/ALT alleles: {row.contig}:{row.pos}")
                    if (row.contig not in reference_lengths or row.start < 0
                            or row.stop > reference_lengths[row.contig]):
                        raise ValueError(f"TAPS SNP coordinate is outside reference FASTA: {row.contig}:{row.pos}")
                    if reference_bases.fetch(row.contig, row.start, row.stop).upper() != row.ref:
                        raise ValueError(f"TAPS SNP REF disagrees with reference FASTA: {row.contig}:{row.pos}")
                    locus = (row.contig, row.pos)
                    if locus != previous_locus:
                        called_alts.clear()
                        previous_locus = locus
                    alts = {alleles[i] for i in called if i}
                    if called_alts & alts:
                        raise ValueError(f"TAPS SNP repeats a called ALT at {row.contig}:{row.pos}")
                    called_alts.update(alts)
                    target.write(record.encode())
                    count += 1
        corrected = str(Path(selected) / "snps.vcf.gz")
        pysam.bcftools.reheader("--fai", f"{reference}.fai", "--output", corrected, raw, catch_stdout=False)
        pysam.tabix_index(corrected, preset="vcf")
        index = Path(f"{output}.tbi")
        index.unlink(missing_ok=True)
        os.replace(corrected, output)
        os.replace(f"{corrected}.tbi", index)
    return count


def _check_rastair_reference_strands(row, counts: tuple[int, ...]) -> None:
    """Check allele-specific counts in a reference CpG with one unambiguous context."""
    if row.ref == "C":
        converted, informative, opposite = "T", "AS_SB_OT", "AS_SB_OB"
    elif row.ref == "G":
        converted, informative, opposite = "A", "AS_SB_OB", "AS_SB_OT"
    else:
        raise ValueError(f"Rastair reference CpG requires C or G at {row.contig}:{row.pos}")
    for field, reference_count, converted_count in (
        (informative, counts[0], counts[1]), (opposite, counts[2], counts[3])
    ):
        values = row.info.get(field)
        if values is None or len(values) != len(row.alleles):
            raise ValueError(f"Rastair VCF requires one {field} count per listed allele at {row.contig}:{row.pos}")
        for allele, value in zip(row.alleles, values):
            if (value is None or value < 0 or (allele == row.ref and value != reference_count)
                    or (allele == converted and value != converted_count)):
                raise ValueError(f"Rastair M5mC_Strands disagrees with {field} at {row.contig}:{row.pos}")


def _rastair_vcf_cpg_evidence(vcf: str, reference: str) -> Iterator[tuple]:
    """Check reference CpG membership at every native locus and yield its covered BED evidence."""
    import pysam

    with open(vcf, "rb") as handle, pysam.VariantFile(handle) as source, pysam.FastaFile(reference) as fasta:
        reference_lengths = dict(zip(fasta.references, fasta.lengths))
        reference_bases = _TapsReferenceWindow(fasta)
        expected = ((source.header.info, "CPG", 0, "Flag"), (source.header.info, "CPGnovo", 0, "Flag"),
                    (source.header.info, "M5mC_Strands", 4, "Integer"), (source.header.info, "DP", 1, "Integer"),
                    (source.header.formats, "DP", 1, "Integer"), (source.header.formats, "GT", 1, "String"))
        strand_fields = ("AS_SB_OT", "AS_SB_OB")
        if any(key in source.header.info for key in strand_fields):
            expected += tuple((source.header.info, key, "R", "Integer") for key in strand_fields)
        for fields, key, number, kind in expected:
            if key not in fields or (fields[key].number, fields[key].type) != (number, kind):
                raise ValueError(f"Rastair VCF requires {key} with Number={number} and Type={kind}")
        last_start_by_contig = {}
        active_locus = main_depth = None
        covered_evidence = None
        writes_allele_strands = None
        for row in source:
            locus = row.rid, row.start
            first_at_locus = locus != active_locus
            # With --all, the main PASS record holds every called SNP. Separate indels can share its anchor.
            nucleotide = all(allele in {"A", "C", "G", "T", "N"} for allele in row.alleles)
            passing_nucleotide = nucleotide and tuple(row.filter) == ("PASS",)
            sample = row.samples["sample"]
            depth = row.info.get("DP")
            if depth is None or depth < 0 or sample.get("DP") != depth:
                raise ValueError(f"Rastair INFO/DP and FORMAT/DP must report the same nonnegative depth "
                                 f"at {row.contig}:{row.pos}")
            if first_at_locus:
                # Native header contig IDs can differ from traversal order. Positions within a contig increase.
                if row.start <= last_start_by_contig.get(row.rid, -1):
                    raise ValueError(f"Rastair native VCF revisits an earlier coordinate at {row.contig}:{row.pos}")
                last_start_by_contig[row.rid] = row.start
                active_locus, main_depth = locus, depth
                covered_evidence = None
                if not passing_nucleotide:
                    raise ValueError(f"Rastair native VCF requires a main PASS nucleotide record first at {row.contig}:{row.pos}")
                if not 0 <= row.start < reference_lengths.get(row.contig, 0):
                    raise ValueError(f"Rastair VCF coordinate is outside the calling FASTA at {row.contig}:{row.pos}")
                left = max(0, row.start - 1)
                end = min(row.start + 2, reference_lengths[row.contig])
                context = reference_bases.fetch(row.contig, left, end).upper()
                center = row.start - left
                reference_base = context[center]
                reference_cpg = context.startswith("CG", center) or (center == 1 and context.startswith("CG"))
            elif passing_nucleotide:
                raise ValueError(f"Rastair native VCF reports an additional PASS nucleotide record at {row.contig}:{row.pos}")
            elif nucleotide and depth != main_depth:
                raise ValueError(f"Rastair nucleotide records disagree on pileup depth at {row.contig}:{row.pos}")
            if nucleotide:
                # Rastair declares these optional fields even when the minimal writer omits both.
                has_ot = "AS_SB_OT" in row.info
                if writes_allele_strands is None:
                    writes_allele_strands = has_ot
                if has_ot != writes_allele_strands or ("AS_SB_OB" in row.info) != has_ot:
                    raise ValueError(f"Rastair allele-specific strand fields must occur together and consistently "
                                     f"at {row.contig}:{row.pos}")
            in_reference = "CPG" in row.info
            de_novo = "CPGnovo" in row.info
            # Main and rejected nucleotide rows share the reference context. Indels at the same anchor omit it.
            if in_reference != (nucleotide and reference_cpg):
                raise ValueError(f"Rastair reference CpG flag disagrees with the calling FASTA at {row.contig}:{row.pos}")
            if not (in_reference or de_novo):
                continue
            if not nucleotide or row.ref != reference_base:
                raise ValueError(f"Rastair CpG requires a nucleotide REF matching the calling FASTA at {row.contig}:{row.pos}")
            counts = row.info.get("M5mC_Strands")
            if (counts is None or len(counts) != 4 or any(v is None or v < 0 for v in counts)
                    or sum(counts) > depth):
                raise ValueError(f"Rastair VCF has invalid M5mC_Strands for depth {depth} at {row.contig}:{row.pos}")
            # A reference CpG that is also de novo can use the other allele's C/G orientation.
            if writes_allele_strands and in_reference and not de_novo:
                _check_rastair_reference_strands(row, counts)
            if depth == 0:
                continue
            evidence = (row.contig, row.start, row.ref, "REF" if in_reference else "NEW", counts, depth)
            # Rejected ALT records repeat the pileup but remap GT to their own ALT list.
            if covered_evidence is not None:
                if evidence != covered_evidence:
                    raise ValueError(f"Rastair native VCF records disagree on CpG evidence at {row.contig}:{row.pos}")
                continue
            alleles = sample.alleles or ()
            if (not first_at_locus or len(alleles) != 2
                    or any(a not in {"A", "C", "G", "T", "N"} for a in alleles)):
                raise ValueError(f"Rastair native VCF requires a main PASS record with a diploid nucleotide GT "
                                 f"at {row.contig}:{row.pos}")
            covered_evidence = evidence
            yield (*evidence, sorted(alleles))


def _emit_rastair_bed(bed: str, stream: TextIO, *, bam_contigs: list[str],
                      vcf_evidence: Iterator[tuple]) -> dict:
    """Write integer inputs for the shared CpG writer and tally native rows and both control denominators."""
    counts = {"native_cpg_rows": 0, "canonical_cpg_rows": 0, "excluded_variant_or_denovo_rows": 0,
              "zero_observation_rows": 0}
    controls = {name: {"mod": 0, "unmod": 0, "sites": 0} for name in ("lambda", "pUC19")}
    required = {"#chr", "start", "end", "strand", "unmod", "mod", "no_snp", "snp", "coverage", "genotype", "cpg"}
    with Path(bed).open() as handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        fieldnames = next(reader, [])
        column = {name: i for i, name in enumerate(fieldnames)}
        if not required.issubset(fieldnames) or len(fieldnames) != len(set(fieldnames)):
            raise ValueError("Rastair BED lacks the native 2.2 header")
        previous = None
        contigs = {name: i for i, name in enumerate(bam_contigs)}
        pending_key = None
        pending = []

        def flush_cpg() -> None:
            if any(gt != base + "/" + base for _, _, _, _, gt, base in pending):
                counts["excluded_variant_or_denovo_rows"] += len(pending)
                return
            for chrom, pos, mod, unmod, gt, base in pending:
                if mod + unmod == 0:
                    counts["zero_observation_rows"] += 1
                    continue
                stream.write(f"{chrom}\t{pos}\t{pos + 1}\t.\t{mod}\t{unmod}\n")
                counts["canonical_cpg_rows"] += 1
                if chrom in controls:
                    controls[chrom]["mod"] += mod
                    controls[chrom]["unmod"] += unmod
                    controls[chrom]["sites"] += 1

        for row in reader:
            counts["native_cpg_rows"] += 1
            label = f"Rastair BED {bed} line {reader.line_num}"
            if len(row) != len(fieldnames) or any(row[column[key]] == "" for key in required):
                raise ValueError(f"{label} has missing or extra fields")
            origin = row[column["cpg"]]
            if origin not in {"REF", "NEW"}:
                raise ValueError(f"{label} has invalid CpG origin: {origin!r} (requires REF or NEW)")
            strand, genotype = row[column["strand"]], row[column["genotype"]]
            if strand not in {"+", "-", "."} or re.fullmatch(r"[ACGTN]/[ACGTN]", genotype) is None:
                raise ValueError(f"{label} has invalid Rastair strand or genotype: {strand!r}, {genotype!r}")
            chrom = row[column["#chr"]]
            if chrom not in contigs:
                raise ValueError(f"{label} contig {chrom!r} is absent from the calling BAM dictionary")
            numeric = [row[column[k]] for k in ("start", "end", "mod", "unmod", "no_snp", "snp", "coverage")]
            if any(re.fullmatch(r"[0-9]+", value) is None for value in numeric):
                raise ValueError(f"{label} has non-integer coordinates/counts (requires nonnegative ASCII integers)")
            pos, end, mod, unmod, no_snp, snp, depth = map(int, numeric)
            if end != pos + 1 or mod + unmod + no_snp + snp > depth:
                raise ValueError(f"{label}: Invalid Rastair coordinate/counts: {chrom}:{pos}")
            key = (contigs[chrom], pos)
            if previous is not None and key <= previous:
                raise ValueError(f"{label} is not ordered or contains duplicate positions")
            previous = key
            evidence = next(vcf_evidence, None)
            if evidence is None or evidence[:2] != (chrom, pos):
                raise ValueError(f"{label}: CpG locus disagrees with native VCF at {chrom}:{pos + 1}")
            _, _, base, native_origin, native_counts, native_depth, native_gt = evidence
            if (origin, (unmod, mod, no_snp, snp), depth, sorted(genotype.split("/"))) != (
                native_origin, native_counts, native_depth, native_gt
            ):
                raise ValueError(f"{label}: CpG origin, strand counts, coverage or genotype disagree with native VCF at {chrom}:{pos + 1}")
            if origin == "REF" and strand != ("+" if base == "C" else "-"):
                raise ValueError(f"{label}: Rastair strand disagrees with reference {base} at {chrom}:{pos + 1}")
            if origin == "NEW":
                counts["excluded_variant_or_denovo_rows"] += 1
                continue
            start = pos if base == "C" else pos - 1
            cpg_key = (chrom, start)
            if cpg_key != pending_key:
                flush_cpg()
                pending = []
                pending_key = cpg_key
            pending.append((chrom, pos, mod, unmod, genotype, base))
        extra = next(vcf_evidence, None)
        if extra is not None:
            raise ValueError(f"Rastair BED ends before the covered native VCF locus {extra[0]}:{extra[1] + 1}")
        flush_cpg()
    for name, value in controls.items():
        denominator = value["mod"] + value["unmod"]
        counts[f"{name}_cpg_mod"] = value["mod"]
        counts[f"{name}_cpg_observations"] = denominator
        counts[f"{name}_cpg_sites"] = value["sites"]
        metric = "false_positive_pct" if name == "lambda" else "conversion_pct"
        counts[f"{name}_{metric}"] = 100.0 * value["mod"] / denominator if denominator else None
    return counts


def emit_rastair_cpg(bed: str, reference: str, alignment_qc: str, output_qc: str, stream: TextIO,
                     *, bam: str, samtools: str, scratch: str, vcf: str, output_snp: str, sample: str, species: str) -> None:
    """Stage candidate SNPs, index, and QC for the cell identified by its BAM, and send CpG counts to the shared writer."""
    snp_path, qc_path = Path(output_snp), Path(output_qc)
    index = Path(f"{output_snp}.tbi")
    locks = {path.parent.resolve() / ".alopex-rastair-call.lock" for path in (snp_path, qc_path)}
    members: list[Path | int] = [
        Path(bed), Path(vcf), Path(bam), Path(reference), Path(alignment_qc), snp_path, index, qc_path, *locks,
    ]
    # The CpG stream can be redirected to a hard link of an input index or another output.
    with suppress(AttributeError, UnsupportedOperation):
        members.append(stream.fileno())
    input_indexes = (*_bam_index_paths(Path(bam)), Path(f"{reference}.fai"), Path(f"{reference}.gzi"),
                     Path(f"{vcf}.tbi"), Path(f"{vcf}.csi"))
    path_label = "TAPS caller inputs, outputs and CpG stream"
    require_distinct_paths(members, label=path_label, protected=input_indexes)
    qc = json.loads(Path(alignment_qc).read_text())
    if qc["sample"] != sample:
        raise ValueError("TAPS caller sample differs from alignment QC")
    check_indexed_bam(Path(bam), qc)
    qc.update(taps_non_cpg_metrics(bam, reference, samtools, scratch, alignment_qc=qc, species=species))
    qc.update({"signal": "5mC+5hmC", "high_cph_status": "not_applicable",
               "min_mapq": TAPS_MIN_MAPQ, "min_baseq": TAPS_MIN_BASEQ,
               "include_flags": TAPS_INCLUDE_FLAGS, "exclude_flags": TAPS_EXCLUDE_FLAGS,
               "guess_read_orientation": True, "mate_overlap_counted_once": True})
    for parent in {snp_path.parent, qc_path.parent}:
        parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".rastair_call.", dir=project_temporary_parent(snp_path)) as directory:
        snp = str(Path(directory) / "snps.vcf.gz")
        qc["snp_sites"] = emit_taps_snps(vcf, snp, sample, reference=reference)
        bam_contigs = [entry["SN"] for entry in qc["reference_sequences"]]
        with closing(_rastair_vcf_cpg_evidence(vcf, reference)) as evidence:
            qc.update(_emit_rastair_bed(bed, stream, bam_contigs=bam_contigs, vcf_evidence=evidence))
        stream.flush()
        # Invalidate old QC only once native files and the stream pass validation. The rule then publishes all four artifacts together.
        with publication_locks(locks):
            require_distinct_paths(members, label=path_label, protected=input_indexes)
            qc_path.unlink(missing_ok=True)
            os.replace(snp, snp_path)
            os.replace(f"{snp}.tbi", index)
            # On case-insensitive volumes, a newly created member can occupy the QC path just invalidated.
            if qc_path.exists():
                qc_path.unlink()
                raise ValueError(f"{path_label} must be distinct: {qc_path}")
            atomic_write_json(qc_path, qc)
