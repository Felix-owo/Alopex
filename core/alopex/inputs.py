"""Raw inputs, manifests, barcodes, and demultiplexing commit boundaries."""
from __future__ import annotations

import sys

_LOADED_MODULE_CODE = sys._getframe().f_code

import stat
import fcntl
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
import uuid
import warnings
import zlib
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager, nullcontext
from functools import lru_cache
from itertools import islice
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import MappingProxyType
from typing import Any, TextIO, TypedDict, cast

from .abundance import review_threshold
from .config import (
    DD_CONSENSUS,
    DD_PROTOCOLS,
    BarcodeRow,
    CONFIG_TEMPLATE_YAML,
    CellIdentityRow,
    DROPLET_DESIGN_RESOURCE,
    DROPLET_DESIGN_SHA256,
    DemuxCompletion,
    DemuxIndex,
    DemuxRow,
    DiscoveredSamples,
    MappedDemuxRuns,
    ProjectSampleRow,
    ProtocolPolicy,
    SAMPLE_ID_RE,
    _PROTOCOLS,
    _integer,
    _object,
    _text,
    default_dna_route,
    file_identity,
    get_protocol,
    get_protocol_policy,
    get_raw_route,
    load_project_config,
    logger,
)
from .io import (
    project_temporary_parent,
    atomic_write_bytes,
    _read_json,
    atomic_write_json,
    iter_tree_files,
    output_file_state,
    render_tsv,
    sha256_bytes,
    stat_if_present,
    write_tsv_atomic,
)
from .runtime import (
    effective_cpu_count,
)
from .paths import PIPELINE_ROOT


# Project setup and raw inputs for demultiplexing

FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz")
_MERGED_FASTQ_SUFFIXES = tuple(".merged" + suffix for suffix in FASTQ_SUFFIXES)


_FASTQ_PATTERNS = (
    (
        re.compile(r"^(?P<sample>.+)\.R(?P<read>[12])\.raw(?:\.merged)?\.f(?:ast)?q\.gz$", re.IGNORECASE),
        lambda m: "single",
    ),
    (
        re.compile(
            r"^(?P<sample>.+)[_.-]L(?P<lane>[0-9]{1,3})[_.-]R?(?P<read>[12])(?:[_.-](?P<chunk>[0-9]{3}))?\.f(?:ast)?q\.gz$",
            re.IGNORECASE,
        ),
        lambda m: f"L{int(m.group('lane')):03d}_{m.group('chunk') or '001'}",
    ),
    (
        re.compile(r"^(?P<sample>.+)[_.-]R?(?P<read>[12])[_.-](?P<chunk>[0-9]{3})\.f(?:ast)?q\.gz$", re.IGNORECASE),
        lambda m: f"part_{m.group('chunk')}",
    ),
    (
        re.compile(r"^(?P<sample>.+)[_.-]R?(?P<read>[12])(?:\.merged)?\.f(?:ast)?q\.gz$", re.IGNORECASE),
        lambda m: "single",
    ),
)


def _parse_fastq_inventory_name(path: Path) -> tuple[str, str, str] | None:
    for pattern, segment_fn in _FASTQ_PATTERNS:
        match = pattern.match(path.name)
        if match:
            return match.group("sample"), f"R{match.group('read')}", segment_fn(match)
    return None


def _is_merged_fastq(path: Path) -> bool:
    return path.name.lower().endswith(_MERGED_FASTQ_SUFFIXES)


def _iter_fastq_inventory(
    dir_raw: Path,
    selected_samples: set[str] | None = None,
) -> Iterable[tuple[Path, str, str, str]]:
    unsupported: list[Path] = []
    raw_names: dict[str, str] = {}
    physical_inputs: dict[tuple[int, int], str] = {}
    ignored_count = 0
    ignored_preview: list[str] = []
    export_root = _previous_fastq_output(dir_raw)
    for path in sorted(iter_tree_files(dir_raw, exclude_paths=() if export_root is None else (export_root,))):
        if not path.name.lower().endswith(FASTQ_SUFFIXES):
            continue
        parsed = _parse_fastq_inventory_name(path)
        if selected_samples is not None and (
            parsed is None or parsed[0].removeprefix("样本_") not in selected_samples
        ):
            ignored_count += 1
            if len(ignored_preview) < 5:
                ignored_preview.append(path.name)
            continue
        if export_root is not None and any(
            parent.name.casefold() == export_root.name.casefold() and parent.samefile(export_root)
            for parent in path.resolve().parents
        ):
            raise ValueError(f"Raw input links to a generated FASTQ export: {path}")
        if parsed is None:
            unsupported.append(path)
            continue
        _fastq_record(str(path), seen=physical_inputs)
        original_sample, mate, segment = parsed
        if segment.startswith("L000_"):
            raise ValueError(f"FASTQ lane must be within 1-999: {path}")
        sample = original_sample.removeprefix("样本_")
        if SAMPLE_ID_RE.fullmatch(sample) is None:
            raise ValueError(
                "Raw sample names must use letters, digits, '.', '_' and '-' and cannot be '.' or '..': "
                f"{sample!r} from {path} (only a leading '样本_' prefix is removed)"
            )
        previous = raw_names.setdefault(sample, original_sample)
        if previous != original_sample:
            raise ValueError(
                f"FASTQ sample identity collision after removing '样本_': "
                f"{previous!r} and {original_sample!r} both map to {sample!r}; "
                "use distinct sample basenames instead of merging them implicitly"
            )
        yield path, sample, mate, segment

    if ignored_count:
        logger.warning("Skipped %d unregistered FASTQ files. Examples: %s", ignored_count, "; ".join(ignored_preview))
    if unsupported:
        preview = "; ".join(str(path) for path in unsupported[:10])
        more = f"; ... (+{len(unsupported) - 10} more)" if len(unsupported) > 10 else ""
        raise ValueError(
            "FASTQ-like file(s) use unsupported names under "
            f"{dir_raw}: {preview}{more}. Supported examples: "
            "sample.R1.raw.fastq.gz, sample_L001_R1_001.fastq.gz, sample_L1_1.fq.gz, "
            "sample_R1_001.fastq.gz, sample_R1.fastq.gz, sample_1.fq.gz, sample.1.fq.gz "
            "(and matching R2/2; .fq.gz is also accepted)."
        )


def discover_samples(
    dir_raw: Path, *,
    selected_samples: set[str] | None = None,
) -> dict[str, dict[str, list[str]]]:
    """Discover paired FASTQs in deterministic lane and chunk order.

    Accept R1/R2 or trailing 1/2 and numeric lanes 1 through 999. Strip only the legacy sample prefix U+6837 U+672C followed by an underscore.
    Sort paired lanes numerically. Reject normalized identity collisions, duplicate mates, and missing mates. Pair ordinary inputs by parent directory.
    When a sample set is supplied, validate only its inputs and warn about skipped FASTQs. A full scan supplies manifest refresh.
    """
    _require_no_raw_append(dir_raw.parent)
    logger.info("Starting sample discovery in: %s", dir_raw)
    if not dir_raw.is_dir():
        raise FileNotFoundError(f"Raw data directory not found: {dir_raw}")
    inventory: dict[str, dict[tuple[str, Path], dict[str, Path]]] = {}
    duplicates: list[str] = []
    for path, sample, mate, segment in _iter_fastq_inventory(dir_raw, selected_samples):
        # Pair ordinary names within a directory and sort stably by directory path.
        key = (segment, path.parent if segment == "single" else Path())
        segment_map = inventory.setdefault(sample, {}).setdefault(key, {})
        if mate in segment_map and segment_map[mate] != path:
            duplicates.append(
                f"duplicate {mate} for raw sample {sample!r}, segment {segment!r}: "
                f"{segment_map[mate]} and {path}"
            )
            continue
        segment_map[mate] = path

    if duplicates:
        raise ValueError("Ambiguous FASTQ inventory: " + "; ".join(duplicates[:10]))

    incomplete: list[str] = []
    samples: dict[str, dict[str, list[str]]] = {}
    for sample, segments in sorted(inventory.items()):
        families = {
            "lane" if key.startswith("L") else "part" if key.startswith("part_") else "single"
            for key, _ in segments
        }
        if len(families) > 1:
            raise ValueError(
                f"Raw sample {sample!r} mixes incompatible FASTQ naming layouts: {sorted(segments)}"
            )
        if len(segments) > 1 and any(_is_merged_fastq(path) for mates in segments.values() for path in mates.values()):
            raise ValueError(f"Raw sample {sample!r} contains merged FASTQs alongside other segments")
        r1_files: list[str] = []
        r2_files: list[str] = []
        for (segment, _parent), mates in sorted(segments.items()):
            missing = [mate for mate in ("R1", "R2") if mate not in mates]
            if missing:
                incomplete.append(
                    f"{sample!r} segment {segment!r} missing {','.join(missing)}; found "
                    + ", ".join(str(mates[m]) for m in sorted(mates))
                )
                continue
            left, right = mates["R1"], mates["R2"]
            if _is_merged_fastq(left) or _is_merged_fastq(right):
                if left.parent != right.parent or not all(map(_is_merged_fastq, (left, right))):
                    raise ValueError(f"Merged FASTQs must be a pair in one directory: {left}, {right}")
            r1_files.append(str(left.resolve()))
            r2_files.append(str(right.resolve()))
        if r1_files and len(r1_files) == len(r2_files):
            samples[sample] = {"r1": r1_files, "r2": r2_files}

    if incomplete:
        raise FileNotFoundError("Incomplete paired FASTQ input: " + "; ".join(incomplete[:10]))

    preview = ", ".join(
        f"{sample}({len(info['r1'])} pair-file{'s' if len(info['r1']) != 1 else ''})"
        for sample, info in list(sorted(samples.items()))[:5]
    )
    if len(samples) > 5:
        preview += f", ... (+{len(samples) - 5} more)"
    logger.info(
        "Finished sample discovery. Found %d paired raw sample(s)%s",
        len(samples),
        f": {preview}" if preview else "",
    )
    return samples


_RAW_APPEND_JOURNAL = "05_tmp/.raw-fastq-append.json"
_RAW_INPUT_LOCK = "05_tmp/.raw-fastq.lock"


def _require_no_raw_append(project: Path) -> None:
    journal = project / _RAW_APPEND_JOURNAL
    try:
        journal.lstat()
    except FileNotFoundError:
        return
    raise RuntimeError(f"FASTQ merge recovery is pending at {journal}. Finish recovery with the Alopex version that started it.")


@contextmanager
def raw_input_lock(project: Path, *, exclusive: bool) -> Iterator[int]:
    """Coordinate manifest refresh with production input reads. Keep the lock inode stable across processes."""
    path = project / _RAW_INPUT_LOCK
    project_temporary_parent(path, project_dir=project)
    access = os.O_RDWR if exclusive else os.O_RDONLY
    fd = os.open(path, access | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK, 0o666)
    try:
        state = os.fstat(fd)
        if not stat.S_ISREG(state.st_mode) or state.st_nlink != 1:
            raise ValueError(f"Unsafe FASTQ lock: {path}")
        try:
            fcntl.flock(fd, (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH) | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError("FASTQ inputs are busy. Wait for the active Alopex run or manifest refresh.") from exc
        if not exclusive:
            _require_no_raw_append(project)
        yield fd
    finally:
        os.close(fd)


_CASAVA_SEQUENCE_INDEX = re.compile(rb"[12]:[YN]:[0-9]+:([ACGTN]+(?:\+[ACGTN]+)?)(?=\s|\Z)")
_SAM_BARCODE = re.compile(rb"BC:Z:([ACGTN]+(?:[-+][ACGTN]+)?)")


def _fastq_sample_index(fields: list[bytes]) -> bytes:
    if len(fields) < 2:
        return b""
    description = fields[1]
    match = _CASAVA_SEQUENCE_INDEX.match(description)
    index = match[1] if match else b""
    if b"BC:Z:" in description:
        # Auxiliary fields are tab-delimited. A Z field can contain spaces.
        for field in description.rstrip(b"\r\n").split(b"\t"):
            if tag := _SAM_BARCODE.fullmatch(field):
                barcode = tag[1].replace(b"-", b"+")
                if index and index != barcode:
                    raise ValueError(f"Conflicting FASTQ sample indexes on the same read: {fields[0]!r}")
                index = barcode
    return index


@lru_cache(maxsize=256)
def _sample_indexes_compatible(left: bytes, right: bytes) -> bool:
    """Can both annotations describe the same read after masking index cycles?"""
    if not left or not right or left == right:
        return True
    a, b = left.split(b"+"), right.split(b"+")
    if len(a) == len(b):
        return all(x in y or y in x for x, y in zip(a, b, strict=True))
    # A single retained index has no field identifying it as i7 or i5.
    single, dual = (a[0], b) if len(a) == 1 else (b[0], a)
    return any(single in part or part in single for part in dual)


def _fastq_chunk_signature(path: str, mate: int, *, prefix_only: bool, droplet: bool = False) -> tuple[bytes, bytes]:
    """Return the read digest and either the first sequence index or the digest of all ordered indexes."""
    digest = hashlib.sha256()
    indexes = hashlib.sha256()
    has_index = False
    first_index = b""
    mate_suffix = b"/1" if mate == 1 else b"/2"
    seekgene = re.compile(mate_suffix + rb"(:[ACGTN]{17})\Z") if droplet else None
    remaining = 4096
    separator = 2
    try:
        with gzip.open(path, "rb") as compressed, io.BufferedReader(compressed) as stream:
            while lines := stream.readlines(remaining if prefix_only else 1024 * 1024):
                for i in range((separator - 2) % 4, len(lines), 4):
                    if lines[i].startswith(b"@"):
                        fields = lines[i].split(None, 1)
                        name = fields[0]
                        # Droplet replay keeps the barcode and strips one mate marker before appending the fragment tag or UMI.
                        if seekgene and (barcode := seekgene.search(name, 2)):
                            name = name[:barcode.start()] + barcode[1]
                        else:
                            name = name.removesuffix(mate_suffix)
                        lines[i] = name + b"\n"
                        if not prefix_only:
                            index = _fastq_sample_index(fields)
                            indexes.update(index + b"\n")
                            has_index = has_index or bool(index)
                        elif i == 0 and remaining == 4096:
                            first_index = _fastq_sample_index(fields)
                # A plus at the start of a quality line is a Phred score. Only line three is a separator.
                for i in range(separator, len(lines), 4):
                    if lines[i].startswith(b"+"):
                        lines[i] = b"+\n"
                separator = (separator - len(lines)) % 4
                if separator == 2 and not lines[-1].endswith(b"\n"):
                    lines[-1] += b"\n"
                block = b"".join(lines).replace(b"\r\n", b"\n")
                if not prefix_only:
                    digest.update(block)
                    continue
                prefix = block[:remaining]
                digest.update(prefix)
                remaining -= len(prefix)
                if not remaining:
                    break
            if prefix_only:
                return (b"" if remaining == 4096 else digest.digest()), first_index
            return digest.digest(), indexes.digest() if has_index else b""
    except (OSError, EOFError, zlib.error) as exc:
        raise ValueError(f"Cannot read FASTQ chunk {path}: {exc}") from exc


def _fastq_sample_indexes(path: str) -> Iterator[bytes]:
    try:
        with gzip.open(path, "rb") as compressed, io.BufferedReader(compressed) as stream:
            for header in islice(stream, 0, None, 4):
                yield _fastq_sample_index(header.split(None, 1)) if header.startswith(b"@") else b""
    except (OSError, EOFError, zlib.error) as exc:
        raise ValueError(f"Cannot read FASTQ chunk {path}: {exc}") from exc


def reject_duplicate_fastq_chunks(samples: Mapping[str, Mapping[str, Sequence[str]]], *, droplet: bool) -> None:
    """Reject repeated mates within a library and repeated nonempty pairs across libraries."""
    by_prefix: dict[tuple[str, int, bytes] | tuple[bytes, bytes], list[tuple[tuple[str, int], ...]]] = {}
    first_indexes: dict[tuple[str, int], bytes] = {}
    multiple_libraries = len(samples) > 1
    for sample, mates in samples.items():
        multiple_chunks = len(mates["r1"]) > 1
        if not (multiple_chunks or multiple_libraries):
            continue
        for pair in zip(mates["r1"], mates["r2"], strict=True):
            reads = tuple((path, mate) for mate, path in enumerate(pair, 1))
            signatures = [_fastq_chunk_signature(*read, prefix_only=True, droplet=droplet) for read in reads]
            prefixes = tuple(prefix for prefix, _ in signatures)
            for read, (_, index) in zip(reads, signatures, strict=True):
                first_indexes[read] = index
            if multiple_chunks:
                for (path, mate), prefix in zip(reads, prefixes):
                    by_prefix.setdefault((sample, mate, prefix), []).append(((path, mate),))
            if multiple_libraries and all(prefixes):
                by_prefix.setdefault(prefixes, []).append(reads)

    @lru_cache(maxsize=None)
    def digest(path: str, mate: int) -> tuple[bytes, bytes]:
        return _fastq_chunk_signature(path, mate, prefix_only=False, droplet=droplet)

    def indexes_agree(left: tuple[str, int], right: tuple[str, int]) -> bool:
        a, b = digest(*left)[1], digest(*right)[1]
        if not a or not b or a == b:
            return True
        indexes = zip(_fastq_sample_indexes(left[0]), _fastq_sample_indexes(right[0]), strict=True)
        return all(_sample_indexes_compatible(x, y) for x, y in indexes)

    for candidates in by_prefix.values():
        if len(candidates) < 2:
            continue
        indexes = {tuple(first_indexes[read] for read in group) for group in candidates}
        if len(indexes) == len(candidates):
            if len(indexes) == 2:
                left, right = indexes
                if any(not _sample_indexes_compatible(x, y) for x, y in zip(left, right, strict=True)):
                    continue
            elif all(all(key) for key in indexes):
                # Distinct first indexes of a common layout distinguish all candidates in one pass.
                layouts = {tuple(tuple(map(len, index.split(b"+"))) for index in key) for key in indexes}
                if len(layouts) == 1:
                    continue
        seen: dict[tuple[bytes, ...], list[tuple[tuple[str, int], ...]]] = {}
        for reads in candidates:
            identity = tuple(digest(*read)[0] for read in reads)
            previous = seen.setdefault(identity, [])
            for other in previous:
                if all(indexes_agree(a, b) for a, b in zip(other, reads, strict=True)):
                    paths = [" + ".join(path for path, _ in pair) for pair in (other, reads)]
                    raise ValueError(f"Duplicate FASTQ contents after decoding records: {paths[0]} and {paths[1]}")
            previous.append(reads)


def _previous_fastq_output(raw: Path) -> Path | None:
    """Exclude legacy derived files to avoid counting the original chunks twice."""
    root = raw / "merged"
    try:
        state = (root / ".alopex-merged-fastq").lstat()
    except (FileNotFoundError, NotADirectoryError):
        return None
    if not stat.S_ISREG(state.st_mode) or not stat.S_ISDIR(root.lstat().st_mode):
        raise ValueError(f"Unsafe FASTQ export directory: {root}")
    return root


def _fastq_record(path: str, *, seen: dict[tuple[int, int], str] | None = None) -> dict:
    state = Path(path).stat()
    if not stat.S_ISREG(state.st_mode):
        raise ValueError(f"FASTQ chunk is not a regular file: {path}")
    if seen is not None:
        key = (state.st_dev, state.st_ino)
        if key in seen:
            raise ValueError(f"Duplicate FASTQ file alias: {seen[key]} and {path}")
        seen[key] = path
    return {"path": path, "device": state.st_dev, "inode": state.st_ino, "size_bytes": state.st_size,
            "mtime_ns": state.st_mtime_ns, "ctime_ns": state.st_ctime_ns}


def fastq_inventory_records(discovered: DiscoveredSamples) -> list[dict]:
    """Record file state in original library and pair order without rereading terabytes of FASTQs."""
    seen = {}
    return [
        {"raw_sample": sample, "segment": segment, "r1": _fastq_record(r1, seen=seen), "r2": _fastq_record(r2, seen=seen)}
        for sample, mates in sorted(discovered.items())
        for segment, (r1, r2) in enumerate(zip(mates["r1"], mates["r2"], strict=True), 1)
    ]


def verify_snapshot_fastqs(records: Sequence[Mapping]) -> None:
    """During execution and publication, recheck only the sealed chunks for this run. Preserve library selection from the snapshot."""
    for pair in records:
        for side in ("r1", "r2"):
            expected = pair[side]
            if _fastq_record(expected["path"]) != expected:
                raise ValueError(f"FASTQ input changed since run snapshot: {expected['path']}")


_BARCODE_RE = re.compile(r"^[ACGT]+$")


_SUPPORTED_BARCODE_LENGTHS = {8, 10}


def _header_map(fieldnames: list[str] | None) -> dict[str, str]:
    headers: dict[str, str] = {}
    for name in fieldnames or []:
        key = (name or "").lstrip("\ufeff").strip().lower()
        if not key or key in headers:
            raise ValueError(f"Barcode_Map.csv has a blank or duplicate column: {name!r}")
        headers[key] = name
    return headers


def _validate_barcode(value: str, *, column: str, row_number: int) -> None:
    if not _BARCODE_RE.fullmatch(value):
        raise ValueError(
            f"Barcode_Map.csv row {row_number} column {column} must contain only "
            f"uppercase protected A/C/G/T bases; found {value!r}"
        )
    if len(value) not in _SUPPORTED_BARCODE_LENGTHS:
        raise ValueError(
            f"Barcode_Map.csv row {row_number} column {column} must be 8 or 10 bp; "
            f"found {len(value)} for {value!r}"
        )


def _audit_one_substitution_neighborhoods(values: list[str], label: str) -> None:
    by_length: dict[int, list[str]] = {}
    for value in values:
        by_length.setdefault(len(value), []).append(value)
    conflicts: list[tuple[str, str, int]] = []
    for barcodes in by_length.values():
        for i, left in enumerate(barcodes):
            for right in barcodes[i + 1 :]:
                distance = sum(a != b for a, b in zip(left, right, strict=True))
                if distance <= 2:
                    conflicts.append((left, right, distance))
                    if len(conflicts) >= 12:
                        break
            if len(conflicts) >= 12:
                break
        if len(conflicts) >= 12:
            break
    if conflicts:
        detail = "; ".join(f"{a}<->{b}:d={d}" for a, b, d in conflicts)
        raise ValueError(
            f"{label} one-substitution correction neighborhoods overlap; "
            f"unique radius-1 correction is not guaranteed: {detail}"
        )


def _iter_delimited_rows(handle: TextIO, path: Path, *, delimiter: str) -> Iterator[tuple[int, list[str]]]:
    """Reject malformed quotes with the filename and physical line number before later identity records can be swallowed."""
    reader = csv.reader(handle, delimiter=delimiter, strict=True)
    try:
        for values in reader:
            yield reader.line_num, values
    except csv.Error as exc:
        raise ValueError(f"input table {path} line {reader.line_num}: invalid delimited data: {exc}") from exc


def _barcode_field(
    row: Mapping[str | None, object], headers: Mapping[str, str], key: str
) -> str:
    original = headers.get(key)
    return str(row.get(original, "") or "").strip() if original else ""


def validate_barcode_map_for_protocol(
    path: Path, policy: ProtocolPolicy
) -> list[BarcodeRow]:
    """Read and validate typed barcode rows under the current protocol."""
    path = Path(path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        records = _iter_delimited_rows(handle, path, delimiter=",")
        _, fields = next(records, (0, []))
        headers = _header_map(fields)
        required = ["dna_barcode", "cell_order"] + ([] if policy.name in DD_PROTOCOLS else ["plateid"])
        missing = [name for name in required if name not in headers]
        if missing:
            raise ValueError(
                f"Barcode map {path} is incompatible with protocol={policy.name!r}; "
                f"missing column(s): {', '.join(missing)}"
            )

        seen_dna: set[str] = set()
        seen_plate: set[str] = set()
        seen_order: set[str] = set()
        dna_lengths: set[int] = set()
        usable_rows = 0
        barcode_rows: list[BarcodeRow] = []

        for row_index, values in records:
            if not values:
                continue
            if len(values) != len(fields):
                raise ValueError(f"Barcode_Map.csv row {row_index} field count differs from its header")
            raw_row = dict(zip(fields, values))
            dna = _barcode_field(raw_row, headers, "dna_barcode")
            plate = _barcode_field(raw_row, headers, "plateid")
            order = _barcode_field(raw_row, headers, "cell_order")
            if not any((dna, plate, order)):
                continue
            usable_rows += 1
            if not dna or (not plate and policy.name not in DD_PROTOCOLS) or not order:
                raise ValueError(
                    f"Barcode_Map.csv row {row_index} has empty required field(s) for "
                    f"protocol={policy.name}: DNA_Barcode={dna!r}, "
                    f"PlateID={plate!r}, Cell_Order={order!r}"
                )

            if policy.name in DD_PROTOCOLS:
                cell_identity("sample", policy.name, plate, dna)
                if dna not in droplet_design_barcodes():
                    raise ValueError("Droplet called barcode is outside the shared DNA barcode design")
            else:
                _validate_barcode(dna, column="DNA_Barcode", row_number=row_index)
            if plate and SAMPLE_ID_RE.fullmatch(plate) is None:
                raise ValueError(f"Barcode_Map.csv row {row_index} has an unsafe PlateID: {plate!r}")
            dna_lengths.add(len(dna))
            if dna in seen_dna:
                raise ValueError(f"Duplicate DNA_Barcode {dna!r} at row {row_index}")
            if plate and plate in seen_plate:
                raise ValueError(f"Duplicate PlateID {plate!r} at row {row_index}")
            if order in seen_order:
                raise ValueError(f"Duplicate Cell_Order {order!r} at row {row_index}")
            seen_dna.add(dna)
            seen_plate.add(plate)
            seen_order.add(order)

            barcode_rows.append(
                {
                    "dna_barcode": dna,
                    "plate_id": plate,
                    "cell_order": order,
                }
            )

        if usable_rows == 0:
            raise ValueError(f"Barcode map contains no usable rows: {path}")
        if not dna_lengths.issubset({17} if policy.name in DD_PROTOCOLS else _SUPPORTED_BARCODE_LENGTHS):
            raise ValueError(f"Unsupported DNA barcode lengths: {sorted(dna_lengths)}")
        if policy.name not in DD_PROTOCOLS:
            _audit_one_substitution_neighborhoods(sorted(seen_dna), "DNA_Barcode")
        return barcode_rows


PROJECT_SAMPLE_MANIFEST_FIELDS = (
    "sample_id",
    "dna_raw_sample",
    "rna_sample",
    "species",
    "protocol",
    "notes",
)


INITIAL_CELL_MANIFEST_FIELDS = (
    "sample_id",
    "project_sample_id",
    "species",
    "protocol",
    "plate_id",
    "cell_order",
    "dna_barcode",

    "dna_raw_sample",
    "rna_sample",
    "notes",
)


def _require_header(fields: list[str], expected: tuple[str, ...], *, source: Path, label: str) -> None:
    if fields != list(expected):
        raise ValueError(
            f"{label} header/order does not match the current contract: {source}; "
            f"expected={list(expected)!r}, observed={fields!r}"
        )


def _iter_project_sample_manifest_rows(handle: TextIO, path: Path) -> Iterator[tuple[int, dict[str, str]]]:
    """Strictly parse the six-column manifest to reject truncated rows and improperly quoted library records."""
    records = _iter_delimited_rows(handle, path, delimiter="\t")
    _, fields = next(records, (0, []))
    _require_header(fields, PROJECT_SAMPLE_MANIFEST_FIELDS, source=path, label="sample manifest")
    for line_no, values in records:
        if not any(value.strip() for value in values):
            continue
        if len(values) != len(fields):
            relation = "more" if len(values) > len(fields) else "fewer"
            raise ValueError(
                f"sample manifest {path} line {line_no} has {relation} fields than its header "
                f"(expected {len(fields)}, observed {len(values)})"
            )
        yield line_no, dict(zip(fields, values))


def read_project_sample_manifest(
    path: Path,
    *,
    species: str,
    protocol: str,
) -> list[ProjectSampleRow]:
    """Read and validate the user-maintained project sample manifest."""
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return _parse_project_sample_manifest(handle, path=path, species=species, protocol=protocol)


def _parse_project_sample_manifest(
    handle: TextIO, *, path: Path, species: str, protocol: str
) -> list[ProjectSampleRow]:
    input_columns = get_protocol(protocol).raw_input_columns
    rows: list[ProjectSampleRow] = []
    seen_ids: dict[str, int] = {}
    seen_raw: dict[tuple[str, str], tuple[str, str, int]] = {}
    for line_no, raw in _iter_project_sample_manifest_rows(handle, path):
        row = {key: str(raw.get(key, "") or "").strip() for key in PROJECT_SAMPLE_MANIFEST_FIELDS}
        if not any(row.values()):
            continue
        sample_id = row["sample_id"]
        if not sample_id:
            raise ValueError(f"sample_manifest.tsv line {line_no} has empty sample_id")
        if SAMPLE_ID_RE.fullmatch(sample_id) is None:
            raise ValueError(
                f"sample_manifest.tsv line {line_no} sample_id={sample_id!r} contains unsupported characters"
            )
        if not any(row[column] for column in input_columns):
            raise ValueError(
                f"sample_manifest.tsv line {line_no} must define a local FASTQ input: "
                + " or ".join(input_columns)
            )
        if not row["species"]:
            raise ValueError(f"sample_manifest.tsv line {line_no} has empty species")
        if row["species"] != species:
            raise ValueError(
                f"sample_manifest.tsv line {line_no} species={row['species']!r} "
                f"does not match config species={species!r}"
            )
        row_protocol = row["protocol"] if row["protocol"] in DD_PROTOCOLS else row["protocol"].lower()
        if not row_protocol:
            raise ValueError(f"sample_manifest.tsv line {line_no} has empty protocol")
        if row_protocol != protocol:
            raise ValueError(
                f"sample_manifest.tsv line {line_no} protocol={row['protocol']!r} does not match {protocol!r}"
            )
        row["protocol"] = row_protocol
        sid = row["sample_id"]
        if sid in seen_ids:
            raise ValueError(
                f"sample_manifest.tsv line {line_no} repeats sample_id={sid!r} from line {seen_ids[sid]}"
            )
        seen_ids[sid] = line_no
        for column in ("dna_raw_sample", "rna_sample"):
            raw_sample = row[column]
            if not raw_sample:
                continue
            if SAMPLE_ID_RE.fullmatch(raw_sample) is None:
                raise ValueError(
                    f"sample_manifest.tsv line {line_no} {column}={raw_sample!r} contains unsupported characters"
                )
            namespace = "Raw sample" if column in input_columns else "External RNA sample"
            key = (namespace, raw_sample)
            if key in seen_raw:
                other_sid, other_col, other_line = seen_raw[key]
                raise ValueError(
                    f"{namespace} {raw_sample!r} is mapped more than once: "
                    f"{other_sid}/{other_col} (line {other_line}) and {sid}/{column} (line {line_no})"
                )
            seen_raw[key] = (sid, column, line_no)
        rows.append(row)
    if not rows:
        raise ValueError(f"sample_manifest.tsv contains no usable rows: {path}")
    return rows


def _read_existing_manifest_loose(path: Path) -> list[ProjectSampleRow]:
    try:
        state = path.lstat()
    except FileNotFoundError:
        return []
    if stat.S_ISLNK(state.st_mode):
        state = path.stat()
    if not stat.S_ISREG(state.st_mode):
        raise ValueError(f"Existing sample manifest must be a regular file: {path}")
    if state.st_size == 0:
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows: list[ProjectSampleRow] = []
        for _, raw in _iter_project_sample_manifest_rows(handle, path):
            row = {field: str(raw.get(field, "") or "").strip() for field in PROJECT_SAMPLE_MANIFEST_FIELDS}
            if any(row.values()):
                rows.append(row)
        return rows


def build_refreshed_rows(
    discovered_samples: Iterable[str],
    existing_rows: Sequence[Mapping[str, str]],
    *,
    species: str,
    protocol: str,
) -> list[dict[str, str]]:
    """Build deterministic manifest rows from the FASTQ inventory and report removed samples and associations when local inputs disappear."""
    policy = get_protocol(protocol)
    protocol = policy.name
    input_columns = policy.raw_input_columns
    discovered = sorted({str(sample).strip() for sample in discovered_samples if str(sample).strip()})
    discovered_set = set(discovered)
    rows_by_id: dict[str, dict[str, str]] = {}
    raw_owners: dict[str, tuple[str, str]] = {}
    external_rna: set[str] = set()
    for old in existing_rows:
        current_dna = str(
            old.get("dna_raw_sample", "") or ""
        ).strip()
        current_rna = str(old.get("rna_sample", "") or "").strip()
        if current_rna:
            external_rna.add(current_rna)
        kept_dna = current_dna if current_dna in discovered_set else ""
        kept_rna = current_rna
        if not kept_dna:
            association = (
                f" This also removes the link to external RNA sample {current_rna!r}."
                if current_rna else ""
            )
            warnings.warn(
                f"Sample {old.get('sample_id', '')!r} has no local FASTQ files. "
                f"Refreshing the manifest will remove its row.{association}",
                UserWarning,
                stacklevel=2,
            )
            continue
        sample_id = str(old.get("sample_id", "") or "").strip()
        if not sample_id:
            raise ValueError(
                "An existing manifest row that still matches current FASTQs has an empty sample_id; "
                "assign it once before refresh so biological identity is not guessed."
            )
        if sample_id in rows_by_id:
            raise ValueError(f"Existing sample manifest repeats sample_id={sample_id!r}")
        row = {
            "sample_id": sample_id,
            "dna_raw_sample": kept_dna,
            "rna_sample": kept_rna,
            "species": species,
            "protocol": protocol,
            "notes": str(old.get("notes", "") or "").strip(),
        }
        rows_by_id[sample_id] = row
        for column in input_columns:
            raw_sample = row[column]
            if not raw_sample:
                continue
            previous = raw_owners.get(raw_sample)
            if previous is not None:
                raise ValueError(
                    f"Raw sample {raw_sample!r} is mapped more than once: "
                    f"{previous[0]}/{previous[1]} and {sample_id}/{column}"
                )
            raw_owners[raw_sample] = (sample_id, column)

    unmatched = [sample for sample in discovered if sample not in raw_owners]
    misplaced = sorted(set(unmatched) & external_rna)
    if misplaced:
        raise ValueError(
            "FASTQ sample(s) declared only as external RNA links are present in DNA 01_raw: "
            + ", ".join(misplaced)
            + ". Keep RNA FASTQs in the RNA project; DNA inputs require an explicit dna_raw_sample mapping."
        )
    for raw_sample in unmatched:
        if raw_sample in rows_by_id:
            raise ValueError(
                f"New raw sample {raw_sample!r} collides with an existing sample_id; "
                "edit sample_manifest.tsv explicitly instead of inferring a pairing"
            )
        rows_by_id[raw_sample] = {
            "sample_id": raw_sample,
            "dna_raw_sample": raw_sample,
            "rna_sample": "",
            "species": species,
            "protocol": protocol,
            "notes": "",
        }
        raw_owners[raw_sample] = (raw_sample, "dna_raw_sample")

    if set(raw_owners) != discovered_set:
        raise AssertionError("Manifest refresh did not assign every raw sample exactly once")
    return sorted(rows_by_id.values(), key=lambda row: row["sample_id"])


def _canonical_project_manifest_rows(
    rows: Sequence[Mapping[str, object]],
) -> list[dict[str, str]]:


    normalized: list[dict[str, str]] = []
    for raw in rows:
        row = {
            field: str(raw.get(field, "") or "").strip()
            for field in PROJECT_SAMPLE_MANIFEST_FIELDS
        }
        if row["protocol"] not in DD_PROTOCOLS:
            row["protocol"] = row["protocol"].lower()
        normalized.append(row)
    return sorted(normalized, key=lambda row: row["sample_id"])


def discover_project_config(start: str | Path) -> Path:
    """Find the project configuration by searching upward. Skip truly absent candidates and propagate access errors."""
    origin = Path(start).expanduser().resolve(strict=True)
    for base in (origin, *origin.parents):
        candidate = base / "00_config/config.yaml"
        state = stat_if_present(candidate)
        if state is None:
            continue
        if not stat.S_ISREG(state.st_mode):
            raise ValueError(f"Project config must be a regular file: {candidate}")
        return candidate
    raise FileNotFoundError(f"No Alopex project config found from {origin}")


def _resolve_config(project_arg: str | None, config_arg: str | None) -> tuple[Path, Path]:
    cwd = Path.cwd().resolve()
    if config_arg:
        config_path = Path(config_arg).expanduser()
        config_path = (cwd / config_path).resolve() if not config_path.is_absolute() else config_path.resolve()
        if config_path.parent.name != "00_config" or config_path.name != "config.yaml":
            raise ValueError("Alopex only accepts <project>/00_config/config.yaml")
        project = config_path.parent.parent.resolve()
        if project_arg and Path(project_arg).expanduser().resolve() != project:
            raise ValueError("--project and --configfile resolve to different project roots")
    else:
        project = Path(project_arg).expanduser().resolve() if project_arg else cwd
        config_path = project / "00_config" / "config.yaml"

    if not project.is_dir():
        raise FileNotFoundError(f"Project directory does not exist: {project}")
    if not config_path.is_file():
        raise FileNotFoundError(f"Project config not found: {config_path}")
    return project, config_path.resolve()


def refresh_manifest(
    *,
    project_dir: Path,
    config_path: Path,
    dry_run: bool = False,
) -> dict[str, object]:
    """Refresh the library manifest from FASTQ paths and metadata."""
    project_dir = project_dir.absolute()
    if not project_dir.is_dir():
        raise FileNotFoundError(f"Project directory does not exist: {project_dir}")
    config = load_project_config(config_path)
    with nullcontext() if dry_run else raw_input_lock(project_dir, exclusive=True):
        species = str(config["species"])
        protocol = get_protocol_policy(config).name
        raw_dir = project_dir / "01_raw"
        manifest_path = project_dir / "00_config" / "sample_manifest.tsv"

        discovered = discover_samples(raw_dir)
        if not discovered:
            raise ValueError(f"No paired FASTQ samples found under: {raw_dir}")
        existing_rows = _read_existing_manifest_loose(manifest_path)
        rows = build_refreshed_rows(
            discovered.keys(), existing_rows, species=species, protocol=protocol
        )
        if not rows:
            raise ValueError("Manifest refresh produced no rows")

        new_text = render_tsv(rows, PROJECT_SAMPLE_MANIFEST_FIELDS)
        validated = _parse_project_sample_manifest(
            io.StringIO(new_text), path=manifest_path, species=species, protocol=protocol
        )
        map_discovered_samples_to_manifest(discovered, validated, protocol=protocol)
        changed = _canonical_project_manifest_rows(existing_rows) != rows
        backup_path: Path | None = None

        if changed and not dry_run:
            original_manifest = original_mode = None
            if stat_if_present(manifest_path) is not None:
                original_manifest = manifest_path.read_bytes()
                original_mode = stat.S_IMODE(manifest_path.stat().st_mode)
            try:
                if original_manifest is not None and existing_rows:
                    backup_path = manifest_path.with_name(f"{manifest_path.name}.bak")
                    atomic_write_bytes(backup_path, original_manifest, mode=original_mode)
                write_tsv_atomic(manifest_path, rows, PROJECT_SAMPLE_MANIFEST_FIELDS, mode=original_mode)
            except BaseException:
                if original_manifest is None:
                    manifest_path.unlink(missing_ok=True)
                elif stat_if_present(manifest_path) is None or manifest_path.read_bytes() != original_manifest:
                    atomic_write_bytes(manifest_path, original_manifest, mode=original_mode)
                raise

        return {
            "project_dir": project_dir,
            "config_path": config_path,
            "raw_dir": raw_dir,
            "manifest_path": manifest_path,
            "species": species,
            "protocol": protocol,
            "discovered_count": len(discovered),
            "row_count": len(rows),
            "changed": changed,
            "backup_path": backup_path,
            "chunk_count": sum(len(mates["r1"]) for mates in discovered.values()),
            "rows": rows,
            "text": new_text,
        }


def init_project_directory(project_dir: str | Path, pipeline_root: str | Path) -> Path:
    """Initialize project directories, configuration, manifest header, barcode map, and launcher symlink."""
    def create_input(path: Path, content: bytes) -> None:
        # Create exclusively so dangling symlinks and files created by a concurrent initializer are protected.
        try:
            handle = path.open("xb")
        except FileExistsError:
            if not stat.S_ISREG(path.stat().st_mode):
                raise ValueError(f"Project input must be a regular file: {path}")
            return
        with handle:
            handle.write(content)

    if not str(project_dir):
        raise ValueError("empty project path")
    root = Path(pipeline_root).expanduser().resolve()
    project = Path(project_dir).expanduser()
    project.mkdir(parents=True, exist_ok=True)
    project = project.resolve()
    if project == root:
        raise ValueError("the Pipeline installation directory cannot also be a project")
    for name in ("00_config", "01_raw", "02_work", "03_results", "04_logs", "05_tmp"):
        (project / name).mkdir(exist_ok=True)
    config = project / "00_config" / "config.yaml"
    create_input(config, CONFIG_TEMPLATE_YAML.encode("utf-8"))
    manifest = project / "00_config" / "sample_manifest.tsv"
    create_input(manifest, b"sample_id\tdna_raw_sample\trna_sample\tspecies\tprotocol\tnotes\n")
    barcode = project / "00_config" / "Barcode_Map.csv"
    if load_project_config(config)["analysis"]["protocol"] not in DD_PROTOCOLS:
        try:
            barcode_state = barcode.stat()
        except FileNotFoundError:
            source = root / "resources" / "Barcode_Map.csv"
            create_input(barcode, source.read_bytes())
        else:
            if not stat.S_ISREG(barcode_state.st_mode):
                raise ValueError(f"Project input must be a regular file: {barcode}")
    launcher = project / "run_pipeline.sh"
    if not launcher.exists() and not launcher.is_symlink():
        launcher.symlink_to(root / "core" / "run_pipeline.sh")
    elif not launcher.is_symlink():
        print(f"WARNING: {launcher} already exists and was not replaced.")
    return project


def print_refresh_result(args, result) -> int:
    """Format manifest refresh status for preview, update, or unchanged results and report the paired chunk count."""
    action = "Previewed" if args.dry_run else ("Updated" if result["changed"] else "Unchanged")
    print(f"{action} sample manifest")
    print(f"  Project:  {result['project_dir']}")
    print(f"  Config:   {result['config_path']}")
    print(f"  Raw:      {result['raw_dir']}")
    print(f"  Manifest: {result['manifest_path']}")
    print(f"  Protocol: {result['protocol']}")
    print(f"  Species:  {result['species']}")
    print(f"  FASTQ samples: {result['discovered_count']}")
    print(f"  Manifest rows: {result['row_count']}")
    print(f"  Paired FASTQ chunks: {result['chunk_count']}")
    if result["backup_path"]:
        print(f"  Backup:   {result['backup_path']}")
    if args.dry_run:
        print("\n" + str(result["text"]), end="")
    return 0


# Cell identification and demultiplexing commit boundaries

def demux_source_revision(source_root: str | Path, *, calling_only: bool = False) -> str:
    """Include all Rust sources in demux identity. Calling excludes only independent output and replay code and keeps shared spool validation."""
    root = Path(source_root).expanduser().resolve()
    main_rs = root / "src" / "main.rs"
    paths = [root / "Cargo.toml", root / "Cargo.lock", main_rs,
             root.parent.parent / DROPLET_DESIGN_RESOURCE]
    missing = [path for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "missing Rust source identity file(s): " + ", ".join(map(str, missing))
        )
    rust_sources = sorted(path for path in iter_tree_files(root / "src") if path.name.endswith(".rs"))
    # Include newly added shared source in both identities by default so fixed file lists cannot omit dependencies.
    output_only = {"src/output.rs", "src/boundaries.rs", "src/plate_rescue.rs", "src/droplet/replay.rs"}
    paths.remove(main_rs)
    paths.extend(path for path in rust_sources
                 if not calling_only or path.relative_to(root).as_posix() not in output_only)
    digest = hashlib.sha256()
    for path in sorted(paths, key=lambda item: Path(os.path.relpath(item, root)).as_posix()):
        relative = Path(os.path.relpath(path, root)).as_posix().encode()
        data = path.read_bytes()
        digest.update(len(relative).to_bytes(4, "big"))
        digest.update(relative)
        digest.update(len(data).to_bytes(8, "big"))
        digest.update(data)
    return "sha256:" + digest.hexdigest()


def verify_demux_binary_revision(binary_path: str | Path, expected_revision: str) -> None:
    """Compare the fingerprint embedded by demux_rs --build-info with the current source."""
    binary = Path(binary_path).expanduser().resolve()
    if not binary.is_file():
        raise FileNotFoundError(f"demux binary missing: {binary}")
    completed = subprocess.run(
        [str(binary), "--build-info"],
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
    )
    payload = json.loads(completed.stdout)
    if not isinstance(payload, dict):
        raise ValueError("demux --build-info did not return a JSON object")
    actual = payload.get("source_revision")
    if actual != expected_revision:
        raise ValueError(
            f"demux binary source revision mismatch: {actual!r} != {expected_revision!r}"
        )


DEMUX_REPORT_SCHEMA_VERSION = 8


_REPORT_FIELDS = {
    "schema_version", "build_version", "source_revision", "mode",
    "retention_policy", "retention_threshold", "input_fastq_pairs", "input_sources", "source_read_pairs",
    "input_read_pairs", "usable_read_pairs", "matched_reads", "read_fates", "samples", "boundary_diagnostics", "plate_well_agreement", "plate_rescue",
}


_FATE_FIELDS = {"dna_assigned", "ambiguous", "unmatched", "short"}


_SAMPLE_FIELDS = {
    "sample_name", "cell_sample_id", "plate_id", "cell_order", "dna_barcode",
    "dna_read_count", "dna_status",
}


_OUTPUT_STATUSES = {"Pass", "Zero_Output", "Low_Reads_Removed"}


class DemuxReadFates(TypedDict):
    dna_assigned: int
    ambiguous: int
    unmatched: int
    short: int


class DemuxReportSample(TypedDict):
    sample_name: str
    cell_sample_id: str
    plate_id: str
    cell_order: str
    dna_barcode: str
    dna_read_count: int
    dna_status: str


class BoundaryDiagnostics(TypedDict):
    r2_barcode_conflicts: int
    r2_cut_conflicts: int
    reasons: dict[str, int]
    identified_pairs: int
    exact_barcode_candidates: int
    low_quality_me_candidates: int


class PlateRescueReport(TypedDict):
    policy: str
    paired: int
    r1_quality: int
    primary_retrimmed: int


class FastqSource(TypedDict):
    path: str
    size_bytes: int
    mtime_ns: int


class DemuxReport(TypedDict):
    input_sources: list[list[FastqSource]]
    source_read_pairs: list[int]
    plate_rescue: PlateRescueReport | None
    boundary_diagnostics: BoundaryDiagnostics
    plate_well_agreement: dict[str, int] | None
    schema_version: int
    build_version: str
    source_revision: str
    mode: str
    retention_policy: str
    retention_threshold: int
    input_fastq_pairs: int
    input_read_pairs: int
    usable_read_pairs: int
    matched_reads: int
    read_fates: DemuxReadFates
    samples: list[DemuxReportSample]


def cell_status(reads: int, threshold: int) -> str:
    """Derive cell state from read count. Use Zero_Output at 0, Low_Reads_Removed below the cutoff, and Pass otherwise."""
    return "Zero_Output" if reads == 0 else "Low_Reads_Removed" if reads < threshold else "Pass"


def read_demux_report(path: str | Path) -> DemuxReport:
    """Load the current native report and validate its source and read accounting."""

    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"Demux report is missing: {source}")
    try:
        raw = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Invalid demux report JSON {source}: {exc}") from exc
    return _parse_demux_report(raw, source)


def _validate_source_read_pairs(value: object, lanes: int, total: int, source: Path) -> None:
    if (not isinstance(value, list) or len(value) != lanes
            or sum(_integer(n, "source_read_pairs", source) for n in value) != total):
        raise ValueError(f"Invalid demux source_read_pairs: {source}")


def _parse_demux_report(raw: object, source: Path, *, retention_policy: str = "matched_read_pairs") -> DemuxReport:
    report = _object(raw, _REPORT_FIELDS, "Demux report", source)

    schema = _integer(report["schema_version"], "schema_version", source)
    if schema != DEMUX_REPORT_SCHEMA_VERSION:
        raise ValueError(f"Unsupported demux report schema_version={schema}; expected {DEMUX_REPORT_SCHEMA_VERSION}: {source}")
    for field in ("build_version", "source_revision", "mode", "retention_policy"):
        _text(report[field], field, source)
    mode = cast(str, report["mode"])
    dd_modes = {get_protocol(name).demux_mode: name for name in DD_PROTOCOLS}
    if mode not in {"dna-only", "dna-only-taps", *dd_modes}:
        raise ValueError(f"Demux report mode is unsupported: {mode!r}: {source}")
    if report["retention_policy"] != retention_policy:
        raise ValueError(f"Demux report retention_policy is unsupported: {source}")

    counts = {
        field: _integer(report[field], field, source)
        for field in (
            "retention_threshold", "input_fastq_pairs", "input_read_pairs",
            "usable_read_pairs", "matched_reads",
        )
    }
    if counts["input_fastq_pairs"] < 1:
        raise ValueError(f"input_fastq_pairs must be at least 1: {source}")
    sources = report["input_sources"]
    if not isinstance(sources, list) or len(sources) != counts["input_fastq_pairs"]:
        raise ValueError(f"Invalid demux input_sources: {source}")
    _validate_source_read_pairs(report["source_read_pairs"], len(sources), counts["input_read_pairs"], source)
    for lane in sources:
        if not isinstance(lane, list) or len(lane) != 2:
            raise ValueError(f"Invalid FASTQ mate pair in input_sources: {source}")
        for mate in lane:
            record = _object(mate, set(FastqSource.__annotations__), "input_sources", source)
            if not Path(_text(record["path"], "input_sources.path", source)).is_absolute() or type(record["mtime_ns"]) is not int:
                raise ValueError(f"Invalid FASTQ path or modification time in input_sources: {source}")
            _integer(record["size_bytes"], "input_sources.size_bytes", source)
    fate = _object(report["read_fates"], _FATE_FIELDS, "read_fates", source)
    fates = {key: _integer(fate[key], f"read_fates.{key}", source) for key in _FATE_FIELDS}
    if counts["input_read_pairs"] != sum(fates.values()):
        raise ValueError(f"Demux report input/read-fate accounting is inconsistent: {source}")
    if counts["usable_read_pairs"] != counts["input_read_pairs"] - fates["short"]:
        raise ValueError(f"Demux report usable/input/short accounting is inconsistent: {source}")
    if counts["matched_reads"] != fates["dna_assigned"]:
        raise ValueError(f"Demux report matched/read-fate accounting is inconsistent: {source}")
    diag = _object(report["boundary_diagnostics"], set(BoundaryDiagnostics.__annotations__), "boundary_diagnostics", source)
    reasons = diag["reasons"]
    allowed = ({"fragment_tag_tie", "incomplete_layout"} if mode == "dna-only-dd-met3"
               else {"cb_position_tie", "insert_start_tie", "incomplete_layout"} if mode in dd_modes
               else {"all_layouts_one_well", "best_layouts_one_well", "best_layouts_multiple_wells"})
    if not isinstance(reasons, dict) or set(reasons) - allowed:
        raise ValueError(f"Invalid ambiguity reasons for {mode}: {source}")
    total = sum(_integer(v, str(k), source) for k, v in reasons.items())
    if total > fates["ambiguous"] or (mode not in dd_modes and total != fates["ambiguous"]):
        raise ValueError(f"Demux ambiguity accounting is inconsistent: {source}")
    for k in ("identified_pairs", "exact_barcode_candidates", "low_quality_me_candidates", "r2_barcode_conflicts", "r2_cut_conflicts"):
        if _integer(diag[k], k, source) > total:
            raise ValueError(f"Demux ambiguity count exceeds candidate pairs: {k} in {source}")
    if mode in dd_modes:
        if (report["plate_well_agreement"] is not None or report["plate_rescue"] is not None
                or any(diag[k] for k in ("r2_barcode_conflicts", "r2_cut_conflicts", "exact_barcode_candidates", "low_quality_me_candidates"))):
            raise ValueError(f"Droplet report contains plate well counts: {source}")
    else:
        agreement = _object(report["plate_well_agreement"], allowed, "plate_well_agreement", source)
        categories = {k: _integer(v, k, source) for k, v in agreement.items()}
        rescue = _object(report["plate_rescue"], set(PlateRescueReport.__annotations__), "plate_rescue", source)
        paired = _integer(rescue["paired"], "plate_rescue.paired", source)
        quality = _integer(rescue["r1_quality"], "plate_rescue.r1_quality", source)
        retrimmed = _integer(rescue["primary_retrimmed"], "plate_rescue.primary_retrimmed", source)
        if (rescue["policy"] not in ("off", "paired", "balanced")
                or paired + quality + retrimmed > categories["all_layouts_one_well"] - reasons.get("all_layouts_one_well", 0)
                or (paired and rescue["policy"] == "off") or (quality and rescue["policy"] != "balanced")):
            raise ValueError(f"Demux plate rescue accounting is inconsistent: {source}")
        if (sum(categories.values()) != counts["matched_reads"] + total
                or any(categories[k] < reasons.get(k, 0) for k in allowed)
                or categories["best_layouts_multiple_wells"] != reasons.get("best_layouts_multiple_wells", 0)):
            raise ValueError(f"Demux plate well accounting is inconsistent: {source}")
    if mode not in dd_modes and (diag["r2_cut_conflicts"] > diag["identified_pairs"]
            or diag["identified_pairs"] + diag["r2_barcode_conflicts"] != total - reasons.get("best_layouts_multiple_wells", 0)):
        raise ValueError(f"Demux identified well accounting is inconsistent: {source}")
    samples = report["samples"]
    if not isinstance(samples, list) or not samples:
        raise ValueError(f"Demux report samples must be a non-empty array: {source}")
    sample_names: set[str] = set()
    cell_ids: set[str] = set()
    dna_total = 0
    threshold = counts["retention_threshold"]
    for index, value in enumerate(samples):
        label = f"samples[{index}]"
        sample = _object(value, _SAMPLE_FIELDS, label, source)
        for field in (
            "sample_name", "cell_sample_id", "plate_id", "cell_order", "dna_barcode",
            "dna_status",
        ):
            _text(sample[field], f"{label}.{field}", source, empty=(field == "plate_id" and mode in dd_modes))
        sample_name, cell_id, plate = (
            cast(str, sample[key]) for key in ("sample_name", "cell_sample_id", "plate_id")
        )
        if SAMPLE_ID_RE.fullmatch(sample_name) is None or SAMPLE_ID_RE.fullmatch(cell_id) is None:
            raise ValueError(f"{label} has an invalid sample identity: {source}")
        if cell_id != cell_identity(sample_name, dd_modes.get(mode, "cabernet"), plate, sample["dna_barcode"]):
            raise ValueError(f"{label}.cell_sample_id does not match sample_name/plate_id: {source}")
        if cell_id in cell_ids:
            raise ValueError(f"Demux report repeats cell_sample_id={cell_id!r}: {source}")
        cell_ids.add(cell_id)
        sample_names.add(sample_name)

        dna_reads = _integer(sample["dna_read_count"], f"{label}.dna_read_count", source)
        dna_status = cast(str, sample["dna_status"])
        if dna_status not in _OUTPUT_STATUSES or dna_status != cell_status(dna_reads, threshold):
            raise ValueError(f"{label}.dna_status does not match dna_read_count: {source}")
        dna_total += dna_reads

    if len(sample_names) != 1:
        raise ValueError(f"Demux report must contain exactly one project sample identity: {source}")
    if dna_total != fates["dna_assigned"]:
        raise ValueError(f"Demux report sample/read-fate accounting is inconsistent: {source}")
    return cast(DemuxReport, report)


def _validate_droplet_stage_paths(inputs: Sequence[str | Path], spool: Path,
                                  counts: Path, structure: Path) -> None:
    """Check that final destinations are isolated as well as temporary outputs, which are the only paths visible to the native process."""
    protected: dict[Path, tuple[int, int]] = {}
    def protect_input_entries(path: Path, current: Path) -> Path:
        parts = path.parts
        if path.is_absolute():
            current, parts = Path(path.anchor), parts[1:]
        for index, part in enumerate(parts):
            if part == "..":
                current = current.parent
                continue
            current = current / part
            # Protect input symlinks and their ancestors so the route to external raw data remains readable.
            metadata = current.lstat()
            protected[current] = (metadata.st_dev, metadata.st_ino)
            if stat.S_ISLNK(metadata.st_mode):
                current.resolve(strict=True)  # Retain rejection of cycles and invalid links and protect each intermediate entry in the chain.
                current = protect_input_entries(current.readlink(), current.parent)
                metadata = current.stat()
                protected[current] = (metadata.st_dev, metadata.st_ino)
            if index < len(parts) - 1 and not stat.S_ISDIR(metadata.st_mode):
                raise NotADirectoryError(f"Droplet stage input ancestor must be a directory: {path}")
        return current
    for source in inputs:
        path = Path(source)
        expected = path.resolve(strict=True)
        expected_metadata = expected.stat()
        actual = protect_input_entries(path, Path.cwd())
        actual_metadata = actual.stat()
        if (actual_metadata.st_dev, actual_metadata.st_ino) != (expected_metadata.st_dev, expected_metadata.st_ino):
            raise RuntimeError(f"Droplet stage input changed while resolving: {source}")
        protected[actual] = (actual_metadata.st_dev, actual_metadata.st_ino)

    outputs: list[tuple[Path, bool, tuple[int, int] | None, set[tuple[int, int]]]] = []
    for destination, directory in ((spool, True), (counts, False), (structure, False)):
        absolute = destination.absolute()
        resolved = Path(absolute.anchor).resolve(strict=True)
        parts = absolute.parts[1:]
        for index, part in enumerate(parts):
            if part == "..":
                resolved = resolved.parent
                continue
            resolved = resolved / part
            try:
                metadata = resolved.lstat()
            except FileNotFoundError:
                continue
            last = index == len(parts) - 1
            if stat.S_ISLNK(metadata.st_mode):
                if last:
                    raise ValueError(f"Droplet stage output must not be a symlink: {destination}")
                resolved = resolved.resolve(strict=True)
                metadata = resolved.stat()
            if not last and not stat.S_ISDIR(metadata.st_mode):
                raise ValueError(f"Droplet stage output ancestor must be a directory: {destination}")
        identity = None
        if resolved.exists():
            metadata = resolved.stat()
            identity = (metadata.st_dev, metadata.st_ino)
            valid_type = stat.S_ISDIR(metadata.st_mode) if directory else stat.S_ISREG(metadata.st_mode)
            if not valid_type or (not directory and metadata.st_nlink != 1):
                raise ValueError(f"Droplet stage output must have an exclusive valid type: {destination}")
        if (identity is not None and identity in protected.values()) or any(
                resolved == source or (directory and source.is_relative_to(resolved)) for source in protected):
            raise ValueError(f"Droplet stage output overlaps an input: {destination}")
        parents = set()
        for parent in resolved.parents:
            try:
                metadata = parent.stat()
            except FileNotFoundError:
                continue
            if not stat.S_ISDIR(metadata.st_mode):
                raise ValueError(f"Droplet stage output ancestor must be a directory: {destination}")
            parents.add((metadata.st_dev, metadata.st_ino))
        for other, other_directory, other_identity, other_parents in outputs:
            if (resolved == other or (directory and other.is_relative_to(resolved))
                    or (other_directory and resolved.is_relative_to(other))
                    or (identity is not None and identity == other_identity)
                    or (directory and identity is not None and identity in other_parents)
                    or (other_directory and other_identity is not None and other_identity in parents)):
                raise ValueError(f"Droplet stage outputs overlap: {destination}")
        outputs.append((resolved, directory, identity, parents))

    # Probe nonexistent output names in the target namespace to detect case and Unicode aliases before they have inodes.
    groups: dict[tuple[int, int], tuple[Path, list[tuple[Path, bool]]]] = {}
    for resolved, directory, _, _ in outputs:
        parent = resolved.parent
        while not parent.exists():
            parent = parent.parent
        metadata = parent.stat()
        members = groups.setdefault((metadata.st_dev, metadata.st_ino), (parent, []))[1]
        members.append((resolved.relative_to(parent), directory))
    for parent, members in groups.values():
        if len(members) < 2:
            continue
        parent = parent.resolve(strict=True)
        parent_metadata = parent.stat()
        probe = Path(tempfile.mkdtemp(prefix=".alopex_output_names.", dir=parent))
        probe_metadata = probe.stat()
        failure = None
        try:
            planned: list[tuple[Path, bool]] = []
            for suffix, directory in members:
                path = probe / suffix
                path.parent.mkdir(parents=True, exist_ok=True)
                if directory:
                    path.mkdir(exist_ok=True)
                else:
                    with path.open("xb"):
                        pass
                for other, other_directory in planned:
                    if (path.samefile(other)
                            or (directory and any(path.samefile(p) for p in other.parents))
                            or (other_directory and any(other.samefile(p) for p in path.parents))):
                        raise ValueError(f"Droplet stage output names overlap on the target filesystem: {suffix}")
                planned.append((path, directory))
        except BaseException as error:
            failure = error
            raise
        finally:
            try:
                current_parent, current_probe = parent.lstat(), probe.lstat()
                if (stat.S_ISLNK(current_parent.st_mode) or stat.S_ISLNK(current_probe.st_mode)
                        or (current_parent.st_dev, current_parent.st_ino) != (parent_metadata.st_dev, parent_metadata.st_ino)
                        or (current_probe.st_dev, current_probe.st_ino) != (probe_metadata.st_dev, probe_metadata.st_ino)):
                    raise OSError(f"Droplet output namespace probe changed before cleanup: {probe}")
                shutil.rmtree(probe)
            except OSError as cleanup_error:
                if failure is None:
                    raise
                logger.warning("Droplet output namespace probe cleanup failed; preserved %s: %s", probe, cleanup_error)


DROPLET_SPOOL_VERSION = 6


def stage_droplet_reads(r1: Sequence[str | Path], r2: Sequence[str | Path], spool: str | Path,
                        counts: str | Path, structure: str | Path, *, binary: str | Path,
                        decoder_python: str | Path, threads: int, protocol: str = "DD-MET5") -> None:
    """Scan pairs once and commit barcode staging with complete counts. Any read or write failure prevents commit."""
    if not r1 or len(r1) != len(r2) or threads < 1:
        raise ValueError("Droplet stage requires ordered paired FASTQs and positive threads")
    spool, counts, structure = map(Path, (spool, counts, structure))
    _validate_droplet_stage_paths([*r1, *r2, binary, decoder_python], spool, counts, structure)
    spool.parent.mkdir(parents=True, exist_ok=True)
    counts.parent.mkdir(parents=True, exist_ok=True)
    structure.parent.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix=".droplet_stage.", dir=project_temporary_parent(spool)))
    owned_root = root.stat()
    preserve_backup = False
    try:
        for destination in (spool, counts, structure):
            if destination.parent.stat().st_dev != root.stat().st_dev:
                raise OSError("Droplet stage outputs and temporary directory must share a filesystem")
        staged = root / "spool"
        command = [str(binary), "droplet-stage", "--mode", get_protocol(protocol).demux_mode, "--spool", str(staged), "--counts-output", str(root / "counts.tsv"),
                   "--count-metrics", str(root / "structure.json"), "--decoder-python", str(decoder_python), "--threads", str(threads)]
        for flag, paths in (("--r1", r1), ("--r2", r2)):
            for path in paths:
                command.extend((flag, str(path)))
        subprocess.run(command, check=True)
        current_root = root.lstat()
        if (current_root.st_dev, current_root.st_ino) != (owned_root.st_dev, owned_root.st_ino):
            raise RuntimeError(f"Droplet stage temporary directory changed: {root}")
        plan = json.loads((staged / "manifest.json").read_text())
        metrics = json.loads((root / "structure.json").read_text())
        if plan.get("version") != DROPLET_SPOOL_VERSION:
            raise ValueError("Droplet stage wrote an unsupported spool format. Rebuild the demultiplexer with Doctor.")
        if plan.get("mode") != get_protocol(protocol).demux_mode or plan["input_fastq_pairs"] != len(r1) or plan["pairs"] != metrics["input_reads"]:
            raise ValueError("Droplet staged pair accounting differs from structure counts")
        _validate_source_read_pairs(plan.get("source_read_pairs"), len(r1), metrics["input_reads"], staged / "manifest.json")
        metrics["protocol"] = protocol
        metrics["tag_source"] = DD_CONSENSUS[protocol].source
        if protocol == "DD-MET3":
            metrics["fragment_tag_with_n"] = metrics.pop("umi_with_n")
        (root / "structure.json").write_text(json.dumps(metrics, indent=2) + "\n")
        _validate_droplet_stage_paths([*r1, *r2, binary, decoder_python], spool, counts, structure)
        backup = root / "previous"
        backup.mkdir()
        saved: dict[Path, tuple[Path, tuple[int, int, int, int]]] = {}
        installed: dict[Path, tuple[int, int, int, int]] = {}
        def path_identity(path: Path) -> tuple[int, int, int, int]:
            metadata = path.lstat()
            return metadata.st_dev, metadata.st_ino, metadata.st_size, metadata.st_mtime_ns
        try:
            # Remove the spool and manifest first, then replace its two members. Commit the spool last, including during rollback.
            for name, destination in (("spool", spool), ("counts.tsv", counts), ("structure.json", structure)):
                if destination.exists():
                    previous = backup / name
                    # Record each rename before executing it to cover interruptions after the rename but before Python observes completion.
                    saved[destination] = (previous, path_identity(destination))
                    os.replace(destination, previous)
            for source, destination in ((root / "counts.tsv", counts),
                                        (root / "structure.json", structure), (staged, spool)):
                installed[destination] = path_identity(source)
                os.replace(source, destination)
        except BaseException as error:
            try:
                for destination, identity in reversed(installed.items()):
                    if not destination.exists():
                        continue
                    if path_identity(destination) != identity:
                        raise OSError(f"Droplet stage rollback destination changed: {destination}")
                    if destination.is_dir():
                        shutil.rmtree(destination)
                    else:
                        destination.unlink()
                for destination in (counts, structure, spool):
                    if destination not in saved:
                        continue
                    previous, identity = saved[destination]
                    if not previous.exists() and not previous.is_symlink():
                        if (not destination.exists() or path_identity(destination) != identity):
                            raise OSError(f"Droplet stage backup and original destination changed: {destination}")
                        continue
                    if path_identity(previous) != identity:
                        raise OSError(f"Droplet stage backup changed: {previous}")
                    if destination.exists() or destination.is_symlink():
                        raise FileExistsError(f"Droplet stage rollback destination is occupied: {destination}")
                    os.replace(previous, destination)
            except BaseException as recovery_error:
                preserve_backup = True
                message = f"Droplet stage rollback failed; original backups retained at {root}"
                logger.error(message)
                error.add_note(message)
                raise error from recovery_error
            raise
    finally:
        if not preserve_backup:
            try:
                current_root = root.lstat()
                if (current_root.st_dev, current_root.st_ino) != (owned_root.st_dev, owned_root.st_ino):
                    logger.warning("Refusing to clean replaced Droplet stage directory: %s", root)
                else:
                    shutil.rmtree(root)
            except FileNotFoundError:
                pass
            except OSError as cleanup_error:
                logger.warning("Droplet stage temporary cleanup failed at %s: %s", root, cleanup_error)


def droplet_output_disk_mb(spool: str | Path) -> int:
    """Size output scratch from committed compressed staging with headroom for copies and compression variation."""
    spool = Path(spool)
    plan = json.loads((spool / "manifest.json").read_text())
    total = sum((spool / f"{i:04}.pack").stat().st_size for i in range(plan["shards"]))
    return max(1024, math.ceil(total * 2 / 1024 ** 2) + 512)


def copy_demux_fastq(source: str | Path, destination: str | Path, workers: int = 1) -> dict[str, object]:
    """Materialize each complete FASTQ with bounded copies. Try to release consumed file cache and let the caller roll back on failure."""
    started = time.monotonic()
    source, destination = Path(source), Path(destination)
    if source.is_symlink() or destination.is_symlink() or source.resolve() == destination.resolve():
        raise ValueError("FASTQ materialization requires distinct real directories")
    destination.mkdir(parents=True, exist_ok=True)
    if any(destination.iterdir()):
        raise ValueError("FASTQ materialization destination must be empty")
    paths = []
    for path in iter_tree_files(source):
        info = path.lstat()
        if stat.S_ISDIR(info.st_mode):
            continue
        if not stat.S_ISREG(info.st_mode) or not path.name.endswith(".fastq.gz"):
            raise ValueError(f"Unexpected demux output: {path}")
        paths.append((path, path.relative_to(source), info.st_size))
    paths.sort(key=lambda record: (-record[2], str(record[1])))
    for parent in sorted({relative.parent for _, relative, _ in paths}, key=lambda p: (len(p.parts), str(p))):
        (destination / parent).mkdir(parents=True, exist_ok=True)
    advise = getattr(os, "posix_fadvise", None)
    discard = getattr(os, "POSIX_FADV_DONTNEED", None)
    streamed = callable(advise) and discard is not None
    limit = 4 if streamed else 8
    count = min(limit, effective_cpu_count(workers))
    def release(fd: int, offset: int, length: int) -> None:
        try:
            advise(fd, offset, length, discard)
        except OSError:
            pass
    def one(record: tuple[Path, Path, int]) -> int:
        path, relative, size = record
        target = destination / relative
        if streamed:
            copied = 0
            advised = 0
            buffer = bytearray(1024 * 1024)
            with path.open("rb", buffering=0) as incoming, target.open("xb", buffering=0) as outgoing:
                while n := incoming.readinto(buffer):
                    view = memoryview(buffer)[:n]
                    while view:
                        written = os.write(outgoing.fileno(), view)
                        if written <= 0:
                            raise OSError(f"Incomplete demux FASTQ write: {target}")
                        view = view[written:]
                    copied += n
                    if copied - advised >= 8 * 1024 * 1024:
                        release(incoming.fileno(), advised, copied - advised)
                        release(outgoing.fileno(), advised, copied - advised)
                        advised = copied
                release(incoming.fileno(), advised, 0)
                release(outgoing.fileno(), advised, 0)
            if copied != size:
                raise OSError(f"Incomplete demux FASTQ read: {path}")
        else:
            shutil.copyfile(path, target)
        if target.stat().st_size != size:
            raise OSError(f"Incomplete demux FASTQ copy: {path}")
        return size
    with ThreadPoolExecutor(max_workers=count) as pool:
        copied = sum(pool.map(one, paths))
    return {"files": len(paths), "bytes": copied, "copy_seconds": time.monotonic() - started,
            "copy_workers": count, "copy_strategy": "bounded_stream" if streamed else "native_copy"}


@lru_cache(maxsize=1)
def droplet_design_barcodes() -> frozenset[str]:
    """Read the fixed DD DNA barcode design for calling independently of RNA cell lists."""
    path = PIPELINE_ROOT / DROPLET_DESIGN_RESOURCE
    data = path.read_bytes()
    if sha256_bytes(data) != DROPLET_DESIGN_SHA256:
        raise ValueError("DD DNA design barcode resource SHA256 mismatch")
    return frozenset(gzip.decompress(data).decode("ascii").splitlines())


def call_droplet_cells(
    counts_path: str | Path, output: str | Path, metrics_path: str | Path,
    *, demux_binary: str | Path | None = None, threads: int = 1,
    spool: str | Path | None = None, protocol: str = "DD-MET5",
) -> None:
    """Call cells using the fixed valley and quality and shared-molecule filters. Restrict results to design barcodes and record excluded raw identities."""
    rows = []
    seen = set()
    qualities = {}
    with Path(counts_path).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != ["barcode", "count", "below_q20", "q30"]:
            raise ValueError("Droplet counts require barcode/count/below_q20/q30 columns")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Droplet count row columns disagree with header at {counts_path}:{reader.line_num}")
            barcode, count = row["barcode"], int(row["count"])
            if not re.fullmatch(r"[ACGT]{17}", barcode) or count < 1 or barcode in seen:
                raise ValueError("Invalid or duplicate Droplet barcode count")
            low, high = ([int(n) for n in row[key].split(",")] for key in ("below_q20", "q30"))
            if len(low) != 17 or len(high) != 17 or any(a < 0 or b < 0 or a + b > count for a, b in zip(low, high)):
                raise ValueError("Invalid Droplet per-base quality counts")
            seen.add(barcode)
            if "C" not in barcode and count > 100:
                rows.append((barcode, count))
                qualities[barcode] = (low, high)
    rows.sort(key=lambda row: (-row[1], row[0]))
    if protocol not in DD_PROTOCOLS:
        raise ValueError(f"Unsupported calling protocol: {protocol}")
    if spool is not None:
        plan = json.loads((Path(spool) / "manifest.json").read_text())
        if plan.get("version") != DROPLET_SPOOL_VERSION:
            raise ValueError("Unsupported Droplet spool format. Restage the original paired FASTQs.")
        if plan.get("mode") != get_protocol(protocol).demux_mode:
            raise ValueError("Droplet spool chemistry disagrees with calling protocol")
    metrics = {"protocol": protocol, "method": "log10_count_plus_one_valley_200bins_23smooth_20distance", "eligible_barcodes": len(rows), "called_cells": 0}
    failure = "Droplet calling requires two separated peaks among AGT barcodes with count >100"
    if rows and rows[0][1] != rows[-1][1]:
        values = [math.log10(count + 1) for _, count in rows]
        lower, upper = min(values), max(values)
        width = (upper - lower) / 200
        hist = [0] * 200
        for value in values:
            hist[min(199, int((value - lower) / width))] += 1
        smooth = [sum(hist[max(0, i - 11):min(200, i + 12)]) / 23 for i in range(200)]
        centers = [lower + (i + 0.5) * width for i in range(200)]
        peaks = []
        i = 1
        while i < 199:
            start = i
            while i < 199 and abs(smooth[i + 1] - smooth[start]) <= 1e-12:
                i += 1
            if smooth[start] > smooth[start - 1] + 1e-12 and i < 199 and smooth[i] > smooth[i + 1] + 1e-12:
                peaks.append((start + i) // 2)
            i += 1
        selected = []
        for peak in sorted(peaks, key=lambda p: (-smooth[p], p)):
            if all(abs(peak - other) >= 20 for other in selected):
                selected.append(peak)
        metrics.update(histogram=hist, smoothed=smooth, bin_centers=centers, peaks=selected)
        if len(selected) >= 2:
            left, right = sorted(selected[:2])
            valley = smooth[left + 1:right]
            low = min(valley)
            minima = [i + left + 1 for i, value in enumerate(valley) if abs(value - low) <= 1e-12]
            start = end = int(minima[0])
            for pos in minima[1:]:
                if pos != end + 1:
                    break
                end = int(pos)
            valley_bin = (start + end) // 2
            threshold = float(10 ** centers[valley_bin] - 1)
            called = [(bc, n) for bc, n in rows if n >= threshold]
            metrics.update(valley_bin=valley_bin, threshold=threshold, called_cells=len(called), called_read_pairs=sum(n for _, n in called))
            failure = "" if called and low < min(smooth[left], smooth[right]) - 1e-12 else failure
        else:
            called = []
    else:
        called = []
    if protocol == "DD-MET5":
        review = review_threshold(rows)
        metrics["abundance_review"] = review
        if review["status"] == "available":
            # Compare abundance selection on the same design before either molecule screening or correction.
            design = droplet_design_barcodes()
            primary = {bc for bc, _ in called if bc in design}
            proposed = {bc for bc, n in rows if n >= review["threshold"] and bc in design}
            review.update(shared_design_barcodes=len(proposed & primary),
                          mixture_only=sorted(proposed - primary), valley_only=sorted(primary - proposed))
    metrics["status"] = "failed" if failure else "screening"
    metrics["failure"] = failure
    Path(metrics_path).parent.mkdir(parents=True, exist_ok=True)
    Path(metrics_path).write_text(json.dumps(metrics, indent=2) + "\n")
    if failure:
        Path(output).unlink(missing_ok=True)
        raise ValueError(failure)
    metrics["initial_called_cells"] = len(called)
    metrics["initial_called_read_pairs"] = metrics["called_read_pairs"]
    screen = {"method": "unique_hamming1_quality_complete_parent_scan", "parent_min_ratio": 5,
              "child_min_below_q20_fraction": 0.2, "low_quality_min_enrichment": 5,
              "independent_support": "child Q30 reads at the differing base below original valley threshold",
              "minimum_shared_umis": 3, "minimum_shared_inserts": 3,
              "signature": "exact_umi12_insert32", "child_signature_cap": 4096, "parent_scan": "complete",
              "evaluated": [], "removed_barcodes": 0, "removed_exact_read_pairs": 0}
    if protocol == "DD-MET3":
        screen = {k: v for k, v in screen.items() if k not in ("minimum_shared_umis", "minimum_shared_inserts", "child_signature_cap", "parent_scan", "signature")}
        screen["method"] = "barcode_quality_diagnostics_only"
    metrics["barcode_error_screen"] = screen
    counts = dict(called)
    candidates = []
    for child, count in called:
        neighbors = [(neighbor, pos) for pos, base in enumerate(child) for alternative in "AGT"
                     if alternative != base
                     if counts.get(neighbor := child[:pos] + alternative + child[pos + 1:], 0) > count]
        if not neighbors:
            continue
        decision = {"barcode": child, "count": count, "higher_neighbors": sorted(bc for bc, _ in neighbors),
                    "decision": "retain", "reason": "multiple_higher_neighbors"}
        screen["evaluated"].append(decision)
        if len(neighbors) != 1:
            continue
        parent, pos = neighbors[0]
        low, high = qualities[child]
        parent_low = qualities[parent][0][pos]
        decision.update(parent=parent, position=pos + 1, parent_count=counts[parent],
                        below_q20=low[pos], q30=high[pos], parent_below_q20=parent_low)
        if counts[parent] < 5 * count:
            decision["reason"] = "insufficient_abundance_ratio"
        elif high[pos] >= threshold:
            decision["reason"] = "independent_q30_support"
        elif low[pos] < 0.2 * count or low[pos] * counts[parent] < 5 * parent_low * count:
            decision["reason"] = "insufficient_quality_evidence"
        elif protocol == "DD-MET3":
            decision["reason"] = "quality_suspect_without_experimental_umi"
        else:
            decision["reason"] = "pending_molecule_evidence"
            candidates.append(decision)
    try:
        design = droplet_design_barcodes()
        if candidates:
            if spool is None or demux_binary is None or threads < 1:
                raise ValueError("Droplet error screening requires staged reads and demux binary for molecule evidence")
            selected = [{key: r[key] for key in ("barcode", "parent")} for r in candidates]
            with tempfile.TemporaryDirectory(prefix=".droplet_evidence.", dir=project_temporary_parent(metrics_path)) as tmp:
                pair_file, evidence_file = Path(tmp) / "pairs.json", Path(tmp) / "molecules.json"
                pair_file.write_text(json.dumps(selected))
                command = [str(demux_binary), "--mode", get_protocol(protocol).demux_mode, "--threads", str(threads),
                           "--evidence-pairs", str(pair_file), "--evidence-output", str(evidence_file)]
                command.extend(["--droplet-spool", str(spool)])
                subprocess.run(command, check=True)
                evidence = json.loads(evidence_file.read_text())
            if (evidence["signature"] != screen["signature"] or evidence["child_cap"] != screen["child_signature_cap"]
                    or evidence["parent_scan"] != "complete" or set(evidence["pairs"]) != {r["barcode"] for r in selected}):
                raise ValueError("Droplet molecule evidence identity mismatch")
            proposed = set()
            for decision in candidates:
                child, parent = decision["barcode"], decision["parent"]
                values = evidence["pairs"][child]
                shared = values["shared_signatures"]
                sampled, child_reads, parent_reads = (values[key] for key in
                    ("child_sampled_signatures", "child_eligible_reads", "parent_eligible_reads"))
                if (values["parent"] != parent or any(type(n) is not int for n in (sampled, child_reads, parent_reads))
                        or not 0 <= len(shared) <= sampled <= min(evidence["child_cap"], child_reads)
                        or not 0 <= child_reads <= counts[child] or not len(shared) <= parent_reads <= counts[parent]
                        or type(values["child_saturated"]) is not bool
                        or (values["child_saturated"] and (sampled != evidence["child_cap"] or child_reads <= sampled))
                        or any(re.fullmatch(r"[0-9a-f]{22}", key) is None for key in shared) or len(set(shared)) != len(shared)):
                    raise ValueError("Invalid Droplet molecule evidence signatures or pair identity")
                shared = sorted(shared)
                umis = {key[:6] for key in shared}
                inserts = {key[6:] for key in shared}
                decision.update(child_sampled_signatures=sampled, child_eligible_reads=child_reads,
                                child_saturated=values["child_saturated"], parent_eligible_reads=parent_reads,
                                shared_signatures=len(shared), shared_umis=len(umis), shared_inserts=len(inserts),
                                shared_examples=shared[:3])
                decision["reason"] = "insufficient_shared_molecules"
                if len(umis) >= 3 and len(inserts) >= 3:
                    proposed.add(child)
            removed = set()
            for decision in candidates:
                if decision["barcode"] in proposed:
                    if decision["parent"] in proposed:
                        decision["reason"] = "parent_is_error_candidate"
                    else:
                        decision.update(decision="remove", reason="quality_and_shared_molecules")
                        removed.add(decision["barcode"])
            screen.update(removed_barcodes=len(removed), removed_exact_read_pairs=sum(counts[bc] for bc in removed))
            called = [(bc, n) for bc, n in called if bc not in removed]
        if protocol == "DD-MET5":
            screen.update(molecule_checked=len(candidates),
                          insufficient_molecule_evidence=sum(r["reason"] == "insufficient_shared_molecules" for r in candidates),
                          child_signatures_capped=sum(r["child_saturated"] for r in candidates))
        design_called = {bc for bc, _ in called if bc in design}
        excluded = []
        for barcode, count in called:
            if barcode in design:
                continue
            neighbors = sorted(neighbor for pos, base in enumerate(barcode) for alt in "AGT" if alt != base
                               if (neighbor := barcode[:pos] + alt + barcode[pos + 1:]) in design_called)
            excluded.append({"barcode": barcode, "count": count, "called_design_neighbors": neighbors,
                             "read_assignment": "unique_hamming1" if len(neighbors) == 1 else
                                                "ambiguous" if neighbors else "unmatched"})
        metrics["barcode_design_filter"] = {
            "method": "called_intersect_fixed_design_preserve_uncalled_design",
            "resource": DROPLET_DESIGN_RESOURCE, "sha256": DROPLET_DESIGN_SHA256,
            "design_barcodes": len(design), "called_before_design_filter": len(called),
            "excluded_candidates": len(excluded), "excluded_exact_read_pairs": sum(r["count"] for r in excluded),
            "excluded": excluded,
        }
        called = [(bc, n) for bc, n in called if bc in design_called]
        if not called:
            raise ValueError("Droplet calling retained no cells within the fixed methylation barcode design")
        metrics.update(status="complete", called_cells=len(called), called_read_pairs=sum(n for _, n in called))
    except Exception as exc:
        metrics.update(status="failed", failure=f"Droplet calling failed: {exc}")
        Path(metrics_path).write_text(json.dumps(metrics, indent=2) + "\n")
        Path(output).unlink(missing_ok=True)
        raise
    Path(metrics_path).write_text(json.dumps(metrics, indent=2) + "\n")
    destination = Path(output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    content = "DNA_Barcode,Cell_Order\n" + "".join(f"{bc},{i}\n" for i, (bc, _) in enumerate(called, 1))
    if not destination.exists() or destination.read_text() != content:
        atomic_write_bytes(destination, content.encode("utf-8"))


def _cell_order_key(value: str) -> tuple[int, int | str]:
    """Match Rust i64 ordering. Sort non-ASCII digits or out-of-range values by the original text."""
    match = re.fullmatch(r"([+-]?)([0-9]+)", value)
    if match:
        # Strip leading zeros only for numeric comparison so Python's decimal conversion limit does not change Rust's valid integer set.
        digits = match[2].lstrip("0") or "0"
        if len(digits) <= 19:
            number = int(match[1] + digits)
            if -(1 << 63) <= number < (1 << 63):
                return (0, number)
    return (1, value)


def cell_identity(project: str, protocol: str, plate: str, barcode: str) -> str:
    """Construct a unique cell ID for the plate or Droplet protocol."""
    if protocol in DD_PROTOCOLS:
        if plate or not re.fullmatch(r"[AGT]{17}", barcode):
            raise ValueError("Droplet requires a 17 bp AGT barcode and empty plate_id")
        return f"{project}_{barcode}"
    if not plate or SAMPLE_ID_RE.fullmatch(plate) is None:
        raise ValueError("Plate protocol requires a valid plate_id")
    return f"{project}_{plate}"


def write_initial_cell_manifest(
    project_manifest: str,
    barcode_map: str,
    out_tsv: str,
    *,
    species: str,
    protocol: str,
    called_cells: Sequence[Sequence[str]] = (),
    project_sample_id: str | None = None,
) -> None:
    """Expand identities using the plate map or called cells. Optionally write only selected registered Droplet libraries."""
    project_rows = read_project_sample_manifest(
        Path(project_manifest), species=species, protocol=protocol
    )
    if project_sample_id is not None:
        if protocol not in DD_PROTOCOLS or project_sample_id not in {r["sample_id"] for r in project_rows}:
            raise ValueError("Per-library cell manifest requires a registered Droplet sample")
        project_rows = [row for row in project_rows if row["sample_id"] == project_sample_id]
    called = dict(called_cells)
    if protocol in DD_PROTOCOLS:
        if len(called) != len(called_cells) or set(called) != {r["sample_id"] for r in project_rows}:
            raise ValueError("Called-cell libraries must exactly match project manifest")
    elif called:
        raise ValueError("Called-cell inputs require droplet protocol")
    rows: list[CellIdentityRow] = []
    seen: set[str] = set()
    for project in project_rows:
        project_id = project["sample_id"]
        barcode_rows = validate_barcode_map_for_protocol(Path(called[project_id] if protocol in DD_PROTOCOLS else barcode_map), get_protocol(protocol))
        for barcode in barcode_rows:
            cell_id = cell_identity(project_id, protocol, barcode["plate_id"], barcode["dna_barcode"])
            if SAMPLE_ID_RE.fullmatch(cell_id) is None:
                raise ValueError(
                    f"Canonical cell Sample ID contains unsupported characters: {cell_id!r}. "
                    "Check sample_id and Barcode_Map.csv PlateID."
                )
            if cell_id in seen:
                raise ValueError(f"Canonical cell Sample ID collision: {cell_id!r}")
            seen.add(cell_id)
            rows.append(
                {
                    "sample_id": cell_id,
                    "project_sample_id": project_id,
                    "species": project["species"],
                    "protocol": project["protocol"],
                    "plate_id": barcode["plate_id"],
                    "cell_order": barcode["cell_order"],
                    "dna_barcode": barcode["dna_barcode"],
                    "dna_raw_sample": project["dna_raw_sample"],
                    "rna_sample": project["rna_sample"],
                    "notes": project["notes"],
                }
            )

    def sort_key(row: Mapping[str, str]) -> tuple[object, ...]:
        raw_order = str(row.get("cell_order", "") or "").strip()
        return (row.get("project_sample_id", ""), _cell_order_key(raw_order), row.get("plate_id", ""))

    write_tsv_atomic(
        out_tsv,
        sorted(rows, key=sort_key),
        INITIAL_CELL_MANIFEST_FIELDS,
    )


def read_cell_identity_manifest(path: str | Path) -> dict[str, CellIdentityRow]:
    """Read the pre-demux cell identity snapshot and index it by cell ID."""
    source = Path(path)
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        records = _iter_delimited_rows(handle, source, delimiter="\t")
        _, fields = next(records, (0, []))
        _require_header(fields, INITIAL_CELL_MANIFEST_FIELDS, source=source, label="initial cell manifest")
        rows: dict[str, CellIdentityRow] = {}
        for line_no, values in records:
            if not values:
                continue
            if len(values) != len(fields):
                raise ValueError(
                    f"Initial cell manifest line {line_no} has {len(values)} fields; "
                    f"expected {len(fields)}: {source}"
                )
            row = {key: value.strip() for key, value in zip(fields, values, strict=True)}
            cell_id = row.get("sample_id", "")
            if not cell_id:
                if any(row.values()):
                    raise ValueError(
                        f"Initial cell manifest line {line_no} has values but no sample_id: {source}"
                    )
                continue
            if SAMPLE_ID_RE.fullmatch(cell_id) is None:
                raise ValueError(
                    f"Initial cell manifest line {line_no} has invalid sample_id={cell_id!r}: {source}"
                )
            if SAMPLE_ID_RE.fullmatch(row.get("project_sample_id", "")) is None:
                raise ValueError(
                    f"Initial cell manifest line {line_no} has invalid project_sample_id="
                    f"{row.get('project_sample_id')!r}: {source}"
                )
            if cell_id != cell_identity(row["project_sample_id"], row["protocol"], row["plate_id"], row["dna_barcode"]):
                raise ValueError(
                    f"Initial cell manifest line {line_no} sample_id does not match "
                    f"project_sample_id/plate_id: {source}"
                )
            if not row["species"] or row["protocol"] not in _PROTOCOLS:
                raise ValueError(
                    f"Initial cell manifest line {line_no} has invalid species/protocol: {source}"
                )
            if not row["cell_order"] or not row["dna_barcode"]:
                raise ValueError(
                    f"Initial cell manifest line {line_no} has incomplete cell identity: {source}"
                )
            if not any(row[column] for column in get_protocol(row["protocol"]).raw_input_columns):
                raise ValueError(
                    f"Initial cell manifest line {line_no} has no raw sample route: {source}"
                )
            if cell_id in rows:
                raise ValueError(f"Initial cell manifest repeats sample_id={cell_id!r} at line {line_no}")
            rows[cell_id] = row
    if not rows:
        raise ValueError(f"Initial cell manifest contains no cells: {source}")
    return rows


def validate_demux_report_against_cell_manifest(
    report: DemuxReport,
    cell_manifest: str,
    project_sample_id: str,
) -> None:
    """Require Rust demux output identities to match the initial cell snapshot."""
    expected_all = read_cell_identity_manifest(cell_manifest)
    expected = {
        cell_id: row
        for cell_id, row in expected_all.items()
        if row.get("project_sample_id") == project_sample_id
    }
    if not expected:
        raise ValueError(
            f"Initial cell manifest has no rows for project_sample_id={project_sample_id!r}"
        )
    seen: set[str] = set()
    for sample in report["samples"]:
        reported_project = sample["sample_name"]
        plate = sample["plate_id"]
        cell_id = sample["cell_sample_id"]
        if reported_project != project_sample_id:
            raise ValueError(
                f"Demux report project identity mismatch: {reported_project!r} != {project_sample_id!r}"
            )
        row = expected.get(cell_id)
        if row is None:
            raise ValueError(f"Demux report emitted unknown canonical Sample ID: {cell_id!r}")
        checks = {
            "plate_id": plate,
            "cell_order": sample["cell_order"],
            "dna_barcode": sample["dna_barcode"],
        }
        for key, observed in checks.items():
            expected_value = str(row.get(key, "") or "").strip()
            if observed != expected_value:
                raise ValueError(
                    f"Demux identity mismatch for {cell_id!r}: {key}={observed!r}, "
                    f"initial manifest={expected_value!r}"
                )
        if cell_id in seen:
            raise ValueError(f"Demux report repeats canonical Sample ID: {cell_id!r}")
        seen.add(cell_id)
    missing = sorted(set(expected) - seen)
    extra = sorted(seen - set(expected))
    if missing or extra:
        detail = []
        if missing:
            detail.append("missing=" + ",".join(missing[:20]))
        if extra:
            detail.append("extra=" + ",".join(extra[:20]))
        raise ValueError("Demux report / initial cell manifest mismatch: " + "; ".join(detail))


def manifest_raw_samples(manifest_rows: list[ProjectSampleRow], protocol: str) -> set[str]:
    """Select local physical inputs registered in the manifest. External RNA associations serve downstream linkage."""
    return {
        row[column] for row in manifest_rows
        for column in get_protocol(protocol).raw_input_columns if row.get(column)
    }


def map_discovered_samples_to_manifest(
    discovered: DiscoveredSamples,
    manifest_rows: list[ProjectSampleRow],
    *,
    protocol: str,
) -> MappedDemuxRuns:
    """Map only registered raw FASTQs to canonical samples and routes, and reject missing registered inputs."""
    route_id = default_dna_route(protocol)
    expected_raw = {
        row["dna_raw_sample"]: row["sample_id"]
        for row in manifest_rows if row.get("dna_raw_sample")
    }
    missing_fastq = sorted(expected_raw.keys() - discovered.keys())
    if missing_fastq:
        raise ValueError("Raw FASTQ / sample_manifest mismatch: manifest raw sample(s) without paired FASTQ: " + ", ".join(missing_fastq))

    mapped: MappedDemuxRuns = {}
    for raw_sample in sorted(expected_raw):
        sid = expected_raw[raw_sample]
        if sid in mapped:
            raise ValueError(f"Canonical demux run ID collision: {sid!r}")
        mapped[sid] = {
            "r1": discovered[raw_sample]["r1"],
            "r2": discovered[raw_sample]["r2"],
            "raw_sample": raw_sample,
            "sample_id": sid,
            "route_id": route_id,
        }
    return mapped


DEMUX_MANIFEST_FIELDS = (
    "demux_sample", "project_sample_id", "raw_sample", "pipeline_mode", "route_id", "demux_mode",
    "downstream_dna", "demux_report_schema_version", "demux_build_version", "demux_source_revision",
    "retention_policy", "retention_threshold",
    "high_cph_role", "plate_id", "cell_order", "dna_barcode",
    "dna_reads", "input_fastq_pairs", "input_read_pairs", "usable_read_pairs",
    "matched_reads", "unmatched_reads", "ambiguous_reads", "short_reads", "unassigned_rate",
    "dna_r1", "dna_r2", "dna_status",
)


DEMUX_CELL_STATUSES = {"Pass", "Zero_Output", "Low_Reads_Removed"}


def _validate_cell_status(
    modality: str,
    reads: int,
    status: str,
    *,
    threshold: int,
    line_no: int,
    path: Path,
) -> None:
    if status not in DEMUX_CELL_STATUSES:
        raise ValueError(
            f"Demux manifest line {line_no} has invalid {modality}_status={status!r}: {path}"
        )
    expected = cell_status(reads, threshold)
    if status != expected:
        raise ValueError(
            f"Demux manifest line {line_no} has {modality}_reads={reads} but "
            f"{modality}_status={status!r}; expected {expected!r}: {path}"
        )


def _demux_report_fields(report: DemuxReport) -> dict[str, str]:
    pairs = report["input_read_pairs"]
    assigned = report["matched_reads"]
    return {
        "demux_mode": report["mode"],
        "demux_report_schema_version": str(report["schema_version"]),
        "demux_build_version": report["build_version"],
        "demux_source_revision": report["source_revision"],
        "retention_policy": report["retention_policy"],
        "retention_threshold": str(report["retention_threshold"]),
        "input_fastq_pairs": str(report["input_fastq_pairs"]),
        "input_read_pairs": str(pairs),
        "usable_read_pairs": str(report["usable_read_pairs"]),
        "matched_reads": str(assigned),
        "unmatched_reads": str(report["read_fates"]["unmatched"]),
        "ambiguous_reads": str(report["read_fates"]["ambiguous"]),
        "short_reads": str(report["read_fates"]["short"]),
        "unassigned_rate": f"{(pairs - assigned) / pairs if pairs else 0.0:.6f}",
    }


def _demux_cell_fields(sample: DemuxReportSample) -> dict[str, str]:
    return {
        "demux_sample": sample["cell_sample_id"],
        "project_sample_id": sample["sample_name"],
        "plate_id": sample["plate_id"],
        "cell_order": sample["cell_order"],
        "dna_barcode": sample["dna_barcode"],
        "dna_reads": str(sample["dna_read_count"]),
        "dna_status": sample["dna_status"],
    }


def write_demux_manifest(
    report: DemuxReport,
    out_tsv: str,
    dna_out_dir: str,
    pipeline_mode: str,
    route_id: str,
    downstream_dna: bool,
    raw_sample: str,
    cell_manifest_path: str,
) -> None:
    """Convert the Rust report to the canonical checkpoint manifest."""
    validate_demux_report_against_cell_manifest(
        report, cell_manifest_path, report["samples"][0]["sample_name"]
    )

    demux_mode = report["mode"]
    policy = get_protocol(pipeline_mode)
    route = get_raw_route(route_id, policy.name)
    if demux_mode != route.demux_mode:
        raise ValueError(
            f"Demux report mode {demux_mode!r} does not match raw route "
            f"{route.route_id!r} ({route.demux_mode!r})"
        )
    if not isinstance(downstream_dna, bool):
        raise ValueError("downstream_dna must be a boolean")
    if downstream_dna != route.downstream_dna:
        raise ValueError(
            f"Raw route downstream-DNA mismatch for {route.route_id!r}: "
            f"requested={downstream_dna}, expected={route.downstream_dna}"
        )
    if SAMPLE_ID_RE.fullmatch(str(raw_sample)) is None:
        raise ValueError(f"raw_sample has an invalid identity: {raw_sample!r}")
    shared = {
        **_demux_report_fields(report),
        "raw_sample": raw_sample,
        "pipeline_mode": policy.name,
        "route_id": route.route_id,
        "downstream_dna": "true" if route.downstream_dna else "false",
        "high_cph_role": route.high_cph_role,
    }
    rows = []
    for sample in report["samples"]:
        cell_sample_id = sample["cell_sample_id"]
        dna_dir = Path(dna_out_dir) / cell_sample_id
        rows.append({
            **shared, **_demux_cell_fields(sample),
            "dna_r1": str(dna_dir / f"{cell_sample_id}_R1.fastq.gz"),
            "dna_r2": str(dna_dir / f"{cell_sample_id}_R2.fastq.gz"),
        })
    rows.append({**dict.fromkeys(DEMUX_MANIFEST_FIELDS, ""), **shared, "demux_sample": "__SUMMARY__"})
    write_tsv_atomic(out_tsv, rows, DEMUX_MANIFEST_FIELDS)
    read_demux_manifest(out_tsv)


def read_demux_manifest(manifest_path: str) -> list[DemuxRow]:
    """Read the complete demux manifest and reject any inconsistency."""
    path = Path(manifest_path)
    if not path.is_file():
        raise FileNotFoundError(f"Demux manifest is missing: {path}")
    rows: list[DemuxRow] = []
    row_lines: list[int] = []
    with path.open("rb") as raw:
        if raw.seek(0, os.SEEK_END) == 0:
            raise ValueError(f"Demux manifest is empty: {path}")
        raw.seek(-1, os.SEEK_END)
        if raw.read(1) not in (b"\r", b"\n"):
            raise ValueError(f"Demux manifest has no terminal newline and may be truncated: {path}")
        raw.seek(0)
        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as handle:
            records = _iter_delimited_rows(handle, path, delimiter="\t")
            _, header = next(records, (0, []))
            _require_header(header, DEMUX_MANIFEST_FIELDS, source=path, label="Demux manifest")
            for line_number, values in records:
                if not any(value.strip() for value in values):
                    raise ValueError(f"Demux manifest contains a blank row at line {line_number}: {path}")
                if len(values) != len(header):
                    raise ValueError(
                        f"Demux manifest row {line_number} in {path} has {len(values)} fields; "
                        f"expected {len(header)}. Remove the corrupt manifest and rerun demux."
                    )
                rows.append(dict(zip(header, values, strict=True)))
                row_lines.append(line_number)

    summaries = [idx for idx, row in enumerate(rows) if row["demux_sample"] == "__SUMMARY__"]
    if len(summaries) != 1 or summaries[0] != len(rows) - 1:
        raise ValueError(
            f"Demux manifest must contain exactly one terminal __SUMMARY__ row: {path}"
        )
    cells = rows[:-1]
    if not cells:
        raise ValueError(f"Demux manifest contains no cell rows: {path}")
    summary = rows[-1]

    def nonnegative_int(row: Mapping[str, str], field: str, line_no: int) -> int:
        raw = str(row.get(field, ""))
        if not re.fullmatch(r"[0-9]+", raw):
            raise ValueError(
                f"Demux manifest line {line_no} has invalid non-negative integer "
                f"{field}={raw!r}: {path}"
            )
        return int(raw)

    def unit_float(row: Mapping[str, str], field: str, line_no: int) -> float:
        raw = str(row.get(field, ""))
        try:
            value = float(raw)
        except ValueError as exc:
            raise ValueError(
                f"Demux manifest line {line_no} has invalid numeric {field}={raw!r}: {path}"
            ) from exc
        if not 0.0 <= value <= 1.0:
            raise ValueError(
                f"Demux manifest line {line_no} has out-of-range {field}={raw!r}: {path}"
            )
        return value

    summary_line = row_lines[-1]
    if summary["demux_report_schema_version"] != str(DEMUX_REPORT_SCHEMA_VERSION):
        raise ValueError(
            f"Demux manifest {path} uses report schema "
            f"{summary['demux_report_schema_version']!r}; Alopex requires schema {DEMUX_REPORT_SCHEMA_VERSION}"
        )
    for field in (
        "project_sample_id", "plate_id", "cell_order", "dna_barcode",
        "dna_reads", "dna_r1", "dna_r2",
        "dna_status",
    ):
        if summary[field] != "":
            raise ValueError(
                f"Demux manifest summary field {field} must be empty, found {summary[field]!r}: {path}"
            )

    repeated_fields = (
        "raw_sample", "pipeline_mode", "route_id", "demux_mode", "downstream_dna",
        "demux_report_schema_version", "demux_build_version", "demux_source_revision",
        "retention_policy", "retention_threshold",
        "high_cph_role", "input_fastq_pairs", "input_read_pairs",
        "usable_read_pairs", "matched_reads", "unmatched_reads", "ambiguous_reads",
        "short_reads", "unassigned_rate",
    )
    for idx, cell in enumerate(cells):
        for field in repeated_fields:
            if cell[field] != summary[field]:
                raise ValueError(
                    f"Demux manifest line {row_lines[idx]} field {field} differs from summary: {path}"
                )

    if summary["downstream_dna"] not in {"true", "false"}:
        raise ValueError(f"Invalid downstream_dna value in demux manifest: {path}")
    if summary["retention_policy"] != "matched_read_pairs":
        raise ValueError(
            f"Unsupported demux retention_policy={summary['retention_policy']!r}: {path}"
        )

    try:
        route = get_raw_route(summary["route_id"], summary["pipeline_mode"])
    except Exception as exc:
        raise ValueError(f"Invalid protocol/raw route in demux manifest {path}") from exc
    observed_route = (
        summary["demux_mode"], summary["downstream_dna"],
        summary["high_cph_role"],
    )
    expected_route = (
        route.demux_mode, "true" if route.downstream_dna else "false",
        route.high_cph_role,
    )
    if observed_route != expected_route:
        raise ValueError(
            f"Demux manifest route metadata is inconsistent: observed={observed_route!r}, "
            f"expected={expected_route!r}: {path}"
        )

    threshold = nonnegative_int(summary, "retention_threshold", summary_line)
    totals = {
        field: nonnegative_int(summary, field, summary_line)
        for field in (
            "input_fastq_pairs", "input_read_pairs", "usable_read_pairs", "matched_reads",
            "unmatched_reads", "ambiguous_reads", "short_reads",
        )
    }
    if totals["input_fastq_pairs"] < 1:
        raise ValueError(f"Demux manifest input_fastq_pairs must be >= 1: {path}")
    if totals["usable_read_pairs"] != totals["input_read_pairs"] - totals["short_reads"]:
        raise ValueError(f"Demux manifest usable/input/short read accounting is inconsistent: {path}")
    if (
        totals["matched_reads"] + totals["unmatched_reads"] + totals["ambiguous_reads"]
        != totals["usable_read_pairs"]
    ):
        raise ValueError(f"Demux manifest terminal read-fate accounting is inconsistent: {path}")
    expected_unassigned = (
        (totals["input_read_pairs"] - totals["matched_reads"]) / totals["input_read_pairs"]
        if totals["input_read_pairs"] else 0.0
    )
    if abs(unit_float(summary, "unassigned_rate", summary_line) - expected_unassigned) > 5.1e-7:
        raise ValueError(f"Demux manifest unassigned_rate is inconsistent with read counts: {path}")

    seen_cells: set[str] = set()
    project_ids: set[str] = set()
    assigned_reads = 0
    for idx, cell in enumerate(cells):
        line_no = row_lines[idx]
        cell_id = cell["demux_sample"]
        if SAMPLE_ID_RE.fullmatch(cell_id) is None or cell_id == "__SUMMARY__":
            raise ValueError(f"Demux manifest line {line_no} has invalid cell ID {cell_id!r}: {path}")
        if cell_id in seen_cells:
            raise ValueError(f"Demux manifest repeats cell ID {cell_id!r}: {path}")
        seen_cells.add(cell_id)
        project_id = cell["project_sample_id"]
        if SAMPLE_ID_RE.fullmatch(project_id) is None:
            raise ValueError(
                f"Demux manifest line {line_no} has invalid project_sample_id={project_id!r}: {path}"
            )
        project_ids.add(project_id)
        if (not cell["plate_id"] and route.protocol not in DD_PROTOCOLS) or not cell["dna_barcode"] or not cell["dna_r1"] or not cell["dna_r2"]:
            raise ValueError(f"Demux manifest line {line_no} has incomplete cell identity/paths: {path}")
        if not cell["cell_order"].strip():
            raise ValueError(f"Demux manifest line {line_no} has empty cell_order: {path}")
        dna_reads = nonnegative_int(cell, "dna_reads", line_no)
        assigned_reads += dna_reads
        unit_float(cell, "unassigned_rate", line_no)

        _validate_cell_status(
            "dna", dna_reads, cell["dna_status"],
            threshold=threshold, line_no=line_no, path=path,
        )
    if len(project_ids) != 1:
        raise ValueError(f"Demux manifest must describe exactly one project sample: {path}")
    if assigned_reads != totals["matched_reads"]:
        raise ValueError(
            f"Demux manifest cell read sum {assigned_reads} != matched_reads "
            f"{totals['matched_reads']}: {path}"
        )
    return rows


def write_run_metadata(
    report_path: str,
    mqc_path: str,
    manifest_path: str,
    dna_dir: str,
    pipeline_mode: str,
    route_id: str,
    downstream_dna: str,
    raw_sample: str,
    cell_manifest_path: str,
    *, calling_metrics: str = "", structure_metrics: str = "",
) -> None:
    """Build MultiQC JSON and the checkpoint manifest from one pass over the Rust report."""
    report = read_demux_report(report_path)
    write_demux_mqc(report, mqc_path, pipeline_mode, route_id, calling_metrics=calling_metrics, structure_metrics=structure_metrics)
    write_demux_manifest(
        report,
        manifest_path,
        dna_dir,
        pipeline_mode,
        route_id,
        str(downstream_dna).strip().lower() == "true",
        raw_sample,
        cell_manifest_path,
    )


DEMUX_COMPLETION_SCHEMA = 3


_CONTENT_VERIFIED_KEYS = ("manifest", "initial_cell_manifest", "ambiguities", "report")


_EXISTENCE_KEYS = ("multiqc",)


def _cell_set_digest(cell_ids: list[str]) -> str:
    payload = "".join(f"{cell_id}\n" for cell_id in sorted(cell_ids)).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def validate_demux_manifest_against_cell_manifest(
    manifest_path: str | Path,
    cell_manifest_path: str | Path,
    project_sample_id: str,
    *,
    rows: list[DemuxRow] | None = None,
) -> None:
    """Require the demux manifest to include every planned cell from the initial manifest exactly once."""
    expected_all = read_cell_identity_manifest(cell_manifest_path)
    expected = {
        cell_id: row
        for cell_id, row in expected_all.items()
        if row.get("project_sample_id") == project_sample_id
    }
    if not expected:
        raise ValueError(
            f"Initial cell manifest has no cells for project_sample_id={project_sample_id!r}"
        )
    observed_rows = [
        row for row in (rows if rows is not None else read_demux_manifest(str(manifest_path)))
        if row["demux_sample"] != "__SUMMARY__"
    ]
    observed = {row["demux_sample"]: row for row in observed_rows}
    if set(observed) != set(expected):
        missing = sorted(set(expected) - set(observed))
        extra = sorted(set(observed) - set(expected))
        detail = []
        if missing:
            detail.append("missing=" + ",".join(missing[:20]))
        if extra:
            detail.append("extra=" + ",".join(extra[:20]))
        raise ValueError(
            "Demux manifest / initial cell manifest cell-set mismatch: " + "; ".join(detail)
        )
    for cell_id, demux in observed.items():
        planned = expected[cell_id]
        for field in ("project_sample_id", "plate_id", "cell_order", "dna_barcode"):
            if str(demux.get(field, "")) != str(planned.get(field, "")):
                raise ValueError(
                    f"Demux identity mismatch for {cell_id!r}: {field}="
                    f"{demux.get(field)!r}, initial manifest={planned.get(field)!r}"
                )


def _validate_committed_fastqs(
    rows: list[DemuxRow], dna_dir: Path
) -> None:
    dna_root = dna_dir.resolve()
    if not dna_root.is_dir():
        raise FileNotFoundError(
            f"Committed demux output directory is missing: DNA={dna_root}"
        )
    seen_files: set[tuple[int, int]] = set()
    for row in rows:
        if row["dna_status"] != "Pass":
            continue
        cell = row["demux_sample"]
        for mate in (1, 2):
            fastq = Path(row[f"dna_r{mate}"]).resolve()
            if fastq != dna_root / cell / f"{cell}_R{mate}.fastq.gz":
                raise ValueError(f"Committed DNA FASTQ does not match {cell} R{mate}: {fastq}")
            try:
                info = fastq.stat()
            except FileNotFoundError as exc:
                raise FileNotFoundError(f"Committed DNA FASTQ is missing for {cell} R{mate}: {fastq}") from exc
            if not stat.S_ISREG(info.st_mode):
                raise ValueError(f"Committed DNA FASTQ is not a regular file: {fastq}")
            identity = (info.st_dev, info.st_ino)
            if identity in seen_files:
                raise ValueError(f"Committed DNA FASTQ is reused across cells or mates: {fastq}")
            seen_files.add(identity)


def _load_committed_completion(
    completion_path: str | Path,
) -> tuple[dict[str, Any], dict[str, Path], str, str]:
    completion_file = Path(completion_path).resolve()
    if not completion_file.is_file():
        raise FileNotFoundError(f"Demux completion manifest is missing: {completion_file}")
    try:
        value = json.loads(completion_file.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ValueError(f"Invalid demux completion manifest {completion_file}: {exc}") from exc
    if not isinstance(value, dict):
        raise ValueError(f"Demux completion manifest root must be an object: {completion_file}")
    if (_integer(value.get("schema_version"), "schema_version", completion_file) != DEMUX_COMPLETION_SCHEMA
            or value.get("status") != "committed"):
        raise ValueError(f"Expected committed demux schema_version {DEMUX_COMPLETION_SCHEMA}: {completion_file}")
    _integer(value.get("cell_count"), "cell_count", completion_file)
    generation = _text(value.get("generation_id"), "generation_id", completion_file)
    if re.fullmatch(r"[0-9a-f]{32}", generation) is None:
        raise ValueError(f"Demux completion generation_id is invalid: {completion_file}")
    run_id = _text(value.get("run_id"), "run_id", completion_file)
    project_sample_id = _text(value.get("project_sample_id"), "project_sample_id", completion_file)
    if SAMPLE_ID_RE.fullmatch(run_id) is None or SAMPLE_ID_RE.fullmatch(project_sample_id) is None:
        raise ValueError(f"Demux completion has an invalid run/project identity: {completion_file}")

    identities: dict[str, Path] = {}
    for key in (*_CONTENT_VERIFIED_KEYS, *_EXISTENCE_KEYS):
        recorded = value.get(key)
        if not isinstance(recorded, dict):
            raise ValueError(f"Demux completion is missing file identity {key!r}: {completion_file}")
        _integer(recorded.get("size_bytes"), f"{key}.size_bytes", completion_file)
        digest = _text(recorded.get("sha256"), f"{key}.sha256", completion_file)
        if re.fullmatch(r"[0-9a-f]{64}", digest) is None:
            raise ValueError(f"Demux completion has an invalid {key} sha256: {completion_file}")
        path = Path(_text(recorded.get("path"), f"{key}.path", completion_file))
        if not path.is_absolute():
            raise ValueError(f"Demux completion requires an absolute {key} path: {completion_file}")
        path = path.resolve()
        if not path.is_file():
            raise FileNotFoundError(f"Committed demux file is missing: {path}")
        identities[key] = path
    if identities["ambiguities"] != Path(str(identities["report"]) + ".ambiguities.jsonl.gz"):
        raise ValueError(f"Ambiguity ledger belongs to another report: {completion_file}")
    directory = Path(_text(value.get("dna_dir"), "dna_dir", completion_file))
    if not directory.is_absolute():
        raise ValueError(f"Demux completion requires an absolute dna_dir: {completion_file}")
    if not directory.is_dir():
        raise FileNotFoundError(f"Committed demux output directory is missing: {directory}")
    return value, identities, run_id, project_sample_id


def demux_ledger_sources(stream: TextIO, path: Path, report: DemuxReport) -> list[list[str]]:
    header = json.loads(stream.readline())
    if (header["schema_version"] != 3 or header["mode"] != report["mode"]
            or header["sources"] != report["input_sources"]):
        raise ValueError(f"Invalid ambiguity ledger sources: {path}")
    return [[mate["path"] for mate in lane] for lane in report["input_sources"]]


def _check_droplet_boundary(
    row: dict, met3: bool, lookup: Callable[[str], tuple[str | None, str]], path: Path,
) -> None:
    candidates = row["candidates"]
    for candidate in candidates:
        anchor = _integer(candidate.get("anchor_start"), "candidate.anchor_start", path)
        cut = _integer(candidate.get("insert_start"), "candidate.insert_start", path)
        tag_start = _integer(candidate.get("tag_start"), "candidate.tag_start", path)
        cb_start = candidate.get("barcode_start")
        if cb_start is not None:
            _integer(cb_start, "candidate.barcode_start", path)
        expected_cb_start = 0 if met3 else (anchor - 29 if anchor >= 29 else None)
        if (cb_start != expected_cb_start or tag_start != (cut if met3 else anchor - 12)
                or type(candidate.get("complete")) is not bool):
            raise ValueError(f"Invalid Droplet barcode or tag layout at {row['source']}/{row['pair']}: {path}")
    first = candidates[0]
    observed = first.get("barcode")
    stable = observed is not None and all(
        (c.get("barcode"), c.get("barcode_start")) == (observed, first["barcode_start"])
        for c in candidates
    )
    complete = all(c["complete"] for c in candidates)
    if not complete:
        reason = "incomplete_layout"
    elif met3:
        reason = "fragment_tag_tie"
    else:
        reason = "insert_start_tie" if stable else "cb_position_tie"
    barcode = method = None
    if stable and (met3 or complete):
        if not isinstance(observed, str) or re.fullmatch(r"[ACGT]{17}", observed) is None:
            raise ValueError(f"Invalid observed Droplet barcode: {path}")
        barcode, method = lookup(observed)
    if (row["reason"] != reason or row["barcode"] != barcode or row.get("r2_conflict") is not None
            or any(c.get("barcode_match") != method for c in candidates)):
        raise ValueError(f"Droplet ambiguity disagrees with its barcode layouts at {row['source']}/{row['pair']}: {path}")


def _check_plate_boundary(row: dict, cells: dict[str, str], path: Path) -> str | None:
    barcode, cell, candidates = row["barcode"], row["cell"], row["candidates"]
    reason, conflict = row["reason"], row.get("r2_conflict")
    if any(type(c.get("edits")) is not int or not 0 <= c["edits"] <= 3
           or not isinstance(c.get("barcode"), str) or c["barcode"] not in cells for c in candidates):
        raise ValueError(f"Invalid plate ambiguity candidate at {row['source']}/{row['pair']}: {path}")
    best = min(c["edits"] for c in candidates)
    best_layouts = [c for c in candidates if c["edits"] == best]
    best_codes = {c["barcode"] for c in best_layouts}
    expected_code = next(iter(best_codes)) if len(best_codes) == 1 else None
    expected_reason = ("best_layouts_multiple_wells" if expected_code is None else
                       "all_layouts_one_well" if all(c["barcode"] == expected_code for c in candidates)
                       else "best_layouts_one_well")
    # A foreign R2 barcode removes the R1 identity. A cut conflict retains the well.
    if reason != expected_reason or ((barcode is not None or conflict is None) and barcode != expected_code):
        raise ValueError(f"Plate ambiguity disagrees with its candidate wells at {row['source']}/{row['pair']}: {path}")
    if conflict is not None:
        cut_conflict = cell is not None
        fields = {"barcode", "me_start"}
        alternatives = cut_conflict and isinstance(conflict, dict) and "alternative_insert_starts" in conflict
        if cut_conflict:
            fields.add("alternative_insert_starts" if alternatives else "insert_start")
        witness = _object(conflict, fields, "r2_conflict", path)
        me_start = _integer(witness["me_start"], "r2_conflict.me_start", path)
        if len(best_codes) != 1:
            raise ValueError(f"Invalid conflicting R2 barcode: {path}")
        if cut_conflict:
            if alternatives:
                values = witness["alternative_insert_starts"]
                if not isinstance(values, list) or not 2 <= len(values) <= 29:
                    raise ValueError(f"Invalid conflicting R2 cut alternatives: {path}")
                cuts = [_integer(v, "r2_conflict.alternative_insert_starts", path) for v in values]
                if cuts != sorted(set(cuts)) or witness["barcode"] != barcode:
                    raise ValueError(f"Invalid conflicting R2 cut alternatives: {path}")
            else:
                cuts = [_integer(witness["insert_start"], "r2_conflict.insert_start", path)]
            primary_cuts = {_integer(c["insert_start"], "candidate.insert_start", path) for c in best_layouts}
            if (witness["barcode"] not in (None, barcode) or barcode not in best_codes or me_start < 44
                    or len(primary_cuts) != 1 or not primary_cuts.isdisjoint(cuts)):
                raise ValueError(f"Invalid conflicting R2 cut: {path}")
            # The R1 layouts record the barcode end and ME start on this same read.
            spacers = set()
            for layout in best_layouts:
                match = layout.get("barcode_match")
                if match not in ("exact", "substitution", "suffix"):
                    raise ValueError(f"Invalid conflicting R2 cut barcode layout: {path}")
                observed_length = len(barcode) - int(match == "suffix")
                barcode_start = _integer(layout.get("barcode_start"), "candidate.barcode_start", path)
                anchor = _integer(layout.get("anchor_start"), "candidate.anchor_start", path)
                spacers.add(anchor - barcode_start - observed_length)
            if len(spacers) != 1:
                raise ValueError(f"Inconsistent spacer for conflicting R2 cut: {path}")
            spacer = spacers.pop()
            placements = primary_cuts.union(cuts)
            if not 0 <= spacer <= 20 or not all(26 <= cut - spacer <= 54 for cut in placements):
                raise ValueError(f"Invalid conflicting R2 cut window: {path}")
            return "r2_cut_conflicts"
        if witness["barcode"] not in cells or witness["barcode"] in best_codes:
            raise ValueError(f"Invalid conflicting R2 barcode: {path}")
        return "r2_barcode_conflicts"
    return None


def _check_boundary_rows(path: Path, report: DemuxReport) -> None:
    cells = {r["dna_barcode"]: r["cell_sample_id"] for r in report["samples"]}
    droplet = report["plate_well_agreement"] is None

    @lru_cache(maxsize=4096)
    def droplet_match(observed: str) -> tuple[str | None, str]:
        if observed in cells:
            return observed, "exact"
        if report["retention_policy"] == "reviewed_exact_pairs" or observed in droplet_design_barcodes():
            return None, "uncalled"
        matches = [neighbor for i, base in enumerate(observed) for alt in "AGT" if alt != base
                   if (neighbor := observed[:i] + alt + observed[i + 1:]) in cells]
        if len(matches) == 1:
            return matches[0], "unique_h1"
        return None, "multiple_called" if matches else "uncalled"

    totals = dict.fromkeys(("identified_pairs", "exact_barcode_candidates", "low_quality_me_candidates",
                            "r2_barcode_conflicts", "r2_cut_conflicts"), 0)
    reasons: dict[str, int] = {}
    previous = (0, 0)
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        sources = demux_ledger_sources(stream, path, report)
        for line in stream:
            row = json.loads(line)
            source, pair = (_integer(row[k], k, path) for k in ("source", "pair"))
            if not (0 < source <= len(sources) and 0 < pair <= report["source_read_pairs"][source - 1]
                    and (source, pair) > previous):
                raise ValueError(f"Invalid ambiguity source order: {path}")
            previous = (source, pair)
            barcode, cell = row["barcode"], row["cell"]
            conflict = row.get("r2_conflict")
            candidates = row["candidates"]
            if ((barcode is None) != (cell is None) or (barcode is not None and cells.get(barcode) != cell)
                    or not isinstance(candidates, list) or len(candidates) < (1 if conflict is not None else 2)
                    or any(not isinstance(c, dict) for c in candidates)):
                raise ValueError(f"Invalid ambiguity cell or candidate layouts: {path}")
            reason = row["reason"]
            if droplet:
                _check_droplet_boundary(row, report["mode"] == "dna-only-dd-met3", droplet_match, path)
            elif key := _check_plate_boundary(row, cells, path):
                totals[key] += 1
            reasons[reason] = reasons.get(reason, 0) + 1
            totals["identified_pairs"] += int(cell is not None)
            for field, key in (("exact_priority", "exact_barcode_candidates"), ("low_q", "low_quality_me_candidates")):
                if type(row[field]) is not bool:
                    raise ValueError(f"Invalid ambiguity proposal flag: {path}")
                totals[key] += int(row[field])
    if {"reasons": reasons, **totals} != report["boundary_diagnostics"]:
        raise ValueError(f"Ambiguity ledger disagrees with demux report: {path}")


def write_demux_completion(
    out_json: str,
    *,
    run_id: str,
    project_sample_id: str,
    manifest_path: str,
    report_path: str,
    mqc_path: str,
    dna_dir: str,
    cell_manifest_path: str,
) -> None:
    """Write the commit boundary for one complete published demux generation."""
    boundary_path = Path(str(report_path) + ".ambiguities.jsonl.gz")
    members = (manifest_path, report_path, boundary_path, cell_manifest_path, mqc_path)
    before = [output_file_state(Path(path).stat()) for path in members]
    rows = read_demux_manifest(manifest_path)
    validate_demux_manifest_against_cell_manifest(
        manifest_path, cell_manifest_path, project_sample_id, rows=rows
    )
    _validate_committed_fastqs(rows, Path(dna_dir))
    cell_ids = [row["demux_sample"] for row in rows if row["demux_sample"] != "__SUMMARY__"]
    report = read_demux_report(report_path)
    if any(rows[-1][key] != value for key, value in _demux_report_fields(report).items()):
        raise ValueError(f"Demux report and manifest disagree on the library settings or counts: {report_path}")
    samples = {sample["cell_sample_id"]: sample for sample in report["samples"]}
    if set(samples) != set(cell_ids):
        raise ValueError(f"Demux report and manifest identify different cells: {report_path}")
    for row in rows[:-1]:
        cell = row["demux_sample"]
        if any(row[key] != value for key, value in _demux_cell_fields(samples[cell]).items()):
            raise ValueError(f"Demux report and manifest disagree for cell {cell}: {report_path}")
    _check_boundary_rows(boundary_path, report)
    completion: DemuxCompletion = {
        "schema_version": DEMUX_COMPLETION_SCHEMA,
        "status": "committed",
        "generation_id": uuid.uuid4().hex,
        "run_id": str(run_id),
        "project_sample_id": str(project_sample_id),
        "cell_count": len(cell_ids),
        "cell_ids_sha256": _cell_set_digest(cell_ids),
        "manifest": file_identity(manifest_path),
        "report": file_identity(report_path),
        "ambiguities": file_identity(boundary_path),
        "multiqc": file_identity(mqc_path),
        "initial_cell_manifest": file_identity(cell_manifest_path),
        "dna_dir": str(Path(dna_dir).resolve()),
    }
    for path, original in zip(members, before, strict=True):
        if output_file_state(Path(path).stat()) != original:
            raise ValueError(f"Demux file changed while validating completion: {path}")
    atomic_write_json(Path(out_json), completion)


def validate_demux_completion(
    completion_path: str | Path,
    *,
    expected_manifest_path: str | Path | None = None,
    expected_cell_manifest_path: str | Path | None = None,
) -> dict[str, Any]:
    """Check a demux generation's commit record and all semantic inputs."""
    value, identities, _run_id, project_sample_id = _load_committed_completion(completion_path)
    completion_file = Path(completion_path).resolve()
    for key in _CONTENT_VERIFIED_KEYS:
        observed = file_identity(identities[key])
        if observed != value[key]:
            raise ValueError(
                f"Demux completion file identity changed for {key}: {identities[key]}; "
                "rerun the demux checkpoint"
            )
    if expected_manifest_path is not None and identities["manifest"] != Path(expected_manifest_path).resolve():
        raise ValueError(f"Demux completion points to the wrong manifest: {completion_file}")
    if (
        expected_cell_manifest_path is not None
        and identities["initial_cell_manifest"] != Path(expected_cell_manifest_path).resolve()
    ):
        raise ValueError(f"Demux completion points to the wrong initial cell manifest: {completion_file}")

    rows = read_demux_manifest(str(identities["manifest"]))
    validate_demux_manifest_against_cell_manifest(
        identities["manifest"], identities["initial_cell_manifest"], project_sample_id, rows=rows
    )
    cell_ids = [row["demux_sample"] for row in rows if row["demux_sample"] != "__SUMMARY__"]
    if value.get("cell_count") != len(cell_ids) or value.get("cell_ids_sha256") != _cell_set_digest(cell_ids):
        raise ValueError(f"Demux completion cell set does not match its manifest: {completion_file}")
    _validate_committed_fastqs(rows, Path(value["dna_dir"]))
    value["_manifest_path"] = str(identities["manifest"])
    value["_cell_manifest_path"] = str(identities["initial_cell_manifest"])
    value["_rows"] = rows
    return value


def demux_manifest_index(
    state_dir: str | Path,
    run_ids: list[str] | tuple[str, ...],
    *, protocol: str,
) -> DemuxIndex:
    """Validate a committed generation and current protocol, then build run and cell indexes and the ordered pass list.

    DAG expansion callers manage memoization. This module performs stateless validation and indexing.
    """
    state_dir = Path(state_dir).resolve()
    protocol = get_protocol(protocol).name
    normalized_runs = tuple(sorted({str(run_id).strip() for run_id in run_ids}))
    if not normalized_runs or any(
        SAMPLE_ID_RE.fullmatch(run_id) is None for run_id in normalized_runs
    ):
        raise ValueError("run_ids must contain valid canonical demux run IDs")
    completions = [
        state_dir / run_id / "completion.json"
        for run_id in normalized_runs
    ]
    missing = [path for path in completions if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Current run is missing demux completion manifest(s): "
            + ", ".join(str(path) for path in missing)
        )

    by_cell: dict[str, tuple[Path, DemuxRow]] = {}
    passing: list[str] = []
    for completion in completions:
        run_id = completion.parent.name
        manifest = completion.parent / "manifest.tsv"
        committed = validate_demux_completion(
            completion, expected_manifest_path=manifest
        )
        if committed["run_id"] != run_id:
            raise ValueError(
                f"Demux completion directory/run_id mismatch: {completion}"
            )
        rows = tuple(row for row in committed["_rows"] if row["demux_sample"] != "__SUMMARY__")
        for row in rows:
            if row["pipeline_mode"] != protocol:
                raise ValueError(f"Demux manifest was produced under a different protocol: {manifest}")
            if row["downstream_dna"] != "true":
                continue
            sample = row["demux_sample"]
            if sample in by_cell:
                raise ValueError(f"Canonical DNA cell {sample!r} appears in more than one committed demux run")
            by_cell[sample] = (manifest, row)
            if row["dna_status"] == "Pass":
                passing.append(sample)
    return DemuxIndex(state_dir, normalized_runs, MappingProxyType(by_cell), tuple(passing))


def read_demux_generation(
    completion_path: str | Path,
    *,
    expected_manifest_path: str | Path,
    expected_cell_manifest_path: str | Path,
) -> dict[str, Any]:
    """Read one committed generation for aggregation using structural validation.

    DAG expansion validates hashes, cell-set digest, FASTQ presence, and manifest-to-cell semantics
    through validate_demux_completion. This reader checks parseability, matching declared identities,
    and file presence. Aggregation callers check row-level bindings such as cell ownership
    and route and raw-library associations.
    """
    value, identities, _run_id, _project_sample_id = _load_committed_completion(completion_path)
    completion_file = Path(completion_path).resolve()
    if identities["manifest"] != Path(expected_manifest_path).resolve():
        raise ValueError(f"Demux completion points to the wrong manifest: {completion_file}")
    if identities["initial_cell_manifest"] != Path(expected_cell_manifest_path).resolve():
        raise ValueError(f"Demux completion points to the wrong initial cell manifest: {completion_file}")

    rows = read_demux_manifest(str(identities["manifest"]))
    cell_ids = [row["demux_sample"] for row in rows if row["demux_sample"] != "__SUMMARY__"]
    if value.get("cell_count") != len(cell_ids) or value.get("cell_ids_sha256") != _cell_set_digest(cell_ids):
        raise ValueError(f"Demux completion cell set does not match its manifest: {completion_file}")

    value["_manifest_path"] = str(identities["manifest"])
    value["_cell_manifest_path"] = str(identities["initial_cell_manifest"])
    value["_rows"] = rows
    return value


def resolve_demux_fastq_from_manifest(
    demux_sample: str,
    read_pair: int,
    *,
    manifest_index: DemuxIndex,
) -> Path:
    """Resolve DNA FASTQs only for committed manifest rows with dna_status=Pass."""
    base = Path(str(demux_sample)).name
    key = f"dna_r{int(read_pair)}"
    match = manifest_index.by_cell.get(base)

    if match is None:
        raise FileNotFoundError(
            f"No current demux manifest row found for DNA sample {base!r}. "
            "The checkpoint manifest is the sole authority; remove stale demux markers "
            "and rerun demultiplexing instead of guessing a path."
        )
    manifest, row = match
    manifest = manifest.resolve()
    try:
        manifest.relative_to(manifest_index.state_dir)
    except ValueError as exc:
        raise ValueError(
            f"Manifest index entry escapes the committed demux state directory: {manifest}"
        ) from exc
    if row.get("dna_status") != "Pass":
        raise ValueError(
            f"Demux sample {base!r} is present in {manifest} but "
            f"dna_status={row.get('dna_status')!r}; it must not enter downstream DNA analysis."
        )
    value = str(row.get(key, "") or "").strip()
    if not value:
        raise ValueError(f"Manifest {manifest} has no {key} path for {base!r}")
    path = Path(value)
    if not path.is_file():
        raise FileNotFoundError(
            f"Manifest {manifest} points to missing FASTQ for {base!r}: {path}. "
            "Remove the stale/corrupt demux outputs and rerun the checkpoint."
        )
    return path


def write_demux_mqc(
    report: DemuxReport, out_json: str, pipeline_mode: str, route_id: str,
    *, calling_metrics: str = "", structure_metrics: str = "",
) -> None:
    """Convert demultiplexing statistics into MultiQC custom content."""
    rep = report
    policy = get_protocol(pipeline_mode)
    route = get_raw_route(route_id, policy.name)
    demux_mode = rep["mode"]
    if demux_mode != route.demux_mode:
        raise ValueError(
            f"Demux report mode {demux_mode!r} does not match raw route "
            f"{route.route_id!r} ({route.demux_mode!r})"
        )
    data = {}
    for sample in rep["samples"]:
        key = sample["cell_sample_id"]
        row = {
            "Protocol": policy.name,
            "Route": route.route_id,
            "PlateID": sample["plate_id"],
            "Cell_Order": sample["cell_order"],
            "DNA_Barcode": sample["dna_barcode"],
            "DNA_Reads": sample["dna_read_count"],
            "DNA_Status": sample["dna_status"],
        }
        data[key] = row

    fate = rep["read_fates"]
    summary = {
        "Input_Read_Pairs": rep["input_read_pairs"],
        "Usable_Read_Pairs": rep["usable_read_pairs"],
        "Matched_Read_Pairs": rep["matched_reads"],
        "Short_Read_Pairs": fate["short"],
        "Ambiguous_Read_Pairs": fate["ambiguous"],
        "Identified_With_Unresolved_Layout": rep["boundary_diagnostics"]["identified_pairs"],
        "Unmatched_Read_Pairs": fate["unmatched"],
    }
    if rescue := rep["plate_rescue"]:
        summary.update(Plate_Rescue_Policy=rescue["policy"], R2_Confirmed_Pairs=rescue["paired"],
                       R1_Quality_Rescued_Pairs=rescue["r1_quality"],
                       R2_Retrimmed_Primary_Pairs=rescue["primary_retrimmed"],
                       Conflicting_R2_Barcode_Pairs=rep["boundary_diagnostics"]["r2_barcode_conflicts"],
                       Conflicting_R2_Cut_Pairs=rep["boundary_diagnostics"]["r2_cut_conflicts"])
    if pipeline_mode in DD_PROTOCOLS:
        calling = _read_json(Path(calling_metrics), "Droplet calling")
        structure = _read_json(Path(structure_metrics), "Droplet structure")
        policy_tag = DD_CONSENSUS[pipeline_mode]
        if (calling.get("protocol") != pipeline_mode or structure.get("protocol") != pipeline_mode
                or structure.get("tag_source") != policy_tag.source
                or calling.get("barcode_design_filter", {}).get("sha256") != DROPLET_DESIGN_SHA256):
            raise ValueError("Droplet calling/structure protocol, tag source or design identity mismatch")
        if (calling.get("status") != "complete" or calling["called_cells"] != len(rep["samples"])
                or structure["input_reads"] != rep["input_read_pairs"]):
            raise ValueError("Droplet calling/structure/report count mismatch")
        screen = calling["barcode_error_screen"]
        summary.update({"Called_Cells": calling["called_cells"], "Calling_Threshold": calling["threshold"],
                        "Tag_Source": structure["tag_source"], "DNA_Barcode_Design_SHA256": DROPLET_DESIGN_SHA256,
                        "Design_Excluded_Candidates": calling["barcode_design_filter"]["excluded_candidates"],
                        "Design_Excluded_Exact_Read_Pairs": calling["barcode_design_filter"]["excluded_exact_read_pairs"],
                        "Barcode_Error_Candidates_Removed": screen["removed_barcodes"],
                        "Structured_Reads": structure["structured_reads"],
                        ("Structured_UMI_With_N" if pipeline_mode == "DD-MET5" else "Structured_Fragment_Tag_With_N"): structure[f"{DD_CONSENSUS[pipeline_mode].tag}_with_n"]})
        if pipeline_mode == "DD-MET5":
            summary.update({
                "Barcode_Molecule_Candidates_Checked": screen["molecule_checked"],
                "Barcode_Insufficient_Molecule_Evidence": screen["insufficient_molecule_evidence"],
                "Barcode_Child_Signatures_Capped": screen["child_signatures_capped"],
            })
    route_key = re.sub(r"[^A-Za-z0-9_.-]+", "_", route.route_id)
    obj = {
        "id": f"demux_rs_{route_key}",
        "section_name": f"Demultiplexing Stats: {route.route_id}",
        "description": (
            f"Protocol={policy.name}; route={route.route_id}; "
            f"read interpreter={demux_mode}; "
            f"retention threshold={rep['retention_threshold']} read pairs. "
            f"Run summary: {summary}"
        ),
        "plot_type": "table",
        "pconfig": {
            "id": f"demux_rs_table_{route_key}",
            "title": f"Demultiplexing Statistics: {route.route_id}",
            "col1_header": "Sample Name",
        },
        "data": data,
    }
    atomic_write_json(out_json, obj)
