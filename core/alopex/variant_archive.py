"""Archive cell-level Bismark SNV evidence from one verified Cabernet delivery."""
from __future__ import annotations

import sys

_LOADED_MODULE_CODE = sys._getframe().f_code

from bisect import bisect_left
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack
import gzip
from itertools import zip_longest
import json
from multiprocessing import get_context
from multiprocessing.util import Finalize
from operator import itemgetter
import os
from pathlib import Path
import re
import resource
import stat
import tempfile
import time
from typing import TextIO

import pysam

from .config import ProjectLayout, SAMPLE_ID_RE, get_backend, reference_sequence_identity
from .delivery import (bind_run_snapshot, load_run_manifest, read_sealed_final_manifest,
                       run_manifest_state, verified_published_output_states)
from .identity import PythonSourceGraph, assert_loaded_sources_current, capture_loaded_source_codes
from .inputs import _iter_delimited_rows
from .io import (_fsync_directory, atomic_write_bytes, canonical_json_bytes, output_file_state, project_temporary_parent,
                 publication_locks, sha256_bytes, sha256_file)
from .paths import CORE_ROOT
from .runtime import effective_cpu_count
from .science import _require_bismark_cell
from .variant_codec import read_tile, write_tile
from .variant_evidence import scan_tile


_MANIFEST = "QC_Results/sample_manifest.tsv"
_TILE_BP = 1_000_000
_SCHEMA = 1
_TILE_INPUTS = None
_LOADED_SOURCE_CODES = capture_loaded_source_codes()


def _directory(path: Path, *, create: bool = False) -> Path:
    if create:
        path.mkdir(mode=0o700, exist_ok=True)
    if not stat.S_ISDIR(path.lstat().st_mode):
        raise ValueError(f"Variant archive requires a real directory: {path}")
    return path


def _file_state(path: Path) -> tuple[int, ...]:
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"Variant archive input must be a regular file: {path}")
    return output_file_state(info)


def _delivery_inputs(project: Path, delivery_id: str, library: str | None):
    marker = project / "03_results/run_manifest.json"
    marker_state = run_manifest_state(marker)
    manifest = load_run_manifest(project, validate_outputs=False)
    if manifest["status"] != "complete" or manifest["delivery"]["id"] != delivery_id:
        raise ValueError("Variant archive requires the expected complete Alopex delivery")
    run = manifest["run"]
    if run["snapshot_id"] != delivery_id or run["protocol"] != "cabernet" or run["methylation_backend"] != "bismark":
        raise ValueError("Variant archive currently supports only native Cabernet/Bismark deliveries")
    snapshot_path = Path(run["snapshot_path"])
    bound = bind_run_snapshot(snapshot_path)
    snapshot = bound.payload
    basis = snapshot["basis"]
    if snapshot["snapshot_id"] != delivery_id or Path(basis["project"]["path"]).resolve() != project:
        raise ValueError("Variant archive snapshot differs from the delivery or project")
    config = bound.project_config()
    if config["analysis"]["protocol"] != "cabernet" or get_backend(config) != "bismark":
        raise ValueError("Variant archive requires the sealed Cabernet/Bismark route")
    if config["retention"]["keep_final_bam"] is not True:
        raise ValueError("Bismark BAMs were not retained; use a delivery run with retention.keep_final_bam: true")

    ref = Path(run["reference_path"]).resolve()
    if ref != Path(basis["reference"]["resolved_path"]).resolve():
        raise ValueError("Variant archive FASTA differs from the sealed delivery reference")
    fai = Path(f"{ref}.fai")
    if fai != Path(basis["reference"]["fai"]["path"]).resolve():
        raise ValueError("Variant archive FAI differs from the sealed delivery reference")
    ref_states = [(path, _file_state(path)) for path in (ref, fai)]
    if reference_sequence_identity(ref) != basis["reference"]["content"]:
        raise ValueError("Variant archive FASTA/FAI content changed after delivery")

    sample_path = project / "03_results" / _MANIFEST
    state = verified_published_output_states(project, manifest, paths={_MANIFEST})[_MANIFEST]
    record = next(entry for entry in manifest["outputs"] if entry["path"] == _MANIFEST)
    required = {"project_sample_id", "dna_raw_sample", "dna_status", "backend_qc_status",
                "methylation_backend", "retained_bam_sha256"}
    libraries = {}
    for row in read_sealed_final_manifest(sample_path, record, required=required):
        cell_id = row["sample_id"]
        if row["analysis_status"] != "PASS":
            continue
        library_id = row["project_sample_id"]
        if (not library_id or SAMPLE_ID_RE.fullmatch(library_id) is None
                or not row["dna_raw_sample"] or row["methylation_backend"] != "bismark"):
            raise ValueError("Variant archive found inconsistent released cell/library metadata")
        digest = row["retained_bam_sha256"]
        if not re.fullmatch(r"[0-9a-f]{64}", digest or ""):
            raise ValueError(f"Missing or invalid sealed retained BAM SHA-256 for {cell_id}")
        libraries.setdefault(library_id, []).append(dict(cell_id=cell_id, dna_raw_sample=row["dna_raw_sample"],
                                                        sha256=digest))
    if library is None and len(libraries) == 1:
        library = next(iter(libraries))
    if library not in libraries:
        raise ValueError("Select a released library with --library (project_sample_id)")
    cells = libraries[library]
    if len({c["dna_raw_sample"] for c in cells}) != 1:
        raise ValueError("One variant archive must contain exactly one released DNA library")
    work = _directory(project / "02_work")
    _directory(work / "bismark")
    layout = ProjectLayout(work, project / "03_results", "bismark")
    for cell in cells:
        cell["bam"] = layout.cell(cell["cell_id"]).processed_bam
    bam_states = [(row["bam"], _file_state(row["bam"])) for row in cells]
    if len({state[:2] for _, state in bam_states}) != len(cells):
        raise ValueError("Distinct cells may not share a physical BAM")

    def guard():
        bound.assert_current()
        if run_manifest_state(marker) != marker_state or _file_state(sample_path) != state:
            raise ValueError("Alopex delivery changed during variant archiving")
        if any(_file_state(path) != expected for path, expected in [*ref_states, *bam_states]):
            raise ValueError("A reference or retained BAM changed during variant archiving")

    guard()
    return library, cells, ref, basis["reference"]["content"], bam_states, guard


def _tiles(fasta, bed: TextIO | None):
    lengths = dict(zip(fasta.references, fasta.lengths))
    intervals = {name: [] for name in lengths}
    if bed is None:
        for name, length in lengths.items():
            intervals[name].append((0, length))
    else:
        for line in bed:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 3 or cols[0] not in lengths:
                raise ValueError("Expected BED chromosome, start and end on the sealed reference")
            chrom, start, end = cols[0], int(cols[1]), int(cols[2])
            if not 0 <= start < end <= lengths[chrom]:
                raise ValueError("Variant archive BED ranges are zero-based, half-open and within the reference")
            intervals[chrom].append((start, end))
    selected = []
    for chrom, ranges in intervals.items():
        merged = []
        for start, end in sorted(ranges):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        for start, end in merged:
            selected.extend((chrom, left, min(left + _TILE_BP, end)) for left in range(start, end, _TILE_BP))
    if not selected:
        raise ValueError("Variant archive selection has no genomic intervals")
    return selected


def _forced(stream: TextIO | None, tiles):
    selected = [[] for _ in tiles]
    if stream is None:
        return selected
    # Tiles on each reference sequence are disjoint and sorted. A one-based
    # position belongs to the first tile with end >= pos, provided start < pos.
    by_chrom = defaultdict(list)
    for i, (chrom, start, end) in enumerate(tiles):
        by_chrom[chrom].append((start, end, i))
    tile_end = itemgetter(1)
    path = Path(stream.name)
    rows = _iter_delimited_rows(stream, path, delimiter="\t")
    _, fields = next(rows, (0, []))
    names = {name.strip().casefold() for name in fields}
    required = ("chrom", "pos1", "ref", "alt")
    if "" in names or len(names) != len(fields) or not set(required).issubset(fields):
        raise ValueError(f"Forced SNVs require distinct, nonempty TSV columns including chrom, pos1, ref, alt: {path}")
    coordinates = itemgetter(*(fields.index(name) for name in required))
    for line_no, values in rows:
        if not values:
            continue
        if len(values) != len(fields):
            raise ValueError(f"Forced SNV table {path} line {line_no} has {len(values)} fields, expected {len(fields)}")
        chrom, pos1, ref, alt = coordinates(values)
        pos = int(pos1)
        ranges = by_chrom.get(chrom, ())
        j = bisect_left(ranges, pos, key=tile_end)
        if j == len(ranges) or pos <= ranges[j][0]:
            raise ValueError(f"Forced SNV is outside the selected archive regions: {path} line {line_no}")
        selected[ranges[j][2]].append((pos, ref, alt))
    return [sorted(set(group)) for group in selected]


def _check_existing(destination, identity):
    try:
        _directory(destination)
    except FileNotFoundError:
        return None
    receipt = destination / "completion.json"
    receipt_state = _file_state(receipt)
    saved = json.loads(receipt.read_text(encoding="utf-8"))
    if saved.get("status") != "complete" or saved.get("identity") != identity:
        raise ValueError("Existing variant archive has a different input/option identity; it was left unchanged")
    checksum = saved.pop("receipt_sha256", None)
    if (sha256_bytes(canonical_json_bytes(saved)) != checksum
            or sha256_bytes(canonical_json_bytes(saved.get("inputs"))) != identity):
        raise ValueError("Existing variant archive completion record checksum differs")
    names = {"cells.json.gz", *(entry["file"] for entry in saved["tiles"])}
    if set(saved["files"]) != names or set(p.name for p in destination.iterdir()) != names | {receipt.name}:
        raise ValueError("Existing variant archive inventory differs from its completion record")
    states = {receipt: receipt_state}
    for name, info in saved["files"].items():
        path = destination / name
        if Path(name).name != name or (state := _file_state(path))[2] != info["bytes"]:
            raise ValueError("Existing variant archive file is missing or has changed size")
        states[path] = state
        if sha256_file(path) != info["sha256"]:
            raise ValueError("Existing variant archive file checksum differs")
    if any(_file_state(path) != state for path, state in states.items()):
        raise ValueError("Existing variant archive changed during verification")
    return saved["metrics"]


def _parallel_jobs(function, tasks, workers, *, initializer=None, initargs=()):
    """Keep one task in flight per worker and reap workers before scratch cleanup."""
    if workers == 1:
        yield from map(function, tasks)
        return
    tasks = iter(tasks)
    executor = ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                   initializer=initializer, initargs=initargs)
    pending = set()
    try:
        for _ in range(workers):
            if (task := next(tasks, None)) is not None:
                pending.add(executor.submit(function, task))
        while pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            # Surface any failed result before scheduling more work.
            results = [future.result() for future in done]
            for result in results:
                if (task := next(tasks, None)) is not None:
                    pending.add(executor.submit(function, task))
                yield result
    finally:
        executor.shutdown(wait=True, cancel_futures=True)


def _sort_index_cell(task):
    cell, sorted_path, sizes = task
    sample, original = cell["cell_id"], cell["bam"]
    if sha256_file(original) != cell["sha256"]:
        raise ValueError(f"Retained BAM SHA-256 differs from the sealed Cabernet delivery for {sample}")
    with pysam.AlignmentFile(str(original), "rb") as bam:
        _require_bismark_cell(bam.header, sample)
        if dict(zip(bam.references, bam.lengths)) != sizes:
            raise ValueError(f"Retained Bismark BAM/reference contig dictionaries differ for {sample}")
    # Run samtools in separate processes, with no extra HTSlib threads.
    # Never use an unverified sidecar or alter the native pair-adjacent BAM.
    try:
        pysam.sort("-@", "0", "-T", str(sorted_path.with_suffix(".spill")), "-o",
                   str(sorted_path), str(original), catch_stdout=False)
        # BAI can only address positions below 2^29 on each reference sequence.
        index = Path(f"{sorted_path}.csi" if max(sizes.values()) > 1 << 29 else f"{sorted_path}.bai")
        pysam.index("-c" if index.suffix == ".csi" else "-b", "-@", "0", str(sorted_path), str(index), catch_stdout=False)
    except pysam.utils.SamtoolsError as exc:
        raise ValueError(f"Could not sort/index retained BAM for {sample}: {exc}") from exc
    return sorted_path.stat().st_size + index.stat().st_size


def _open_tile_inputs(stack, reference, sorted_paths, original_paths):
    fasta = stack.enter_context(pysam.FastaFile(str(reference)))
    bams = tuple(stack.enter_context(pysam.AlignmentFile(str(p), "rb", require_index=True))
                 for p in sorted_paths)
    originals = tuple(stack.enter_context(pysam.AlignmentFile(str(p), "rb"))
                      for p in original_paths)
    return fasta, bams, originals


def _init_tile_worker(reference, sorted_paths, original_paths):
    # Handles belong to the worker; never share indexed fetch cursors across processes.
    global _TILE_INPUTS
    with ExitStack() as stack:
        _TILE_INPUTS = _open_tile_inputs(stack, reference, sorted_paths, original_paths)
        owned = stack.pop_all()
    Finalize(None, owned.close, exitpriority=10)


def _verified_tile(task, inputs):
    i, (chrom, start, end), targets, stage = task
    fasta, bams, originals = inputs
    rows = scan_tile(bams, fasta, chrom, start, end, forced=targets, audit=bool(originals),
                     audit_bams=originals or None)
    name = f"tile_{i:06d}.snv.gz"
    path = stage / name
    if write_tile(path, rows) != len(rows):
        raise ValueError(f"Variant archive encoder did not write all alleles in {chrom}:{start}-{end}")
    if any(a != b for a, b in zip_longest(rows, read_tile(path, n_cells=len(bams)))):
        raise ValueError(f"Variant archive decode differs from BAM membership in {chrom}:{start}-{end}")
    return (i, dict(file=name, chrom=chrom, start0=start, end0=end, alleles=len(rows)),
            dict(alleles=len(rows), informative=sum(len(row[4]) for row in rows),
                 alt_positive=sum(len(row[5]) for row in rows), mixed=sum(len(row[6]) for row in rows)))


def _verified_worker_tile(task):
    return _verified_tile(task, _TILE_INPUTS)


def _tile_results(tiles, forced, stage, reference, sorted_paths, audit_sources, workers):
    tasks = ((i, tile, targets, stage) for i, (tile, targets) in enumerate(zip(tiles, forced, strict=True)))
    args = (reference, sorted_paths, audit_sources)
    if workers == 1:
        with ExitStack() as stack:
            inputs = _open_tile_inputs(stack, *args)
            for task in tasks:
                yield _verified_tile(task, inputs)
    else:
        yield from _parallel_jobs(_verified_worker_tile, tasks, workers, initializer=_init_tile_worker, initargs=args)


def archive_variants(project_dir: Path, *, expected_delivery_id: str, library: str | None = None,
                     bed: Path | None = None, forced_sites: Path | None = None, audit_bam: bool = False,
                     workers: int = 1):
    """Write exact per-cell SNV membership for a single native delivery library."""
    clock = time.monotonic()
    if type(workers) is not int or workers < 1:
        raise ValueError("Variant archive workers must be a positive integer")
    assert_loaded_sources_current(_LOADED_SOURCE_CODES)
    worker_budget = effective_cpu_count(workers)
    project = Path(project_dir).expanduser().resolve()
    library, cells, reference, ref_content, bam_states, guard_delivery = _delivery_inputs(project, expected_delivery_id, library)
    with ExitStack() as stack, pysam.FastaFile(str(reference)) as fasta:
        sources = {path: stack.enter_context(path.open(encoding="utf-8-sig", newline=""))
                   for path in (bed, forced_sites) if path is not None}
        # Track the opened inputs, including the targets of user-supplied symlinks.
        selection_states = {path: output_file_state(os.fstat(stream.fileno())) for path, stream in sources.items()}
        tiles = _tiles(fasta, sources.get(bed))
        forced = _forced(sources.get(forced_sites), tiles)
        sizes = dict(zip(fasta.references, fasta.lengths))

    def guard():
        guard_delivery()
        for path, state in selection_states.items():
            if output_file_state(path.stat()) != state:
                raise ValueError(f"Variant archive selection changed during verification: {path}")

    sort_workers = min(worker_budget, len(cells))
    tile_workers = min(worker_budget, len(tiles))
    signature = dict(schema_version=_SCHEMA, delivery_id=expected_delivery_id, library=library,
                     reference=str(reference), reference_content=ref_content, tiles=tiles, forced=forced,
                     inputs=[{"cell": c["cell_id"], "bam": str(path), "sha256": c["sha256"], "state": state}
                             for c, (path, state) in zip(cells, bam_states, strict=True)],
                     code={name: sha256_file(Path(__file__).with_name(name)) for name in
                           ("variant_archive.py", "variant_evidence.py", "variant_codec.py")},
                     input_checks=PythonSourceGraph((CORE_ROOT,), loaded_sources=_LOADED_SOURCE_CODES).dependencies(
                         ("alopex.inputs._iter_delimited_rows", "alopex.science._require_bismark_cell",
                          "alopex.science._require_sam_qname", "alopex.science._sam_tags")),
                     pysam=pysam.__version__, samtools=pysam.__samtools_version__,
                     policy="Bismark XG; safe-source discovery; both-source exclusive biallelic cell evidence; "
                            "BQ0 / MAPQ0 / end-mask0",
                     audit_original_bams=audit_bam)
    identity = sha256_bytes(canonical_json_bytes(signature))
    _directory(project / "06_downstream", create=True)
    parent = _directory(project / "06_downstream/variant_evidence", create=True)
    dest = parent / library
    with publication_locks({parent / f".{library}.lock"}):
        guard()
        existing = _check_existing(dest, identity)
        if existing is not None:
            assert_loaded_sources_current(_LOADED_SOURCE_CODES)
            guard()
            return {**existing, "status": "reused", "output": str(dest)}
        # In addition to each BAM, reserve a descriptor for its index and
        # for each original sequential audit handle if requested.
        fd_limit, _ = resource.getrlimit(resource.RLIMIT_NOFILE)
        if fd_limit != resource.RLIM_INFINITY and fd_limit < 64 + (2 + audit_bam) * len(cells):
            raise ValueError("Too few open files allowed for the variant archive cohort")
        tmp = project_temporary_parent(dest, project_dir=project)
        with tempfile.TemporaryDirectory(dir=tmp, prefix="variant-archive.") as scratch:
            scratch = Path(scratch)
            stage = scratch / "archive"
            stage.mkdir(mode=0o700)
            index_path = stage / "cells.json.gz"
            with index_path.open("xb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
                    compressed.write(canonical_json_bytes([
                        {k: c[k] for k in ("cell_id", "dna_raw_sample")} for c in cells
                    ]))
                raw.flush()
                os.fsync(raw.fileno())
            original_paths = tuple(c["bam"] for c in cells)
            sorted_paths = tuple(scratch / f"cell-{i}.bam" for i in range(len(cells)))
            print(f"Variant archive: preparing {len(cells)} retained BAMs with {sort_workers} workers", file=sys.stderr)
            start_sort = time.monotonic()
            sort_tasks = ((cell, path, sizes) for cell, path in zip(cells, sorted_paths, strict=True))
            sort_bytes = sum(_parallel_jobs(_sort_index_cell, sort_tasks, sort_workers))
            sort_seconds = time.monotonic() - start_sort
            counts = dict(alleles=0, informative=0, alt_positive=0, mixed=0)
            shard_receipts = [None] * len(tiles)
            print(f"Variant archive: counting {len(tiles)} genomic tiles with {tile_workers} workers", file=sys.stderr)
            start_tiles = time.monotonic()
            for i, receipt, tile_counts in _tile_results(tiles, forced, stage, reference, sorted_paths,
                                                        original_paths if audit_bam else (), tile_workers):
                if shard_receipts[i] is not None:
                    raise RuntimeError("Variant archive produced a duplicate tile receipt")
                shard_receipts[i] = receipt
                for k in counts:
                    counts[k] += tile_counts[k]
            tile_seconds = time.monotonic() - start_tiles
            if any(entry is None for entry in shard_receipts):
                raise RuntimeError("Variant archive did not produce every requested tile")
            start_hashes = time.monotonic()
            files = {path.name: dict(bytes=path.stat().st_size, sha256=sha256_file(path))
                     for path in stage.iterdir()}
            metrics = dict(n_cells=len(cells), n_tiles=len(tiles), bases=sum(e - s for _, s, e in tiles),
                           original_bam_audit="exact" if audit_bam else "not_run",
                           cell_allele_pairs=len(cells) * counts["alleles"],
                           stored_payload_bytes=sum(entry["bytes"] for entry in files.values()),
                           input_bam_bytes=sum(state[2] for _, state in bam_states), sorted_copy_bytes=sort_bytes,
                           sort_workers=sort_workers, tile_workers=tile_workers, sort_seconds=sort_seconds,
                           tile_seconds=tile_seconds, hash_seconds=time.monotonic() - start_hashes,
                           elapsed_seconds=time.monotonic() - clock, **counts)
            receipt = dict(status="complete", identity=identity, inputs=signature, tiles=shard_receipts,
                           files=files, metrics=metrics)
            receipt["receipt_sha256"] = sha256_bytes(canonical_json_bytes(receipt))
            atomic_write_bytes(stage / "completion.json", canonical_json_bytes(receipt), mode=0o600)
            assert_loaded_sources_current(_LOADED_SOURCE_CODES)
            if dest.exists() or dest.is_symlink():
                raise ValueError("Variant archive destination appeared during preparation; it was left unchanged")
            guard()
            stage.rename(dest)
            _fsync_directory(parent)
    return {**metrics, "status": "complete", "output": str(dest)}
