"""Notebook QC directly from published Alopex CpG and sample manifests."""

from __future__ import annotations

import gzip
import hashlib
import sys

_LOADED_MODULE_CODE = sys._getframe().f_code
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import batched
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import numpy as np
import pandas as pd

from ..config import cpg_representation, primary_analysis_contigs, validate_tss_reference
from ..delivery import load_run_manifest, load_run_snapshot_basis, read_sealed_final_manifest, verified_published_output_states
from ..identity import assert_loaded_sources_current, capture_loaded_source_codes
from . import diagnostics, matrix, methyltree, qc

_LOADED_SOURCE_CODES = capture_loaded_source_codes()


@dataclass(frozen=True)
class RawQCProject:
    """Inputs for a selected set of cells from a completed delivery."""

    project_dir: Path
    cpg_dir: Path
    cpg_files: tuple[str, ...]
    cells: tuple[dict[str, Any], ...]
    genome: str
    chrom_sizes: dict[str, int]
    coordinate_base: int
    delivery_id: str
    sample_manifest_sha256: str
    reference_path: Path
    tss_bed: Path
    assert_current: Callable[[], None]

    @property
    def sample_ids(self) -> tuple[str, ...]:
        return tuple(cell["sample_id"] for cell in self.cells)


@dataclass(frozen=True)
class RawQCSummary:
    """Per-cell sample metadata, chromosome diagnostics, and optional TSS profiles."""

    samples: pd.DataFrame
    chromosomes: pd.DataFrame
    tss: pd.DataFrame
    assert_current: Callable[[], None]

    def save_sample_sheet(self, output_dir: str | Path) -> Path:
        assert_loaded_sources_current(_LOADED_SOURCE_CODES)
        path = Path(output_dir) / "sample_sheet.tsv.gz"
        sheet = gzip.compress(self.samples.to_csv(sep="\t", index=False).encode("utf-8"), mtime=0)
        path.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".sample-sheet-", dir=qc.project_temporary_parent(path)) as scratch:
            staged = Path(scratch) / path.name
            staged.write_bytes(sheet)
            qc._fsync_file(staged)
            with qc._qc_write_lock(path.parent):
                qc._replace_checked_output(staged, path, self.assert_current)
        return path


def load_raw_project(
    project_dir: str | Path, sample_ids: list[str] | tuple[str, ...] | None = None,
) -> RawQCProject:
    """Load published inputs and bind coordinates to the delivery's reference snapshot.

    Explicit sample IDs keep their given order. When omitted, use all active cells
    in sample-ID order. Only the snapshot basis is needed from upstream provenance.
    """
    assert_loaded_sources_current(_LOADED_SOURCE_CODES)
    project = Path(project_dir).expanduser().resolve()
    manifest_file = project / "03_results/run_manifest.json"
    state = qc.run_manifest_state(manifest_file)
    manifest = load_run_manifest(manifest_file, validate_outputs=False)
    if manifest["status"] != "complete" or manifest["pipeline"]["name"] != "Alopex":
        raise ValueError(f"Expected a completed Alopex delivery in {project / '03_results'}")
    delivery_id = qc._manifest_delivery_id(manifest)
    run = manifest["run"]
    snapshot_path = Path(run["snapshot_path"]).resolve()
    snapshot_state = qc.output_file_state(snapshot_path.lstat())
    snapshot = load_run_snapshot_basis(snapshot_path)
    basis = snapshot["basis"]
    analysis = basis["analysis"]
    representation = run["cpg_representation"]
    if (snapshot["snapshot_id"] != delivery_id or run["snapshot_id"] != delivery_id
            or Path(basis["project"]["path"]).resolve() != project
            or any(analysis[key] != run[key] for key in ("species", "protocol", "methylation_backend"))
            or cpg_representation(analysis["cpg_coordinate_base"]) != representation):
        raise ValueError("Run manifest does not match the sealed snapshot")
    reference_path = Path(run["reference_path"]).resolve()
    fai, assert_reference_current = qc._bind_snapshot_reference(snapshot, reference_path)
    records = {record["path"]: record for record in manifest["outputs"]}
    table = qc.FINAL_MANIFEST
    table_key = table.relative_to("03_results").as_posix()
    reader = read_sealed_final_manifest(project / table, records[table_key], required=qc.REQUIRED_MANIFEST_FIELDS)
    rows = qc._active_manifest_cells(reader, protocol=analysis["protocol"], backend=analysis["methylation_backend"],
                                     representation=representation, selected=None if sample_ids is None else set(sample_ids))
    active = {cell["sample_id"]: cell for cell in rows}

    selected = tuple(sorted(active) if sample_ids is None else sample_ids)
    if not selected or len(selected) != len(set(selected)):
        raise ValueError("Select one or more distinct published sample IDs")
    unavailable = [sid for sid in selected if sid not in active]
    if unavailable:
        raise ValueError(f"No active CpG results for {', '.join(unavailable)}")
    cells = tuple(active[sid] for sid in selected)
    base = qc._source_cpg_coordinate_base(representation)
    cpg_dir = project / "03_results/CpG"
    files = tuple(Path(cell["cpg_path"]).name for cell in cells)
    selected_outputs = {table_key}
    for cell, name in zip(cells, files, strict=True):
        key = f"CpG/{name}"
        cell["cpg_output_identity"] = records[key]
        selected_outputs.add(key)
    output_states = verified_published_output_states(project, manifest, paths=selected_outputs)

    def check_delivery():
        qc._check_delivery_file(manifest_file, state, manifest=True)
        qc._check_delivery_file(snapshot_path, snapshot_state)
        for relative, expected in output_states.items():
            qc._check_delivery_file(project / "03_results" / relative, expected)
        assert_reference_current()

    sizes = qc._read_chrom_sizes(fai)
    tss_bed = qc._resolve_tss_paths(run["species"], pipeline_root=Path(manifest["pipeline"]["source_root"]))
    check_delivery()
    return RawQCProject(project, cpg_dir, files, cells, run["species"], sizes,
                        base, delivery_id, records[table_key]["sha256"], reference_path, tss_bed, check_delivery)


@dataclass(frozen=True)
class _TSSCoordinates:
    reference: pd.DataFrame
    uns: dict[str, int]


def _tss_scores(profiles: pd.DataFrame) -> pd.Series:
    scores = {}
    for sample, part in profiles.groupby("Sample_ID", sort=False):
        distance = part["position_coarse"].abs().to_numpy()
        methylation = part["meth_frac"].to_numpy()
        if len(part) > 1 and np.ptp(distance) and np.ptp(methylation):
            scores[sample] = np.corrcoef(distance, methylation)[0, 1]
    return pd.Series(scores, dtype=float)


def summarize_raw_qc(
    project: RawQCProject, *, nCG_cutoff: int = 100_000, tss_bed: str | Path | None = None,
    workers: int = 1,
) -> RawQCSummary:
    """Summarize each CpG file once with Alopex QC's original count and rate rules.

    Optional TSS input is the 0-based Alopex TSS BED. The summary retains MethylTree
    sample-sheet aliases, with HQ based on the selected nCG cutoff.
    Workers set the CPU budget. Use 0 for automatic allocation or 1 for serial execution.
    """
    assert_loaded_sources_current(_LOADED_SOURCE_CODES)
    nCG_cutoff = methyltree._count_cutoff(nCG_cutoff, "nCG_cutoff")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 0:
        raise ValueError("workers must be a nonnegative integer")
    tss_bed = Path(tss_bed) if tss_bed is not None else None
    receipt = Path(f"{tss_bed}.reference.json") if tss_bed is not None else None
    assert_current = qc._reference_guard(tss_bed, receipt, before_commit=project.assert_current)
    assert_current()
    if tss_bed is not None:
        validate_tss_reference(project.reference_path, tss_bed)
    worker_count = qc._bounded_cpg_workers(workers, len(project.cells))
    base = project.coordinate_base
    reference = matrix.cpg_reference(project.chrom_sizes, base)
    lengths = reference["reference_bp_length"].to_numpy(dtype=np.int64)
    offsets = np.r_[0, np.cumsum(lengths + base)]
    host = set(primary_analysis_contigs(project.genome))
    classes = [qc._chromosome_class(chrom, host) for chrom in reference["reference_seq_name"]]
    category_order = ("host", "lambda", "pUC19", "mtDNA", "auxiliary")
    categories = np.asarray([category_order.index(name) for name in classes], dtype=np.int64)
    window_offsets = np.zeros_like(offsets)
    bin_size = 500_000
    bins = np.r_[0, np.cumsum((lengths + bin_size - 1) // bin_size)]

    tss_reference = _TSSCoordinates(reference, {"cpg_coordinate_base": base})
    tss_index = diagnostics.tss_intervals(tss_bed, reference, host) if tss_bed is not None else None

    def calculate(cell_file):
        cell, filename = cell_file
        sid, clone = cell["sample_id"], cell["project_sample_id"]
        path = project.cpg_dir / filename
        with qc._managed_cpg_text(path) as stream:
            row = matrix.read_cpg_counts(stream, path, reference, base)

        # QC uses the same compensated sums as the processor. No 1 Mb matrix is built here.
        sites, coverage, fractions, _, _ = qc._summarize_cpg_row(
            row.indices, row.methyl, row.coverage, offsets, categories, window_offsets, base,
        )
        means = np.divide(fractions, sites, out=np.full(5, np.nan), where=sites > 0)
        total = qc._checked_cpg_coverage(sid, coverage, cell["expected_cpg_coverage"])
        signals = coverage / total * 100 if total else np.full(5, np.nan)
        depths = qc._coverage_bins(row.indices, row.coverage, offsets, bins, bin_size, base, categories == 0)
        cell_summary = {
            "Sample_ID": sid,
            "Sample_Unique_CpG_Sites": sites[0],
            "Sample_Meth_CpG_Rate%": means[0] * 100,
            "Lambda_Unique_CpG_Sites": sites[1],
            "Lambda_Meth_CpG_Rate%": means[1] * 100,
            "pUC19_Unique_CpG_Sites": sites[2],
            "pUC19_Meth_CpG_Rate%": means[2] * 100,
            "Signal_Host_Rate%": signals[0],
            "Signal_Lambda_Rate%": signals[1],
            "Signal_pUC19_Rate%": signals[2],
            "Signal_mtDNA_Rate%": signals[3],
            "Gini_Index": qc._gini_from_sorted_positive(np.sort(depths)),
        }
        chromosome_rows = [
            {**stats, "CloneID": clone}
            for stats in diagnostics.chromosome_row(reference, offsets, row, sid, classes)
        ]
        profile = None
        if tss_index is not None:
            profile = diagnostics.tss_profile_row(tss_reference, row, sid, clone, tss_index)
        return cell_summary, means[3], chromosome_rows, profile

    def summaries():
        cell_files = zip(project.cells, project.cpg_files, strict=True)
        if worker_count <= 1:
            yield from map(calculate, cell_files)
            return
        # Collect results in input order and limit the number of pending cells.
        with ThreadPoolExecutor(max_workers=worker_count) as executor:
            for batch in batched(cell_files, 2 * worker_count):
                yield from executor.map(calculate, batch)

    profiles, chrom_rows, cell_rows, mt_rates = [], [], [], {}
    for cell_summary, mt_rate, chromosome_rows, profile in summaries():
        cell_rows.append(cell_summary)
        mt_rates[cell_summary["Sample_ID"]] = mt_rate
        chrom_rows.extend(chromosome_rows)
        if profile is not None:
            profiles.append(profile)

    pipeline = pd.DataFrame(project.cells).assign(
        demux_clone_id=[cell["project_sample_id"] for cell in project.cells],
        demux_plate_id=[cell["plate_id"] for cell in project.cells],
    )
    columns = qc.QC_INFO_COLUMNS
    frame = qc._merge_pipeline_qc(pipeline, pd.DataFrame(cell_rows))[list(columns)]
    chromosomes = pd.DataFrame(chrom_rows)
    # The raw workflow adds the MethylTree schema but has no processor filter-reason table.
    samples = methyltree._sample_info(frame, project.cells, nCG_cutoff)
    samples.insert(samples.columns.get_loc("pUC19_rate") + 1, "chrM_rate", samples["sample"].map(mt_rates))
    samples["mapping_valid"] = samples["Mapping_efficiency"] > 50
    coverage = chromosomes.groupby("Sample_ID", sort=False)["coverage"].sum()
    chr1 = chromosomes.loc[chromosomes["chrom"].eq("chr1")].set_index("Sample_ID")["coverage"]
    samples["chr1_reads_ratio"] = samples["sample"].map(chr1 / coverage.where(coverage > 0))
    samples["alopex_delivery_id"] = project.delivery_id
    samples["alopex_sample_manifest_sha256"] = project.sample_manifest_sha256
    samples["alopex_cpg_sha256"] = [cell["cpg_output_identity"]["sha256"] for cell in project.cells]
    # Bind the measured primary-strand count before the editable sample sheet leaves compact QC.
    samples["alopex_ncg_sha256"] = [
        hashlib.sha256(f"{sid}\0{digest}\0{count}".encode()).hexdigest()
        for sid, digest, count in zip(samples["sample"], samples["alopex_cpg_sha256"], samples["nCG"], strict=True)
    ]
    tss = diagnostics.tss_profile_frame(profiles)
    if tss_index is not None:
        samples["TSS_score"] = samples["sample"].map(_tss_scores(tss))
    assert_current()
    return RawQCSummary(samples, chromosomes, tss, assert_current)
