"""Summarization, MultiQC, snapshots, sealed delivery, and post-publication cleanup."""
from __future__ import annotations

import stat
import datetime as dt
import glob
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys

_LOADED_MODULE_CODE = sys._getframe().f_code
import tempfile
import uuid
from collections.abc import Collection, Iterable, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from .config import (
    DD_CONSENSUS,
    DD_CONSENSUS_QC_SUFFIX,
    DD_PROTOCOLS,
    CellOutputPaths,
    DROPLET_DESIGN_RESOURCE,
    DROPLET_DESIGN_SHA256,
    MULTIQC_BISCUIT_SOURCE_SUFFIXES,
    PUBLIC_RESULT_DIR_NAMES,
    ProjectLayout,
    ProjectSampleRow,
    SAMPLE_ID_RE,
    _parse_project_config,
    backend_active_index_paths,
    canonical_raw_route_id,
    cell_artifacts,
    cpg_representation,
    default_dna_route,
    get_backend,
    logger,
    read_environment_identity,
    reference_identity,
    resolve_bismark_alignment,
    resolve_reference,
    active_reference_digest,
)
from .inputs import (
    INITIAL_CELL_MANIFEST_FIELDS,
    _RAW_INPUT_LOCK,
    _cell_order_key,
    _iter_delimited_rows,
    _parse_project_sample_manifest,
    discover_samples,
    manifest_raw_samples,
    map_discovered_samples_to_manifest,
    read_cell_identity_manifest,
    read_demux_generation,
    fastq_inventory_records,
    reject_duplicate_fastq_chunks,
    verify_snapshot_fastqs,
)
from .io import (
    project_temporary_parent,
    _fsync_directory,
    _make_tree_read_only,
    _read_json,
    _remove_path,
    _safe_relative,
    _utc_now,
    atomic_write_bytes,
    atomic_write_json,
    canonical_json_bytes,
    iter_tree_files,
    output_file_state,
    sha256_bytes,
    sha256_file,
    stable_file_identity,
    staged_native_outputs,
    write_tsv_atomic,
)
from .runtime import (
    MULTIQC_MAX_CELLS,
    effective_cpu_count,
)
from .science import (
    _biscuit_mapq_counts,
    _bismark_pair_reports,
    _bismark_trimmed_mates,
    _bismark_version_text,
    _high_cph_multiqc_payload,
    _native_count,
    _parse_cph_methylation_pct,
    _parse_cutadapt_metrics,
    _read_biscuit_native_mapping,
    _read_dupsifter_metrics,
    _read_high_cph_summary,
    build_metrics,
    parse_bismark_extraction_report,
    read_droplet_umi_qc,
)


# Summarization and delivery of per-cell results and reports

def _write_pair_level_multiqc(rows: list[dict[str, object]], out_json: Path) -> None:
    data: dict[str, dict[str, object]] = {}
    for row in rows:
        if row.get("backend_qc_status") != "PASS":
            continue
        sample = str(row["sample_id"])
        input_pairs = int(row["cutadapt_input_pairs"])
        trimmed_pairs = int(row["trimmed_pairs"])
        accepted_pairs = int(row["backend_accepted_pairs"])
        duplicate_pairs = int(row["duplicate_pairs"])
        postdedup_pairs = int(row["postdedup_pairs"])
        final_pairs = int(row["final_retained_pairs"])
        non_cpg = float(row["non_cpg_methylation_pct"])
        data[sample] = {
            "Backend": row["methylation_backend"],
            "Mapping_Policy": row["mapping_policy"],
            "Input_Pairs": input_pairs,
            "Trimmed_Pairs": trimmed_pairs,
            "Accepted_Pairs": accepted_pairs,
            "PostDedup_Pairs": postdedup_pairs,
            "Final_Retained_Pairs": final_pairs,
            "Trim_Retention_pct": (
                100.0 * trimmed_pairs / input_pairs if input_pairs else 0.0
            ),
            "Native_Mapping_pct": float(row["native_mapping_pct"]),
            "Native_Mapping_Unit": row["native_mapping_unit"],
            "Duplicate_Pair_Rate_pct": (None if row.get("protocol") in DD_PROTOCOLS else
                100.0 * duplicate_pairs / accepted_pairs if accepted_pairs else 0.0
            ),
            "Dedup_Policy": row["dedup_policy"],
            **{key: row[key] for key in ("cpg_read_observations", "cpg_umi_observations", "cpg_ambiguous_umi_sites", "cpg_fragment_tag_observations", "cpg_ambiguous_fragment_tag_sites") if key in row},
            "PostDedup_Retention_pct": (
                100.0 * postdedup_pairs / accepted_pairs if accepted_pairs else 0.0
            ),
            "Final_Pair_Yield_pct": (
                100.0 * final_pairs / input_pairs if input_pairs else 0.0
            ),
            "High_CpH_Flag_Rate_pct": (None if row["methylation_backend"] == "rastair" else 100.0 * float(row["high_cph_fraction"])),
            "High_CpH_Status": row["high_cph_role"],
            **{key: row[key] for key in ("lambda_cpg_observations", "lambda_false_positive_pct", "pUC19_cpg_observations", "pUC19_conversion_pct", "bam_primary_records") if key in row},
            "Non_CpG_Methylation_pct": non_cpg if math.isfinite(non_cpg) else None,
            **{key: row[key] for key in ("non_cpg_observations", "non_cpg_candidate_pairs", "non_cpg_oriented_pairs", "non_cpg_ambiguous_pairs", "snp_sites") if key in row},
        }
    payload = {
        "id": "dna_pipeline_pair_level_qc",
        "section_name": "Alopex pair-level QC",
        "description": (
            "Read-pair retention funnel plus backend-native mapping QC. BISCUIT native "
            "mapping counts mapped MAPQ>=40 records among all post-dedup non-secondary "
            "records, including supplementary alignments. Bismark native mapping is "
            "unique concordant read pairs. These mapping percentages use declared units "
            "and must not be treated as the same numerator definition. TAPS uses proper primary pairs "
            "with at least one MAPQ>=20 non-QC-failed mate; duplicate flags are excluded only during calling. "
            "TAPS Non-CpG is uncorrected CHG/CHH conversion in host pairs with unambiguous CpG-based orientation; "
            "SNPs/errors may contribute and unorientable pairs are excluded. "
            "TAPS high-CpH filtering is not applicable; cDNA is not excluded. Lambda assumes unmethylated "
            "DNA (CpG false positives); pUC19 assumes CpG-methylated DNA (conversion); missing coverage is not assessed."
        ),
        "plot_type": "table",
        "pconfig": {
            "id": "dna_pipeline_pair_level_qc_table",
            "title": "Canonical pair-level QC",
            "col1_header": "Cell",
        },
        "data": data,
    }
    atomic_write_json(out_json, payload)


def _write_cutadapt_multiqc(rows: list[dict[str, object]], out_json: Path) -> None:
    data: dict[str, dict[str, object]] = {}
    for row in rows:
        if row.get("backend_qc_status") != "PASS":
            continue
        input_pairs = int(row["cutadapt_input_pairs"])
        trimmed_pairs = int(row["trimmed_pairs"])
        data[str(row["sample_id"])] = {
            "Input_Pairs": input_pairs,
            "Trimmed_Pairs": trimmed_pairs,
            "Trim_Retention_pct": (
                100.0 * trimmed_pairs / input_pairs if input_pairs else 0.0
            ),
            "R1_Adapter_pct": float(row["r1_adapter_pct"]),
            "R2_Adapter_pct": float(row["r2_adapter_pct"]),
        }
    payload = {
        "id": "dna_pipeline_cutadapt_qc",
        "section_name": "Alopex Cutadapt R1/R2 QC",
        "description": (
            "Lightweight trimming QC parsed from the production Cutadapt JSON; "
            "no FASTQ is rescanned for presentation."
        ),
        "plot_type": "table",
        "pconfig": {
            "id": "dna_pipeline_cutadapt_qc_table",
            "title": "Cutadapt R1 / R2 QC",
            "col1_header": "Cell",
        },
        "data": data,
    }
    atomic_write_json(out_json, payload)


@dataclass(frozen=True)
class FinalManifestOptions:
    """Retain validated summary options from one read of the project configuration."""

    backend: str
    cpg_coordinate_base: int
    generate_snp: bool
    keep_final_bam: bool


@dataclass(frozen=True)
class CellMetricJob:
    """Pass a cell's identity, paths, and options to its summary worker as serializable data."""

    cell_id: str
    protocol: str
    dna_reads: str
    paths: CellOutputPaths
    public_paths: CellOutputPaths
    options: FinalManifestOptions
    bismark_version: str
    mates: tuple[str, str]


@dataclass(frozen=True)
class NativeCellMetrics:
    """Keep native metric definitions and join the shared summary using separate read-pair counts."""

    accepted_pairs: int
    rejected_pairs: int
    duplicate_pairs: int
    postdedup_pairs: int
    fields: dict[str, object]

    def manifest_fields(self) -> dict[str, object]:
        """Expand the pair funnel and native metrics while preserving read and UMI units."""
        return {**self.fields, "backend_accepted_pairs": self.accepted_pairs,
                "backend_rejected_pairs": self.rejected_pairs,
                "duplicate_pairs": self.duplicate_pairs, "postdedup_pairs": self.postdedup_pairs}


def write_final_sample_manifest(
    initial_cell_manifest: str,
    intermediate_dir: str,
    staged_results_dir: str,
    out_tsv: str,
    *,
    options: Mapping[str, object],
    published_results_dir: str | None = None,
    bismark: str | None = None,
    pair_qc_multiqc_json: str | None = None,
    cutadapt_qc_multiqc_json: str | None = None,
    workers: int = 1,
) -> None:
    """Join committed demux identities with enabled per-cell artifacts into the final manifest.

    Orchestrate five stages that parse options, plan expected routes, merge committed generations,
    calculate per-cell metrics, and sort and write the results. Stages exchange data through explicit arguments.
    """
    intermediate = Path(intermediate_dir)
    demux_state = intermediate / "demux" / "state"
    results = Path(staged_results_dir)
    published_results = Path(published_results_dir) if published_results_dir else results
    opts = _parse_final_options(options)
    layout = ProjectLayout(intermediate, results, opts.backend)
    published_layout = ProjectLayout(intermediate, published_results, opts.backend)
    output = Path(out_tsv)

    initial_cells = read_cell_identity_manifest(initial_cell_manifest)
    cells: dict[str, dict[str, object]] = {
        cell_id: dict(row) for cell_id, row in initial_cells.items()
    }


    expected_runs = _plan_expected_runs(cells, demux_state)
    cell_mates = _merge_committed_generations(
        demux_state,
        initial_cell_manifest,
        cells,
        expected_runs,
        results,
    )
    _require_declared_routes(cells)
    _apply_cell_metrics(
        cells,
        cell_mates=cell_mates,
        layout=layout,
        published_layout=published_layout,
        options=opts,
        bismark=bismark,
        workers=workers,
    )
    _emit_final_tsv(cells, output, pair_qc_multiqc_json, cutadapt_qc_multiqc_json)


def _parse_final_options(options: Mapping[str, object]) -> FinalManifestOptions:

    backend = str(options.get("methylation_backend", "")).strip().lower()
    if backend not in {"biscuit", "bismark", "rastair"}:
        raise ValueError("methylation_backend must be biscuit, bismark or rastair")
    option_fields = {
        "generate_snp",
        "keep_final_bam",

        "methylation_backend",
        "cpg_coordinate_base",
    }
    if set(options) != option_fields:
        missing = sorted(option_fields - set(options))
        extra = sorted(set(options) - option_fields)
        details = []
        if missing:
            details.append("missing=" + ",".join(missing))
        if extra:
            details.append("unsupported=" + ",".join(extra))
        raise ValueError("Final manifest options do not match the current contract: " + "; ".join(details))
    active_options = dict(options)
    for key, value in active_options.items():
        if key in {"methylation_backend", "cpg_coordinate_base"}:
            continue
        if not isinstance(value, bool):
            raise ValueError(f"Final manifest option {key} must be a boolean")
    cpg_representation(active_options["cpg_coordinate_base"])
    return FinalManifestOptions(
        backend=backend, cpg_coordinate_base=active_options["cpg_coordinate_base"],
        generate_snp=active_options["generate_snp"], keep_final_bam=active_options["keep_final_bam"],
    )


def _plan_expected_runs(
    cells: dict[str, dict[str, object]],
    demux_state: Path,
) -> dict[str, dict[str, str]]:


    expected_runs: dict[str, dict[str, str]] = {}
    for record in cells.values():
        project_id = str(record.get("project_sample_id", "") or "").strip()
        protocol = str(record.get("protocol", "") or "").strip()
        dna_raw_sample = str(record.get("dna_raw_sample", "") or "").strip()
        routes = []
        if dna_raw_sample:
            routes.append((project_id, default_dna_route(protocol), dna_raw_sample))
        for run_id, route_id, raw_sample in routes:
            expected = {
                "project_sample_id": project_id,
                "route_id": route_id,
                "raw_sample": raw_sample,
                "protocol": protocol,
            }
            if expected_runs.setdefault(run_id, expected) != expected:
                raise ValueError(f"Demux run_id={run_id!r} has conflicting project sample routes")
    missing_run_files = []
    for run_id in sorted(expected_runs):
        for name in ("manifest.tsv", "completion.json"):
            path = demux_state / run_id / name
            if not path.is_file():
                missing_run_files.append(path)
    if missing_run_files:
        raise FileNotFoundError(
            "Current run is missing committed demux route file(s): "
            + ", ".join(str(path) for path in missing_run_files)
        )
    return expected_runs


def _require_declared_routes(cells: dict[str, dict[str, object]]) -> None:
    for cell_id, record in cells.items():
        protocol = str(record.get("protocol", "") or "").strip()
        if str(record.get("dna_raw_sample", "") or "").strip():
            expected_route = default_dna_route(protocol)
            if record.get("dna_route_id") != expected_route:
                raise ValueError(
                    f"Cell {cell_id!r} declares dna_raw_sample but has no matching committed "
                    f"demux route {expected_route!r}"
                )


def _stage_demux_evidence(results: Path, run_id: str, committed: Mapping) -> None:
    """Keep the report and sparse recovery list available after FASTQ and state reclamation."""
    folder = Path("QC_Results/demux") / run_id
    _check_result_directories(results, folder / "report.json", label="demux evidence")
    names = ("report.json.ambiguities.jsonl.gz", "report.json")
    identities = [committed[key] for key in ("ambiguities", "report")]
    sources = [Path(record["path"]) for record in identities]
    outputs = [results / folder / name for name in names]
    with staged_native_outputs(sources, outputs) as candidates:
        for source, candidate, identity in zip(sources, candidates, identities, strict=True):
            shutil.copyfile(source, candidate)
            if candidate.stat().st_size != identity["size_bytes"] or sha256_file(candidate) != identity["sha256"]:
                raise ValueError(f"Demux evidence changed after completion for {run_id}: {source}")


def _merge_committed_generations(
    demux_state: Path,
    initial_cell_manifest: str,
    cells: dict[str, dict[str, object]],
    expected_runs: dict[str, dict[str, str]],
    results: Path,
) -> dict[str, tuple[str, str]]:
    cell_mates = {}
    for run_id, expected_run in sorted(expected_runs.items()):
        manifest = demux_state / run_id / "manifest.tsv"
        completion = demux_state / run_id / "completion.json"

        committed = read_demux_generation(
            completion,
            expected_manifest_path=manifest,
            expected_cell_manifest_path=(demux_state.parent / "calling" / run_id / "cell_manifest.tsv")
            if expected_run["protocol"] in DD_PROTOCOLS else initial_cell_manifest,
        )
        if expected_run["protocol"] in DD_PROTOCOLS:
            local_cells = read_cell_identity_manifest(committed["_cell_manifest_path"])
            expected_cells = {cell_id: {key: str(row[key]) for key in INITIAL_CELL_MANIFEST_FIELDS}
                              for cell_id, row in cells.items()
                              if row["project_sample_id"] == expected_run["project_sample_id"]}
            if local_cells != expected_cells:
                raise ValueError(f"Droplet library identity differs from project cell manifest: {run_id!r}")
        if committed.get("run_id") != run_id:
            raise ValueError(
                f"Demux completion {completion} declares run_id={committed.get('run_id')!r}; "
                f"expected {run_id!r}"
            )
        _stage_demux_evidence(results, run_id, committed)
        for demux in committed["_rows"]:
            cell_id = str(demux.get("demux_sample", "") or "").strip()
            if not cell_id or cell_id == "__SUMMARY__":
                continue
            if cell_id not in cells:
                raise ValueError(
                    f"Demux manifest {manifest} contains cell {cell_id!r} absent from initial cell manifest"
                )
            record = cells[cell_id]
            project_id = str(demux.get("project_sample_id", "") or "").strip()


            route = canonical_raw_route_id(str(demux.get("route_id", "") or ""))
            raw = str(demux.get("raw_sample", "") or "")
            if (
                project_id != expected_run["project_sample_id"]
                or route != expected_run["route_id"]
                or raw != expected_run["raw_sample"]
            ):
                raise ValueError(
                    f"Demux route {run_id!r} does not match the declared sample route: "
                    f"observed=({project_id!r}, {route!r}, {raw!r}), "
                    f"expected=({expected_run['project_sample_id']!r}, "
                    f"{expected_run['route_id']!r}, {expected_run['raw_sample']!r})"
                )
            if str(demux.get("downstream_dna", "")).strip().lower() == "true":
                if record.get("dna_route_id"):
                    raise ValueError(f"Cell {cell_id!r} has more than one downstream-DNA demux route")
                if demux["dna_status"] == "Pass":
                    cell_mates[cell_id] = (demux["dna_r1"], demux["dna_r2"])
                record.update({
                    "dna_route_id": route,
                    "dna_raw_sample": raw,
                    "dna_reads": demux.get("dna_reads", "0"),
                    "dna_status": demux.get("dna_status", ""),
                    "dna_input_read_pairs": demux.get("input_read_pairs", "0"),
                    "dna_matched_read_pairs": demux.get("matched_reads", "0"),
                    "dna_unassigned_rate": demux.get("unassigned_rate", ""),
                    "high_cph_role": demux.get("high_cph_role", ""),
                })
    return cell_mates


def _taps_cell_metrics(
    cell_id: str, paths: Mapping[str, Path], cutadapt: Mapping[str, object],
) -> NativeCellMetrics:
    qc = json.loads(paths["rastair_qc"].read_text())
    if qc["sample"] != cell_id or qc["backend"] != "rastair":
        raise ValueError("TAPS QC identity disagrees with the active cell")
    bam_counts = ("bam_records", "bam_primary_records", "bam_secondary_records", "bam_supplementary_records",
                  "bam_duplicate_records", "bam_unmapped_records")
    controls = {"lambda": "lambda_false_positive_pct", "pUC19": "pUC19_conversion_pct"}
    control_counts = tuple(f"{name}_cpg_{unit}" for name in controls for unit in ("mod", "observations", "sites"))
    for key in (*bam_counts, *control_counts, "native_cpg_rows", "canonical_cpg_rows", "zero_observation_rows",
                "excluded_variant_or_denovo_rows", "trimmed_pairs", "backend_accepted_pairs", "backend_rejected_pairs",
                "duplicate_pairs", "postdedup_pairs", "unmapped_pairs", "discordant_pairs", "quality_rejected_pairs",
                "non_cpg_chg_mod", "non_cpg_chg_unmod", "non_cpg_chh_mod", "non_cpg_chh_unmod",
                "non_cpg_observations", "non_cpg_candidate_pairs", "non_cpg_oriented_pairs",
                "non_cpg_ambiguous_pairs", "snp_sites"):
        if type(qc.get(key)) is not int or qc[key] < 0:
            raise ValueError(f"TAPS QC requires a nonnegative integer: {key}")
    if qc["trimmed_pairs"] != cutadapt["trimmed_pairs"] or qc["bam_primary_records"] != 2 * qc["trimmed_pairs"]:
        raise ValueError("TAPS BAM and Cutadapt pair counts disagree")
    accepted, rejected, duplicates, postdedup = (qc[k] for k in (
        "backend_accepted_pairs", "backend_rejected_pairs", "duplicate_pairs", "postdedup_pairs"))
    if accepted + rejected != qc["trimmed_pairs"] or postdedup + duplicates != accepted:
        raise ValueError("TAPS pair funnel does not close")
    if sum(qc[k] for k in ("unmapped_pairs", "discordant_pairs", "quality_rejected_pairs")) != rejected:
        raise ValueError("TAPS rejection categories do not close")
    # Secondary and supplementary categories may overlap. Each retained pair has at least one nonduplicate alignment.
    nonprimary = qc["bam_records"] - qc["bam_primary_records"]
    secondary, supplementary = qc["bam_secondary_records"], qc["bam_supplementary_records"]
    # Accepted and discordant pairs have at least one mapped mate. Both mates are mapped for quality-rejected pairs.
    both_unmapped = 2 * qc["unmapped_pairs"]
    max_unmapped = both_unmapped + accepted + qc["discordant_pairs"] + nonprimary
    if (not max(secondary, supplementary) <= nonprimary <= secondary + supplementary
            or not duplicates <= qc["bam_duplicate_records"] <= qc["bam_records"] - postdedup
            or not both_unmapped <= qc["bam_unmapped_records"] <= max_unmapped):
        raise ValueError("TAPS BAM record counts disagree with alignment flags or pair counts")
    if (qc["canonical_cpg_rows"] + qc["excluded_variant_or_denovo_rows"] + qc["zero_observation_rows"]
            != qc["native_cpg_rows"] or sum(qc[f"{name}_cpg_sites"] for name in controls) > qc["canonical_cpg_rows"]
            or (qc["canonical_cpg_rows"] > 0 and postdedup == 0)):
        raise ValueError("TAPS native, canonical and control CpG site counts disagree")
    for name, rate_key in controls.items():
        modified, observations, sites = (qc[f"{name}_cpg_{unit}"] for unit in ("mod", "observations", "sites"))
        if modified > observations or sites > observations or bool(sites) != bool(observations):
            raise ValueError(f"TAPS {name} CpG counts disagree")
        if rate_key not in qc:
            raise ValueError(f"TAPS QC is missing {rate_key}")
        rate = qc[rate_key]
        if observations:
            if type(rate) not in (int, float) or rate != 100.0 * modified / observations:
                raise ValueError(f"TAPS {rate_key} disagrees with CpG counts")
        elif rate is not None:
            raise ValueError(f"TAPS {rate_key} must be null without CpG observations")
    non_cpg = {k: v for k, v in qc.items() if k.startswith("non_cpg_")}
    if non_cpg.get("non_cpg_metric_source") != "taps_oriented_host_chg_chh_conversion":
        raise ValueError("TAPS non-CpG QC source is invalid")
    modified = sum(qc[f"non_cpg_{context}_mod"] for context in ("chg", "chh"))
    total = modified + sum(qc[f"non_cpg_{context}_unmod"] for context in ("chg", "chh"))
    if (total != qc["non_cpg_observations"]
            or (total > 0 and qc["non_cpg_oriented_pairs"] == 0)
            or qc["non_cpg_oriented_pairs"] + qc["non_cpg_ambiguous_pairs"] != qc["non_cpg_candidate_pairs"]
            or not 0 <= qc["non_cpg_candidate_pairs"] <= postdedup):
        raise ValueError("TAPS non-CpG accounting does not close")
    rate = qc["non_cpg_methylation_pct"]
    if total:
        valid_rate = type(rate) in (int, float) and rate == 100.0 * modified / total
    else:
        valid_rate = type(rate) is float and math.isnan(rate)
    if not valid_rate:
        raise ValueError("TAPS non-CpG percentage disagrees with counts")
    return NativeCellMetrics(accepted, rejected, duplicates, postdedup, {
        **{k: qc[k] for k in (*bam_counts, *control_counts, *controls.values())},
        "snp_sites": qc["snp_sites"], "methylation_signal": "5mC+5hmC",
        "mapping_policy": "bwa_rastair_eligible_pairs", "native_mapping_policy": "bwa_proper_primary_any_mate_mapq20",
        "native_mapping_unit": "read_pairs", "native_mapping_pct": 100.0 * accepted / qc["trimmed_pairs"] if qc["trimmed_pairs"] else 0.0,
        "both_primary_mapped_pairs": accepted, "one_primary_mapped_pairs": 0,
        "unmapped_pairs": qc["unmapped_pairs"], "ambiguous_pairs": "", "no_primary_pairs": "",
        "discordant_pairs": qc["discordant_pairs"], "quality_rejected_pairs": qc["quality_rejected_pairs"],
        "final_retained_pairs": postdedup,
        "dedup_policy": "samtools_markdup_flag_exclude_in_rastair", "pair_qc_metric_unit": "read_pairs",
        "high_cph_assessed_pairs": 0, "high_cph_flagged_pairs": 0, "high_cph_removed_pairs": 0,
        "high_cph_fraction": "nan", "high_cph_role": "not_applicable", **non_cpg,
    })


def _biscuit_cell_metrics(
    cell_id: str, paths: Mapping[str, Path], trimmed_pairs: int,
) -> NativeCellMetrics:
    if not paths["dupsifter_multiqc"].is_file():
        raise FileNotFoundError(f"Active cell is missing Dupsifter QC: {paths['dupsifter_multiqc']}")
    native, pairs = _read_dupsifter_metrics(paths["dupsifter_multiqc"], cell_id, trimmed_pairs)
    mapping = _read_biscuit_native_mapping(paths["mapq_table"])
    both, single = pairs["both_primary_mapped_pairs"], pairs["one_primary_mapped_pairs"]
    duplicate_single = native["Dup_Forward"] + native["Dup_Reverse"]
    primary_mapped = 2 * (both - native["Dup_Both"]) + single - duplicate_single
    extra_mapped = mapping["optimally_aligned_reads"] + mapping["suboptimally_aligned_reads"] - primary_mapped
    extra_unmapped = mapping["unaligned_native_reads"] - 2 * pairs["unmapped_pairs"]
    # Pre-dedup primary totals show how many unmapped mates existed. Removing a duplicated single-end template can remove one of them.
    mates = native["Primary_Reads"] - 2 * (both + pairs["unmapped_pairs"]) - single
    min_mates = max(0, mates - duplicate_single)
    max_mates = min(mates, single - duplicate_single)
    if (extra_mapped < 0 or extra_unmapped < min_mates
            or extra_mapped + max(0, extra_unmapped - max_mates) > native["Secondary_Supplementary"]):
        raise ValueError(f"BISCUIT MAPQ counts disagree with Dupsifter for {cell_id!r}: {paths['mapq_table']}")
    counts = [pairs.pop(key) for key in (
        "backend_accepted_pairs", "backend_rejected_pairs", "duplicate_pairs", "postdedup_pairs")]
    return NativeCellMetrics(*counts, {
        **mapping, **pairs, "ambiguous_pairs": "",
        "mapping_policy": "biscuit_any_primary_pair_funnel",
        "dedup_policy": "dupsifter_wgbs_signature_remove_dups",
        "non_cpg_methylation_pct": _parse_cph_methylation_pct(paths["cph_table"]),
        "non_cpg_metric_source": "biscuit_cph_retention_by_read_position",
    })


def _bismark_cell_metrics(
    job: CellMetricJob, paths: Mapping[str, Path], trimmed_pairs: int,
    summary: Mapping[str, object], cutadapt: Mapping[str, object],
) -> NativeCellMetrics:
    metrics = build_metrics(
        sample=job.cell_id, version=job.bismark_version,
        trimmed_mates=_bismark_trimmed_mates(cutadapt, paths["cutadapt_json"]),
        alignment_report=paths["bismark_align_report"], dedup_report=paths["bismark_dedup_report"],
        filter_summary=summary, protocol=job.protocol,
    )
    total_pairs = int(metrics["total_pairs"])
    if total_pairs != trimmed_pairs:
        raise ValueError(
            f"Bismark report disagrees with Cutadapt output for {job.cell_id!r}: "
            f"bismark={total_pairs}, cutadapt={trimmed_pairs}"
        )
    accepted = int(metrics["accepted_pairs"])
    rejected = int(metrics["unmapped_pairs"]) + int(metrics["ambiguous_pairs"])
    if accepted + rejected != trimmed_pairs:
        raise ValueError(f"Bismark pair funnel is inconsistent for {job.cell_id!r}")
    fields = {
        "native_mapping_policy": "bismark_unique_concordant_pairs",
        "native_mapping_unit": "read_pairs",
        "native_mapping_pct": 100.0 * accepted / trimmed_pairs if trimmed_pairs else 0.0,
        "both_primary_mapped_pairs": accepted, "one_primary_mapped_pairs": 0,
        "unmapped_pairs": int(metrics["unmapped_pairs"]), "ambiguous_pairs": int(metrics["ambiguous_pairs"]),
        "no_primary_pairs": "", "mapping_policy": "bismark_unique_concordant",
        "dedup_policy": DD_CONSENSUS[job.protocol].dedup_policy if job.protocol in DD_PROTOCOLS else "bismark_paired_endpoint_orientation",
    }
    if job.protocol in DD_PROTOCOLS:
        tag = DD_CONSENSUS[job.protocol]
        contexts = metrics["umi_qc"]["contexts"]
        cph_m = sum(contexts[k]["methyl"] for k in ("CHG", "CHH"))
        cph_total = cph_m + sum(contexts[k]["unmethyl"] for k in ("CHG", "CHH"))
        fields.update({
            "non_cpg_methylation_pct": 100.0 * cph_m / cph_total if cph_total else float("nan"),
            "non_cpg_metric_source": tag.cph_source,
            "molecule_qc_metric_unit": tag.unit,
            "cpg_read_observations": contexts["CpG"]["read_observations"],
            "tag_source": tag.source,
            tag.count_field: contexts["CpG"]["methyl"] + contexts["CpG"]["unmethyl"],
            tag.ambiguous_field: contexts["CpG"][f"ambiguous_{tag.tag}s"],
        })
    else:
        extraction = parse_bismark_extraction_report(paths["bismark_extract_report"], job.cell_id)
        if extraction.pairs != metrics["final_retained_pairs"]:
            raise ValueError(f"Bismark extraction input disagrees with the retained pairs for {job.cell_id!r}")
        fields.update({
            "non_cpg_methylation_pct": extraction.non_cpg_pct,
            "non_cpg_metric_source": "bismark_extraction_chg_chh",
        })
        if job.options.keep_final_bam:
            if "retained_bam_sha256" not in summary:
                raise ValueError(f"Missing retained BAM hash for {job.cell_id}. Rerun the Bismark filter.")
            fields["retained_bam_sha256"] = summary["retained_bam_sha256"]
    return NativeCellMetrics(accepted, rejected, int(metrics["duplicate_pairs"]),
                             int(metrics["postdedup_pairs"]), fields)


def _filtered_cell_metrics(
    job: CellMetricJob, paths: Mapping[str, Path], trimmed_pairs: int, cutadapt: Mapping[str, object],
) -> NativeCellMetrics:
    if not paths["high_cph_summary"].is_file():
        raise FileNotFoundError(f"Active cell is missing high-CpH summary: {paths['high_cph_summary']}")
    summary = _read_high_cph_summary(paths["high_cph_summary"], job.cell_id, job.options.backend)
    if summary["protocol"] != job.protocol:
        raise ValueError(f"High-CpH summary protocol disagrees with the cell identity: {paths['high_cph_summary']}")
    native = (_biscuit_cell_metrics(job.cell_id, paths, trimmed_pairs) if job.options.backend == "biscuit"
              else _bismark_cell_metrics(job, paths, trimmed_pairs, summary, cutadapt))
    assessed = int(summary["candidate_read_pairs"])
    removed = int(summary["flagged_read_pairs"])
    if assessed + int(summary["excluded_read_pairs"]) > native.postdedup_pairs:
        raise ValueError(f"High-CpH accounting exceeds post-dedup pairs for {job.cell_id!r}")
    native.fields.update({
        "high_cph_assessed_pairs": assessed, "high_cph_flagged_pairs": removed,
        "high_cph_removed_pairs": removed, "final_retained_pairs": native.postdedup_pairs - removed,
        "pair_qc_metric_unit": "read_pairs", "high_cph_fraction": float(summary["high_cph_fraction"]),
    })
    return native


def _metrics_for_cell(job: CellMetricJob) -> tuple[str, dict[str, object]]:
    options = job.options
    artifacts = cell_artifacts(job.paths, job.protocol,
        generate_snp=options.generate_snp or options.backend == "rastair", keep_final_bam=options.keep_final_bam)
    cutadapt_path = artifacts.metrics["cutadapt_json"]
    cutadapt_report = _read_json(cutadapt_path, "Cutadapt report")
    cutadapt = _parse_cutadapt_metrics(cutadapt_path, job.mates, cutadapt_report)
    try:
        demux_pairs = int(job.dna_reads.strip())
    except ValueError as exc:
        raise ValueError(f"Active cell {job.cell_id!r} has invalid dna_reads") from exc
    if cutadapt["cutadapt_input_pairs"] != demux_pairs:
        raise ValueError(
            f"Cutadapt input disagrees with demux DNA pairs for {job.cell_id!r}: "
            f"cutadapt={cutadapt['cutadapt_input_pairs']}, demux={demux_pairs}"
        )
    if options.backend == "rastair":
        native = _taps_cell_metrics(job.cell_id, artifacts.metrics, cutadapt)
    else:
        native = _filtered_cell_metrics(job, artifacts.metrics, int(cutadapt["trimmed_pairs"]), cutadapt_report)
    parsed_inputs = set(artifacts.metrics.values())
    for path in artifacts.final_inputs:
        if path in parsed_inputs:
            continue
        if path in artifacts.retained_bams:
            path = working_bam_path(path)
        if not path.is_file():
            raise FileNotFoundError(f"Active cell is missing a declared result or QC file: {path}")
    project = job.public_paths.result_root.parent
    updates = {**cutadapt, **native.manifest_fields(),
               "methylation_backend": options.backend, "backend_qc_status": "PASS", "analysis_status": "PASS",
               "cpg_path": str(job.public_paths.cpg.relative_to(project)),
               "cpg_representation": cpg_representation(options.cpg_coordinate_base),
               "snp_path": str(job.public_paths.snp.relative_to(project)) if options.generate_snp or options.backend == "rastair" else ""}
    if options.backend == "rastair":
        updates.update({
            "retained_bam_path": str(job.paths.marked_bam.relative_to(project)) if options.keep_final_bam else "",
            "retained_bam_index": str(job.paths.marked_bam_index.relative_to(project)) if options.keep_final_bam else "",
            "retained_bam_role": "taps_all_alignments_marked_duplicates_for_variant_reanalysis" if options.keep_final_bam else "",
        })
    return job.cell_id, updates


def _apply_cell_metrics(
    cells: dict[str, dict[str, object]],
    *,
    cell_mates: Mapping[str, tuple[str, str]],
    layout: ProjectLayout,
    published_layout: ProjectLayout,
    options: FinalManifestOptions,
    bismark: str | None,
    workers: int = 1,
) -> None:
    backend = options.backend
    bismark_version = _bismark_version_text(bismark) if backend == "bismark" else ""
    jobs: list[CellMetricJob] = []
    for cell_id, record in cells.items():
        is_active = str(record.get("dna_status", "")) == "Pass"
        if not is_active:
            record.update(
                {
                    "methylation_backend": backend,
                    "backend_qc_status": "NOT_RUN",
                    "cpg_path": "",
                    "cpg_representation": "",
                    "snp_path": "",
                    "analysis_status": "NOT_ANALYZED",
                }
            )
            continue
        jobs.append(CellMetricJob(
            cell_id=cell_id, protocol=str(record["protocol"]).strip(), mates=cell_mates[cell_id],
            dna_reads=str(record.get("dna_reads", "")), paths=layout.cell(cell_id),
            public_paths=published_layout.cell(cell_id), options=options, bismark_version=bismark_version,
        ))
    if not jobs:
        return
    workers = min(effective_cpu_count(workers), 8, len(jobs))
    if workers == 1:
        for job in jobs:
            cell_id, updates = _metrics_for_cell(job)
            cells[cell_id].update(updates)
        return
    try:
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor
        from concurrent.futures.process import BrokenProcessPool

        pool_context = multiprocessing.get_context("fork")
        pool = ProcessPoolExecutor(max_workers=workers, mp_context=pool_context)
    except (OSError, ValueError) as exc:
        print(f"WARNING: metric worker pool unavailable ({exc}); falling back to sequential",
              file=sys.stderr)
        pending = [_metrics_for_cell(job) for job in jobs]
    else:
        try:
            with pool:
                pending = list(pool.map(_metrics_for_cell, jobs, chunksize=max(1, min(16, len(jobs) // workers))))
        except BrokenProcessPool as exc:
            print(f"WARNING: metric worker pool unavailable ({exc}); falling back to sequential",
                  file=sys.stderr)
            pending = [_metrics_for_cell(job) for job in jobs]
    for cell_id, updates in pending:
        cells[cell_id].update(updates)


def _emit_final_tsv(
    cells: dict[str, dict[str, object]],
    output: Path,
    pair_qc_multiqc_json: str | None,
    cutadapt_qc_multiqc_json: str | None,
) -> None:
    preferred = [
        "sample_id", "project_sample_id", "species", "protocol", "plate_id", "cell_order",
        "dna_barcode", "dna_raw_sample", "rna_sample",
        "dna_route_id", "dna_reads", "dna_status",
        "dna_input_read_pairs",
        "dna_matched_read_pairs", "dna_unassigned_rate",


        "analysis_status",
        "cutadapt_input_pairs", "trimmed_pairs", "both_primary_mapped_pairs",
        "one_primary_mapped_pairs", "backend_accepted_pairs", "backend_rejected_pairs",
        "unmapped_pairs", "ambiguous_pairs", "no_primary_pairs", "duplicate_pairs",
        "postdedup_pairs", "high_cph_assessed_pairs", "high_cph_flagged_pairs",
        "high_cph_removed_pairs", "final_retained_pairs",
        "mapping_policy", "native_mapping_policy", "native_mapping_unit",
        "native_mapping_pct", "dedup_policy", "pair_qc_metric_unit",
        "r1_adapter_pct", "r2_adapter_pct", "non_cpg_methylation_pct",
        "non_cpg_metric_source", "high_cph_fraction",
        "high_cph_role", "methylation_backend", "backend_qc_status",
        "cpg_path", "cpg_representation", "snp_path",
        "notes",
    ]
    rows = list(cells.values())
    extra = sorted({key for row in rows for key in row} - set(preferred))
    fields = preferred + extra

    def cell_sort_key(item: Mapping[str, object]) -> tuple[object, ...]:
        raw_order = str(item.get("cell_order", "") or "").strip()
        return (
            str(item.get("project_sample_id", "")),
            _cell_order_key(raw_order),
            str(item.get("plate_id", "")),
            str(item.get("sample_id", "")),
        )

    sorted_rows = sorted(rows, key=cell_sort_key)
    if pair_qc_multiqc_json is not None:
        _write_pair_level_multiqc(sorted_rows, Path(pair_qc_multiqc_json))
    if cutadapt_qc_multiqc_json is not None:
        _write_cutadapt_multiqc(sorted_rows, Path(cutadapt_qc_multiqc_json))

    write_tsv_atomic(output, sorted_rows, fields)


def should_skip_biscuit_dup_report(report_path: str) -> str | None:
    """Explain why a BISCUIT duplicate report is unsuitable for MultiQC, or return None if it can be included."""
    path = Path(report_path)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        return f"unreadable file: {exc}"

    required_patterns = {
        "total_reads": r"Number of reads:\s+(\d+)",
        "q40_reads": r"Number of q40-reads:\s+(\d+)",
    }
    values = {}
    for key, pattern in required_patterns.items():
        match = re.search(pattern, text, re.MULTILINE)
        if match is None:
            return f"missing required field for MultiQC biscuit parser: {key}"
        values[key] = int(match.group(1))

    reasons = []
    if values["total_reads"] == 0:
        reasons.append("Number of reads == 0")
    if values["q40_reads"] == 0:
        reasons.append("Number of q40-reads == 0")
    if reasons:
        return ", ".join(reasons)
    return None


def _is_multiqc_source_candidate(path: Path) -> bool:
    name = path.name

    if not path.is_file():
        return False


    large_suffixes = (
        ".fastq.gz", ".fq.gz", ".bam", ".bai", ".cram", ".crai",
        ".vcf.gz", ".vcf.gz.tbi", ".bed.gz", ".bed.gz.tbi",
        ".tsv.zst", ".zst",
    )
    if name.endswith(large_suffixes):
        return False


    if name.endswith("_mqc.json"):
        return True
    if name.endswith(".cutadapt.json"):
        return True
    if name.endswith("_dup_report.txt"):
        return True


    if name.endswith(
        (
            "_PE_report.txt",
            ".deduplication_report.txt",
            "_splitting_report.txt",
            "M-bias.txt",
        )
    ):
        return True


    parts = path.parts
    # Cell IDs may contain dots. Keep internal dots when removing compound report suffixes.
    if tuple(parts[-4:-2]) == ("biscuit", "qc") and path.suffix in {
        ".txt", ".json", ".tsv", ".csv"
    }:
        return True

    return False


def _iter_explicit_multiqc_files(inputs: Iterable[str | Path]) -> Iterable[Path]:
    for raw in inputs:
        source = Path(raw).expanduser()
        if not source.exists():
            raise FileNotFoundError(f"Declared MultiQC source is missing: {source}")
        if not source.is_file():
            raise ValueError(f"Declared MultiQC source is not a file: {source}")
        yield source


def prefetch_multiqc_native_libraries(prefix: Path) -> tuple[int, int]:
    """Prefetch bounded ranges of the current MultiQC interpreter and Polars image to reduce cold-page waits on Lustre.

    Leave environment and library selection to the native process. Warn on prefetch failure and use the native MultiQC exit code.
    """
    seen: set[tuple[int, int]] = set()
    files, read_bytes = 0, 0
    for pattern in (
        "lib/python*/site-packages/_polars_runtime_*/*.so",
        "lib/python*/site-packages/polars/*.so",
        "lib/libpython*.so*",
        "lib/libpython*.dylib",
        # Interpreter startup can stall before loading Polars. Read the interpreter last to keep its pages warm until exec.
        "bin/python",
    ):
        for library in sorted(prefix.glob(pattern)):
            try:
                identity = library.stat()
                if not stat.S_ISREG(identity.st_mode):
                    continue
                key = (identity.st_dev, identity.st_ino)
                if key in seen:
                    continue
                seen.add(key)
                with library.open("rb") as handle:
                    while block := handle.read(8 * 1024 * 1024):
                        read_bytes += len(block)
                files += 1
            except OSError as exc:
                logger.warning("Could not prefetch a MultiQC library. MultiQC will still check its environment: %s: %s", library, exc)
    return files, read_bytes


def run_multiqc_report(file_list: Path, config_file: Path, output_dir: Path, comment: str) -> int:
    """Run MultiQC in a separate backend process with native defaults and explicit pipeline configuration only."""
    import multiqc
    from multiqc.core.update_config import ClConfig

    sources = json.loads(file_list.read_text(encoding="utf-8"))
    if (not isinstance(sources, list) or not sources
            or any(not isinstance(path, str) or not path for path in sources)):
        raise ValueError("MultiQC source list must be a nonempty JSON array of paths")

    # The native CLI implicitly loads and recursively merges user renaming, filtering, and custom_data settings.
    # Isolate that configuration entry point while preserving HOME, installed files, and native parsing and exit behavior.
    find_user_files = multiqc.config.find_user_files
    multiqc.config.find_user_files = lambda: None
    try:
        result = multiqc.run(
            # The line-oriented list cannot represent newline characters, and positional inputs are subject to globbing.
            # Preserve literal characters in JSON and escape each entry before native discovery to exclude same-name decoys.
            *(glob.escape(path) for path in sources),
            cfg=ClConfig(
                config_files=[config_file.resolve(strict=True)],
                output_dir=output_dir, filename="multiqc_report.html",
                force=True, report_comment=comment, no_version_check=True,
            ),
            interactive=False,
        )
        # MultiQC may return 0 if other modules succeed, even after a BISCUIT exception.
        # Require the BISCUIT module only when the report received a nonempty MAPQ distribution.
        if (result.sys_exit_code == 0 and any(path.endswith("_mapq_table.txt") for path in sources)
                and "biscuit" not in multiqc.list_modules()):
            raise RuntimeError("MultiQC did not render the declared BISCUIT MAPQ data")
        return result.sys_exit_code
    finally:
        multiqc.config.find_user_files = find_user_files


def write_multiqc_file_list(
    inputs: Iterable[str | Path],
    out_list: str,
) -> tuple[int, list[str]]:
    """Write the sole JSON source list consumed by the report, preserving literal paths and the complete DAG dependencies."""
    unique_sources: dict[str, Path] = {}
    skipped: list[str] = []
    for candidate in _iter_explicit_multiqc_files(inputs):
        if not _is_multiqc_source_candidate(candidate):
            continue
        source = candidate.resolve(strict=True)
        if source.name.endswith("_dup_report.txt"):
            reason = should_skip_biscuit_dup_report(str(source))
            if reason is not None:
                skipped.append(f"{source}\t{reason}")
                continue
        unique_sources[str(source)] = source

    if not unique_sources:
        raise ValueError(
            "The explicit MultiQC source set is empty; refusing to publish an empty report"
        )

    file_list = Path(out_list)
    atomic_write_bytes(file_list, canonical_json_bytes(sorted(unique_sources)) + b"\n")

    logger.info(
        "Prepared explicit MultiQC file list with %d sources; skipped %d dup reports",
        len(unique_sources),
        len(skipped),
    )
    return len(unique_sources), skipped


def select_multiqc_samples(samples: Iterable[str]) -> list[str]:
    """Select at most 1,000 cells by SHA-256 of cell ID, independently of input order and Python's random seed."""
    ranked = sorted(set(samples), key=lambda sample: (hashlib.sha256(sample.encode("utf-8")).digest(), sample))
    return sorted(ranked[:MULTIQC_MAX_CELLS])


def _check_multiqc_native_reports(paths: Sequence[Path], selected_mates: Mapping[str, tuple[str, str]],
                                  protocol: str) -> dict[str, dict[str, tuple[int, int] | int]]:
    """Validate selected cell reports and return per-context read observations for M-bias reconciliation."""
    suffixes = ("_PE_report.txt", ".deduplication_report.txt", "_splitting_report.txt")
    native = {}
    read_counts = {}
    for path in paths:
        if path.name.endswith(DD_CONSENSUS_QC_SUFFIX):
            sample = path.name.removesuffix(DD_CONSENSUS_QC_SUFFIX)
            if protocol not in DD_PROTOCOLS or sample not in selected_mates or sample in read_counts:
                raise ValueError(f"Unexpected Droplet consensus table for {protocol}: {path}")
            contexts = read_droplet_umi_qc(path, sample, protocol)["contexts"]
            read_counts[sample] = {key: value["read_observations"] for key, value in contexts.items()}
        elif path.name.endswith(suffixes):
            if path.name in native and native[path.name] != path:
                raise ValueError(f"Duplicate Bismark report for MultiQC: {path}")
            native[path.name] = path
    pair_rows = {}
    if any(name.endswith("_splitting_report.txt") for name in native):
        pair_tables = [p for p in paths if p.name == "pair_level_qc_mqc.json"]
        if len(pair_tables) != 1:
            raise ValueError("Bismark extraction reports need the final pair-level QC table")
        pair_rows = _read_json(pair_tables[0], "pair-level QC")["data"]
    for path in paths:
        if not path.name.endswith(".cutadapt.json"):
            continue
        sample = path.name.removesuffix(".cutadapt.json")
        if sample not in selected_mates:
            raise ValueError(f"Unexpected Cutadapt report outside the selected cells: {path}")
        report = _read_json(path, "Cutadapt report")
        metrics = _parse_cutadapt_metrics(path, selected_mates[sample], report)
        alignment = native.pop(sample + "_PE_report.txt", None)
        if alignment is None:
            continue
        dedup = native.pop(sample + ".deduplication_report.txt", None)
        extract = native.pop(sample + "_splitting_report.txt", None)
        if protocol in DD_PROTOCOLS and (dedup or extract):
            raise ValueError(f"Unexpected plate Bismark report for {protocol}: {sample}")
        aligned, _ = _bismark_pair_reports(alignment, dedup, sample, _bismark_trimmed_mates(report, path))
        if aligned["total"] != metrics["trimmed_pairs"]:
            raise ValueError(f"Bismark alignment input disagrees with Cutadapt: {alignment}")
        if extract:
            extraction = parse_bismark_extraction_report(extract, sample)
            pct = extraction.non_cpg_pct
            row = pair_rows.get(sample, {})
            if (type(row.get("Final_Retained_Pairs")) is not int or row["Final_Retained_Pairs"] != extraction.pairs
                    or isinstance(row.get("Non_CpG_Methylation_pct"), bool)
                    or "Non_CpG_Methylation_pct" not in row
                    or row["Non_CpG_Methylation_pct"] != (pct if math.isfinite(pct) else None)):
                raise ValueError(f"Bismark extraction disagrees with final pair-level QC: {extract}")
            read_counts[sample] = extraction.counts
    if native:
        raise ValueError(f"Bismark reports lack a matching Cutadapt or alignment report: {list(native)}")
    return read_counts


def _multiqc_mbias_source(path: Path, out_dir: Path, protocol: str,
                          expected: Mapping[str, tuple[int, int] | int]) -> Path:
    """Validate per-cycle counts for both ends and preserve a separate MultiQC column for missing percentages."""
    text = path.read_text(encoding="utf-8")
    blocks = text.strip("\n").split("\n\n")
    droplet = protocol in DD_PROTOCOLS
    if droplet and not blocks.pop(0).startswith(f"Alopex {protocol} read-level M-bias;"):
        raise ValueError(f"Wrong Droplet M-bias protocol in {path}")
    totals = {context: [0, 0] for context in expected}
    sections = set()
    mate_lengths = {}
    for block in blocks:
        lines = block.splitlines()
        header = re.fullmatch(r"(CpG|CHG|CHH) context \((R[12])\)", lines[0]) if lines else None
        if not header or header.groups() in sections or len(lines) < 3 or not lines[2].startswith("position\t"):
            raise ValueError(f"Invalid or repeated M-bias section in {path}")
        sections.add(header.groups())
        total = totals[header[1]]
        previous = 0
        for line in lines[3:]:
            try:
                pos, methyl, unmethyl, percentage, coverage = line.split("\t")
                cycle, m, u, n = map(_native_count, (pos, methyl, unmethyl, coverage))
            except ValueError as exc:
                raise ValueError(f"Invalid M-bias data in {path}: {line!r}") from exc
            # Droplet writes only observed cycles. Bismark writes the full 1-based series with blank percentages for zero coverage.
            if cycle <= previous or (not droplet and cycle != previous + 1):
                raise ValueError(f"Invalid M-bias cycle in {path}: {line!r}")
            display = format(100.0 * m / n, ".8f" if droplet else ".2f") if n else ""
            if m + u != n or (droplet and not n) or percentage != display:
                raise ValueError(f"M-bias percentage or coverage disagrees with its counts in {path}: {line!r}")
            previous = cycle
            total[0] += m
            total[1] += u
        if not droplet and mate_lengths.setdefault(header[2], previous) != previous:
            raise ValueError(f"M-bias contexts have different cycle ranges for {header[2]} in {path}")
    observed = {context: sum(values) if droplet else tuple(values) for context, values in totals.items()}
    if len(sections) != 6 or observed != expected:
        raise ValueError(f"M-bias read observations disagree with the cell report: {path}")
    # MultiQC's whitespace splitting could mistake final-column coverage 0 for 0% methylation. Encode explicit NaN as null in the plot.
    projection = re.sub(r"\t\t(0+)$", r"\tnan\t\1", text, flags=re.MULTILINE)
    if projection != text:
        path = out_dir / "mbias" / path.name
        atomic_write_bytes(path, projection.encode("utf-8"))
    return path


def prepare_sampled_multiqc_sources(
    inputs: Iterable[str | Path], selected_mates: Mapping[str, tuple[str, str]], total_cells: int,
    out_dir: Path, *, protocol: str,
) -> tuple[list[str], str]:
    """Align displayed subsets and Bismark report suffixes. Use the already selected source set and leave the source files intact."""
    selected = selected_mates.keys()
    sampled = total_cells > len(selected)
    paths = [Path(raw) for raw in inputs]
    read_counts = _check_multiqc_native_reports(paths, selected_mates, protocol)
    out_dir.mkdir(parents=True, exist_ok=True)
    report_config = {
        "fn_clean_trim": [],
        # Cutadapt can mistake a hyphen anywhere in a path for stdin and fall back to a shared scratch basename.
        # Use the pipeline's cell report names explicitly and remove only trailing artifact suffixes for each module.
        # MultiQC's default substring trimming can also break the association between valid cell IDs and custom tables.
        # BISCUIT applies repeated name cleaning. Start with the original report name each time so suffixes inside IDs remain intact.
        "use_filename_as_sample_name": ["cutadapt", "biscuit"],
        "section_comments": {"biscuit-mapping-overview":
            "BISCUIT counts each post-dedup alignment record with SAM flag 0x100 clear. "
            "This includes supplementary alignments. The denominator includes unmapped records."},
        "fn_clean_exts": [{
            "type": "regex", "module": "bismark",
            "pattern": r"(?:_PE_report|_splitting_report|\.deduplication_report|\.M-bias)\.txt$",
        }, {
            "type": "regex", "module": "cutadapt", "pattern": r"\.cutadapt\.json$",
        }, {
            "type": "regex", "module": "biscuit",
            "pattern": r"_(?:" + "|".join(map(re.escape, MULTIQC_BISCUIT_SOURCE_SUFFIXES)) + r")$",
        }],
    }
    if policy := DD_CONSENSUS.get(protocol):
        # Override the display text without modifying the validated consensus receipts.
        report_config["custom_data"] = {f"alopex_droplet_{policy.tag}_consensus": {
            "description": f"Per-cell consensus at each cytosine uses {policy.source} tags. "
                           "M-bias counts read bases before consensus.",
        }}
    atomic_write_json(out_dir / "multiqc_config.json", report_config)
    sources = []
    for path in paths:
        if path.name.endswith(".M-bias.txt"):
            sample = path.name.removesuffix(".M-bias.txt")
            if sample not in read_counts:
                raise ValueError(f"M-bias lacks the selected cell's extraction or consensus report: {path}")
            path = _multiqc_mbias_source(path, out_dir, protocol, read_counts[sample])
        elif path.name.endswith("_mapq_table.txt"):
            table = path.read_text(encoding="utf-8")
            counts = _biscuit_mapq_counts(path, table)
            total = sum(counts.values())
            if total == 0:
                # Native MultiQC derives rates from record totals. Empty cells remain in the Alopex per-cell table.
                continue
            if total == counts["unmapped"] or "," in table:
                # The native plot divides each MAPQ bin by mapped count and accepts only integers without thousands separators.
                # Keep the bin counts and names in the temporary display table. Scientific analysis uses the complete original table.
                path = out_dir / "biscuit" / "qc" / path.parent.name / path.name
                rows = [f"{key}\t{value}\n" for key, value in counts.items() if value]
                atomic_write_bytes(path, ("BISCUITqc Mapping Quality Table\nMapQ\tCount\n" + "".join(rows)).encode())
        elif sampled and path.name.endswith("_mqc.json") and not path.name.endswith(DD_CONSENSUS_QC_SUFFIX):
            payload = json.loads(path.read_text(encoding="utf-8"))
            data = payload["data"]
            if set(data) - selected:
                payload["data"] = {sample: values for sample, values in data.items() if sample in selected}
                payload["description"] = (
                    str(payload.get("description", ""))
                    + " The cell table shows the sampled cells. The library-level Run summary counts the entire library."
                )
                projected = out_dir / (hashlib.sha256(str(path).encode("utf-8")).hexdigest() + "_mqc.json")
                atomic_write_json(projected, payload)
                path = projected
        sources.append(str(path))
    scope = (
        f"MultiQC per-cell QC covers {len(selected):,} / {total_cells:,} active DNA cells. "
        + ("Above 1,000 active cells, all per-cell modules use the same 1,000 cells selected by SHA256 of cell ID. "
           if sampled else "QC includes every active cell. ")
        + "The library-level demultiplexing summary counts the entire library. "
          "The complete results and final sample manifest retain all cells."
    )
    return sources, scope


def prepare_high_cph_multiqc_sources(
    inputs: Iterable[str | Path], out_json: Path, *, backend: str, protocol: str,
) -> list[str]:
    """Regenerate removed display JSON from retained filter summaries without rerunning scientific rules."""
    sources: list[str] = []
    aggregate: dict[str, object] = {
        "id": "dna_pipeline_high_cph_rebuilt", "section_name": "High-CpH Read Assessment",
        "plot_type": "table", "data": {},
    }
    for raw in inputs:
        path = Path(raw)
        if not path.name.endswith("_filter_summary.json"):
            sources.append(str(path))
            continue
        sample, _, kind = path.name.removesuffix("_filter_summary.json").rpartition(".")
        if not sample or {"bsconv": "biscuit", "nonconversion": "bismark"}.get(kind) != backend:
            raise ValueError(f"Unexpected high-CpH summary for {backend}: {path}")
        summary = _read_high_cph_summary(path, sample, backend)
        if summary["protocol"] != protocol:
            raise ValueError(f"High-CpH summary disagrees with the current protocol: {path}")
        if sample in aggregate["data"]:
            raise ValueError(f"Duplicate high-CpH summary for {sample!r}: {path}")
        payload = _high_cph_multiqc_payload(sample, summary)
        if not aggregate["data"]:
            aggregate = payload
        else:
            aggregate["data"].update(payload["data"])
    atomic_write_json(out_json, aggregate)
    sources.append(str(out_json))
    return sources


# Summarization and delivery of snapshots under a publication lock

SNAPSHOT_SCHEMA_VERSION = 11


_SOURCE_ROOTS = ("core",)


_SOURCE_SUFFIXES = {".py", ".sh", ".yaml", ".toml", ".rs", ".lock"}


_SOURCE_EXCLUDED_PARTS = {
    ".git", ".ipynb_checkpoints", ".pytest_cache", ".snakemake", "__pycache__", "conda", "target", "vendor"
}


def _pipeline_source_identity(root: Path) -> Mapping[str, object]:
    records: list[dict[str, object]] = []
    bowtie2_launcher = root / "core/bismark/bowtie2"
    for top in _SOURCE_ROOTS:
        base = root / top
        try:
            base.stat()
        except FileNotFoundError:
            continue
        for path in sorted(iter_tree_files(base, exclude_names=_SOURCE_EXCLUDED_PARTS)):
            if (path.suffix.lower() not in _SOURCE_SUFFIXES and path.name != "Snakefile"
                    and path != bowtie2_launcher and path.parent != root / "core/reference"):
                continue
            if not stat.S_ISREG(path.stat().st_mode):
                continue
            identity = stable_file_identity(path)
            records.append({
                "path": str(path.relative_to(root)),
                "size_bytes": identity["size_bytes"],
                "sha256": identity["sha256"],
            })
    design = root / DROPLET_DESIGN_RESOURCE
    try:
        design_stat = design.stat()
    except FileNotFoundError:
        design_stat = None
    if design_stat is not None and stat.S_ISREG(design_stat.st_mode):
        identity = stable_file_identity(design)
        records.append({"path": DROPLET_DESIGN_RESOURCE, "size_bytes": identity["size_bytes"],
                        "sha256": identity["sha256"]})
    return {
        "method": "production-source-tree-v1",
        "sha256": sha256_bytes(canonical_json_bytes(records)),
        "file_count": len(records),
    }


def _environment_observation(label: str, prefix: Path) -> Mapping[str, object]:
    resolved = prefix.expanduser().resolve()
    warnings: list[str] = []
    try:
        record: Mapping[str, object] | None = read_environment_identity(resolved)
    except (FileNotFoundError, ValueError, OSError) as exc:
        record = None
        warnings.append(str(exc))
    return {
        "label": label,
        "resolved_prefix": str(resolved),
        "record": record,
        "capture_warnings": warnings,
    }


def _fastq_inventory(
    raw_dir: Path, manifest_rows: list[ProjectSampleRow], *, protocol: str,
) -> list[Mapping[str, object]]:
    discovered = discover_samples(raw_dir, selected_samples=manifest_raw_samples(manifest_rows, protocol))
    map_discovered_samples_to_manifest(discovered, manifest_rows, protocol=protocol)
    if not discovered:
        raise ValueError(f"no paired FASTQ samples found under: {raw_dir}")
    records = fastq_inventory_records(discovered)
    reject_duplicate_fastq_chunks(discovered, droplet=protocol in DD_PROTOCOLS)
    return records


def _executable_identity(path: Path) -> Mapping[str, object]:
    if not path.is_file():
        return {"path": str(path), "present": False}
    observation: dict[str, object] = {
        "present": True,
        **stable_file_identity(path, hash_content=True),
    }
    if path.name == "demux_rs":
        try:
            completed = subprocess.run(
                [str(path), "--build-info"], check=False, capture_output=True,
                text=True, timeout=20,
            )
            observation["build_info_exit_code"] = completed.returncode
            if completed.returncode == 0:
                observation["build_info"] = json.loads(completed.stdout)
            else:
                observation["build_info_error"] = completed.stderr.strip()
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            observation["build_info_error"] = str(exc)
    return observation


def _backend_reference_observation(
    config: Mapping[str, object], reference: Path, *, expected_reference: Mapping | None = None,
) -> Mapping[str, object]:
    backend = get_backend(dict(config))
    kind = ("bismark-local" if resolve_bismark_alignment(config).local_alignment else "bismark-combined") if backend == "bismark" else backend
    content = active_reference_digest(reference, kind, expected_reference)

    if backend == "bismark":
        public = Path(f"{reference}.bismark")
        if not public.is_dir():
            raise FileNotFoundError(f"Bismark reference directory is missing or invalid: {public}")
        resolved = public.resolve(strict=True)
        genome = resolved / "genome.fa"
        if not genome.is_file() or genome.stat().st_size == 0:
            raise FileNotFoundError(f"Incomplete Bismark reference generation: {resolved}")
        local_alignment = resolve_bismark_alignment(config).local_alignment
        indexes = backend_active_index_paths(
            reference, "bismark", bismark_local_alignment=local_alignment
        )
        missing = [path for path in indexes if not path.is_file() or path.stat().st_size == 0]
        if missing:
            raise FileNotFoundError(
                "Incomplete Bismark index generation: "
                + ", ".join(str(path) for path in missing[:8])
            )
        return {
            "backend": "bismark",
            "kind": kind, "content_sha256": content,
            "alignment_mode": "local-faithful" if local_alignment else "end-to-end-combined",
            "public_path": str(public.absolute()),
            "resolved_path": str(resolved),
            "genome": stable_file_identity(genome, hash_content=False),
            "indexes": [stable_file_identity(path, hash_content=False) for path in indexes],
        }

    indexes = backend_active_index_paths(reference, backend)
    missing = [path for path in indexes if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError(
            f"Incomplete {backend} reference generation: "
            + ", ".join(str(path) for path in missing)
        )
    return {
        "backend": backend,
        "kind": kind, "content_sha256": content,
        "indexes": [stable_file_identity(path, hash_content=False) for path in indexes],
    }


def verify_run_snapshot_inputs(basis: Mapping) -> None:
    verify_snapshot_fastqs(basis["raw_fastqs"])
    reference, backend = basis["reference"], basis["backend_reference"]
    digest = active_reference_digest(Path(reference["resolved_path"]), backend["kind"], reference["content"])
    if digest != backend["content_sha256"]:
        raise ValueError("Reference index generation differs from the frozen run snapshot")


def _observe_snapshot_input(path: Path) -> tuple[bytes, dict[str, object]]:
    """Read each small run input once and use those same bytes for parsing and content identity."""
    before = path.stat()
    content = path.read_bytes()
    after = path.stat()
    if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns, before.st_ctime_ns) != (
        after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns,
    ):
        raise RuntimeError(f"file changed while reading run input: {path}")
    return content, {
        "path": str(path.resolve()), "size_bytes": len(content),
        "mtime_ns": before.st_mtime_ns, "sha256": sha256_bytes(content),
    }


def _snapshot_basis(
    *,
    pipeline_root: Path,
    project_dir: Path,
    config_path: Path,
    control_env: Path,
    biscuit_env: Path,
    bismark_env: Path,
    rastair_env: Path,
    allow_external_config: bool = False,
) -> Mapping[str, object]:
    config_bytes, config_identity = _observe_snapshot_input(config_path)
    config = _parse_project_config(config_bytes.decode("utf-8"), path=config_path)
    expected_project = config_path.parent.parent.resolve()
    if not allow_external_config and project_dir.resolve() != expected_project:
        raise ValueError(f"project/config mismatch: {project_dir} != {expected_project}")

    sample_manifest = project_dir / "00_config" / "sample_manifest.tsv"
    barcode_map = project_dir / "00_config" / "Barcode_Map.csv"
    for path in (config_path, sample_manifest, *([] if config["analysis"]["protocol"] in DD_PROTOCOLS else [barcode_map])):
        if not path.is_file():
            raise FileNotFoundError(f"run-start input is missing: {path}")

    species = str(config.get("species", "")).strip()
    reference = Path(resolve_reference(config, species, project_dir, pipeline_root=pipeline_root))
    reference_record = reference_identity(
        reference,
        expected_species=species or None,
    )
    control_observation = _environment_observation("control", control_env)
    backend = get_backend(config)
    active_backend_observation = _environment_observation(
        backend, {"biscuit": biscuit_env, "bismark": bismark_env,
                       "rastair": rastair_env}[backend]
    )
    protocol = str(config.get("analysis", {}).get("protocol", "")).strip()
    manifest_bytes, manifest_identity = _observe_snapshot_input(sample_manifest)
    manifest_rows = _parse_project_sample_manifest(
        io.StringIO(manifest_bytes.decode("utf-8-sig"), newline=""), path=sample_manifest,
        species=species, protocol=protocol,
    )
    dd_identity = {}
    if protocol in DD_PROTOCOLS:
        digest = stable_file_identity(pipeline_root / DROPLET_DESIGN_RESOURCE)["sha256"]
        if digest != DROPLET_DESIGN_SHA256:
            raise ValueError("DD DNA barcode design SHA256 mismatch at snapshot creation")
        dd_identity = {"barcode_design_sha256": digest, "tag_source": DD_CONSENSUS[protocol].source}
    return {
        "pipeline": {
            "root": str(pipeline_root.resolve()),
            "source": _pipeline_source_identity(pipeline_root),
        },
        "analysis": {
            "species": species,
            "protocol": protocol,
            "methylation_backend": backend,
            "cpg_coordinate_base": config["analysis"]["cpg_coordinate_base"],
            **dd_identity,
        },
        "project": {
            "path": str(project_dir.resolve()),
            "config": config_identity,
            "sample_manifest": manifest_identity,
            **({} if protocol in DD_PROTOCOLS else {"barcode_map": stable_file_identity(barcode_map, hash_content=True)}),
        },
        "raw_fastqs": _fastq_inventory(
            project_dir / "01_raw",
            manifest_rows,
            protocol=protocol,
        ),
        "reference": reference_record,
        "backend_reference": _backend_reference_observation(config, reference, expected_reference=reference_record["content"]),
        "environments": {
            "control": control_observation,
            backend: active_backend_observation,
        },
        "executables": {
            "demux_rs": _executable_identity(
                pipeline_root / "conda" / "rust" / "bin" / "demux_rs"
            ),
        },
    }


def _copy_observed_file(
    source: Path, destination: Path, expected: Mapping[str, object], input_store: Path,
    *, link_parent: Path | None = None,
) -> Mapping[str, object]:
    destination.parent.mkdir(parents=True, exist_ok=True)
    input_store.mkdir(parents=True, exist_ok=True)
    shared = input_store / f"{expected['sha256']}.{destination.name}"
    if not shared.exists():
        with source.open("rb") as src, destination.open("wb") as dst:
            shutil.copyfileobj(src, dst, length=1024 * 1024)
            dst.flush()
            os.fsync(dst.fileno())
        copied = stable_file_identity(destination, hash_content=True)
        for key in ("size_bytes", "sha256"):
            if copied.get(key) != expected.get(key):
                raise RuntimeError(f"file changed while creating run snapshot: {source}")
        destination.chmod(0o444)
        try:
            os.link(destination, shared)
        except FileExistsError:
            pass
        destination.unlink()
    if shared.is_symlink():
        raise ValueError(f"snapshot input store may not contain a symlink: {shared}")
    if shared.stat().st_mode & 0o222:
        raise ValueError(f"snapshot input store must be read-only: {shared}")
    copied = stable_file_identity(shared, hash_content=True)
    for key in ("size_bytes", "sha256"):
        if copied.get(key) != expected.get(key):
            raise RuntimeError(f"snapshot input store identity changed: {shared}")
    destination.symlink_to(os.path.relpath(shared, link_parent if link_parent is not None else destination.parent))
    return {
        "source_path": str(source.resolve()),
        "snapshot_path": str(destination.name),
        "size_bytes": copied["size_bytes"],
        "sha256": copied["sha256"],
    }


def create_run_snapshot(
    *,
    pipeline_root: str | Path,
    project_dir: str | Path,
    config_path: str | Path,
    control_env: str | Path,
    biscuit_env: str | Path,
    bismark_env: str | Path,
    rastair_env: str | Path,
    allow_external_config: bool = False,
) -> Path:
    """Create or reuse the unique immutable launch snapshot for this run basis."""
    pipeline = Path(pipeline_root).expanduser().resolve()
    project = Path(project_dir).expanduser().resolve()
    config = Path(config_path).expanduser().resolve()
    basis = _snapshot_basis(
        pipeline_root=pipeline,
        project_dir=project,
        config_path=config,
        control_env=Path(control_env).expanduser().resolve(),
        biscuit_env=Path(biscuit_env).expanduser().resolve(),
        bismark_env=Path(bismark_env).expanduser().resolve(),
        rastair_env=Path(rastair_env).expanduser().resolve(),
        allow_external_config=allow_external_config,
    )
    snapshot_id = sha256_bytes(canonical_json_bytes(basis))
    snapshots_root = project / "04_logs" / "provenance" / "snapshots"
    input_store = snapshots_root.parent / "inputs"
    snapshots_root.mkdir(parents=True, exist_ok=True)
    final = snapshots_root / snapshot_id
    manifest = final / "manifest.json"
    if manifest.is_file():
        bind_run_snapshot(manifest)
        return manifest

    stage = Path(tempfile.mkdtemp(prefix=f".{snapshot_id}.", dir=project_temporary_parent(final, project_dir=project)))
    try:
        inputs_dir = stage / "inputs"
        project_basis = basis["project"]
        copies = {
            "config": _copy_observed_file(
                Path(str(project_basis["config"]["path"])), inputs_dir / "config.yaml",
                project_basis["config"], input_store, link_parent=final / "inputs",
            ),
            "sample_manifest": _copy_observed_file(
                Path(str(project_basis["sample_manifest"]["path"])),
                inputs_dir / "sample_manifest.tsv", project_basis["sample_manifest"], input_store, link_parent=final / "inputs",
            ),
            **({} if basis["analysis"]["protocol"] in DD_PROTOCOLS else {"barcode_map": _copy_observed_file(
                Path(str(project_basis["barcode_map"]["path"])),
                inputs_dir / "Barcode_Map.csv", project_basis["barcode_map"], input_store, link_parent=final / "inputs",
            )}),
        }
        payload = {
            "schema_version": SNAPSHOT_SCHEMA_VERSION,
            "snapshot_id": snapshot_id,
            "recorded_at_utc": dt.datetime.now(dt.UTC).isoformat(),
            "basis": basis,
            "input_copies": copies,
        }
        (stage / "manifest.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        _make_tree_read_only(stage)
        try:
            os.replace(stage, final)
        except OSError:
            if not manifest.is_file():
                raise
            _remove_path(stage)
        bind_run_snapshot(manifest)
        return manifest
    except Exception:
        _remove_path(stage)
        raise


def load_run_snapshot_basis(path: str | Path) -> Mapping[str, object]:
    manifest = Path(path).expanduser().resolve()
    try:
        payload = json.loads(manifest.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError(f"invalid run snapshot JSON: {manifest}: {exc}") from exc
    if not isinstance(payload, dict) or payload.get("schema_version") != SNAPSHOT_SCHEMA_VERSION:
        raise ValueError(f"unsupported run snapshot schema: {manifest}")
    basis = payload.get("basis")
    if not isinstance(basis, dict):
        raise ValueError(f"run snapshot basis is missing: {manifest}")
    expected_id = sha256_bytes(canonical_json_bytes(basis))
    if payload.get("snapshot_id") != expected_id or manifest.parent.name != expected_id:
        raise ValueError(f"run snapshot content address is invalid: {manifest}")
    return payload


@dataclass(frozen=True)
class BoundRunSnapshot:
    """Keep the verified configuration bytes and file identities for one operation."""

    payload: Mapping
    config_path: Path
    config_bytes: bytes
    file_states: Mapping[Path, tuple[int, ...]]

    def project_config(self) -> dict[str, object]:
        return _parse_project_config(self.config_bytes.decode("utf-8"), path=self.config_path)

    def assert_current(self) -> None:
        for path, expected in self.file_states.items():
            try:
                observed = path.stat()
            except OSError as exc:
                raise ValueError(f"Run snapshot input changed after validation: {path}") from exc
            if output_file_state(observed) != expected:
                raise ValueError(f"Run snapshot input changed after validation: {path}")


def bind_run_snapshot(path: str | Path) -> BoundRunSnapshot:
    """Verify the content address and each input copy, following the snapshot's store links."""
    manifest = Path(path).expanduser().resolve()
    states = {manifest: output_file_state(manifest.stat())}
    payload = load_run_snapshot_basis(manifest)
    project = payload["basis"].get("project")
    copies = payload.get("input_copies")
    if not isinstance(project, Mapping) or not isinstance(copies, Mapping):
        raise ValueError(f"run snapshot input copies are malformed: {manifest}")
    keys = ["config", "sample_manifest"]
    if payload["basis"]["analysis"]["protocol"] not in DD_PROTOCOLS:
        keys.append("barcode_map")
    for key in keys:
        record, expected = copies.get(key), project.get(key)
        if not isinstance(record, Mapping) or not isinstance(expected, Mapping):
            raise ValueError(f"run snapshot {key} copy is malformed")
        relative = str(record.get("snapshot_path", ""))
        path = manifest.parent / "inputs" / relative
        if Path(relative).name != relative or not path.is_file():
            raise FileNotFoundError(f"run snapshot {key} copy is missing: {path}")
        observed = path.stat()
        states[path] = output_file_state(observed)
        if key == "config":
            config_path, config_bytes = path, path.read_bytes()
            digest = sha256_bytes(config_bytes)
        else:
            digest = sha256_file(path)
        if observed.st_size != expected.get("size_bytes") or digest != expected.get("sha256"):
            raise ValueError(f"run snapshot {key} copy changed: {path}")
        if record.get("size_bytes") != observed.st_size or record.get("sha256") != digest:
            raise ValueError(f"run snapshot {key} copy identity disagrees with basis")
    bound = BoundRunSnapshot(payload, config_path, config_bytes, states)
    bound.assert_current()
    return bound


RUN_MANIFEST_SCHEMA_VERSION = 8


DELIVERY_READY_SCHEMA_VERSION = 4


_DELIVERY_DIR_NAMES = frozenset(PUBLIC_RESULT_DIR_NAMES)


def _delivery_id(value: object) -> str:
    text = str(value)
    if len(text) != 64 or any(character not in "0123456789abcdef" for character in text):
        raise ValueError(f"invalid delivery id: {text!r}")
    return text


def _output_relative_is_owned(relative: Path) -> bool:
    return relative.parts[0] in _DELIVERY_DIR_NAMES


def _check_result_directories(root: Path, relative: Path, *, label: str) -> None:
    directory = root
    for part in (*relative.parts[:-1], None):
        try:
            mode = directory.lstat().st_mode
        except FileNotFoundError:
            pass
        else:
            if not stat.S_ISDIR(mode):
                raise ValueError(f"{label} requires real result directories: {directory}")
        if part is not None:
            directory /= part


def _staged_file_state(observed: os.stat_result, *, include_ctime: bool = False) -> dict[str, int]:
    """Use ctime to recheck staging. Public delivery identity is content-based."""
    state = {"device": observed.st_dev, "inode": observed.st_ino,
             "size_bytes": observed.st_size, "mtime_ns": observed.st_mtime_ns}
    if include_ctime:
        state["ctime_ns"] = observed.st_ctime_ns
    return state


def _output_state_digest(record: Mapping[str, object], state: tuple[int, ...]) -> str:
    return sha256_bytes(canonical_json_bytes([record["path"], record["sha256"], state]))


@lru_cache(maxsize=8192)
def _published_content_hash(path: Path, state: tuple[int, ...]) -> str:
    """Reread the bytes after a change in machine or file state. One process can reuse a previously verified state."""
    if output_file_state(path.lstat()) != state:
        raise ValueError(f"published delivery output changed before hashing: {path}")
    digest = sha256_file(path)
    if output_file_state(path.lstat()) != state:
        raise ValueError(f"published delivery output changed while hashing: {path}")
    return digest


def _staged_regular_file(path: Path) -> os.stat_result:
    try:
        observed = path.lstat()
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"declared staged result is missing: {path}") from exc
    if not stat.S_ISREG(observed.st_mode):
        raise ValueError(f"staged result must be a regular file without symlinks: {path}")
    return observed


def _final_manifest_rows(handle, path, required):
    """Use the same row boundaries and cell identities when sealing and consuming a final manifest."""
    rows = _iter_delimited_rows(handle, path, delimiter="\t")
    line, fields = next(rows, (1, []))
    if len(fields) != len(set(fields)) or any(not field or "\0" in field for field in fields):
        raise ValueError(f"{path} line {line}: invalid final manifest header")
    missing = sorted({"sample_id", "analysis_status", *required} - set(fields))
    if missing:
        raise ValueError(f"{path} line {line}: missing required field(s): {', '.join(missing)}")
    seen = set()
    for line, values in rows:
        if not values:
            continue
        location = f"{path} line {line}"
        if len(values) != len(fields):
            raise ValueError(f"{location}: final manifest row differs from its header width")
        if any("\0" in value for value in values):
            raise ValueError(f"{location}: NUL in final manifest row")
        row = dict(zip(fields, values))
        sample_id = row["sample_id"]
        if SAMPLE_ID_RE.fullmatch(sample_id) is None or sample_id in seen:
            raise ValueError(f"{location}: invalid or duplicate sample_id: {sample_id!r}")
        seen.add(sample_id)
        status = row["analysis_status"]
        if status not in {"PASS", "NOT_ANALYZED"}:
            raise ValueError(f"{location}: invalid analysis status for {sample_id}")
        analyzed = status == "PASS"
        if (("dna_status" in row and (row["dna_status"] == "Pass") != analyzed)
                or ("backend_qc_status" in row and row["backend_qc_status"] != ("PASS" if analyzed else "NOT_RUN"))):
            raise ValueError(f"{location}: inconsistent analysis and QC status for {sample_id}")
        if analyzed and "cpg_path" in row and not row["cpg_path"].strip():
            raise ValueError(f"{location}: analyzed sample is missing its CpG path")
        if not analyzed and (row.get("cpg_path", "").strip() or row.get("snp_path", "").strip()):
            raise ValueError(f"{location}: analysis status and result paths disagree")
        yield location, row


def _staged_output_inventory(results: Path, *, previous: Mapping[str, object]) -> list[dict[str, object]]:
    old_outputs = previous.get("outputs")
    hashes = {}
    if isinstance(old_outputs, list):
        hashes = {item["path"]: item.get("sha256") for item in old_outputs
                  if isinstance(item, Mapping) and isinstance(item.get("path"), str)}
    delivery = previous.get("delivery")
    digests = delivery.get("output_state_sha256") if isinstance(delivery, Mapping) else None
    public = results.parent.parent / "03_results"
    manifest = Path("QC_Results/sample_manifest.tsv")
    declared = {manifest, Path("QC_Results/multiqc_report.html")}
    _check_result_directories(results, manifest, label="staged delivery")
    manifest_path = results / manifest
    manifest_state = _staged_file_state(_staged_regular_file(manifest_path), include_ctime=True)
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        for location, row in _final_manifest_rows(handle, manifest_path, {"cpg_path", "snp_path"}):
            sample_id = row["sample_id"]
            if row.get("dna_raw_sample"):
                run_id = row["project_sample_id"]
                if SAMPLE_ID_RE.fullmatch(run_id) is None:
                    raise ValueError(f"{location}: invalid demux library ID")
                folder = Path("QC_Results/demux") / run_id
                declared.update((folder / "report.json", folder / "report.json.ambiguities.jsonl.gz"))
            paths = CellOutputPaths(results.parent, results, sample_id,
                                    str(row.get("methylation_backend") or ""))
            for field, files in paths.public_result_files.items():
                value = str(row.get(field) or "").strip()
                if not value:
                    continue
                relative = files[0].relative_to(results)
                if value != f"03_results/{relative.as_posix()}":
                    raise ValueError(f"{location}: invalid {field}: {value!r}")
                declared.update(path.relative_to(results) for path in files)

    records: list[dict[str, object]] = []
    for relative in sorted(declared):
        _check_result_directories(results, relative, label="staged delivery")
        path = results / relative
        observed = _staged_regular_file(path)
        state = _staged_file_state(observed, include_ctime=True)
        if relative == manifest and state != manifest_state:
            raise ValueError(f"staged manifest changed during inventory: {path}")
        name = relative.as_posix()
        digest = sha256_file(path)
        if _staged_file_state(path.lstat(), include_ctime=True) != state:
            raise ValueError(f"staged output changed while hashing: {path}")
        receipt = {"path": name, "size_bytes": state["size_bytes"], "sha256": digest, "stage_identity": state}
        # A second link can represent already published bytes whose original digest must survive retries.
        if observed.st_nlink > 1 and hashes.get(name) != digest:
            _check_result_directories(public, relative, label="published delivery")
            published = public / relative
            try:
                current = published.lstat()
            except FileNotFoundError:
                pass
            else:
                if os.path.samestat(observed, current):
                    state_verified = (isinstance(digests, Mapping)
                                      and digests.get(name) == _output_state_digest(receipt, output_file_state(current)))
                    if not state_verified:
                        problem = ("shares changed published content" if name in hashes
                                   else "is shared with publication without a verified hash")
                        raise ValueError(
                            f"staged output {problem}: {published}. Restore the verified bytes and receipt or rerun its producer."
                        )
        records.append(receipt)
    return records


class _StagedOutputChanged(ValueError):
    """The current staged files differ from the recorded ready identity."""


def _validate_inventory(
    root: Path,
    records: object,
    *,
    label: str,
    staged: bool = False,
    newly_linked: Collection[str] = (),
    output_state_digests: Mapping[str, str] | None = None,
) -> list[dict[str, object]]:
    if not isinstance(records, list) or not records:
        raise ValueError(f"{label} inventory is empty or malformed")
    validated: list[dict[str, object]] = []
    seen: set[str] = set()
    restored_path = None
    for raw in records:
        if not isinstance(raw, Mapping):
            raise ValueError(f"{label} inventory contains a malformed record")
        if (
            type(raw.get("size_bytes")) is not int
            or raw["size_bytes"] < 0
            or re.fullmatch(r"[0-9a-f]{64}", str(raw.get("sha256", ""))) is None
        ):
            raise ValueError(f"{label} inventory contains an invalid size/hash record")
        relative = _safe_relative(raw.get("path", ""), label=f"{label} output path")
        if not _output_relative_is_owned(relative):
            raise ValueError(f"{label} inventory contains an unknown output: {relative}")
        key = relative.as_posix()
        if key in seen:
            raise ValueError(f"{label} inventory repeats output: {key}")
        seen.add(key)
        _check_result_directories(root, relative, label=label)
        path = root / relative
        observed = path.lstat()
        if not stat.S_ISREG(observed.st_mode):
            raise ValueError(f"{label} output must be a regular file: {path}")
        size_changed = observed.st_size != raw["size_bytes"]
        record = dict(raw)
        if staged:
            state = raw.get("stage_identity")
            actual = _staged_file_state(observed, include_ctime=True)
            if not isinstance(state, dict) or any(type(value) is not int for value in state.values()):
                raise ValueError(f"invalid staged output identity: {path}")
            if size_changed or ((state != actual or key in newly_linked) and (
                sha256_file(path) != raw["sha256"]
                or _staged_file_state(path.lstat(), include_ctime=True) != actual
            )):
                # Retain the known original digests. Rebuilding the ready marker alone could approve unverified modifications.
                raise ValueError(f"staged output content changed: {path}; restore verified output or rerun its producer")
            if {key: value for key, value in state.items() if key != "ctime_ns"} != _staged_file_state(observed):
                # Verify the complete inventory first and retain the original digests in the ready record for any other damaged files.
                restored_path = path
            record["stage_identity"] = actual
        else:
            if size_changed:
                raise ValueError(f"{label} output size changed: {path}")
            state = output_file_state(observed)
            recorded = output_state_digests.get(key) if output_state_digests is not None else None
            if (recorded != _output_state_digest(record, state)
                    and _published_content_hash(path, state) != raw["sha256"]):
                raise ValueError(f"{label} output checksum changed: {path} (SHA-256)")
            record["verified_state"] = state
        validated.append(record)
    if restored_path is not None:
        raise _StagedOutputChanged(f"staged output identity changed: {restored_path}; rerun to regenerate delivery-ready")
    return validated


def _previous_delivery_receipt(project: Path, ready: Path) -> Mapping[str, object]:
    """Read the completed inventory or the retained receipt from interrupted publication."""
    try:
        previous = load_run_manifest(project, validate_outputs=False)
    except (FileNotFoundError, ValueError):
        pass
    else:
        if previous.get("status") == "complete":
            return previous
    try:
        return load_delivery_ready(ready, validate_staged=False)
    except (FileNotFoundError, ValueError):
        return {}


def write_delivery_ready(
    out_json: str | Path,
    *,
    staged_results_dir: str | Path,
    run_snapshot_path: str | Path,
) -> Path:
    """Build one inventory from the CpG and SNP files and fixed QC artifacts declared in the final sample manifest.

    Publish only declared staging files. Record the binding between sealed inventory and run snapshot,
    with fixed staging and public paths implied by the project layout.
    """
    output = Path(out_json).expanduser().resolve()
    stage_input = Path(staged_results_dir).expanduser().absolute()
    _check_result_directories(stage_input.parent.parent, Path("02_work/results_stage/_"), label="staged delivery")
    stage_results = stage_input.resolve()
    project = stage_results.parent.parent
    expected_publish_root = project / "05_tmp" / "finalize" / output.parent.name
    if output.parent != expected_publish_root.resolve(strict=False):
        raise ValueError(f"delivery-ready path is outside its publication transaction: {output}")
    expected_stage = (project / "02_work" / "results_stage").resolve(strict=False)
    if stage_results != expected_stage:
        raise ValueError(f"biological result stage must be stable: {stage_results} != {expected_stage}")

    snapshot_path = Path(run_snapshot_path).expanduser().resolve()
    bound = bind_run_snapshot(snapshot_path)
    snapshot = bound.payload
    basis = snapshot.get("basis")
    if not isinstance(basis, Mapping):
        raise ValueError("run snapshot basis is missing")
    project_record = basis.get("project")
    if not isinstance(project_record, Mapping):
        raise ValueError("run snapshot delivery identity is incomplete")
    snapshot_project = Path(str(project_record.get("path", ""))).resolve()
    if snapshot_project != project.resolve():
        raise ValueError("run snapshot project and delivery project disagree")
    delivery_id = _delivery_id(output.parent.name)
    if snapshot.get("snapshot_id") != delivery_id:
        raise ValueError("delivery generation must use the run snapshot id")

    previous = _previous_delivery_receipt(project, output)
    outputs = _staged_output_inventory(stage_results, previous=previous)
    payload: dict[str, object] = {
        "schema_version": DELIVERY_READY_SCHEMA_VERSION,
        "delivery_id": delivery_id,
        "recorded_at_utc": _utc_now(),
        "project_dir": str(project.resolve()),
        "run_snapshot_path": str(snapshot_path),
        "outputs": outputs,
    }
    config = bound.project_config()
    if config["retention"]["keep_final_bam"]:
        cells = _retained_bam_cells(project, config, outputs, results=stage_results, check_work=True)
        receipts = [previous.get("delivery", previous).get("retained_bams", {})]
        if "delivery" in previous:
            try:
                pending = load_delivery_ready(output, validate_staged=False)
            except FileNotFoundError:
                pass
            else:
                receipts.append(pending.get("retained_bams", {}))
        payload["retained_bams"] = _pin_working_bams(cells, receipts)
    bound.assert_current()
    atomic_write_json(output, payload)
    return output


def load_delivery_ready(
    path: str | Path, *, validate_staged: bool = True
) -> dict[str, object]:
    manifest = Path(path).expanduser().resolve()
    if not stat.S_ISREG(manifest.stat().st_mode):
        raise ValueError(f"Delivery-ready receipt must be a regular file: {manifest}")
    payload = _read_json(manifest, "delivery-ready")
    if payload.get("schema_version") != DELIVERY_READY_SCHEMA_VERSION:
        raise ValueError(f"unsupported delivery-ready schema: {manifest}")
    project = Path(str(payload.get("project_dir", ""))).expanduser().resolve()


    stage = project / "02_work" / "results_stage"
    _check_result_directories(project, Path("02_work/results_stage/_"), label="staged delivery")
    delivery_id = _delivery_id(payload.get("delivery_id", ""))
    expected_root = project / "05_tmp" / "finalize" / delivery_id
    if manifest.parent != expected_root.resolve(strict=False):
        raise ValueError("delivery-ready location and delivery_id disagree")
    if validate_staged:
        _validate_inventory(stage, payload.get("outputs"), label="staged delivery", staged=True)
        config = bind_run_snapshot(payload["run_snapshot_path"]).project_config()
        if config["retention"]["keep_final_bam"]:
            _ready_bam_members(project, payload, config, confirm=True)
    return payload


def _manifest_path(project: Path) -> Path:
    return project / "03_results" / "run_manifest.json"


def _run_manifest_entry(path: Path) -> os.stat_result:
    entry = path.lstat()
    if not (stat.S_ISREG(entry.st_mode) or stat.S_ISLNK(entry.st_mode)):
        raise ValueError(f"Delivery manifest must be a regular file or symlink: {path}")
    return entry


def run_manifest_state(path: Path) -> tuple[int, ...]:
    """Bind both the entry and target of a valid file symlink. The target must be a regular delivery file."""
    entry = _run_manifest_entry(path)
    if stat.S_ISLNK(entry.st_mode):
        target = path.stat()
        state = output_file_state(entry) + output_file_state(target)
    else:
        target = entry
        state = output_file_state(entry)
    if not stat.S_ISREG(target.st_mode):
        raise ValueError(f"Delivery manifest must be a regular file: {path}")
    return state


def verified_published_output_states(
    project: Path, manifest: Mapping, *, paths: Collection[str] | None = None,
) -> dict[str, tuple[int, ...]]:
    """Verify all or the selected delivery items and return their observed file states."""
    delivery = manifest.get("delivery")
    digests = delivery.get("output_state_sha256") if isinstance(delivery, Mapping) else None
    outputs = manifest.get("outputs")
    if paths is not None and isinstance(outputs, list):
        outputs = [
            record for record in outputs
            if not isinstance(record, Mapping) or not isinstance(record.get("path"), str)
            or record["path"] in paths
        ]
    records = _validate_inventory(project / "03_results", outputs, label="published delivery",
                                  output_state_digests=digests if isinstance(digests, Mapping) else None)
    states = {Path(record["path"]).as_posix(): record["verified_state"] for record in records}
    if paths is not None and (missing := set(paths) - states.keys()):
        raise ValueError(f"Published delivery does not list: {', '.join(sorted(missing))}")
    return states


def _assert_delivery_current(
    bound: BoundRunSnapshot, public: Path, states: Mapping[str, tuple[int, ...]],
    bam_states: Mapping[Path, tuple[int, ...]],
) -> None:
    """Close the verification window after slow BAM reads and after committing a new marker."""
    verify_run_snapshot_inputs(bound.payload["basis"])
    checked = set()
    for name, expected in states.items():
        relative = Path(name)
        if relative.parent not in checked:
            _check_result_directories(public, relative, label="published delivery")
            checked.add(relative.parent)
        path = public / relative
        if output_file_state(path.lstat()) != expected:
            raise ValueError(f"Published output changed during verification: {path}")
    for path, expected in bam_states.items():
        if output_file_state(path.lstat()) != expected:
            raise ValueError(f"Published retained BAM changed during verification: {path}")
    bound.assert_current()


def load_run_manifest(
    path_or_project: str | Path,
    *,
    validate_outputs: bool = True,
) -> dict[str, object]:
    path = Path(path_or_project).expanduser().absolute()
    if path.name == "run_manifest.json":
        if path.parent.name != "03_results":
            raise ValueError(f"run manifest project and location disagree: {path}")
        project = path.parent.parent.resolve()
    else:
        project = path.resolve()
    manifest = _manifest_path(project)
    state = run_manifest_state(manifest)
    payload = _read_json(manifest, "run manifest")
    if payload.get("schema_version") != RUN_MANIFEST_SCHEMA_VERSION:
        raise ValueError(f"unsupported run manifest schema: {manifest}")
    owner = payload.get("project_dir")
    if not isinstance(owner, str) or not Path(owner).is_absolute() or Path(owner).resolve() != project:
        raise ValueError("run manifest project and location disagree")
    if validate_outputs:
        verified_published_output_states(project, payload)
    if run_manifest_state(manifest) != state:
        raise ValueError(f"Sealed delivery changed while reading the run manifest: {manifest}")
    return payload


_PUBLIC_DIRNAME = "03_results"


def read_sealed_final_manifest(
    path: Path, record: Mapping[str, object], *, required: Collection[str] = (),
) -> Iterable[dict[str, str]]:
    """Parse the same bytes used to verify the delivery hash so a second read cannot mix generations."""
    content = path.read_bytes()
    if sha256_bytes(content) != record["sha256"]:
        raise ValueError(f"Published final sample manifest SHA-256 disagrees with the sealed delivery: {path}")
    handle = io.TextIOWrapper(io.BytesIO(content), encoding="utf-8-sig", newline="")
    return (row for _, row in _final_manifest_rows(handle, path, required))


def _publish_hardlink(stage: Path, public: Path, relative: Path) -> bool:
    """Return True after installation. For an existing identical file, retain its state for staging receipt verification."""
    source = stage / relative
    destination = public / relative
    try:
        installed = destination.lstat()
    except FileNotFoundError:
        pass
    else:
        if os.path.samestat(source.lstat(), installed):
            return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = project_temporary_parent(destination) / f".{destination.name}.tmp.{os.getpid()}.{uuid.uuid4().hex}"
    os.link(source, tmp)
    try:
        os.replace(tmp, destination)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return True


def _prune_stale_public_files(public: Path, allowed: set[str]) -> None:
    def scan_failed(error: OSError) -> None:
        raise error

    # rglob may hide scan errors. Finish removing obsolete files before committing the new delivery marker.
    # Walk without following directory symlinks and unlink only the symlink entries themselves.
    for directory, _subdirectories, filenames in public.walk(top_down=False, on_error=scan_failed):
        for name in filenames:
            path = directory / name
            if path.relative_to(public).as_posix() not in allowed:
                path.unlink()
        if directory != public and not any(directory.iterdir()):
            directory.rmdir()


def _run_manifest_payload(ready: Mapping[str, object], snapshot: Mapping[str, object]) -> dict[str, object]:
    snapshot_path = Path(str(ready["run_snapshot_path"])).resolve()
    basis = snapshot["basis"]
    if not isinstance(basis, Mapping):
        raise ValueError("run snapshot basis is missing")
    pipeline_record = basis.get("pipeline")
    analysis_record = basis.get("analysis")
    reference_record = basis.get("reference")
    if not all(isinstance(item, Mapping) for item in (pipeline_record, analysis_record, reference_record)):
        raise ValueError("run snapshot provenance identity is incomplete")
    project_record = basis.get("project")
    if (snapshot.get("snapshot_id") != ready["delivery_id"]
            or not isinstance(project_record, Mapping)
            or Path(str(project_record.get("path", ""))).resolve() != Path(str(ready["project_dir"])).resolve()):
        raise ValueError("delivery-ready and run snapshot generation/project disagree")
    return {
        "schema_version": RUN_MANIFEST_SCHEMA_VERSION,
        "project_dir": str(ready["project_dir"]),
        "recorded_at_utc": _utc_now(),
        "status": "complete",
        "delivery": {
            "id": ready["delivery_id"],
        },
        "pipeline": {
            "name": "Alopex",
            "source_root": str(pipeline_record.get("root", "")),
        },
        "run": {
            "protocol": str(analysis_record.get("protocol", "")),
            **({k: analysis_record[k] for k in ("barcode_design_sha256", "tag_source")}
               if analysis_record.get("protocol") in DD_PROTOCOLS else {}),
            "species": str(analysis_record.get("species", "")),
            "methylation_backend": str(analysis_record.get("methylation_backend", "")),
            "cpg_representation": cpg_representation(analysis_record["cpg_coordinate_base"]),
            "snapshot_id": snapshot["snapshot_id"],
            "snapshot_path": str(snapshot_path),
            "reference_path": str(Path(str(reference_record.get("resolved_path", ""))).resolve()),
        },
        "outputs": [{key: item[key] for key in ("path", "size_bytes", "sha256")}
                    for item in ready["outputs"]],
    }


def publish_delivery(ready_path: str | Path) -> Path:
    """Publish a sealed result tree into the real 03_results/ directory.

    Invalidate first and commit last. Remove the old run_manifest.json before changing public files,
    and publish the new marker only after installing and verifying every declared file.
    The marker certifies one complete generation. Interrupted publication leaves the marker absent,
    and leaves the staging source intact. Hardlink every published file from stable staging,
    then install each destination atomically with os.replace. A launcher retry repeats publication.
    Production publication runs inside Snakemake's onsuccess callback with the project lock held.
    The lock releases after publication and BAM and demux cleanup.
    """
    ready_manifest = Path(ready_path).expanduser().resolve()
    ready = load_delivery_ready(ready_manifest, validate_staged=False)
    project = Path(str(ready["project_dir"])).resolve()
    public = project / _PUBLIC_DIRNAME
    stage = project / "02_work" / "results_stage"

    def validate_staged(records, *, newly_linked=()):
        try:
            return _validate_inventory(stage, records, label="staged delivery", staged=True, newly_linked=newly_linked)
        except _StagedOutputChanged:
            # An onsuccess failure leaves the completed ready rule intact. Invalidate only receipts that are no longer valid.
            ready_manifest.unlink(missing_ok=True)
            raise

    outputs = validate_staged(ready.get("outputs"))
    snapshot_path = Path(str(ready["run_snapshot_path"])).resolve()
    bound = bind_run_snapshot(snapshot_path)
    snapshot = bound.payload
    payload = _run_manifest_payload(ready, snapshot)
    verify_run_snapshot_inputs(snapshot["basis"])
    config = bound.project_config()
    for record in outputs:
        _check_result_directories(public, Path(record["path"]), label="published delivery")

    paths = ()
    if config["retention"]["keep_final_bam"]:
        paths = _ready_bam_members(project, ready, config)

    bound.assert_current()
    marker = _manifest_path(project)
    try:
        _run_manifest_entry(marker)
        marker.unlink()
    except FileNotFoundError:
        pass
    else:
        _fsync_directory(marker.parent)

    public.mkdir(parents=True, exist_ok=True)

    allowed: set[str] = set()
    newly_linked: set[str] = set()
    for record in outputs:
        relative = _safe_relative(record["path"], label="published output path")
        allowed.add(relative.as_posix())
        if _publish_hardlink(stage, public, relative):
            newly_linked.add(relative.as_posix())

    _prune_stale_public_files(public, allowed)
    # Creating a hardlink changes ctime and can hide a concurrent write. Verify content against ready before issuing a public receipt.
    outputs = validate_staged(outputs, newly_linked=newly_linked)
    states = {}
    for record in outputs:
        relative = Path(record["path"])
        observed = (public / relative).lstat()
        if _staged_file_state(observed, include_ctime=True) != record["stage_identity"]:
            raise ValueError(f"published delivery is not the verified staged hardlink: {relative}")
        states[record["path"]] = output_file_state(observed)
    payload["delivery"]["output_state_sha256"] = {
        record["path"]: _output_state_digest(record, states[record["path"]]) for record in outputs
    }

    bound.assert_current()
    with _install_retained_bams(ready_manifest.parent, paths, marker):
        bam_states = {}
        for path in paths:
            record = ready["retained_bams"][path.name]
            state = _verify_bam_member(working_bam_path(path), record, ready_pin=True, confirm=True)
            if state != output_file_state(_staged_regular_file(path)):
                raise ValueError(f"Retained BAM is not the verified pin: {path}")
            bam_states[path] = state
        if bam_states:
            payload["delivery"]["retained_bams"] = {
                path.name: {"state": list(state), "sha256": ready["retained_bams"][path.name]["sha256"]}
                for path, state in bam_states.items()
            }
        verify_run_snapshot_inputs(snapshot["basis"])
        if verified_published_output_states(project, payload) != states:
            raise ValueError("Published outputs changed before manifest commit")
        bound.assert_current()
        atomic_write_json(marker, payload)
        _assert_delivery_current(bound, public, states, bam_states)

    if not config["retention"]["keep_final_bam"]:
        try:
            for path in _retained_bam_paths(project, config, payload["outputs"], include_work=True):
                path.unlink(missing_ok=True)
        except (OSError, ValueError) as exc:
            logger.warning("Could not fully reclaim unretained BAMs: %s", exc)

    finalize_root = project / "05_tmp" / "finalize"
    if ready_manifest.parent.parent == finalize_root:
        _remove_path(ready_manifest.parent)
    clean_demux_scratch_after_publish(project)
    return marker


def working_bam_path(retained: Path) -> Path:
    """Keep the native BAM basename but give DAG writers a private directory across retention changes."""
    backend_dir = retained.parent
    return backend_dir.parent / "bam_work" / backend_dir.name / retained.name


def _producer_bam_hashes(cell: CellOutputPaths) -> dict:
    report = cell.rastair_qc if cell.backend == "rastair" else cell.high_cph_summary
    try:
        data = _read_json(report, "BAM producer receipt")
    except FileNotFoundError:
        return {}
    if cell.backend == "bismark":
        return {"bam": data.get("retained_bam_sha256")}
    return data.get("indexed_bam_sha256", {})


def _pin_working_bams(cells: Iterable[CellOutputPaths], receipts: Sequence[Mapping]) -> dict:
    """Bind the private work inodes to content without an extra large-file scan when the producer has a digest."""
    records = {}
    for cell in cells:
        hashes = _producer_bam_hashes(cell)
        for destination in cell.retained_bam_files:
            source = working_bam_path(destination)
            state = output_file_state(_staged_regular_file(source))
            digest = hashes.get(destination.suffix[1:])
            verified = False
            reused = False
            for receipt in receipts:
                old = receipt.get(destination.name, {})
                if old.get("state", [])[:2] != list(state[:2]):
                    continue
                if digest is not None and digest != old["sha256"]:
                    raise ValueError(f"Receipts disagree for the same BAM inode: {source}")
                digest = old["sha256"]
                reused = True
                verified |= old["state"] == list(state) and old.get("verified_at_ready", True)
            if digest is None or (reused and not verified):
                observed_digest = _published_content_hash(source, state)
                if digest is not None and digest != observed_digest:
                    raise ValueError(f"Retained BAM pin SHA-256 changed: {source}")
                digest = observed_digest
                verified = True
            if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
                raise ValueError(f"Invalid producer SHA-256 for {source}")
            records[destination.name] = {"state": list(state), "sha256": digest, "verified_at_ready": verified}
    return records


def _verify_bam_member(path: Path, record: Mapping, *, ready_pin: bool, confirm: bool = False) -> tuple[int, ...]:
    """Ready fixes the producing inode. A published file can also be restored from verified identical bytes."""
    state = output_file_state(_staged_regular_file(path))
    if not isinstance(record, Mapping):
        raise ValueError(f"Invalid retained BAM identity: {path}")
    saved = record.get("state")
    digest = record.get("sha256")
    verified = record.get("verified_at_ready") if ready_pin else True
    if (type(verified) is not bool or not isinstance(saved, list)
            or len(saved) != 5 or any(type(v) is not int for v in saved)
            or (ready_pin and saved[:2] != list(state[:2])) or not isinstance(digest, str)
            or not re.fullmatch(r"[0-9a-f]{64}", digest)):
        raise ValueError(f"Invalid retained BAM identity: {path}")
    # Linking and in-place writes can both change ctime. Only a stable content read distinguishes them.
    if saved != list(state) or (confirm and not verified):
        if _published_content_hash(path, state) != digest:
            raise ValueError(f"Retained BAM pin SHA-256 changed: {path}")
    return state


def _ready_bam_members(project: Path, ready: Mapping, config: Mapping, *, confirm=False) -> tuple[Path, ...]:
    paths = _retained_bam_paths(project, config, ready["outputs"], results=project / "02_work/results_stage")
    records = ready.get("retained_bams")
    if not isinstance(records, dict) or records.keys() != {path.name for path in paths}:
        raise ValueError("Delivery-ready retained BAM inventory disagrees with the final manifest")
    for path in paths:
        _verify_bam_member(working_bam_path(path), records[path.name], ready_pin=True, confirm=confirm)
    return paths


@contextmanager
def _install_retained_bams(transaction: Path, paths: tuple[Path, ...], marker: Path):
    """Withdraw a failed commit even without BAM retention. Restore any replaced links."""
    backups = Path(tempfile.mkdtemp(prefix="bam-rollback.", dir=transaction)) if paths else None
    replaced = []
    try:
        for path in paths:
            source = working_bam_path(path)
            try:
                previous = path.lstat()
            except FileNotFoundError:
                backup = None
            else:
                if not stat.S_ISREG(previous.st_mode):
                    raise ValueError(f"Retained BAM destination must be a regular file: {path}")
                if os.path.samestat(previous, _staged_regular_file(source)):
                    continue
                backup = backups / path.name
                os.link(path, backup)
            replaced.append((path, backup))
            _publish_hardlink(source.parent, path.parent, Path(path.name))
        if replaced:
            _fsync_directory(replaced[0][0].parent)
        yield
    except BaseException:
        marker.unlink(missing_ok=True)
        _fsync_directory(marker.parent)
        for path, backup in reversed(replaced):
            if backup is None:
                path.unlink(missing_ok=True)
            else:
                os.replace(backup, path)
        if backups is not None:
            shutil.rmtree(backups)
        raise
    else:
        if backups is not None:
            shutil.rmtree(backups)


def _retained_bam_paths(
    project: Path, config: Mapping[str, object], inventory: Iterable[Mapping[str, object]],
    *, results: Path | None = None, include_work: bool = False,
) -> tuple[Path, ...]:
    paths = []
    for cell in _retained_bam_cells(project, config, inventory, results=results, check_work=include_work or results is not None):
        retained = cell.retained_bam_files
        if include_work:
            paths.extend(working_bam_path(path) for path in retained)
        paths.extend(retained)
    return tuple(paths)


def _retained_bam_cells(project, config, inventory, *, results, check_work):
    layout = ProjectLayout(project / "02_work", project / "03_results", get_backend(config))
    directories = [layout.intermediate_dir, layout.intermediate_dir / layout.backend]
    if check_work:
        work = layout.intermediate_dir / "bam_work"
        directories.extend((work, work / layout.backend))
    for directory in directories:
        try:
            mode = directory.lstat().st_mode
        except FileNotFoundError:
            continue
        if not stat.S_ISDIR(mode):
            raise ValueError(f"Retained BAMs require real directories: {directory}")
    relative = "QC_Results/sample_manifest.tsv"
    record = next((entry for entry in inventory if entry["path"] == relative), None)
    if record is None:
        raise ValueError(f"Published delivery inventory omits {relative}")
    reader = read_sealed_final_manifest((results or layout.result_root) / relative, record)
    for row in reader:
        if row["analysis_status"] != "PASS":
            continue
        yield layout.cell(row["sample_id"])


def clean_demux_scratch_after_publish(project_dir: str | Path) -> None:
    """After publication, remove the demux commit boundary before deleting its FASTQs. Preserve files on failure and reject directory-symlink cleanup."""
    project = Path(project_dir).expanduser().resolve()
    scratch = project / "02_work" / "demux"
    try:
        for directory in (project / "02_work", scratch):
            if not stat.S_ISDIR(directory.lstat().st_mode):
                logger.warning("Refusing to reclaim demux scratch through a non-directory: %s", directory)
                return
    except FileNotFoundError:
        return
    except OSError as exc:
        logger.warning("Demux directory could not be checked; preserving scratch: %s: %s", scratch, exc)
        return
    try:
        _remove_path(scratch / "state")
    except OSError as exc:
        logger.warning("Demux state could not be removed; preserving FASTQs: %s: %s", scratch, exc)
        return
    try:
        _remove_path(scratch)
    except OSError as exc:
        logger.warning("Could not fully reclaim demux scratch: %s: %s", scratch, exc)


def _unsealed_project_state_paths(project: Path) -> tuple[str, ...]:
    state_paths: list[str] = []
    for relative in ("02_work", "03_results"):
        path = project / relative
        if path.is_dir() and any(path.iterdir()):
            state_paths.append(relative)
    runtime_tmp = project / "05_tmp"
    if runtime_tmp.is_dir():
        state_paths.extend(
            f"05_tmp/{child.name}"
            for child in sorted(runtime_tmp.iterdir(), key=lambda item: item.name)
            if child.name != "xdg_cache" and child != project / _RAW_INPUT_LOCK
        )
    return tuple(state_paths)


def _verified_completed_bam_states(project: Path, config: Mapping, manifest: Mapping) -> dict[Path, tuple[int, ...]]:
    keep = config["retention"]["keep_final_bam"]
    paths = _retained_bam_paths(project, config, manifest["outputs"], include_work=not keep)
    if not keep:
        for path in paths:
            try:
                path.lstat()
            except FileNotFoundError:
                continue
            raise ValueError(f"unretained BAM/index awaits cleanup under the Snakemake lock: {path}")
        return {}

    proofs = manifest["delivery"].get("retained_bams", {})
    if not isinstance(proofs, Mapping):
        raise ValueError("Invalid published retained BAM inventory")
    states = {}
    for path in paths:
        try:
            states[path] = _verify_bam_member(path, proofs.get(path.name), ready_pin=False)
        except FileNotFoundError as exc:
            raise ValueError(f"requested retained BAM/index is missing: {path}") from exc
    if proofs.keys() != {path.name for path in paths}:
        raise ValueError("Published retained BAM inventory disagrees with the final manifest")
    return states


def project_status(
    *,
    project_dir: str | Path,
    current_snapshot: str | Path | None = None,
) -> dict[str, object]:
    """Inspect resumable and public project states without making provenance identity trigger recomputation.

    The provenance snapshot records the run for audit.
    Snakemake determines reuse from its DAG, inputs, parameters, code, environment, and incomplete-output state.
    For complete_current, compare this launch snapshot's content address and check declared retained BAMs and indexes without recomputing the basis.
    """
    project = Path(project_dir).expanduser().resolve()
    public_manifest = _manifest_path(project)
    try:
        _run_manifest_entry(public_manifest)
    except FileNotFoundError:
        pass
    else:
        try:
            marker_state = run_manifest_state(public_manifest)
            manifest = load_run_manifest(public_manifest, validate_outputs=False)
            output_states = verified_published_output_states(project, manifest)
        except (FileNotFoundError, ValueError) as exc:
            return {
                "status": "resumable",
                "reason": f"public manifest will be replaced: {exc}",
            }
        if manifest.get("status") == "complete":
            reason = "completed delivery found without a launch snapshot to compare"
            if current_snapshot is not None:
                try:
                    bound = bind_run_snapshot(current_snapshot)
                    snapshot = bound.payload
                    if manifest["run"]["snapshot_id"] == snapshot["snapshot_id"]:
                        config = bound.project_config()
                        scratch = project / "02_work" / "demux"
                        try:
                            scratch_mode = scratch.lstat().st_mode
                        except FileNotFoundError:
                            pass
                        else:
                            if stat.S_ISDIR(scratch_mode):
                                return {
                                    "status": "resumable",
                                    "reason": f"demux scratch awaits cleanup under the Snakemake lock: {scratch}",
                                }
                            logger.warning("Refusing to resume demux cleanup through a non-directory: %s", scratch)
                        bam_states = _verified_completed_bam_states(project, config, manifest)
                        _assert_delivery_current(bound, public_manifest.parent, output_states, bam_states)
                        if run_manifest_state(public_manifest) != marker_state:
                            raise ValueError(f"Public delivery changed during verification: {public_manifest}")
                        return {
                            "status": "complete_current",
                            "manifest": str(public_manifest),
                            "delivery_id": manifest.get("delivery", {}).get("id", ""),
                        }
                except (OSError, ValueError, RuntimeError, KeyError, TypeError) as exc:
                    return {"status": "resumable", "reason": f"could not verify current delivery: {exc}"}
                reason = "completed delivery and current launch snapshot have different content addresses"
            return {"status": "resumable", "reason": reason}
        return {
            "status": "resumable",
            "reason": "public manifest status is not complete; normal execution will repair it",
        }
    if _unsealed_project_state_paths(project):
        return {
            "status": "resumable",
            "reason": "existing Snakemake work found without a public delivery manifest",
        }
    return {"status": "new"}
