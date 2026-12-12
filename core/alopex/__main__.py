"""Parse arguments, dispatch internal Alopex commands, and handle exit status."""
from __future__ import annotations

import argparse
import json
import os
import shlex
import signal
import subprocess
import sys
from pathlib import Path

from .config import (
    DD_PROTOCOLS,
    BISCUIT_INDEX_SUFFIXES,
    BISCUIT_TRANSIENT_SUFFIXES,
    MANAGED_SPECIES,
    SPIKE_CONTIGS,
    _reference_file_present,
    backend_active_index_paths,
    envs_section_sha256,
    envs_spec_logical_name,
    export_config_scalars,
    load_project_config,
    managed_alignment_contigs,
    validate_downstream_reference,
    validate_tss_reference,
    validate_reference_component,
)
from .delivery import (
    create_run_snapshot,
    project_status,
    run_multiqc_report,
    write_delivery_ready,
    write_final_sample_manifest,
)
from .inputs import (
    _resolve_config,
    call_droplet_cells,
    copy_demux_fastq,
    demux_source_revision,
    discover_project_config,
    droplet_output_disk_mb,
    init_project_directory,
    print_refresh_result,
    raw_input_lock,
    refresh_manifest,
    stage_droplet_reads,
    verify_demux_binary_revision,
    write_demux_completion,
    write_initial_cell_manifest,
    write_run_metadata,
)
from .io import (
    publish,
)
from .maintenance import (
    _ANALYSIS_MASK_INTERVALS,
    append_spikein_contigs,
    begin_reference_build,
    build_downstream_references,
    environment_is_reusable,
    fai_contract_check,
    finalize_release,
    import_reference_binding,
    mask_analysis_reference,
    publish_release,
    rebuild_source_fai,
    record_environment_identity,
    relocate_downstream_bindings,
    seal_downstream_reference_bindings,
    seal_reference_component,
    stage_route_config,
    synthesize_route_config,
    validate_benchmark,
    validate_gencode_annotation,
    validate_release,
    verify_route_outputs,
    write_envs_section_spec,
)
from .reviewed import export_reviewed_droplet
from .runtime import (
    read_controller_progress,
)
from .science import (
    call_droplet_cpg,
    check_indexed_bam,
    check_biscuit_indexed_bam,
    index_bam_for_report,
    emit_biscuit_cpg,
    emit_rastair_cpg,
    biscuit_pileup_lines,
    mask_bismark_extraction_overlap,
    run_bismark_pair_split,
    run_bismark_filter_summary,
    _read_biscuit_native_mapping,
    run_bsconv_extraction,
    taps_bwa_insert_model,
    write_dupsifter_mqc,
    write_biscuit_pileup_stats,
    write_bismark_coverage_identity,
    verified_bismark_coverage,
    write_taps_alignment_qc,
)


# Internal CLI

def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m alopex", description="Internal command-line interface for Alopex.")
    commands = parser.add_subparsers(dest="command", required=True)

    present = commands.add_parser("present-command", help="Run and monitor a command, log its full output, and return its exit status.")
    present.add_argument("--mode", choices=("doctor", "doctor-conda", "doctor-reference", "doctor-demux", "doctor-download", "pipeline"), required=True)
    present.add_argument("--title", required=True)
    present.add_argument("--log-dir", type=Path, required=True)
    present.add_argument("--project", type=Path)
    present.add_argument("argv", nargs=argparse.REMAINDER)

    multiqc_report = commands.add_parser("multiqc-report", help="Generate a pipeline MultiQC report using isolated configuration.")
    multiqc_report.add_argument("--file-list", type=Path, required=True, help="Pipeline-generated JSON list of source paths.")
    multiqc_report.add_argument("--config", type=Path, required=True)
    multiqc_report.add_argument("--output-dir", type=Path, required=True)
    multiqc_report.add_argument("--comment", default="")


    init = commands.add_parser("init-project", help="Create the project directory structure, templates, and launcher symlink.")
    init.add_argument("path", nargs="?", default=".", help="Project directory. Defaults to the current directory.")
    init.add_argument("--pipeline-root", required=True, help="Pipeline installation root for templates and the launcher symlink.")
    discover_config = commands.add_parser("discover-project-config", help="Search parent directories for the project configuration. Report access errors immediately.")
    discover_config.add_argument("start", type=Path)
    scalars = commands.add_parser("config-scalars", help="Emit the configuration values for platform routing as shell assignments ready for eval.")
    scalars.add_argument("--config", required=True)
    progress = commands.add_parser("controller-progress", help="Read new progress entries from the controller log without writing state files.")
    progress.add_argument("--log", required=True)
    progress.add_argument("--offset", type=int, default=0)
    synthesize = commands.add_parser("synthesize-config", help="Generate the effective configuration for test mode.")
    for field in ('--source', '--destination', '--route'):
        synthesize.add_argument(field, required=True)
    refresh = commands.add_parser("refresh-manifest", help="Refresh the sample manifest from 01_raw/.")
    refresh.add_argument("--project", help="Project root. Defaults to the current directory.")
    refresh.add_argument("--configfile", help="Project configuration path. Must be <project>/00_config/config.yaml.")
    refresh.add_argument("--dry-run", action="store_true", help="Preview the proposed manifest without writing it.")
    read_lock = commands.add_parser("with-raw-input-lock", help="Run the production launcher under a shared raw-input lock.")
    read_lock.add_argument("project", type=Path)
    read_lock.add_argument("launcher")


    create = commands.add_parser("snapshot-create", help="Create or reuse a content-addressed run snapshot.")
    for field in ('--pipeline-root', '--project', '--config', '--control-env', '--biscuit-env',
                      '--bismark-env', '--rastair-env'):
        create.add_argument(field, required=True)
    create.add_argument("--allow-external-config", action="store_true")
    status = commands.add_parser("project-status", help="Print delivery status for the project as JSON.")
    status.add_argument("--project", required=True)
    status.add_argument("--current-snapshot")
    variant = commands.add_parser("archive-variants", help="Archive cell-level SNV evidence from retained Cabernet/Bismark BAMs.")
    variant.add_argument("--project", type=Path, required=True)
    variant.add_argument("--expected-delivery-id", required=True)
    variant.add_argument("--library", help="Released project_sample_id; required when more than one library passed.")
    variant.add_argument("--bed", type=Path, help="Optional zero-based, half-open genomic intervals.")
    variant.add_argument("--forced-sites", type=Path, help="Optional TSV chrom,pos1,ref,alt of alleles to recount even without an ALT seed.")
    variant.add_argument("--audit-bam", action="store_true", help="Independently verify the original retained BAMs; use with bounded test regions.")
    variant.add_argument("--workers", type=int, default=1, help="Maximum single-core workers for sorting and scanning within the current CPU allocation (default: 1).")
    ready = commands.add_parser("delivery-ready", help="Write the delivery_ready marker for the publication transaction.")
    for field in ('--ready', '--staged-results', '--run-snapshot'):
        ready.add_argument(field, required=True)
    atomic = commands.add_parser("atomic-publish", help="Validate and atomically publish a set of files from scratch.")
    atomic.add_argument("--file", action="append", nargs=2, metavar=("SOURCE", "DESTINATION"),
                        required=True, dest="files")
    atomic.add_argument("--commit-last", default="")
    atomic.add_argument("--bam-destination", default="")
    atomic.add_argument("--samtools", default="samtools")


    stats = commands.add_parser("biscuit-pileup-stats", help="Record the identity and row count of the decompressed native VCF from stdin.")
    stats.add_argument("--output", type=Path, required=True)
    stats.add_argument("--sample", required=True)
    stats.add_argument("--mapped-reads", type=int, required=True)
    pileup = commands.add_parser("biscuit-vcf", help="Validate and write the complete BISCUIT VCF for the cell.")
    biscuit_cpg = commands.add_parser("biscuit-cpg", help="Write integer BISCUIT CpG counts from native SP and CV values.")
    mapq = commands.add_parser("check-biscuit-mapq", help="Validate the native MAPQ table before publishing QC.")
    mapq.add_argument("table", type=Path)
    index_bam = commands.add_parser("index-bam", help="Build the staged BAM index and bind it to the producer report.")
    index_bam.add_argument("--extra-threads", type=int, default=0)
    check_bam = commands.add_parser("check-indexed-bam", help="Verify a BAM and its BAI against their producer report.")
    check_biscuit = commands.add_parser("check-biscuit-bam", help="Verify the cell, processing stage and indexed BISCUIT BAM.")
    for command_parser in (index_bam, check_biscuit):
        command_parser.add_argument("--samtools", required=True)
        command_parser.add_argument("--producer", choices=("dupsifter", "bsconv"), required=True)
        command_parser.add_argument("--sample", required=True)
    for command_parser in (index_bam, check_bam, check_biscuit):
        command_parser.add_argument("--bam", type=Path, required=True)
        command_parser.add_argument("--report", type=Path, required=True)
    for command_parser in (pileup, biscuit_cpg):
        command_parser.add_argument("--vcf", required=True)
        command_parser.add_argument("--stats", required=True)
        command_parser.add_argument("--sample", required=True)
    for command_parser in (stats, pileup, biscuit_cpg):
        command_parser.add_argument("--fai", required=True, type=Path)

    seal_cov = commands.add_parser("seal-bismark-coverage", help="Reconcile native coverage with its cell report.")
    read_cov = commands.add_parser("read-bismark-coverage", help="Stream the coverage bound to this cell and report.")
    for command_parser in (seal_cov, read_cov):
        command_parser.add_argument("--identity", required=True, type=Path)
        command_parser.add_argument("--report", required=True, type=Path)
        command_parser.add_argument("--sample", required=True)
        command_parser.add_argument("--protocol", required=True, choices=("cabernet", *DD_PROTOCOLS))

    taps_insert = commands.add_parser("taps-bwa-insert-model", help="Infer the TAPS BWA insert-size distribution while retaining long fragments.")
    for field in ("r1", "r2", "bwa", "prefix", "scratch"):
        taps_insert.add_argument("--" + field, required=True)
    taps_insert.add_argument("--threads", type=int, required=True)

    taps_qc = commands.add_parser("taps-alignment-qc", help="Count retained and callable alignments in the TAPS BAM.")
    for field in ("bam", "samtools", "scratch", "sample", "output"):
        taps_qc.add_argument("--" + field, required=True)
    taps_qc.add_argument("--build-index-threads", type=int, help="Build the BAI in job scratch with this many extra threads.")
    taps_cpg = commands.add_parser("rastair-cpg", help="Convert native Rastair counts and record control QC.")
    for field in ("bed", "reference", "alignment-qc", "output-qc", "bam", "samtools", "scratch", "vcf", "output-snp", "sample", "species"):
        taps_cpg.add_argument("--" + field, required=True)

    write_initial = commands.add_parser("write-cell-manifest", help="Write the initial cell manifest.")
    for field in ('project_manifest', 'barcode_map', 'out_tsv'):
        write_initial.add_argument(field)
    write_initial.add_argument("--species", required=True)
    write_initial.add_argument("--protocol", required=True)
    write_initial.add_argument("--project-sample-id")
    write_initial.add_argument("--called-cells", action="append", type=lambda value: value.split(":", 1), default=[])
    umi = commands.add_parser("call-droplet-cpg", help="Call molecular consensus by cytosine site and UMI.")
    for field in ("bam", "reference", "coverage", "qc", "mbias", "scratch", "samtools", "sample"):
        umi.add_argument("--" + field, required=True)
    umi.add_argument("--protocol", choices=DD_PROTOCOLS, required=True)
    umi.add_argument("--threads", type=int, default=1)
    calling = commands.add_parser("call-droplet-cells", help="Call Droplet cells using the trough between the two modes.")
    for field in ("counts", "output", "metrics"):
        calling.add_argument("--" + field, required=True)
    calling.add_argument("--demux-binary", required=True)
    calling.add_argument("--protocol", choices=DD_PROTOCOLS, required=True)
    calling.add_argument("--threads", type=int, default=1)
    calling.add_argument("--spool", required=True)
    stage_droplet = commands.add_parser("stage-droplet-reads", help="Parse paired reads, stage raw barcodes, and commit complete counts.")
    for mate in ("r1", "r2"):
        stage_droplet.add_argument("--" + mate, action="append", required=True)
    for field in ("spool", "counts", "structure", "binary", "decoder-python"):
        stage_droplet.add_argument("--" + field, required=True)
    stage_droplet.add_argument("--protocol", choices=DD_PROTOCOLS, required=True)
    stage_droplet.add_argument("--threads", type=int, required=True)
    review = commands.add_parser("export-reviewed-droplet", help="Export exact pairs for additional, independently reviewed cells.")
    for field in ("primary-report", "reviewed-cells", "output"):
        review.add_argument("--" + field, required=True)
    review.add_argument("--spool", help="Reuse the staged pairs for the same raw library.")
    review.add_argument("--threads", type=int, default=4)
    write_metadata = commands.add_parser("write-demux-metadata", help="Write MultiQC data and the manifest within the demux transaction.")
    for arg in ("report_path", "mqc_path", "manifest_path", "dna_dir",
                "pipeline_mode", "route_id", "downstream_dna", "raw_sample", "cell_manifest_path"):
        write_metadata.add_argument(arg)
    write_metadata.add_argument("--calling-metrics", default="")
    write_metadata.add_argument("--structure-metrics", default="")
    write_completion = commands.add_parser("write-demux-completion", help="Write the completion record within the demux transaction.")
    write_completion.add_argument("out_json")
    for field in ('--run-id', '--project-sample-id', '--manifest', '--report', '--mqc',
                      '--dna-dir', '--cell-manifest'):
        write_completion.add_argument(field, required=True)
    write_final = commands.add_parser("write-sample-manifest", help="Write the final sample manifest.")
    for arg in ("initial_manifest", "intermediate_dir", "staged_results_dir",
                "published_results_dir", "out_tsv", "pair_qc_json", "cutadapt_qc_json"):
        write_final.add_argument(arg)
    write_final.add_argument("--bismark", required=True)
    write_final.add_argument("--workers", required=True, type=int)
    write_final.add_argument("--options-json", required=True)
    write_dupsifter = commands.add_parser("write-dupsifter-qc", help="Write Dupsifter data for MultiQC.")
    write_dupsifter.add_argument("stat_path")
    write_dupsifter.add_argument("out_json")
    write_dupsifter.add_argument("--sample", required=True)
    write_dupsifter.add_argument("--metadata", required=True, help="Path to the Dupsifter job metadata JSON.")
    write_dupsifter.add_argument("--cutadapt-report", required=True, type=Path)
    extract = commands.add_parser("extract-bsconv", help="Extract the high-CpH read classification from the bsconv TSV.")
    extract.add_argument("--bsconv-tsv", required=True, type=Path)
    extract.add_argument("--threshold", required=True, type=float)
    extract.add_argument("--high-read-names", required=True, type=Path)
    extract.add_argument("--summary-json", required=True, type=Path)
    extract.add_argument("--multiqc-json", type=Path)
    extract.add_argument("--sample-name", required=True)
    extract.add_argument("--excluded-contigs-json", required=True,
                         help="JSON array of canonical reference contig names excluded from assessment.")
    extract.add_argument("--alignment-bam", required=True, type=Path)
    extract.add_argument("--samtools", default="samtools")
    extract.add_argument("--protocol", choices=("cabernet",), required=True)
    extract.add_argument("--high-cph-role", choices=("cdna_contamination",),
                         required=True)
    split = commands.add_parser("split-bismark-pairs", help="Route and count Bismark BAM read pairs.")
    split.add_argument("--sample", required=True)
    split.add_argument("--excluded-contigs-json", required=True)
    for field in ('--input-bam', '--bio', '--excluded', '--reference'):
        split.add_argument(field, type=Path, required=True)
    overlap = commands.add_parser("mask-bismark-overlap", help="Mask R2 methylation calls at bases aligned by physical R1 for plate extraction.")
    overlap.add_argument("--sample", required=True)
    overlap.add_argument("--reference", type=Path, required=True)
    overlap.add_argument("source", type=Path)
    overlap.add_argument("output", type=Path)
    disk = commands.add_parser("droplet-output-disk-mb", help="Estimate the scratch space needed for the complete Droplet output.")
    disk.add_argument("--spool", required=True, type=Path)
    copy_fastq = commands.add_parser("copy-demux-fastq", help="Copy complete FASTQ files from job scratch to persistent staging.")
    copy_fastq.add_argument("source", type=Path)
    copy_fastq.add_argument("destination", type=Path)
    copy_fastq.add_argument("--workers", type=int, default=1)
    demux_identity = commands.add_parser("demux-identity", help="Compute the source fingerprint or check the identity compiled into demux_rs.")
    demux_identity.add_argument("operation", choices=("revision", "verify-binary"))
    demux_identity.add_argument("path")
    demux_identity.add_argument("expected_revision", nargs="?")
    summary = commands.add_parser("write-filter-summary", help="Write the Bismark filter summary (schema v3).")
    summary.add_argument("--sample", required=True)
    for field in ('--candidate-pairs', '--removed-pairs', '--excluded-pairs'):
        summary.add_argument(field, type=int, required=True)
    summary.add_argument("--processed-bam", type=Path, required=True)
    summary.add_argument("--samtools", required=True)
    summary.add_argument("--percentage", type=float, required=True)
    summary.add_argument("--minimum-count", type=int, required=True)
    summary.add_argument("--protocol", choices=("cabernet", *DD_PROTOCOLS), required=True)
    summary.add_argument("--high-cph-role", choices=("cdna_contamination",), required=True)
    summary.add_argument("--summary-path", type=Path, required=True)
    summary.add_argument("--multiqc-path", type=Path, required=True)


    bench_validate = commands.add_parser("benchmark-validate", help="Verify the Doctor fixture's SHA256 checksums and read-count conservation.")
    bench_validate.add_argument("--root", required=True)
    bench_validate.add_argument("--manifest", required=True)
    bench_stage = commands.add_parser("benchmark-stage", help="Generate the configuration for a workflow in the sandbox.")
    for field in ('--project', '--reference', '--route'):
        bench_stage.add_argument(field, required=True)
    bench_verify = commands.add_parser("benchmark-verify", help="Check count conservation in the sealed outputs.")
    for field in ('--project', '--manifest', '--route'):
        bench_verify.add_argument(field, required=True)
    env_record = commands.add_parser("env-record", help="Record the environment identity for a new prefix.")
    env_record.add_argument("prefix")
    env_record.add_argument("--envs", required=True, help="Path to envs.yaml defining all five roles.")
    env_record.add_argument("--role", required=True)
    env_spec = commands.add_parser("env-spec", help="Extract one environment role as a standalone Conda specification.")
    for field in ('--envs', '--role', '--destination'):
        env_spec.add_argument(field, required=True)
    env_finalize = commands.add_parser("env-finalize", help="Write the release manifest.")
    for field in ('release', 'release_id', 'expected_subdir'):
        env_finalize.add_argument(field)
    env_publish = commands.add_parser("env-publish", help="Atomically switch conda/current.")
    env_publish.add_argument("current")
    env_publish.add_argument("target")
    env_validate = commands.add_parser("env-validate", help="Validate the current release without writing.")
    env_validate.add_argument("current")
    env_validate.add_argument("expected_subdir")
    env_validate.add_argument("--envs", required=True)
    env_validate.add_argument("--installed", action="store_true", help="Check installed package versions and the platform without importing scientific modules.")
    env_reusable = commands.add_parser("env-reusable", help="Check whether an existing environment prefix can be reused.")
    env_reusable.add_argument("prefix")
    env_reusable.add_argument("--envs", required=True)
    env_reusable.add_argument("--role", required=True)


    fai_check = commands.add_parser("fai-check", help="Validate the FAI against the reference requirements.")
    fai_check.add_argument("--mode", choices=("source", "assembled"), required=True)
    fai_check.add_argument("--label", required=True)
    fai_check.add_argument("--fai", type=Path, required=True)
    fai_check.add_argument("--fasta", type=Path, required=True)
    rebuild_fai = commands.add_parser("rebuild-source-fai", help="Build and validate the source FAI in Doctor's private staging directory.")
    rebuild_fai.add_argument("--label", required=True)
    rebuild_fai.add_argument("--fasta", type=Path, required=True)
    rebuild_fai.add_argument("--samtools", required=True)
    suffixes = commands.add_parser("index-suffixes", help="List BISCUIT index suffixes.")
    suffixes.add_argument("--transient", action="store_true")
    indexes = commands.add_parser("index-paths", help="List all index files for the selected backend and mode.")
    indexes.add_argument("--reference", required=True)
    indexes.add_argument("--backend", choices=("biscuit", "bismark", "rastair"), required=True)
    indexes.add_argument("--bismark-local-alignment", action="store_true")
    indexes.add_argument("--bismark-root")
    build_downstream = commands.add_parser("build-downstream", help="Build the TSS and single-CpG references for downstream analysis.")
    build_downstream.add_argument("--species", required=True, choices=sorted(MANAGED_SPECIES))
    for field in ('--fasta', '--annotation-gtf', '--tss-bed', '--single-cpg-bed'):
        build_downstream.add_argument(field, required=True)
    spikein = commands.add_parser("append-spikein", help="Append lambda and pUC19 to the assembled FASTA.")
    for field in ('--lambda-fasta', '--puc19-fasta', '--target-fasta'):
        spikein.add_argument(field, type=Path, required=True)
    mask_par = commands.add_parser("mask-analysis-reference", help="Mask official analysis-set intervals in the candidate FASTA without changing sequence length.")
    mask_par.add_argument("--species", choices=sorted(_ANALYSIS_MASK_INTERVALS), required=True)
    mask_par.add_argument("--fasta", type=Path, required=True)
    binding = commands.add_parser("reference-binding", help="Manage content bindings for Doctor reference output files and their build inputs.")
    binding.add_argument("action", choices=("begin", "seal", "check", "relocate", "import"))
    binding.add_argument("--reference", type=Path, required=True)
    binding.add_argument("--kind", choices=("fasta", "biscuit", "rastair", "bismark-local", "bismark-combined", "downstream"), default="fasta")
    binding.add_argument("--build-input", type=Path)
    binding.add_argument("--root", type=Path)
    binding.add_argument("--annotation-gtf", type=Path)
    binding.add_argument("--species", choices=sorted(MANAGED_SPECIES))
    binding.add_argument("--tss-bed", type=Path)
    binding.add_argument("--single-cpg-bed", type=Path)
    contigs = commands.add_parser("reference-contigs", help="Print the alignment contigs in order for the pinned assembly.")
    contigs.add_argument("--species", required=True, choices=sorted(MANAGED_SPECIES))
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    command = args.command
    try:

        if command == "present-command":
            from .presentation import run_displayed
            argv = args.argv[1:] if args.argv[:1] == ["--"] else args.argv
            if not argv:
                raise ValueError("present-command requires a child command")
            return run_displayed(argv, mode=args.mode, title=args.title,
                                 log_dir=args.log_dir, project=args.project)

        if command == "multiqc-report":
            return run_multiqc_report(args.file_list, args.config, args.output_dir, args.comment)
        elif command == "init-project":
            project = init_project_directory(args.path, args.pipeline_root)
            print(f"Initialized Alopex project: {project}")
            print("Next:")
            print("  1. Put paired FASTQ files under 01_raw/")
            print("  2. ./run_pipeline.sh --refresh-manifest")
            print("  3. ./run_pipeline.sh --dry-run")
            print("  4. ./run_pipeline.sh")
        elif command == "config-scalars":
            config = load_project_config(args.config)
            for var, value in export_config_scalars(config).items():
                print(f"{var}={shlex.quote(value)}")
        elif command == "discover-project-config":
            print(discover_project_config(args.start))
        elif command == "controller-progress":
            offset, progress = read_controller_progress(args.log, args.offset)
            print(offset, progress)
        elif command == "synthesize-config":
            synthesize_route_config(Path(args.source), Path(args.destination), args.route)
        elif command == "refresh-manifest":
            try:
                project, config_path = _resolve_config(args.project, args.configfile)
                result = refresh_manifest(
                    project_dir=project,
                    config_path=config_path,
                    dry_run=bool(args.dry_run),
                )
            except Exception as exc:
                print(f"ERROR: {exc}", file=sys.stderr)
                return 2
            return print_refresh_result(args, result)

        elif command == "with-raw-input-lock":
            with raw_input_lock(args.project, exclusive=False) as descriptor:
                os.set_inheritable(descriptor, True)
                os.environ["DNA_PIPELINE_RAW_LOCK_PID"] = str(os.getpid())
                os.execvp("bash", ["bash", args.launcher])
        elif command == "snapshot-create":
            print(create_run_snapshot(
                pipeline_root=args.pipeline_root,
                project_dir=args.project,
                config_path=args.config,
                control_env=args.control_env,
                biscuit_env=args.biscuit_env,
                bismark_env=args.bismark_env,
                rastair_env=args.rastair_env,
                allow_external_config=args.allow_external_config,
            ))
        elif command == "project-status":
            result = project_status(
                project_dir=args.project,
                current_snapshot=args.current_snapshot,
            )
            print(json.dumps(result, ensure_ascii=False, sort_keys=True))
        elif command == "archive-variants":
            from .variant_archive import archive_variants

            result = archive_variants(args.project, expected_delivery_id=args.expected_delivery_id,
                                      library=args.library, bed=args.bed, forced_sites=args.forced_sites,
                                      audit_bam=args.audit_bam, workers=args.workers)
            print(json.dumps(result, ensure_ascii=False, sort_keys=True))
        elif command == "delivery-ready":
            run_snapshot = str(args.run_snapshot).strip()
            if not run_snapshot:
                raise ValueError(
                    "publishing requires a launcher-managed run snapshot. "
                    "Direct Snakemake runs stop at 02_work/results_stage; rerun via "
                    "core/run_pipeline.sh to publish."
                )
            write_delivery_ready(
                args.ready,
                staged_results_dir=args.staged_results,
                run_snapshot_path=run_snapshot,
            )
        elif command == "atomic-publish":
            pairs = [(Path(source), Path(destination)) for source, destination in args.files]
            publish(
                pairs,
                commit_last=Path(args.commit_last) if args.commit_last else None,
                bam_destination=Path(args.bam_destination) if args.bam_destination else None,
                samtools=args.samtools,
            )

        elif command == "check-biscuit-mapq":
            _read_biscuit_native_mapping(args.table)
        elif command == "index-bam":
            index_bam_for_report(args.bam, args.samtools, args.extra_threads, args.report, args.sample, args.producer)
        elif command == "check-biscuit-bam":
            check_biscuit_indexed_bam(args.bam, args.samtools, args.report, args.sample, args.producer)
        elif command == "check-indexed-bam":
            check_indexed_bam(args.bam, json.loads(args.report.read_bytes()))
        elif command == "biscuit-pileup-stats":
            write_biscuit_pileup_stats(sys.stdin.buffer, args.output, args.sample, args.mapped_reads, args.fai)
        elif command == "biscuit-vcf":
            sys.stdout.buffer.writelines(biscuit_pileup_lines(args.vcf, args.stats, args.sample, args.fai))
        elif command == "biscuit-cpg":
            emit_biscuit_cpg(args.vcf, sys.stdout, stats=args.stats, sample=args.sample, fai=args.fai)
        elif command == "seal-bismark-coverage":
            write_bismark_coverage_identity(sys.stdin.buffer, args.identity, args.report, args.sample, args.protocol)
        elif command == "read-bismark-coverage":
            sys.stdout.buffer.writelines(
                verified_bismark_coverage(sys.stdin.buffer, args.identity, args.report, args.sample, args.protocol)
            )
        elif command == "call-droplet-cpg":
            call_droplet_cpg(args.bam, args.reference, args.coverage, args.qc, args.mbias, sample=args.sample, scratch=args.scratch, samtools=args.samtools, threads=args.threads, protocol=args.protocol)
        elif command == "call-droplet-cells":
            call_droplet_cells(args.counts, args.output, args.metrics, demux_binary=args.demux_binary, threads=args.threads, spool=args.spool, protocol=args.protocol)
        elif command == "stage-droplet-reads":
            stage_droplet_reads(args.r1, args.r2, args.spool, args.counts, args.structure,
                                binary=args.binary, decoder_python=args.decoder_python, threads=args.threads, protocol=args.protocol)
        elif command == "export-reviewed-droplet":
            export_reviewed_droplet(args.primary_report, args.reviewed_cells, args.output, spool=args.spool, threads=args.threads)
        elif command == "write-cell-manifest":
            write_initial_cell_manifest(
                args.project_manifest, args.barcode_map, args.out_tsv,
                species=args.species, protocol=args.protocol, called_cells=args.called_cells,
                project_sample_id=args.project_sample_id,
            )
        elif command == "write-demux-metadata":
            write_run_metadata(
                args.report_path, args.mqc_path, args.manifest_path, args.dna_dir,
                args.pipeline_mode, args.route_id, args.downstream_dna,
                args.raw_sample, args.cell_manifest_path,
                calling_metrics=args.calling_metrics, structure_metrics=args.structure_metrics,
            )
        elif command == "write-demux-completion":
            write_demux_completion(
                args.out_json,
                run_id=args.run_id,
                project_sample_id=args.project_sample_id,
                manifest_path=args.manifest,
                report_path=args.report,
                mqc_path=args.mqc,
                dna_dir=args.dna_dir,
                cell_manifest_path=args.cell_manifest,
            )
        elif command == "write-sample-manifest":
            write_final_sample_manifest(
                args.initial_manifest, args.intermediate_dir, args.staged_results_dir,
                args.out_tsv,
                options=json.loads(args.options_json),
                published_results_dir=args.published_results_dir,
                bismark=args.bismark,
                pair_qc_multiqc_json=args.pair_qc_json,
                cutadapt_qc_multiqc_json=args.cutadapt_qc_json,
                workers=args.workers,
            )
        elif command == "taps-bwa-insert-model":
            print(taps_bwa_insert_model(args.r1, args.r2, args.bwa, args.prefix, args.scratch, args.threads))
        elif command == "taps-alignment-qc":
            write_taps_alignment_qc(args.bam, args.samtools, args.scratch, args.sample, args.output,
                                    index_threads=args.build_index_threads)
        elif command == "rastair-cpg":
            emit_rastair_cpg(args.bed, args.reference, args.alignment_qc, args.output_qc, sys.stdout,
                             bam=args.bam, samtools=args.samtools, scratch=args.scratch,
                             vcf=args.vcf, output_snp=args.output_snp, sample=args.sample, species=args.species)
        elif command == "write-dupsifter-qc":
            write_dupsifter_mqc(
                args.stat_path, args.out_json, args.sample,
                metadata=json.loads(args.metadata), cutadapt_report=args.cutadapt_report,
            )
        elif command == "extract-bsconv":
            run_bsconv_extraction(args)
        elif command == "split-bismark-pairs":
            return run_bismark_pair_split(args)
        elif command == "mask-bismark-overlap":
            mask_bismark_extraction_overlap(args.source, args.output, args.sample, args.reference)
        elif command == "droplet-output-disk-mb":
            print(droplet_output_disk_mb(args.spool))
        elif command == "copy-demux-fastq":
            print(json.dumps(copy_demux_fastq(args.source, args.destination, args.workers)))
        elif command == "demux-identity":
            if args.operation == "revision":
                if args.expected_revision is not None:
                    raise ValueError("demux-identity revision accepts only the source path")
                print(demux_source_revision(args.path))
            else:
                if args.expected_revision is None:
                    raise ValueError("demux-identity verify-binary requires the expected revision")
                verify_demux_binary_revision(args.path, args.expected_revision)
        elif command == "write-filter-summary":
            run_bismark_filter_summary(args)

        elif command == "benchmark-validate":
            validate_benchmark(Path(args.root), Path(args.manifest))
        elif command == "benchmark-stage":
            stage_route_config(Path(args.project), Path(args.reference), args.route)
        elif command == "benchmark-verify":
            verify_route_outputs(Path(args.project), Path(args.manifest), args.route)
        elif command == "env-record":
            record_environment_identity(
                prefix=args.prefix,
                role=args.role,
                spec_name=envs_spec_logical_name(args.role),
                spec_sha256=envs_section_sha256(args.envs, args.role),
            )
        elif command == "env-spec":
            write_envs_section_spec(args.envs, args.role, args.destination)
        elif command == "env-finalize":
            finalize_release(args.release, args.release_id, args.expected_subdir)
        elif command == "env-publish":
            publish_release(args.current, args.target)
        elif command == "env-validate":
            validate_release(args.current, args.expected_subdir, args.envs, installed=args.installed)
        elif command == "env-reusable":
            environment_is_reusable(args.prefix, args.role, args.envs)

        elif command == "reference-binding":
            if args.action == "relocate" and args.kind != "downstream":
                raise ValueError("relocate requires --kind downstream")
            if args.action == "begin":
                if args.build_input is None:
                    raise ValueError("--build-input is required")
                begin_reference_build(args.reference, args.build_input, args.annotation_gtf)
            elif args.kind == "downstream":
                if args.tss_bed is None or args.single_cpg_bed is None:
                    raise ValueError("downstream bindings require TSS and single-CpG paths")
                if args.action == "relocate":
                    relocate_downstream_bindings(args.reference, args.tss_bed, args.single_cpg_bed)
                elif args.action == "seal":
                    if args.annotation_gtf is None or args.build_input is None:
                        raise ValueError("sealing downstream references requires --annotation-gtf and --build-input")
                    validate_gencode_annotation(args.annotation_gtf, args.species, args.reference)
                    seal_downstream_reference_bindings(args.reference, args.annotation_gtf,
                        args.tss_bed, args.single_cpg_bed, args.build_input)
                else:
                    tss = validate_tss_reference(args.reference, args.tss_bed, args.annotation_gtf)
                    cpg = validate_downstream_reference(args.reference, args.single_cpg_bed, "single-cpg", args.annotation_gtf)
                    if any(tss["annotation"][field] != cpg["annotation"][field] for field in ("sha256", "size_bytes")):
                        raise ValueError("TSS and SingleCpG reference bindings identify different GTF annotations")
                    annotation = args.annotation_gtf
                    if annotation is not None and not _reference_file_present(annotation):
                        annotation = None
                    validate_gencode_annotation(annotation, args.species, args.reference, tss["annotation"]["sha256"])
                    if args.action == "import":
                        for path, kind in ((args.tss_bed, "tss"), (args.single_cpg_bed, "single-cpg")):
                            import_reference_binding(args.reference, kind, artifact=path, annotation=args.annotation_gtf)
            elif args.action == "import":
                import_reference_binding(args.reference, args.kind, root=args.root)
            elif args.action == "seal":
                seal_reference_component(args.reference, args.kind, build_input=args.build_input, root=args.root)
            else:
                validate_reference_component(args.reference, args.kind, root=args.root)
        elif command == "reference-contigs":
            print("\n".join(name for name, _length in managed_alignment_contigs(args.species) if name not in SPIKE_CONTIGS))
        elif command == "fai-check":
            return 0 if fai_contract_check(args.mode, args.label, args.fai, args.fasta) else 1
        elif command == "rebuild-source-fai":
            # subprocess.run reaps the native command. TemporaryDirectory removes this candidate on signal exit.
            def interrupted(signum, _frame):
                raise SystemExit(128 + signum)

            signals = (signal.SIGTERM, signal.SIGHUP)
            original = {sig: signal.signal(sig, interrupted) for sig in signals}
            try:
                return rebuild_source_fai(args.label, args.fasta, args.samtools)
            finally:
                for sig, handler in original.items():
                    signal.signal(sig, handler)
        elif command == "index-suffixes":
            suffixes_list = BISCUIT_TRANSIENT_SUFFIXES if args.transient else BISCUIT_INDEX_SUFFIXES
            print("\n".join(suffixes_list))
        elif command == "index-paths":
            print("\n".join(map(str, backend_active_index_paths(
                args.reference, args.backend,
                bismark_local_alignment=args.bismark_local_alignment,
                bismark_root=args.bismark_root,
            ))))
        elif command == "append-spikein":
            append_spikein_contigs(args.lambda_fasta, args.puc19_fasta, args.target_fasta)
        elif command == "mask-analysis-reference":
            mask_analysis_reference(args.species, args.fasta)
        elif command == "build-downstream":
            payload = build_downstream_references(
                species=args.species,
                fasta=args.fasta,
                annotation_gtf=args.annotation_gtf,
                tss_bed=args.tss_bed,
                single_cpg_bed=args.single_cpg_bed,
            )
            print(json.dumps(payload, ensure_ascii=False, sort_keys=True))
        else:
            raise ValueError(f"unsupported alopex command: {command}")
    except (
        ValueError,
        RuntimeError,
        OSError,
        subprocess.SubprocessError,
    ) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
