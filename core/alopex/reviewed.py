"""Export exact, fully structured reads from independently reviewed Droplet cells."""
from __future__ import annotations

import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from .config import DD_PROTOCOLS, file_identity, get_protocol
from .inputs import (
    DROPLET_SPOOL_VERSION, _iter_delimited_rows, _parse_demux_report, demux_ledger_sources,
    demux_source_revision, droplet_design_barcodes, read_demux_report,
    stage_droplet_reads, verify_demux_binary_revision,
)
from .io import project_temporary_parent
from .paths import PIPELINE_ROOT

_LOADED_MODULE_CODE = sys._getframe().f_code


def export_reviewed_droplet(primary_report: str, reviewed_cells: str, output: str, *,
                            spool: str | None = None, threads: int = 4) -> None:
    primary = Path(primary_report).resolve(strict=True)
    review = Path(reviewed_cells).resolve(strict=True)
    dest = Path(output).absolute()
    if os.path.lexists(dest):
        raise FileExistsError(f"Reviewed export destination already exists: {dest}")
    if threads < 1:
        raise ValueError("threads must be positive")
    evidence = [file_identity(path) for path in (primary, review)]
    report = read_demux_report(primary)
    modes = {get_protocol(p).demux_mode: p for p in DD_PROTOCOLS}
    if report["mode"] not in modes:
        raise ValueError("A Droplet primary demux report is required")
    sample = report["samples"][0]["sample_name"]
    primary_cells = {r["dna_barcode"] for r in report["samples"]}
    design = droplet_design_barcodes()
    barcodes = set()
    with review.open(encoding="utf-8-sig", newline="") as stream:
        rows = _iter_delimited_rows(stream, review, delimiter=",")
        if next(rows, (0, []))[1] != ["sample_name", "DNA_Barcode"]:
            raise ValueError("Reviewed CSV requires the header sample_name,DNA_Barcode")
        for line, row in rows:
            if len(row) != 2 or row[0] != sample or row[1] not in design:
                raise ValueError(f"Invalid library or design barcode at {review}:{line}")
            barcode = row[1]
            if barcode in primary_cells or barcode in barcodes:
                raise ValueError(f"Primary or repeated barcode at {review}:{line}: {barcode}")
            barcodes.add(barcode)
    if not barcodes:
        raise ValueError("The reviewed list has no additional cells")

    ledger = Path(str(primary) + ".ambiguities.jsonl.gz")
    with gzip.open(ledger, "rt", encoding="utf-8") as stream:
        sources = demux_ledger_sources(stream, ledger, report)

    def check_raw_sources() -> None:
        for lane in report["input_sources"]:
            for mate in lane:
                path = Path(mate["path"])
                stat = path.stat()
                if (str(path.resolve()), stat.st_size, stat.st_mtime_ns) != (mate["path"], mate["size_bytes"], mate["mtime_ns"]):
                    raise ValueError(f"Raw FASTQ changed since primary demultiplexing: {path}")

    check_raw_sources()
    existing = Path(spool).resolve(strict=True) if spool is not None else None
    if existing is not None and dest.resolve().is_relative_to(existing):
        raise ValueError("The reviewed export would be inside the input spool")
    dest.parent.mkdir(parents=True, exist_ok=True)
    binary = PIPELINE_ROOT / "conda/rust/bin/demux_rs"
    verify_demux_binary_revision(binary, demux_source_revision(PIPELINE_ROOT / "core/demux_rs"))
    mate1, mate2 = zip(*sources, strict=True)
    with tempfile.TemporaryDirectory(prefix="reviewed_droplet_", dir=project_temporary_parent(dest)) as tmp:
        work = Path(tmp)
        staged = existing or work / "spool"
        if existing is None:
            stage_droplet_reads(mate1, mate2, staged, work / "counts.tsv", work / "structure.json",
                                protocol=modes[report["mode"]], binary=str(binary), threads=threads,
                                decoder_python=str(PIPELINE_ROOT / "conda/current/bismark/bin/python"))
        manifest = json.loads((staged / "manifest.json").read_bytes())
        if (manifest["version"] != DROPLET_SPOOL_VERSION or manifest["mode"] != report["mode"]
                or manifest["sources"] != report["input_sources"] or manifest["source_read_pairs"] != report["source_read_pairs"]
                or manifest["pairs"] != report["input_read_pairs"]):
            raise ValueError("Staged pairs disagree with the primary demux library or raw inputs")
        selected = work / "reviewed.csv"
        with selected.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["DNA_Barcode", "Cell_Order"])
            writer.writerows((cb, rank) for rank, cb in enumerate(sorted(barcodes), 1))
        result = work / "export"
        result.mkdir()
        supplementary = result / "report.json"
        cmd = [str(binary), "--mode", report["mode"], "--droplet-exact-only", "--droplet-spool", str(staged),
               "--sample-name", sample, "--barcode-map", str(selected), "--dna-out-dir", str(result / "fastq"),
               "--json-report", str(supplementary), "--threads", str(threads),
               "--min-matched-read-pairs", str(report["retention_threshold"])]
        for r1, r2 in sources:
            cmd.extend(["--r1", r1, "--r2", r2])
        subprocess.run(cmd, check=True)
        counts = _parse_demux_report(json.loads(supplementary.read_bytes()), supplementary,
                                     retention_policy="reviewed_exact_pairs")
        if (any(counts[key] != report[key] for key in
                ("mode", "input_sources", "source_read_pairs", "input_read_pairs", "retention_threshold"))
                or {r["sample_name"] for r in counts["samples"]} != {sample}
                or {r["dna_barcode"] for r in counts["samples"]} != barcodes):
            raise ValueError("Reviewed replay output disagrees with the requested library or cells")
        written = sum(r["dna_read_count"] for r in counts["samples"] if r["dna_status"] == "Pass")
        check_raw_sources()
        if [file_identity(path) for path in (primary, review)] != evidence:
            raise ValueError("The primary report or reviewed cell list changed during export")
        receipt = {"sample_name": sample, "protocol": modes[report["mode"]], "raw_pairs": counts["input_read_pairs"],
                   "reviewed_cells": len(barcodes), "exact_pairs": counts["matched_reads"], "written_pairs": written,
                   "primary_report": evidence[0], "reviewed_csv": evidence[1], "source_pairs": sources}
        (result / "review.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        if os.path.lexists(dest):
            raise FileExistsError(f"Reviewed export destination already exists: {dest}")
        result.rename(dest)
