# Alopex

Alopex preprocesses paired-end single-cell DNA methylation FASTQs. It demultiplexes and aligns reads, writes methylated and unmethylated CpG counts for each cell, and summarizes quality in a MultiQC report. It supports DD-MET3, DD-MET5, Cabernet, and TAPS on macOS and Slurm-based Linux systems.

[Quick start](#quick-start) · [Installation](#install-and-check) · [Protocols](#choose-a-protocol) · [Results](#read-results) · [Downstream notebooks](#run-downstream-notebooks)

---

## Quick start

Process one human DD-MET3 library called `Patient001`. Use a prepared Alopex installation and your own paired DD-MET3 FASTQs. For a fresh installation, follow [Install and check](#install-and-check) until Doctor reports `FINAL STATUS: READY`.

<a id="configure-a-project"></a>

1. **Create a project and add the reads.** Replace the paths to the installation and FASTQ files. Keep the project separate from the Alopex installation.

   ```bash
   ALOPEX=/path/to/Alopex
   PROJECT="$HOME/alopex-projects/Patient001"
   "$ALOPEX/core/run_pipeline.sh" --init-project "$PROJECT"
   cd "$PROJECT"
   cp /path/to/reads_R1.fastq.gz 01_raw/Patient001_R1.fastq.gz
   cp /path/to/reads_R2.fastq.gz 01_raw/Patient001_R2.fastq.gz
   ```

2. **Set the species and protocol.** In the generated `00_config/config.yaml`, edit these keys within the existing template. Leave the other settings in place.

   ```yaml
   species: hg38
   analysis:
     protocol: DD-MET3
   ```

   On Slurm, set the partition and account as required by your cluster. The template uses `slurm.qos: huge`. Use `slurm.qos: null` for the cluster default.

3. **Register the library.** Check that the manifest has a row with `dna_raw_sample` set to `Patient001`, `species` set to `hg38`, and `protocol` set to `DD-MET3`. Leave `rna_sample` empty for DNA-only analysis.

   ```bash
   ./run_pipeline.sh --refresh-manifest
   cat 00_config/sample_manifest.tsv
   ```

4. **Preview and run.** Check that the dry run selects DD-MET3, Bismark, and hg38. Then launch the analysis from the same directory.

   ```bash
   ./run_pipeline.sh --dry-run
   ```

   ```bash
   ./run_pipeline.sh
   ```

5. **Check the outputs.** Look for `"status": "complete"` in `03_results/run_manifest.json`. Open `03_results/QC_Results/multiqc_report.html` to inspect alignment, conversion, and per-cell QC. See [Read results](#read-results) for the CpG files and [Run downstream notebooks](#run-downstream-notebooks) for optional QC and matrix export.

---

## Install and check

### Get Alopex

Install Conda, Git, curl, gzip, and a C compiler. Download `Alopex-v20.tar.gz`, `SHA256SUMS`, and `SOURCE_SHA256SUMS` from the [v20 release](https://github.com/Felix-owo/Alopex/releases/tag/v20), then verify and extract the archive.

```bash
shasum -a 256 -c SHA256SUMS &&
  tar -xzf Alopex-v20.tar.gz &&
  cd Alopex-v20
```

On Linux, `sha256sum -c SHA256SUMS` is equivalent.

### Prepare reference sources

Create the directory and save the following files under `resources/reference_source/` using the names shown. Decompress the FASTA and GTF downloads where needed. The full Doctor check uses both human and mouse references.

| Required filename | Source |
| --- | --- |
| `hg38.analysis.fa` | [GIABv3 GRCh38 masked no-ALT assembly with decoys](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz) |
| `mm10.fa` | [UCSC GRCm38/mm10](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.fa.gz) |
| `lambda.fa` | [Lambda J02459.1 FASTA](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=J02459.1&rettype=fasta&retmode=text) |
| `pUC19.fa` | [pUC19 L09137.2 FASTA](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=L09137.2&rettype=fasta&retmode=text) |
| `hg38.genes.gtf` | [GENCODE human v48](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/gencode.v48.annotation.gtf.gz) |
| `mm10.genes.gtf` | [GENCODE mouse M25](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz) |

Doctor adds the supplied lambda and pUC19 sequences to the analysis FASTAs, then builds the indexes and downstream reference files.

### Run Doctor

From the Alopex installation directory, set up the managed environments.

```bash
bash core/doctor.sh conda
```

The managed Bismark environment pins Rust Bismark 3.6.0 with SAMtools/HTSlib 1.25. After an update, check the active binary with `conda/current/bismark/bin/bismark --version`.

Run this on your Mac or the HPC login node. On HPC, verify any [transferred reference bundles](#verify-transferred-references) and warm the dependency cache with `bash core/doctor.sh download` if needed. Build the environments and Rust demultiplexer for the target platform.

Run the full check locally on macOS or from a terminal inside an existing Slurm compute allocation on HPC, such as a JupyterLab terminal on the compute node.

```bash
bash core/doctor.sh
```

Continue after `FINAL STATUS: READY`. Doctor reports its logs under `logs/doctor/` and checks small Cabernet/Bismark, Cabernet/BISCUIT, and TAPS/Rastair runs. Linux workflow jobs are submitted through Slurm.

---

## Choose a protocol

Set `analysis.protocol` to match the library preparation. Use one protocol per project, and run `--refresh-manifest` after setting it so the manifest records the correct protocol.

| `analysis.protocol` | Library | Alignment and counting |
| --- | --- | --- |
| `DD-MET3` | SeekGene DD-MET3 droplet DNA | Non-directional Bismark. Uses the first 12 bases of the R1 insert as a fragment tag for CpG consensus. |
| `DD-MET5` | SeekGene DD-MET5 droplet DNA | Non-directional Bismark. Uses the 12-base library UMI in R1 for CpG consensus. |
| `cabernet` | Plate-based Cabernet DNA | Bismark by default, with BISCUIT as an alternative. Deduplicates read pairs and filters pairs with high CpH retention as a sign of non-conversion. |
| `taps` | Plate-based Cabernet–TAPS+ DNA | BWA-MEM and Rastair. Marks duplicates and reports CpG counts, candidate SNPs, and non-CpG conversion QC. |

### Workflow overview

```mermaid
flowchart TD
    inputs("Paired DNA FASTQs<br/>Sample manifest and reference genome") --> protocol("analysis.protocol")

    protocol --> cabernet("Cabernet<br/>Plate barcode and<br/>mosaic-end matching")
    protocol --> droplet("Droplet-MT<br/>DD-MET3 / DD-MET5<br/>17-base R1 barcode<br/>and cell calling")
    protocol --> taps("TAPS<br/>Plate barcode and<br/>TAPS motif matching")

    cabernet --> cabernet_call("Bismark (default) or BISCUIT<br/>Deduplicate and filter<br/>high CpH, then count CpGs")
    droplet --> droplet_call("Non-directional Bismark<br/>Filter high CpH and apply<br/>per-cytosine tag consensus")
    taps --> taps_call("BWA-MEM alignment<br/>Mark duplicates<br/>Rastair calls CpGs<br/>and candidate SNPs")

    cabernet_call --> results("Per-cell CpG count tables<br/>Cell manifest and MultiQC")
    droplet_call --> results
    taps_call --> results
    results -.-> downstream("Optional cell QC and<br/>SingleCpG AnnData export")
    downstream -.-> methyltree("MethylTree lineage analysis")

    classDef stage fill:#e5f2fd,stroke:#96b4d0,color:#0b456f
    classDef setting fill:#f4f9fe,stroke:#7095b5,color:#0b456f,stroke-dasharray:4 3
    class inputs,cabernet,droplet,taps,cabernet_call,droplet_call,taps_call,results,downstream,methyltree stage
    class protocol setting
```

### Droplet libraries

Both DD protocols read a 17-base cell barcode from R1. Alopex calls cells independently for each DNA library using raw read counts across all chunks, the valley in the count distribution, and the bundled DNA barcode design. Cell IDs combine the library ID and the called barcode, as in `Patient001_<barcode>`. DD-MET3 takes its fragment tag from the trimmed insert and keeps those bases in the alignment read. DD-MET5 can use UMI and insert evidence to filter suspect cell barcodes.

For both protocols, consensus is calculated separately for each cell, reference cytosine, and strand. A resolved tag contributes one methylated or unmethylated observation at that site. MultiQC reports M-bias by sequencing cycle for R1 and R2 using the observations before consensus.

### Plate libraries

For Cabernet or TAPS, fill in `00_config/Barcode_Map.csv` with `DNA_Barcode`, `PlateID`, and `Cell_Order`. To use BISCUIT for Cabernet, set `methylation_backend: biscuit` under `cabernet` in the YAML. TAPS uses a fixed Rastair backend and reports a combined 5mC and 5hmC signal with separate non-CpG QC.

For any protocol, put matched chunks such as `Patient001_L001_R1_001.fastq.gz` and `Patient001_L001_R2_001.fastq.gz` under `01_raw/`. The manifest registers each library once. Keep the intended libraries in the manifest and the original FASTQs stable through publication.

### Paired RNA

Process the RNA separately and set `rna_sample` in the DNA manifest to the original RNA library basename. DD-MET3 links to 3′ DDV2 RNA through the official DNA–RNA barcode pairing table. DD-MET5 links to 5′ RNA by exact cell barcode within the linked library. Plate protocols use the linked library and `PlateID`.

For RNA integration, complete DNA publication and the matching Processor QC generation, then set `DNA_PROJECT_ROOT` in the RNA notebook.

---

## Read results

### Project directory layout

Open `03_results/QC_Results/multiqc_report.html` for the QC overview. A finished run has `"status": "complete"` in `03_results/run_manifest.json`. The optional `06_downstream/` directory below shows the notebooks you copy into the project and the files they produce.

```text
<project>/
├── run_pipeline.sh                     # Project launcher
├── 00_config/
│   ├── config.yaml                     # Protocol, reference, and run settings
│   ├── sample_manifest.tsv             # Input library selection
│   └── Barcode_Map.csv                 # Used by plate protocols
├── 01_raw/                             # Original paired FASTQs
├── 02_work/                            # Intermediates, staging, and retained BAMs
├── 03_results/
│   ├── run_manifest.json
│   ├── CpG/
│   │   └── <Sample_ID>.cpg.tsv.zst
│   ├── QC_Results/
│   │   ├── sample_manifest.tsv
│   │   ├── multiqc_report.html
│   │   └── demux/<project_sample_id>/  # Per-library demultiplexing report
│   └── SNP/                            # TAPS or Cabernet/BISCUIT with SNP output enabled
├── 04_logs/
│   ├── controller/                     # Workflow progress and errors
│   ├── rules/                          # Logs from individual processing steps
│   ├── slurm/                          # Slurm job logs
│   └── provenance/                     # Run snapshots and frozen inputs
├── 05_tmp/                             # Job scratch space
└── 06_downstream/
    ├── DNA_QC_Visualization.ipynb          # Copied from Alopex
    ├── plots/                              # Optional QC PDFs
    ├── generate_single_cpg_alopex.ipynb     # Copied from Alopex
    ├── sample_sheet.tsv.gz                 # Written by the QC notebook
    └── out_dir/
        ├── singleCpG_high_coverage.h5ad    # Written by the MethylTree notebook
        └── singleCpG_low_coverage.h5ad     # Written by the MethylTree notebook
```

### Published results

| Under `03_results/` | What it contains |
| --- | --- |
| `run_manifest.json` | The run status, input and reference identities, CpG coordinate convention, and file inventory with checksums. |
| `QC_Results/sample_manifest.tsv` | Processing and QC status, read counts, and paths to available outputs. Look up a cell by `sample_id` and its library by `project_sample_id`. Rows with `NOT_ANALYZED` status have empty CpG and SNP paths. |
| `QC_Results/multiqc_report.html` | Read counts and QC for the processing route, including trimming, mapping, conversion, and methylation bias where applicable. Above 1,000 active cells, the per-cell charts use the same reproducible subset of 1,000 cells. Library summaries still cover the full library. |
| `QC_Results/demux/<project_sample_id>/` | Open `report.json` for assigned reads, plate supplementation by R2 or R1 quality, and unresolved layouts. Use the adjacent `report.json.ambiguities.jsonl.gz` to recover original physical pairs by input chunk and ordinal. |
| `CpG/<Sample_ID>.cpg.tsv.zst` | A compressed table for each released cell with `chrom`, `pos`, `methyl`, and `unmethyl`. The two count columns are integers. |
| `SNP/` | TAPS writes `<Sample_ID>.snps.vcf.gz`. Cabernet with BISCUIT writes `<Sample_ID>.snps.bed.gz` when `common.biscuit.generate_snp` is enabled. Both outputs include tabix indexes. |

The CpG tables keep the two strands of a CpG dyad separate. Positions default to 1-based. Check `run.cpg_representation` in the run manifest before joining tables by position. A row with three methylated and one unmethylated observation represents 75% methylation at that position. Covered unmethylated sites have an observed zero in the methylation matrix. Sites without coverage are missing.

### Alignment and cell-calling files

When final BAMs are retained, look under `02_work/bismark/` for `<Sample_ID>.processed.bam`, `02_work/biscuit/` for `<Sample_ID>.dna.bam`, or `02_work/rastair/` for `<Sample_ID>.marked.bam`. TAPS keeps its marked BAM and index by default. The other protocols keep final BAMs when `retention.keep_final_bam` is enabled.

For DD-MET3 and DD-MET5, `02_work/demux/calling/<library>/calling.json` records barcode calls, thresholds, and diagnostics. DD-MET5 also records a separate abundance review and candidate barcode lists.

### Archive cell-level SNV evidence

For Cabernet with Bismark, set `retention.keep_final_bam` to `true` before processing. Wait for the delivery to complete and leave the project idle. Set `ALOPEX` and `DNA_PROJECT` to absolute paths. Copy `delivery.id` from `03_results/run_manifest.json` into `DELIVERY_ID`.

```bash
PYTHONPATH="$ALOPEX/core" "$ALOPEX/conda/current/bismark/bin/python" -B -m alopex archive-variants \
  --project "$DNA_PROJECT" --expected-delivery-id "$DELIVERY_ID"
```

Use `--library PROJECT_SAMPLE_ID` when more than one library passed. The default covers the whole reference. Use `--bed FILE` to select zero-based half-open intervals. An optional `--forced-sites FILE` TSV takes `chrom`, `pos1`, `ref` and `alt` with one-based positions. Sites without informative cells retain zero support. The archive records evidence for review and does not assign genotypes.

Check `06_downstream/variant_evidence/<project_sample_id>/completion.json` after the command finishes. A matching rerun verifies the archive before reuse. If an older delivery lacks `retained_bam_sha256` for any passing cell, regenerate the delivery from verified inputs with BAM retention enabled.

---

## Run downstream notebooks

Project initialization creates `00_config/` through `05_tmp/`. After preprocessing, create `06_downstream/` and copy the QC notebook into it. The lab's split-matrix workflow uses two additional notebooks. Replace the paths in this example with your installation and project paths.

```bash
ALOPEX=/path/to/Alopex
cd /path/to/Patient001
mkdir -p 06_downstream
cp -i "$ALOPEX/downstream/DNA_QC_Visualization.ipynb" 06_downstream/
# Optional lab split-matrix workflow
cp -i "$ALOPEX/downstream/only_quality_checking_alopex.ipynb" \
  "$ALOPEX/downstream/generate_single_cpg_alopex.ipynb" 06_downstream/
```

Open the notebooks from `06_downstream/` after `03_results/run_manifest.json` reports `"status": "complete"`. The notebooks use the published cell manifest, CpG files, and the reference `.fai` recorded in the delivery. The first code cell configures pandas to display all table columns.

### Calculate cell QC

Run All in the [Alopex QC Notebook](downstream/DNA_QC_Visualization.ipynb) with the `Alopex QC` kernel from Doctor's notebook environment. It writes the standard QC tables and displays QC plots and TSS profiles. Apply your own cell selection criteria to the measured values in `df_qc`. The notebook runs independently of MethylTree.

`GENERATE_ADATA = False` is the default. Set it to `True` in the QC execution cell to also write `06_downstream/SingleCpG_Adata.h5ad`.

### Export SingleCpG matrices

To use the lab's split-matrix export, first run [the compact QC notebook](downstream/only_quality_checking_alopex.ipynb) with `Alopex_lab` to write `sample_sheet.tsv.gz`. Keep the run snapshot at the path recorded in `03_results/run_manifest.json`. Then run [generate_single_cpg_alopex.ipynb](downstream/generate_single_cpg_alopex.ipynb) with `MethylTree_3_10_lab`. It verifies the selected CpG files and FAI, checks cell, clone, well, barcode, and order against the published manifest, and copies the QC metadata into each H5AD's `obs`. Set `feature_dir` to the directory containing the lab's 1-based, half-open `<genome>_singleCpG_mergedStrand.bed`. Use a MethylTree build that supports 64-bit sparse row offsets for large matrices.

- `out_dir/singleCpG_high_coverage.h5ad` contains cells with `nCG >= 500_000`.
- `out_dir/singleCpG_low_coverage.h5ad` contains cells with `nCG < 500_000`.

Change `coverage_cutoff` to use a different split. You can select rows, reorder cells and add annotations. Keep the compact QC identity columns, both integer counts (`nCG` and `Sample_Unique_CpG_Sites`) and all `alopex_*` checksums. If `alopex_ncg_sha256` is missing or the counts have changed, rerun compact QC from the published CpG files and reapply your annotations by sample ID.

The notebook skips empty groups and requires unused output filenames. Before publishing either file, it checks the saved counts and cell order, 1-based end-exclusive BED labels, sparse indices, row offsets and observed methylation fractions. If the kernel stops while publishing, rerun the export cell to recover the interrupted group's files. It preserves existing files on other inodes.

### Register the notebook kernels

Register or refresh `Alopex QC` using the notebook Python prepared by Doctor. Set `ALOPEX` to the absolute installation path. Restart the notebook kernel after registration.

```bash
"$ALOPEX/conda/current/notebook/bin/python" -m ipykernel install --user \
  --name alopex-qc --display-name "Alopex QC" --env PYTHONPATH "$ALOPEX/core"
```

The compact lab notebook uses the separate `Alopex_lab` kernel name.

```bash
"$ALOPEX/conda/current/notebook/bin/python" -m ipykernel install --user \
  --name alopex_lab --display-name Alopex_lab --env PYTHONPATH "$ALOPEX/core"
```

Run the next command from the environment with MethylTree and IPykernel installed.

```bash
python -m ipykernel install --user \
  --name methyltree_3_10_lab --display-name MethylTree_3_10_lab
```

For integrations that require the standard QC completion record and 1 Mb counts, use the Processor CLI via `python -m alopex.downstream.qc --help`.

The v19.2 Processor writes half-open SingleCpG labels for either coordinate base. The same CpG is `chr1:0-2` with base 0 and `chr1:1-3` with base 1. Rerun the Processor to rebuild a legacy Processor matrix from the published CpG files.

---

## Run and recover

Find workflow and rule logs under `04_logs/controller/` and `04_logs/rules/`. Slurm jobs also log under `04_logs/slurm/`. On failure, use the failed rule's log to diagnose the problem, then rerun `./run_pipeline.sh` with `02_work/` and `.snakemake/` in place. Remove a stale lock only after its controller has stopped. Keep enough space in `05_tmp/` for the run's requested scratch space and margin.

Keep the FASTQs, reference, and index files stable during a run. If a DD library fails at cell calling, compare the kit and read lengths with the documented read structure, then inspect `04_logs/rules/droplet_calling/<library>.log`.

### Verify transferred references

Copy the reference, complete index families, downstream targets, and their `.reference.json` receipts to a candidate directory. Import each component from the Alopex installation directory to check its actual contents. The example below checks the FASTA and Bismark index used by DD-MET3 and DD-MET5.

```bash
ref=/path/to/candidate/hg38.primary.lambda.puc19.fa
for kind in fasta bismark-combined; do
  PYTHONPATH=core conda/current/control/bin/python -m alopex reference-binding import \
    --reference "$ref" --kind "$kind"
done
```

Verify the remaining components, then run Doctor and a small alignment before replacing a working installation.

### Check an installation after an update

Run `bash core/doctor.sh conda --check`, `bash core/doctor.sh demux --check`, or `bash core/doctor.sh reference --check` to verify individual components. To update managed environments, run `bash core/doctor.sh conda` from macOS or the HPC login node. To rebuild the native demultiplexer, run `bash core/doctor.sh demux`. Alopex pins Rust Bismark 3.6.0 with SAMtools/HTSlib 1.25.

---

## License

Alopex is distributed under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE).
