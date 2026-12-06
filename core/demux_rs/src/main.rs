//! Demultiplexing entrypoint, shared record types, and plate processing. Submodules handle Droplet stages.
mod barcode_map;
mod boundaries;
mod cli;
mod compression;
mod droplet;
mod fastq_io;
mod matcher;
mod plate_rescue;
mod output;
mod writeback;

use barcode_map::*;
use fastq_io::*;
use matcher::*;
use output::*;

use ahash::{AHashMap, AHashSet};
use anyhow::{Context, Result};
use clap::Parser;
use cli::{Args, DemuxMode, PlateRescue};
use crossbeam_channel::{bounded, Receiver, Sender};
use libdeflate::{CompressionLvl, Compressor};
use rayon::prelude::*;
use serde::Serialize;
use std::collections::BTreeMap;
use std::hash::Hash;
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};
use std::thread::JoinHandle;

static DNA_NATIVE_TABLE: OnceLock<[u8; 256]> = OnceLock::new();
static DNA_BISULFITE_TABLE: OnceLock<[u8; 256]> = OnceLock::new();

const ME_SEQ: &[u8; 19] = b"AGATGTGTATAAGAGACAG";
const LEN_GAP_AFTER_ME: usize = 9;
const MIN_R1_LEN: usize = 20;
const DEFAULT_CHUNK_SIZE: usize = 20_000;
const PROGRESS_EVERY_READS: u64 = 5_000_000;
const BUILD_SOURCE_REVISION: &str = match option_env!("DNA_PIPELINE_SOURCE_REVISION") {
    Some(value) => value,
    None => "unrecorded",
};

#[derive(Debug, Clone)]
struct Config {
    r1: Vec<PathBuf>,
    r2: Vec<PathBuf>,
    barcode_map: PathBuf,
    dna_out_dir: PathBuf,
    json_report: PathBuf,
    sample_name: String,
    min_matched_read_pairs: u64,
    threads: usize,
    dna_w_spacer_len: usize,
    mode: DemuxMode,
    plate_rescue: PlateRescue,
    droplet_exact_only: bool,
    chunk_size: usize,
}

impl Config {
    fn from_args(args: Args) -> Result<Self> {
        if args.sample_name.is_empty()
            || matches!(args.sample_name.as_str(), "." | "..")
            || !args
                .sample_name
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-'))
        {
            anyhow::bail!("--sample-name must be a safe non-empty path component");
        }
        if args.dna_w_spacer_len > 20 {
            anyhow::bail!(
                "--dna-w-spacer-len is unexpectedly large: {}",
                args.dna_w_spacer_len
            );
        }
        if args.r1.is_empty() || args.r2.is_empty() {
            anyhow::bail!("At least one --r1/--r2 FASTQ pair is required");
        }
        if args.r1.len() != args.r2.len() {
            anyhow::bail!(
                "Multi-lane input mismatch: received {} --r1 file(s) but {} --r2 file(s)",
                args.r1.len(),
                args.r2.len()
            );
        }
        for path in &args.r1 {
            ensure_fastq_input(path, "--r1")?;
        }
        for path in &args.r2 {
            ensure_fastq_input(path, "--r2")?;
        }
        let barcode_map = args
            .barcode_map
            .context("--barcode-map is required for demux")?;
        let dna_out_dir = args
            .dna_out_dir
            .context("--dna-out-dir is required for demux")?;
        let json_report = args
            .json_report
            .context("--json-report is required for demux")?;
        ensure_readable_file(&barcode_map, "--barcode-map")?;
        Ok(Self {
            r1: args.r1,
            r2: args.r2,
            barcode_map,
            dna_out_dir,
            json_report,
            sample_name: args.sample_name,
            min_matched_read_pairs: args.min_matched_read_pairs,
            threads: args.threads,
            dna_w_spacer_len: args.dna_w_spacer_len,
            mode: args.mode,
            plate_rescue: args.plate_rescue.unwrap_or(PlateRescue::Balanced),
            droplet_exact_only: args.droplet_exact_only,
            chunk_size: DEFAULT_CHUNK_SIZE,
        })
    }
}

#[derive(Debug, Clone)]
struct CellRow {
    dna_barcode: String,
    plate_id: String,
    cell_order: String,
}


#[derive(Debug, Clone, PartialEq, Eq, Hash)]
enum BucketKey {
    Dna(String),
    Unmatched,
}

impl BucketKey {
    fn is_matched(&self) -> bool {
        matches!(self, Self::Dna(_))
    }

    fn label(&self) -> &str {
        match self {
            Self::Dna(bc) => bc.as_str(),
            Self::Unmatched => "unmatched",
        }
    }
}

#[derive(Debug, Clone)]
struct OutputPaths {
    sources: Vec<(FastqSource, FastqSource)>,
    dna_out_dir: PathBuf,
    json_report: PathBuf,
    sample_name: String,
    dna_cell_ids: AHashMap<String, String>,
    min_matched_read_pairs: u64,
    mode: DemuxMode,
    plate_rescue: PlateRescue,
    droplet_exact_only: bool,
}

impl OutputPaths {
    fn cell_sample_id(&self, barcode: &str) -> Result<&str> {
        self.dna_cell_ids
            .get(barcode)
            .map(String::as_str)
            .with_context(|| format!("No canonical Sample ID for DNA barcode {}", barcode))
    }
}

#[derive(Debug, Default, Clone, Copy, Serialize)]
struct FateCounts {
    dna_assigned: u64,
    ambiguous: u64,
    unmatched: u64,
    short: u64,
}

impl FateCounts {
    fn record(&mut self, fate: TerminalFate) {
        match fate {
            TerminalFate::DnaAssigned => self.dna_assigned += 1,
            TerminalFate::Ambiguous => self.ambiguous += 1,
            TerminalFate::Unmatched => self.unmatched += 1,
            TerminalFate::Short => self.short += 1,
        }
    }

    fn add_assign(&mut self, other: Self) {
        self.dna_assigned += other.dna_assigned;
        self.ambiguous += other.ambiguous;
        self.unmatched += other.unmatched;
        self.short += other.short;
    }

    fn input_read_pairs(self) -> u64 {
        self.dna_assigned + self.ambiguous + self.unmatched + self.short
    }

    fn usable_read_pairs(self) -> u64 {
        self.input_read_pairs().saturating_sub(self.short)
    }

    fn matched_read_pairs(self) -> u64 {
        self.dna_assigned
    }
}

#[derive(Serialize)]
struct DemuxReport<'a> {
    input_sources: &'a [(FastqSource, FastqSource)],
    source_read_pairs: &'a [u64],
    plate_rescue: Option<plate_rescue::Report>,
    boundary_diagnostics: &'a boundaries::Summary,
    plate_well_agreement: Option<boundaries::PlateWellAgreement>,
    schema_version: u32,
    build_version: String,
    source_revision: String,
    mode: String,
    retention_policy: String,
    retention_threshold: u64,
    input_fastq_pairs: usize,
    input_read_pairs: u64,
    usable_read_pairs: u64,
    matched_reads: u64,
    read_fates: FateCounts,
    samples: Vec<SampleStats>,
}

#[derive(Serialize)]
struct SampleStats {
    sample_name: String,
    cell_sample_id: String,
    plate_id: String,
    cell_order: String,
    dna_barcode: String,
    dna_read_count: u64,
    dna_status: String,
}

struct InputChunk {
    // Each span locates a contiguous run of pairs in their original FASTQ chunk.
    sources: Vec<(usize, usize, u64)>,
    r1_seqs: Vec<u8>,
    r1_quals: Vec<u8>,
    r1_ids: Vec<u8>,
    r1_offsets: Vec<usize>,
    r1_id_offsets: Vec<usize>,
    r2_seqs: Vec<u8>,
    r2_quals: Vec<u8>,
    r2_ids: Vec<u8>,
    r2_offsets: Vec<usize>,
    r2_id_offsets: Vec<usize>,
    count: usize,
}

impl InputChunk {
    fn new(capacity: usize) -> Self {
        Self {
            sources: Vec::new(),
            r1_seqs: Vec::with_capacity(capacity * 150),
            r1_quals: Vec::with_capacity(capacity * 150),
            r1_ids: Vec::with_capacity(capacity * 50),
            r1_offsets: vec![0],
            r1_id_offsets: vec![0],
            r2_seqs: Vec::with_capacity(capacity * 150),
            r2_quals: Vec::with_capacity(capacity * 150),
            r2_ids: Vec::with_capacity(capacity * 50),
            r2_offsets: vec![0],
            r2_id_offsets: vec![0],
            count: 0,
        }
    }

    fn clear(&mut self) {
        self.sources.clear();
        self.r1_seqs.clear();
        self.r1_quals.clear();
        self.r1_ids.clear();
        self.r1_offsets.truncate(1);
        self.r1_id_offsets.truncate(1);
        self.r2_seqs.clear();
        self.r2_quals.clear();
        self.r2_ids.clear();
        self.r2_offsets.truncate(1);
        self.r2_id_offsets.truncate(1);
        self.count = 0;
    }

    fn source_pair(&self, index: usize) -> Result<(usize, u64)> {
        let end = self.sources.partition_point(|(offset, _, _)| *offset <= index);
        let &(offset, lane, first) = self.sources[..end].last().context("missing FASTQ source")?;
        Ok((lane, first + (index - offset) as u64))
    }

    fn push_pair(
        &mut self,
        r1_id: &[u8],
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2_id: &[u8],
        r2_seq: &[u8],
        r2_qual: &[u8],
    ) {
        self.r1_ids.extend_from_slice(r1_id);
        self.r1_seqs.extend_from_slice(r1_seq);
        self.r1_quals.extend_from_slice(r1_qual);
        self.r1_id_offsets.push(self.r1_ids.len());
        self.r1_offsets.push(self.r1_seqs.len());

        self.r2_ids.extend_from_slice(r2_id);
        self.r2_seqs.extend_from_slice(r2_seq);
        self.r2_quals.extend_from_slice(r2_qual);
        self.r2_id_offsets.push(self.r2_ids.len());
        self.r2_offsets.push(self.r2_seqs.len());

        self.count += 1;
    }
}

struct FastqBucket {
    r1_raw: Vec<u8>,
    r2_raw: Vec<u8>,
    r1_gzip: Vec<u8>,
    r2_gzip: Vec<u8>,
    count: u64,
}

impl FastqBucket {
    fn new() -> Self {
        Self {
            r1_raw: Vec::new(),
            r2_raw: Vec::new(),
            r1_gzip: Vec::new(),
            r2_gzip: Vec::new(),
            count: 0,
        }
    }

    fn clear(&mut self) {
        self.r1_raw.clear();
        self.r2_raw.clear();
        self.r1_gzip.clear();
        self.r2_gzip.clear();
        self.count = 0;
    }
}

struct AccumulationBuffer {
    boundaries: Vec<boundaries::Row>,
    matched_all_wells_agree: u64,
    rescued: plate_rescue::Counts,
    map: AHashMap<BucketKey, FastqBucket>,
    fates: FateCounts,
}

type WorkChunk = (u64, InputChunk, AccumulationBuffer);
type CompletedChunk = (u64, AccumulationBuffer);

fn insert_completed_chunk<T>(
    pending: &mut BTreeMap<u64, T>,
    next_chunk_id: &mut u64,
    chunk_id: u64,
    item: T,
) -> Result<Vec<T>> {
    if chunk_id < *next_chunk_id || pending.contains_key(&chunk_id) {
        anyhow::bail!("Worker produced duplicate or stale chunk id {chunk_id}");
    }
    pending.insert(chunk_id, item);

    let mut ready = Vec::new();
    while let Some(item) = pending.remove(&*next_chunk_id) {
        ready.push(item);
        *next_chunk_id = (*next_chunk_id)
            .checked_add(1)
            .context("Completed chunk id overflow")?;
    }
    Ok(ready)
}

impl AccumulationBuffer {
    fn new() -> Self {
        Self {
            boundaries: Vec::new(),
            matched_all_wells_agree: 0,
            rescued: Default::default(),
            map: AHashMap::with_capacity(128),
            fates: FateCounts::default(),
        }
    }

    fn bucket_mut(&mut self, key: BucketKey) -> &mut FastqBucket {
        self.map.entry(key).or_insert_with(FastqBucket::new)
    }

    fn clear(&mut self) {
        for bucket in self.map.values_mut() {
            bucket.clear();
        }
        self.matched_all_wells_agree = 0;
        self.rescued = Default::default();
        self.boundaries.clear();
        self.fates = FateCounts::default();
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum MatchCandidate {
    Unique { id: String, distance: u8 },
    Ambiguous { distance: u8 },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BarcodeMatch<'a> {
    Unique { id: &'a str },
    Ambiguous,
    None,
}

type DistMap = AHashMap<Vec<u8>, MatchCandidate>;

struct BarcodeIndex {
    plate_barcodes: Vec<String>,
    candidates: DistMap,
    barcode_len: usize,
}

impl BarcodeIndex {
    fn from_barcodes<'a>(
        barcodes: impl IntoIterator<Item = &'a str>,
        barcode_len: usize,
        mode: DemuxMode,
    ) -> Self {
        let mut candidates = DistMap::new();
        let mut plate_barcodes = Vec::new();
        for id in barcodes {
            let key = id.as_bytes();
            Self::insert_candidate(&mut candidates, key.to_vec(), id, 0);
            for (pos, &original) in key.iter().enumerate() {
                for &base in b"ACGT" {
                    if base != original {
                        let mut substitution = key.to_vec();
                        substitution[pos] = base;
                        Self::insert_candidate(&mut candidates, substitution, id, 1);
                    }
                }
            }
            // Only plate layouts admit loss of the first barcode base. Each index holds one full length.
            if !mode.is_droplet() {
                plate_barcodes.push(id.to_owned());
                Self::insert_candidate(&mut candidates, key[1..].to_vec(), id, 0);
            }
        }
        Self { candidates, barcode_len, plate_barcodes }
    }

    fn lookup(&self, seq: &[u8]) -> BarcodeMatch<'_> {
        match self.candidates.get(seq) {
            Some(MatchCandidate::Unique { id, .. }) => BarcodeMatch::Unique { id: id.as_str() },
            Some(MatchCandidate::Ambiguous { .. }) => BarcodeMatch::Ambiguous,
            None => BarcodeMatch::None,
        }
    }

    fn insert_candidate(map: &mut DistMap, seq: Vec<u8>, id: &str, dist: u8) {
        use std::collections::hash_map::Entry;

        match map.entry(seq) {
            Entry::Vacant(entry) => {
                entry.insert(MatchCandidate::Unique {
                    id: id.to_string(),
                    distance: dist,
                });
            }
            Entry::Occupied(mut entry) => {
                let replacement = match entry.get() {
                    MatchCandidate::Unique {
                        id: existing_id,
                        distance: existing_dist,
                    } if dist < *existing_dist => Some(MatchCandidate::Unique {
                        id: id.to_string(),
                        distance: dist,
                    }),
                    MatchCandidate::Unique {
                        id: existing_id,
                        distance: existing_dist,
                    } if dist == *existing_dist && existing_id != id => {
                        Some(MatchCandidate::Ambiguous { distance: dist })
                    }
                    MatchCandidate::Ambiguous {
                        distance: existing_dist,
                    } if dist < *existing_dist => Some(MatchCandidate::Unique {
                        id: id.to_string(),
                        distance: dist,
                    }),
                    _ => None,
                };
                if let Some(candidate) = replacement {
                    entry.insert(candidate);
                }
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TerminalFate {
    DnaAssigned,
    Ambiguous,
    Unmatched,
    Short,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct ProcResult<'a> {
    all_wells_agree: bool,
    trim_start: usize,
    category: &'a str,
    fate: TerminalFate,
}

impl<'a> ProcResult<'a> {
    fn unmatched() -> Self {
        Self {
            all_wells_agree: false,
            trim_start: 0,
            category: "unmatched",
            fate: TerminalFate::Unmatched,
        }
    }

    fn rejected(fate: TerminalFate) -> Self {
        Self {
            fate,
            ..Self::unmatched()
        }
    }

    fn assigned(assigned_barcode: &'a str, trim_start: usize) -> Self {
        Self {
            trim_start,
            all_wells_agree: false,
            category: assigned_barcode,
            fate: TerminalFate::DnaAssigned,
        }
    }
}

fn main() {
    if std::env::args_os().any(|argument| argument == "--build-info") {
        println!(
            "{}",
            serde_json::json!({
                "name": env!("CARGO_PKG_NAME"),
                "version": env!("CARGO_PKG_VERSION"),
                "source_revision": BUILD_SOURCE_REVISION,
            })
        );
        return;
    }
    env_logger::init();
    if let Err(err) = run() {
        eprintln!("{err:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    init_tables();

    if std::env::args().nth(1).as_deref() == Some("droplet-stage") {
        return droplet::stage::run();
    }
    let args = Args::parse();
    anyhow::ensure!(!args.mode.is_droplet() || args.plate_rescue.is_none(), "--plate-rescue applies only to plate protocols");
    let droplet_spool = args.droplet_spool.clone();
    anyhow::ensure!(
        droplet_spool.is_none() || args.mode.is_droplet(),
        "staged reads require DD-MET3 or DD-MET5 mode"
    );
    anyhow::ensure!(
        !args.mode.is_droplet() || droplet_spool.is_some(),
        "DD methylation requires --droplet-spool from droplet-stage"
    );
    if args.threads == 0 {
        anyhow::bail!("--threads must be greater than 0");
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(
            args.threads
                .saturating_sub(if droplet_spool.is_some() { 4 } else { 0 })
                .max(1),
        )
        .build_global()
        .context("Cannot initialize Rayon global thread pool")?;
    if args.evidence_pairs.is_some() {
        return droplet::evidence::run(&args, droplet_spool.as_deref().unwrap());
    }
    let config = Config::from_args(args)?;

    log::info!(
        "Start demux. Sample: {}; build_version={}; source_revision={}",
        config.sample_name,
        env!("CARGO_PKG_VERSION"),
        BUILD_SOURCE_REVISION
    );

    let cell_rows = load_barcode_map(&config.barcode_map, config.mode)?;
    let dna_bc_lengths = resolve_barcode_lengths(&cell_rows);
    let dna_bc_lengths_label = dna_bc_lengths
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    log::info!("Using DNA barcode lengths: {}bp; DNA barcode-to-ME spacer={}bp",
        dna_bc_lengths_label, config.dna_w_spacer_len);
    log::info!("Using demultiplexing mode: {:?}", config.mode);

    let dna_indices = Arc::new(
        dna_bc_lengths
            .iter()
            .map(|&dna_bc_len| {
                let dna_barcodes = cell_rows
                    .iter()
                    .filter(move |row| row.dna_barcode.len() == dna_bc_len)
                    .map(|row| row.dna_barcode.as_str());
                if config.droplet_exact_only {
                    let candidates = dna_barcodes.map(|id| (id.as_bytes().to_vec(),
                        MatchCandidate::Unique { id: id.to_owned(), distance: 0 })).collect();
                    return Ok(BarcodeIndex { candidates, barcode_len: dna_bc_len, plate_barcodes: Vec::new() });
                }
                let mut index = BarcodeIndex::from_barcodes(dna_barcodes, dna_bc_len, config.mode);
                if config.mode.is_droplet() {
                    droplet::protect_design(&mut index)?;
                }
                Ok(index)
            })
            .collect::<Result<Vec<_>>>()?,
    );
    let dna_cell_ids = cell_rows
        .iter()
        .map(|row| {
            (
                row.dna_barcode.clone(),
                format!(
                    "{}_{}",
                    config.sample_name,
                    if config.mode.is_droplet() {
                        &row.dna_barcode
                    } else {
                        &row.plate_id
                    }
                ),
            )
        })
        .collect::<AHashMap<_, _>>();
    let paths = OutputPaths {
        sources: fastq_sources(&config.r1, &config.r2)?,
        dna_out_dir: config.dna_out_dir.clone(),
        json_report: config.json_report.clone(),
        sample_name: config.sample_name.clone(),
        dna_cell_ids,
        min_matched_read_pairs: config.min_matched_read_pairs,
        mode: config.mode,
        plate_rescue: config.plate_rescue,
        droplet_exact_only: config.droplet_exact_only,
    };

    if let Some(spool) = droplet_spool {
        return droplet::replay::run(&config, cell_rows, dna_indices, paths, &spool);
    }
    prepare_output_roots(&config, None, &cell_rows)?;
    run_pipeline(config, cell_rows, dna_indices, paths)
}

fn run_pipeline(
    config: Config,
    cell_rows: Vec<CellRow>,
    dna_indices: Arc<Vec<BarcodeIndex>>,
    paths: OutputPaths,
) -> Result<()> {
    let pool_capacity = config
        .threads
        .checked_mul(2)
        .context("--threads is too large: channel capacity overflow")?
        .max(1);

    let (tx_input_recycle, rx_input_recycle) = bounded::<InputChunk>(pool_capacity);
    let (tx_acc_recycle, rx_acc_recycle) = bounded::<AccumulationBuffer>(pool_capacity);
    let (tx_work, rx_work) = bounded::<WorkChunk>(pool_capacity);
    let (tx_write, rx_write) = bounded::<CompletedChunk>(pool_capacity);

    for _ in 0..pool_capacity {
        tx_input_recycle
            .send(InputChunk::new(config.chunk_size))
            .context("Cannot initialize input chunk pool")?;
        tx_acc_recycle
            .send(AccumulationBuffer::new())
            .context("Cannot initialize accumulation buffer pool")?;
    }

    let dna_lut = if config.mode == DemuxMode::DnaOnlyTaps {
        DNA_NATIVE_TABLE.get()
    } else {
        DNA_BISULFITE_TABLE.get()
    }
    .context("DNA table was not initialized")?;
    let worker_handle = spawn_worker(
        rx_work,
        tx_write,
        tx_input_recycle,
        dna_indices,
        dna_lut,
        config.dna_w_spacer_len,
        config.plate_rescue,
    );

    let (tx_completion, rx_completion) = bounded(1);
    let input_sources = paths.sources.clone();
    let writer_handle = spawn_writer(rx_write, tx_acc_recycle, paths, cell_rows, rx_completion);

    let read_result = read_fastq_pairs(
        &config.r1,
        &config.r2,
        config.chunk_size,
        &rx_input_recycle,
        &rx_acc_recycle,
        &tx_work,
    ).and_then(|counts| {
        anyhow::ensure!(fastq_sources(&config.r1, &config.r2)? == input_sources, "raw FASTQs changed during demultiplexing");
        Ok(counts)
    });
    drop(tx_work);

    if read_result.is_err() {
        drop(rx_input_recycle);
        drop(rx_acc_recycle);
    }

    let worker_result = match join_thread(worker_handle, "worker") {
        Ok(result) => result,
        Err(err) => Err(err),
    };
    let read_result = read_result.map(|counts| {
        if worker_result.is_ok() { let _ = tx_completion.send(counts); }
    });
    drop(tx_completion);
    let writer_result = match join_thread(writer_handle, "writer") {
        Ok(result) => result,
        Err(err) => Err(err),
    };

    if let Err(writer_err) = writer_result.as_ref() {
        let mut message = format!("Demux writer failed: {writer_err:#}");
        if let Err(worker_err) = worker_result.as_ref() {
            message.push_str(&format!("\nDemux worker also reported: {worker_err:#}"));
        }
        if let Err(reader_err) = read_result.as_ref() {
            message.push_str(&format!("\nFASTQ reader also reported: {reader_err:#}"));
        }
        anyhow::bail!(message);
    }
    if let Err(worker_err) = worker_result.as_ref() {
        let mut message = format!("Demux worker failed: {worker_err:#}");
        if let Err(reader_err) = read_result.as_ref() {
            message.push_str(&format!("\nFASTQ reader also reported: {reader_err:#}"));
        }
        anyhow::bail!(message);
    }
    read_result?;

    let matched_reads = writer_result.expect("writer_result was checked above");
    log::info!("Done. Matched reads: {}", matched_reads);
    Ok(())
}

fn spawn_worker(
    rx_work: Receiver<WorkChunk>,
    tx_write: Sender<CompletedChunk>,
    tx_input_recycle: Sender<InputChunk>,
    dna_indices: Arc<Vec<BarcodeIndex>>,
    dna_lut: &'static [u8; 256],
    dna_w_spacer_len: usize,
    rescue: PlateRescue,
) -> JoinHandle<Result<()>> {
    std::thread::spawn(move || {
        rx_work.into_iter().par_bridge().try_for_each_with(
            (
                tx_write,
                tx_input_recycle,
                dna_indices,
                dna_w_spacer_len,
            ),
            |(writer, recycle_input, dna_indexes, spacer_len),
             (chunk_id, mut input_chunk, mut acc_buf)| {
                process_chunk(
                    &input_chunk,
                    &mut acc_buf,
                    dna_indexes,
                    dna_lut,
                    *spacer_len,
                    rescue,
                )?;
                compress_accumulation(&mut acc_buf)?;
                input_chunk.clear();
                recycle_input
                    .send(input_chunk)
                    .context("Input chunk recycle channel is closed")?;
                writer
                    .send((chunk_id, acc_buf))
                    .context("Writer channel is closed")?;
                Ok::<(), anyhow::Error>(())
            },
        )?;
        Ok(())
    })
}

fn process_chunk(
    input: &InputChunk,
    acc: &mut AccumulationBuffer,
    dna_indices: &[BarcodeIndex],
    dna_lut: &'static [u8; 256],
    dna_w_spacer_len: usize,
    rescue: PlateRescue,
) -> Result<()> {
    let cabernet = dna_lut[b'G' as usize] == b'A';
    for i in 0..input.count {
        let r1_start = input.r1_offsets[i];
        let r1_end = input.r1_offsets[i + 1];
        let r2_start = input.r2_offsets[i];
        let r2_end = input.r2_offsets[i + 1];
        let r1_id_start = input.r1_id_offsets[i];
        let r1_id_end = input.r1_id_offsets[i + 1];
        let r2_id_start = input.r2_id_offsets[i];
        let r2_id_end = input.r2_id_offsets[i + 1];

        let r1_seq = &input.r1_seqs[r1_start..r1_end];
        if r1_seq.len() < MIN_R1_LEN {
            acc.fates.record(TerminalFate::Short);
            continue;
        }
        let mut result = process_read(
            r1_seq,
            dna_indices,
            dna_lut,
            dna_w_spacer_len,
        );
        let r1 = (r1_seq, &input.r1_quals[r1_start..r1_end]);
        let r2 = (&input.r2_seqs[r2_start..r2_end], &input.r2_quals[r2_start..r2_end]);
        let evidence = match result.fate {
            TerminalFate::DnaAssigned | TerminalFate::Ambiguous =>
                plate_rescue::junction(dna_indices, dna_w_spacer_len, cabernet, r1, r2),
            _ => plate_rescue::MateEvidence::Absent,
        };
        let (primary_conflict, different_cut) = if result.fate == TerminalFate::DnaAssigned {
            let conflict = evidence.conflict(result.category, Some(result.trim_start));
            let correction = evidence.single().and_then(|j| {
                j.cut().filter(|&cut| cut != result.trim_start).map(|cut| (j, cut))
            });
            (conflict, correction)
        } else { (None, None) };
        if result.fate == TerminalFate::Ambiguous || primary_conflict.is_some() || different_cut.is_some() {
            let (source, pair) = input.source_pair(i)?;
            let mut observation = plate_boundary(r1.0, r1.1, dna_indices, dna_lut, dna_w_spacer_len)?;
            let conflict = if result.fate == TerminalFate::Ambiguous {
                observation.barcode.as_deref().and_then(|cb| evidence.conflict(cb, None))
            } else { primary_conflict };
            if let Some(conflict) = conflict {
                if !conflict.is_cut() { observation.barcode = None; }
                observation.r2_conflict = Some(conflict);
                result = ProcResult::rejected(TerminalFate::Ambiguous);
            } else if let Some((j, cut)) = different_cut {
                let same_well = j.barcode == Some(result.category);
                let keep_primary = same_well
                    && plate_rescue::supports_primary_cut(&observation, result.category, r1.1, result.trim_start)
                    && j.supported_r1_extension(result.trim_start, dna_w_spacer_len, r1, r2).is_some();
                if !keep_primary {
                    if same_well && plate_rescue::supports_primary_cut(&observation, result.category, r1.1, cut) {
                        result.trim_start = cut;
                        acc.rescued.primary_retrimmed += 1;
                    } else {
                        observation.r2_conflict = Some(j.conflict(Some(cut)));
                        result = ProcResult::rejected(TerminalFate::Ambiguous);
                    }
                }
            } else if let Some((id, cut, mechanism)) = plate_rescue::resolve(
                &observation, rescue, dna_indices, dna_lut, dna_w_spacer_len, r1, r2, &evidence,
            ) {
                result = ProcResult::assigned(id, cut);
                result.all_wells_agree = true;
                acc.rescued.record(mechanism);
            }
            if result.fate == TerminalFate::Ambiguous {
                acc.boundaries.push(boundaries::Row { source, pair, observation });
            }
        }
        acc.fates.record(result.fate);
        if result.fate != TerminalFate::DnaAssigned {
            acc.bucket_mut(BucketKey::Unmatched).count += 1;
            continue;
        }
        acc.matched_all_wells_agree += u64::from(result.all_wells_agree);
        let bucket = acc.bucket_mut(BucketKey::Dna(result.category.to_string()));
        bucket.count += 1;

        write_fastq_record(
            &mut bucket.r1_raw,
            &input.r1_ids[r1_id_start..r1_id_end],
            r1_seq,
            &input.r1_quals[r1_start..r1_end],
            result.trim_start,
            None,
        )?;
        write_fastq_record(
            &mut bucket.r2_raw,
            &input.r2_ids[r2_id_start..r2_id_end],
            &input.r2_seqs[r2_start..r2_end],
            &input.r2_quals[r2_start..r2_end],
            0,
            None,
        )?;
    }
    Ok(())
}

fn init_tables() {
    let native = DNA_NATIVE_TABLE.get_or_init(|| {
        let mut table = [0u8; 256];
        for (idx, value) in table.iter_mut().enumerate() {
            *value = (idx as u8).to_ascii_uppercase();
        }
        table
    });
    DNA_BISULFITE_TABLE.get_or_init(|| {
        let mut table = *native;
        table[b'G' as usize] = b'A';
        table[b'g' as usize] = b'A';
        table
    });

}

fn ensure_fastq_input(path: &Path, label: &str) -> Result<()> {
    ensure_readable_file(path, label)?;
    let name = path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    if !name.ends_with(".fastq.gz") && !name.ends_with(".fq.gz") {
        anyhow::bail!(
            "{} requires a .fastq.gz or .fq.gz suffix: {}",
            label,
            path.display()
        );
    }
    let mut file = std::fs::File::open(path)
        .with_context(|| format!("Cannot open {} gzip FASTQ: {}", label, path.display()))?;
    let mut magic = [0u8; 2];
    std::io::Read::read_exact(&mut file, &mut magic)
        .with_context(|| format!("Cannot read {} gzip header: {}", label, path.display()))?;
    if magic != [0x1f, 0x8b] {
        anyhow::bail!(
            "{} is not gzip FASTQ (expected gzip magic 0x1f 0x8b): {}",
            label,
            path.display()
        );
    }
    Ok(())
}

fn ensure_readable_file(path: &Path, label: &str) -> Result<()> {
    let metadata = std::fs::metadata(path).with_context(|| {
        format!(
            "{} does not exist or is not accessible: {}",
            label,
            path.display()
        )
    })?;
    if !metadata.is_file() {
        anyhow::bail!("{} is not a file: {}", label, path.display());
    }
    Ok(())
}

fn join_thread<T>(handle: JoinHandle<T>, name: &str) -> Result<T> {
    handle.join().map_err(|panic_payload| {
        let message = if let Some(text) = panic_payload.downcast_ref::<&str>() {
            (*text).to_string()
        } else if let Some(text) = panic_payload.downcast_ref::<String>() {
            text.clone()
        } else {
            "unknown panic payload".to_string()
        };
        anyhow::anyhow!("{} thread panicked: {}", name, message)
    })
}

#[cfg(test)]
mod tests {
    #[test]
    fn droplet_technical_anchor_case_preserves_tags_and_insert_boundary() {
        for (mode, prefix, anchor) in [
            (DemuxMode::DdMet3, b"AGTAGTAGTAGTAGTAG".as_slice(),
             b"TTGCTGTCGTCCGTCGTTGCTCGTAGATGTGTATAAGAGACAG".as_slice()),
            (DemuxMode::DdMet5, b"AGTAGTAGTAGTAGTAGACGTNACGTACG".as_slice(),
             b"TTTCTTATATGGGCGTCCGTCGTTGCTCGTAGATGTGTATAAGAGACAG".as_slice()),
        ] {
            for conversion in [(b'C', b'T'), (b'G', b'A')] {
                let converted: Vec<u8> = anchor.iter().map(|&b|
                    if b == conversion.0 { conversion.1 } else { b }).collect();
                for delta in [-1, 0, 1] {
                    let mut observed = converted.clone();
                    match delta {
                        -1 => { observed.remove(15); }
                        1 => observed.insert(15, b'N'),
                        _ => {}
                    }
                    let tail = b"AAAAAAAAATACGNTACGTACAGTC";
                    let upper = [prefix, &observed, tail].concat();
                    for base in observed.iter_mut().step_by(2) {
                        base.make_ascii_lowercase();
                    }
                    let mixed = [prefix, &observed, tail].concat();
                    let layout = droplet::extract(&upper, mode).unwrap();
                    assert_eq!(layout.trim_start, prefix.len() + observed.len() + 9);
                    assert_eq!(droplet::extract(&mixed, mode).unwrap(), layout);
                }
            }
        }
    }

    #[test]
    fn droplet_profiles_offsets_and_edits() {
        let anchor = b"TTTCTTATATGGGCGTCCGTCGTTGCTCGTAGATGTGTATAAGAGACAG";
        let cb = b"AGTAGTAGTAGTAGTAG";
        let umi = b"ACGTNACGTACG";
        for ct in [true, false] {
            let converted: Vec<u8> = anchor
                .iter()
                .map(|&b| {
                    if ct && b == b'C' {
                        b'T'
                    } else if !ct && b == b'G' {
                        b'A'
                    } else {
                        b
                    }
                })
                .collect();
            let mut seq = [
                cb.as_slice(),
                umi,
                &converted,
                b"AAAAAAAAA",
                b"GCGCGCGCGCGCGCGCGCGC",
            ]
            .concat();
            let found = droplet::extract(&seq, DemuxMode::DdMet5).unwrap();
            assert_eq!(found.barcode, cb);
            assert_eq!(found.umi, umi);
            assert_eq!(found.trim_start, 87);
            seq.insert(0, b'G');
            assert_eq!(droplet::extract(&seq, DemuxMode::DdMet5).unwrap().trim_start, 88);
            seq.remove(0);
            seq.remove(0);
            assert!(droplet::extract(&seq, DemuxMode::DdMet5).is_err());
        }
        let original = [
            cb.as_slice(),
            umi,
            anchor,
            b"AAAAAAAAA",
            b"GCGCGCGCGCGCGCGCGCGC",
        ]
        .concat();
        let mut inserted = original.clone();
        inserted.insert(51, b'A');
        assert_eq!(droplet::extract(&inserted, DemuxMode::DdMet5).unwrap().trim_start, 88);
        let mut deleted = original.clone();
        deleted.remove(51);
        assert_eq!(droplet::extract(&deleted, DemuxMode::DdMet5).unwrap().trim_start, 86);
        let mut truncated = original.clone();
        truncated.truncate(70);
        assert!(droplet::extract(&truncated, DemuxMode::DdMet5).is_err());
        let mut invalid = original.clone();
        invalid[0] = b'N';
        assert!(droplet::extract(&invalid, DemuxMode::DdMet5).is_err());
        let mut invalid_umi = original;
        invalid_umi[20] = b'X';
        assert!(droplet::extract(&invalid_umi, DemuxMode::DdMet5).is_err());
    }

    #[test]
    fn droplet_correction_rejects_equal_neighbors_but_keeps_exact() {
        let a = "AAAAAAAAAAAAAAAAA".to_string();
        let b = "TGAAAAAAAAAAAAAAA".to_string();
        let index = BarcodeIndex::from_barcodes([a.as_str(), b.as_str()], 17, DemuxMode::DdMet3);
        assert_eq!(
            index.lookup(a.as_bytes()),
            BarcodeMatch::Unique { id: &a }
        );
        assert_eq!(
            index.lookup(b"TAAAAAAAAAAAAAAAA"),
            BarcodeMatch::Ambiguous
        );
        assert_eq!(
            index.lookup(b"CAAAAAAAAAAAAAAAA"),
            BarcodeMatch::Unique { id: &a }
        );
        assert_eq!(index.lookup(b"NAAAAAAAAAAAAAAAA"), BarcodeMatch::None);
        assert_eq!(index.lookup(&a.as_bytes()[1..]), BarcodeMatch::None);
    }

    #[test]
    fn droplet_fixed_design_keeps_exact_and_rejects_ambiguous_correction() {
        let a = "AAAGAAGAAGAATAGAG".to_string();
        let b = "AAAGAAGAAGAATAGGA".to_string();
        let design = droplet::design_barcodes().unwrap();
        assert_eq!(design.len(), 829_440);
        assert!(design.contains(a.as_bytes()) && design.contains(b.as_bytes()));
        assert!(!design.contains(b"AAAAAAAAAAAAAAAAA".as_slice()));
        let mut index = BarcodeIndex::from_barcodes([a.as_str(), b.as_str()], 17, DemuxMode::DdMet5);
        droplet::protect_design(&mut index).unwrap();
        assert_eq!(
            index.lookup(a.as_bytes()),
            BarcodeMatch::Unique { id: &a }
        );
        assert_eq!(
            index.lookup(b.as_bytes()),
            BarcodeMatch::Unique { id: &b }
        );
        assert_eq!(
            index.lookup(b"AAAGAAGAAGAATAGAA"),
            BarcodeMatch::Ambiguous
        );
        assert_eq!(
            index.lookup(b"CAAGAAGAAGAATAGAG"),
            BarcodeMatch::Unique { id: &a }
        );
        assert_eq!(index.lookup(b"AAAGAAGAAGAATGAGT"), BarcodeMatch::None);
    }

    use super::*;

    #[test]
    fn input_contract_requires_gzip_fastq_suffix_and_magic_on_both_mates() {
        let root = std::env::temp_dir().join(format!(
            "alopex_gzip_contract.{}.{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir(&root).unwrap();
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut encoder, b"@read\nACGT\n+\nIIII\n").unwrap();
        let gzip = encoder.finish().unwrap();
        let good = root.join("good.fastq.gz");
        let barcode = root.join("Barcode_Map.csv");
        std::fs::write(&good, &gzip).unwrap();
        std::fs::write(&barcode, "DNA_Barcode,PlateID,Cell_Order\nACGTACGT,A1,A1\n").unwrap();
        let make_args = |r1: &Path, r2: &Path| {
            Args::try_parse_from([
                "demux_rs",
                "--r1",
                r1.to_str().unwrap(),
                "--r2",
                r2.to_str().unwrap(),
                "--barcode-map",
                barcode.to_str().unwrap(),
                "--dna-out-dir",
                root.join("dna").to_str().unwrap(),
                "--json-report",
                root.join("report.json").to_str().unwrap(),
                "--sample-name",
                "AlopexGzip",
                "--mode",
                "dna-only",
            ])
            .unwrap()
        };
        for (name, content, expected) in [
            (
                "plain.fastq",
                b"@read\nACGT\n+\nIIII\n".as_slice(),
                "suffix",
            ),
            ("plain.fasta", b">read\nACGT\n".as_slice(), "suffix"),
            (
                "renamed.fastq.gz",
                b"@read\nACGT\n+\nIIII\n".as_slice(),
                "gzip magic",
            ),
            (
                "renamed_fasta.fq.gz",
                b">read\nACGT\n".as_slice(),
                "gzip magic",
            ),
            ("short.fq.gz", b"\x1f".as_slice(), "gzip header"),
            ("compressed.fasta.gz", gzip.as_slice(), "suffix"),
        ] {
            let bad = root.join(name);
            std::fs::write(&bad, content).unwrap();
            for (r1, r2, label) in [(&bad, &good, "--r1"), (&good, &bad, "--r2")] {
                let error = Config::from_args(make_args(r1, r2))
                    .expect_err("invalid gzip FASTQ")
                    .to_string();
                assert!(
                    error.contains(label) && error.contains(expected),
                    "{name}: {error}"
                );
            }
            assert!(!root.join("report.json").exists());
            assert!(!root.join("dna").exists());
        }
        for name in ["good.fq.gz", "good.FASTQ.GZ"] {
            let path = root.join(name);
            std::fs::write(&path, &gzip).unwrap();
            Config::from_args(make_args(&good, &path)).expect("valid gzip FASTQ");
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn barcode_map_rejects_ambiguous_columns_and_unsafe_plate_ids() {
        let path = std::env::temp_dir().join(format!(
            "dna_pipeline_barcode_audit.{}.csv",
            std::process::id()
        ));
        for content in [
            "DNA_Barcode, dna_barcode ,PlateID,Cell_Order\nACGTACGT,TGCATGCA,A1,1\n",
            "DNA_Barcode,,PlateID,Cell_Order\nACGTACGT,unused,A1,1\n",
            "DNA_Barcode,PlateID,Cell_Order\nACGTACGT,.,1\n",
            "DNA_Barcode,PlateID,Cell_Order\nACGTACGT,..,1\n",
            "DNA_Barcode,PlateID,Cell_Order\nACGTACGT,A1,\"unfinished\nTTTTCCCC,B1,2\n",
            "DNA_Barcode,PlateID,Cell_Order\nACGTACGT,A1,\"one\"tail\n",
        ] {
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&path)
                .expect("isolated barcode fixture");
            std::io::Write::write_all(&mut file, content.as_bytes()).expect("write fixture");
            drop(file);
            let result = load_barcode_map(&path, DemuxMode::DnaOnly);
            std::fs::remove_file(&path).expect("remove fixture");
            assert!(
                result.is_err(),
                "invalid barcode map was accepted: {content}"
            );
        }
    }

    #[test]
    fn sample_name_cannot_escape_the_output_tree() {
        for name in [".", "..", "../outside", "/tmp/outside", "A/B", "A B"] {
            let args = Args::try_parse_from([
                "demux_rs",
                "--r1",
                "r1.fastq.gz",
                "--r2",
                "r2.fastq.gz",
                "--barcode-map",
                "barcodes.csv",
                "--dna-out-dir",
                "dna",
                "--json-report",
                "report.json",
                "--sample-name",
                name,
            ])
            .expect("current CLI arguments");
            let error =
                Config::from_args(args).expect_err("unsafe sample name must fail before I/O");
            assert!(
                error.to_string().contains("--sample-name"),
                "{name}: {error}"
            );
        }
    }

    fn row(dna: &str, order: &str) -> CellRow {
        CellRow {
            dna_barcode: dna.to_string(),
            plate_id: format!("P{order}"),
            cell_order: order.to_string(),
        }
    }

    #[test]
    fn paired_read_ids_normalize_mate_suffix_and_description() {
        validate_paired_read_ids(b"read-1/1 lane", b"read-1/2 other", false)
            .expect("paired IDs should normalize");
        validate_paired_read_ids(b"read-1", b"read-1", false).unwrap();
        validate_paired_read_ids(b"read-1/1", b"read-1", false).unwrap();
        validate_paired_read_ids(b"read-1/1\x0blane A", b"read-1/2\x0blane B", false).unwrap();
        for (left, right) in [
            (b"read-1/2".as_slice(), b"read-1/1".as_slice()),
            (b"read-1/1", b"read-1/1"),
            (b"read-1/2", b"read-1/2"),
        ] {
            assert!(validate_paired_read_ids(left, right, false).is_err());
        }
    }

    #[test]
    fn illumina_read_fields_identify_the_physical_mate() {
        for (left, right) in [
            (&b"cluster 1:N:0:1"[..], &b"cluster 2:Y:0:ACGT+TGCA"[..]),
            (b"cluster/1\t 1:N:0:", b"cluster 2:N:0:N lane note"),
            (b"cluster", b"cluster 2:N:0:11"),
            (b"cluster/1 note 2:N:0:1", b"cluster/2 1:N:note:1"),
            (b"cluster 2:N:0:free-text", b"cluster/2 other"),
            (b"cluster/1:AAAGAAGAAGAATAGAG 1:N:0:1", b"cluster/2:AAAGAAGAAGAATAGAG"),
        ] {
            validate_paired_read_ids(left, right, false).unwrap();
        }
        for (left, right) in [
            (&b"cluster 2:N:0:1"[..], &b"cluster 1:N:0:1"[..]),
            (b"cluster 1:N:0:ACGT", b"cluster 1:Y:0:ACGT"),
            (b"cluster 2:N:0:ACGT+TGCA", b"cluster"),
            (b"cluster/1 2:N:0:1", b"cluster/2"),
            (b"cluster/1:AAAGAAGAAGAATAGAG", b"cluster/2:AAAGAAGAAGAATAGAG 1:N:0:1"),
        ] {
            assert!(validate_paired_read_ids(left, right, false).is_err());
        }
    }

    #[test]
    fn paired_cluster_indexes_agree_when_both_mates_report_sequences() {
        for (left, right) in [
            (&b"cluster 1:N:0:ACGT"[..], &b"cluster 2:Y:18:ACGT"[..]),
            (b"cluster 1:N:0:ACNT+TGCA", b"cluster 2:N:0:ACNT+TGCA"),
            (b"cluster 1:N:0:ACGT", b"cluster 2:N:0:0"),
            (b"cluster 1:N:0:3", b"cluster 2:N:0:7"),
            (b"cluster 1:N:0:ACGT", b"cluster free text"),
        ] {
            validate_paired_read_ids(left, right, false).unwrap();
        }
        for (left, right) in [
            (&b"cluster 1:N:0:ACGT"[..], &b"cluster 2:N:0:ACGA"[..]),
            (b"cluster 1:N:0:ACGT+TGCA", b"cluster 2:N:0:ACGA+TGCA"),
            (b"cluster 1:N:0:ACGT+TGCA", b"cluster 2:N:0:ACGT+TGCC"),
        ] {
            let error = validate_paired_read_ids(left, right, false).unwrap_err();
            assert!(error.to_string().contains("Conflicting FASTQ sample indexes"));
        }
    }

    #[test]
    fn samtools_sample_barcodes_identify_mates_and_agree_with_casava() {
        for (left, right) in [
            (&b"read\tRG:Z:lane\tBC:Z:ACNT-TGCA"[..], &b"read 2:N:0:ACNT+TGCA"[..]),
            (b"read 1:N:0:ACGT+TGCA\tBC:Z:ACGT-TGCA\tQT:Z:IIII IIII", b"read BC:Z:ACGT+TGCA"),
            (b"read\tBC:Z:0", b"read\tBC:Z:TGCA"),
            (b"read\tCO:Z:comment BC:Z:ACGT\tCB:Z:AAAA\tRX:Z:CCCC", b"read\tBC:Z:TGCA"),
            (b"read text BC:Z:ACGT", b"read\tBC:Z:TGCA"),
        ] {
            validate_paired_read_ids(left, right, false).unwrap();
        }
        for (left, right) in [
            (&b"read\tRG:Z:lane\tBC:Z:ACGT-TGCA"[..], &b"read\tBC:Z:ACGT-TGCT"[..]),
            (b"read BC:Z:ACGT", b"read 2:N:0:CG"),
            (b"read \x0b\tBC:Z:ACNT", b"read BC:Z:ACGT"),
            (b"read 1:N:0:ACGT\tBC:Z:TGCA", b"read"),
            (b"read", b"read\tBC:Z:ACGT\tBC:Z:ACNT"),
        ] {
            assert!(validate_paired_read_ids(left, right, false).unwrap_err().to_string().contains("Conflicting FASTQ sample indexes"));
        }
    }

    #[test]
    fn parsed_fastq_ids_keep_literal_at_and_reject_blank_identifiers() {
        let input = b"@read/1 lane\nACGT\n+\nIIII\n@@read/1 lane\nACGT\n+\nIIII\n@read/1/1 lane\nACGT\n+\nIIII\n";
        let mut reader = needletail::parse_fastx_reader(&input[..]).unwrap();
        let mut names = Vec::new();
        while let Some(record) = reader.next() {
            let mut output = Vec::new();
            write_fastq_record(
                &mut output,
                record.unwrap().id(),
                b"ACGT",
                b"IIII",
                0,
                Some(b"UMI"),
            )
            .unwrap();
            names.push(output.split(|byte| *byte == b'\n').next().unwrap().to_vec());
        }
        assert_eq!(
            names,
            [b"@read:UMI".to_vec(), b"@@read:UMI".to_vec(), b"@read/1:UMI".to_vec()]
        );
        assert!(validate_paired_read_ids(b"@read/1", b"read/2", false).is_err());
        assert!(validate_paired_read_ids(b"read/1", b"@read/2", false).is_err());
        for id in [b"".as_slice(), b" read", b"\tread", b"/1"] {
            assert!(validate_paired_read_ids(id, id, false).is_err());
        }
    }

    #[test]
    fn paired_read_id_mismatch_is_rejected() {
        let error = validate_paired_read_ids(b"read-1/1", b"read-2/2", false)
            .expect_err("different molecule IDs must fail");
        assert!(error.to_string().contains("read-ID mismatch"));
    }

    #[test]
    fn annotated_read_ids_require_matching_stem_barcode_and_mate_direction() {
        let left = b"molecule/1:AAAGAAGAAGAATAGAG";
        let right = b"molecule/2:AAAGAAGAAGAATAGAG";
        validate_paired_read_ids(left, right, false).unwrap();
        for other in [
            &b"other/2:AAAGAAGAAGAATAGAG"[..],
            b"molecule/2:AAAGAAGAAGAATAGAN",
            b"molecule/1:AAAGAAGAAGAATAGAG",
            b"molecule:AAAGAAGAAGAATAGAG",
            b"molecule/2:AAAGAAGAAGAATAGA",
        ] {
            assert!(validate_paired_read_ids(left, other, false).is_err());
        }
        assert!(validate_paired_read_ids(right, left, false).is_err());
    }

    #[test]
    fn droplet_mixed_headers_preserve_the_whole_annotated_name() {
        let supplier = b"cluster/1:AAAGAAGAAGAATAGAG 1:N:0:ACGT";
        for mate in [b"cluster:AAAGAAGAAGAATAGAG".as_slice(),
                     b"cluster:AAAGAAGAAGAATAGAG/2\tBC:Z:ACGT"] {
            validate_paired_read_ids(supplier, mate, true).unwrap();
        }
        validate_paired_read_ids(b"cluster:AAAGAAGAAGAATAGAG/1",
                                 b"cluster/2:AAAGAAGAAGAATAGAG", true).unwrap();
        for mate in [b"cluster:AAAGAAGAAGAATAGAN/2".as_slice(), b"cluster/2",
                     b"cluster:AAAGAAGAAGAATAGAG/1", b"cluster/2:AAAGAAGAAGAATAGAG/2",
                     b"cluster:AAAGAAGAAGAATAGAG/2\tBC:Z:TGCA"] {
            assert!(validate_paired_read_ids(supplier, mate, true).is_err());
        }
    }

    #[test]
    fn droplet_umi_stays_in_the_shared_qname_before_comments() {
        for (left, right) in [
            (&b"read/1"[..], &b"read/2"[..]),
            (&b"read 1:N:0:ATCG"[..], &b"read 2:N:0:ATCG"[..]),
            (&b"read"[..], &b"read"[..]),
        ] {
            for id in [left, right] {
                let mut record = Vec::new();
                write_fastq_record(
                    &mut record,
                    id,
                    b"ACGT",
                    b"IIII",
                    0,
                    Some(b"ACGTACGTACGT"),
                )
                .expect("valid UMI FASTQ");
                assert_eq!(
                    record.split(|b| b.is_ascii_whitespace()).next().unwrap(),
                    b"@read:ACGTACGTACGT"
                );
                assert_eq!(record, b"@read:ACGTACGTACGT\nACGT\n+\nIIII\n");
            }
        }
    }

    #[test]
    fn protected_barcode_alphabet_and_length_are_enforced() {
        validate_barcode_alphabet("ACGTACGT", "DNA_Barcode", 2).expect("valid protected barcode");
        assert!(validate_barcode_alphabet("ACGTNCGT", "DNA_Barcode", 2).is_err());
        assert!(validate_barcode_alphabet("ACGT", "DNA_Barcode", 2).is_err());
    }

    #[test]
    fn dna_mixed_lengths_are_retained() {
        let rows = vec![
            row("ACGTACGT", "1"),
            row("ACGTACGTAA", "2"),
        ];
        let dna = resolve_barcode_lengths(&rows);
        assert_eq!(dna, vec![10, 8]);
    }

    #[test]
    fn dna_demux_matches_both_registered_8bp_and_10bp_barcodes() {
        init_tables();
        let rows = vec![
            row("ACGTACGT", "1"),
            row("TGCATGCAAA", "2"),
        ];
        let lengths = resolve_barcode_lengths(&rows);
        assert_eq!(lengths, vec![10, 8]);

        let indices = lengths
            .iter()
            .map(|&len| {
                BarcodeIndex::from_barcodes(
                    rows.iter()
                        .filter(move |item| item.dna_barcode.len() == len)
                        .map(|item| item.dna_barcode.as_str()),
                    len,
                    DemuxMode::DnaOnly,
                )
            })
            .collect::<Vec<_>>();
        let dna_lut = DNA_BISULFITE_TABLE.get().expect("DNA LUT");

        for barcode in [b"ACGTACGT".as_slice(), b"TGCATGCAAA".as_slice()] {
            let mut read = Vec::new();
            read.extend_from_slice(barcode);
            read.extend_from_slice(ME_SEQ);
            read.extend_from_slice(&vec![b'N'; LEN_GAP_AFTER_ME]);
            read.push(b'G');
            let result = process_read(
                &read,
                &indices,
                dna_lut,
                        0,
            );
            assert_eq!(result.fate, TerminalFate::DnaAssigned);
            assert_eq!(result.category, std::str::from_utf8(barcode).unwrap());
        }
    }

    #[test]
    fn taps_me_uses_four_bases_and_keeps_existing_gap_boundary() {
        init_tables();
        let lut = DNA_NATIVE_TABLE.get().unwrap();
        assert_ne!(lut[b'G' as usize], lut[b'A' as usize]);
        let index = BarcodeIndex::from_barcodes(["ACGTACGT"], 8, DemuxMode::DnaOnly);
        let indices = vec![index];
        let mut read = b"ACGTACGT".to_vec();
        read.extend_from_slice(ME_SEQ);
        read.extend_from_slice(b"CCCCCCCCC");
        read.extend_from_slice(b"GACTACGTACGT");
        let result = process_read(
            &read,
            &indices,
            lut,
            0,
        );
        assert_eq!(result.fate, TerminalFate::DnaAssigned);
        assert_eq!(result.trim_start, 8 + ME_SEQ.len() + LEN_GAP_AFTER_ME);
        let mut converted = read.clone();
        for base in &mut converted[8..8 + ME_SEQ.len()] {
            if *base == b'G' {
                *base = b'A';
            }
        }
        let result = process_read(
            &converted,
            &indices,
            lut,
            0,
        );
        assert_ne!(result.fate, TerminalFate::DnaAssigned);
    }

    #[test]
    fn dna_indel_fallback_trims_at_actual_anchor_end() {
        init_tables();
        let index = BarcodeIndex::from_barcodes(["ACGTACGT"], 8, DemuxMode::DnaOnly);
        for lut in [
            DNA_NATIVE_TABLE.get().unwrap(),
            DNA_BISULFITE_TABLE.get().unwrap(),
        ] {
            for insertion in [true, false] {
                let mut anchor = ME_SEQ.to_vec();
                if insertion {
                    anchor.insert(8, b'C');
                } else {
                    anchor.remove(8);
                }
                let read = [b"ACGTACGT".as_slice(), &anchor, b"NNNNNNNNN", b"GACTACGT"].concat();
                let assigned = process_read(&read, std::slice::from_ref(&index), lut, 0);
                assert_eq!(assigned.fate, TerminalFate::DnaAssigned);
                assert_eq!(
                    &read[assigned.trim_start..],
                    b"GACTACGT",
                    "insertion={insertion}"
                );
            }
        }
    }

    #[test]
    fn plate_me_requires_a_unique_insert_boundary_at_a_supported_barcode() {
        init_tables();
        let index = BarcodeIndex::from_barcodes(["TTACCGAC"], 8, DemuxMode::DnaOnly);
        for lut in [DNA_NATIVE_TABLE.get().unwrap(), DNA_BISULFITE_TABLE.get().unwrap()] {
            for spacer in [b"".as_slice(), b"TTT".as_slice()] {
                // A later exact ME belongs to the insert. The on-layout ME has a two-base deletion.
                let mut anchor = ME_SEQ.to_vec();
                anchor.drain(7..9);
                let read = [b"TTACCGAC", spacer, &anchor, b"NNNNNNNNN", ME_SEQ].concat();
                let hit = process_read(&read, std::slice::from_ref(&index), lut, spacer.len());
                assert_eq!(hit.fate, TerminalFate::DnaAssigned);
                assert_eq!(&read[hit.trim_start..], ME_SEQ);
            }
            // An internal deletion near the end can also pass the fixed-length mismatch test.
            let mut anchor = ME_SEQ.to_ascii_lowercase();
            anchor.remove(16);
            let read = [b"TTACCGAC".as_slice(), &anchor, b"NNNNNNNNN", b"TCAA"].concat();
            let hit = process_read(&read, std::slice::from_ref(&index), lut, 0);
            assert_eq!(hit.fate, TerminalFate::DnaAssigned);
            assert_eq!(&read[hit.trim_start..], b"TCAA");

            // The final ME base could be substituted or deleted. Either choice costs one edit.
            let read = [b"TTACCGAC".as_slice(), &ME_SEQ[..18], b"NNNNNNNNN", b"TCAA"].concat();
            let hit = process_read(&read, std::slice::from_ref(&index), lut, 0);
            assert_eq!(hit.fate, TerminalFate::Ambiguous);
        }
    }

    #[test]
    fn plate_me_compares_scores_across_barcode_lengths_and_rejects_tied_wells() {
        init_tables();
        let lut = DNA_NATIVE_TABLE.get().unwrap();
        for (short, long, observed, expected) in [
            ("GTCATCGT", "CGTCTTCGTA", "CGTCTTCGTA", TerminalFate::DnaAssigned),
            ("ACGTACGT", "GTACGTACGT", "TACGTACGT", TerminalFate::Ambiguous),
        ] {
            let short_index = BarcodeIndex::from_barcodes([short], 8, DemuxMode::DnaOnly);
            let long_index = BarcodeIndex::from_barcodes([long], 10, DemuxMode::DnaOnly);
            let mut indices = [short_index, long_index];
            let read = [observed.as_bytes(), ME_SEQ, b"NNNNNNNNN", b"TCAA"].concat();
            for _ in 0..2 {
                let result = process_read(&read, &indices, lut, 0);
                assert_eq!(result.fate, expected);
                if result.fate == TerminalFate::DnaAssigned {
                    assert_eq!(result.category, long);
                    assert_eq!(&read[result.trim_start..], b"TCAA");
                }
                indices.reverse();
            }
        }
    }

    #[test]
    fn exact_barcode_overrides_ambiguous_one_mismatch_candidate() {
        let index = BarcodeIndex::from_barcodes(
            ["AAAAAAAA", "AAAAAAAC", "AAAAAAAG"],
            8,
            DemuxMode::DnaOnly,
        );
        match index.lookup(b"AAAAAAAG") {
            BarcodeMatch::Unique { id } => {
                assert_eq!(id, "AAAAAAAG");
            }
            other => panic!("expected exact unique match, found {other:?}"),
        }
    }


    #[test]
    fn observed_n_is_not_imputed_by_one_substitution_matching() {
        let index = BarcodeIndex::from_barcodes(["ACGTACGT"], 8, DemuxMode::DnaOnly);
        assert_eq!(index.lookup(b"ACGTACGN"), BarcodeMatch::None);
    }


    #[test]
    fn dna_layout_requires_at_least_one_insert_base_after_gap() {
        init_tables();
        let index = BarcodeIndex::from_barcodes(["ACGTACGT"], 8, DemuxMode::DnaOnly);
        let lut = DNA_BISULFITE_TABLE.get().expect("DNA LUT");

        let mut no_insert = Vec::new();
        no_insert.extend_from_slice(b"ACGTACGT");
        no_insert.extend_from_slice(ME_SEQ);
        no_insert.extend_from_slice(&vec![b'N'; LEN_GAP_AFTER_ME]);
        let rejected =
            process_read(&no_insert, std::slice::from_ref(&index), lut, 0);
        assert_eq!(rejected.fate, TerminalFate::Unmatched);

        no_insert.push(b'G');
        let assigned =
            process_read(&no_insert, std::slice::from_ref(&index), lut, 0);
        assert_eq!(assigned.fate, TerminalFate::DnaAssigned);
    }
}
