//! Sparse, ordered evidence for reads with unresolved technical layouts.
use super::*;
use flate2::{write::GzEncoder, Compression};
use std::fs::{self, File};
use std::io::{BufWriter, Write};

#[derive(Debug, Serialize, Ord, PartialOrd, Eq, PartialEq)]
pub(super) struct Candidate {
    pub edits: u32,
    pub anchor_start: usize,
    pub insert_start: usize,
    pub complete: bool,
    pub barcode: Option<String>,
    pub barcode_start: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barcode_match: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tag: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tag_start: Option<usize>,
}

#[derive(Serialize)]
pub(super) struct Observation {
    pub reason: &'static str,
    pub barcode: Option<String>,
    pub candidates: Vec<Candidate>,
    pub exact_priority: bool,
    pub low_q: bool,
}

pub(super) struct Row {
    pub source: usize,
    pub pair: u64,
    pub observation: Observation,
}

#[derive(Default, Serialize)]
pub(super) struct Summary {
    #[serde(skip)]
    matched_all_wells_agree: u64,
    #[serde(skip)]
    pub rescued: plate_rescue::Counts,
    pub reasons: BTreeMap<&'static str, u64>,
    identified_pairs: u64,
    exact_barcode_candidates: u64,
    low_quality_me_candidates: u64,
}

#[derive(Serialize)]
pub(super) struct PlateWellAgreement {
    all_layouts_one_well: u64,
    best_layouts_one_well: u64,
    best_layouts_multiple_wells: u64,
}

impl Summary {
    pub fn plate_wells(&self, mode: DemuxMode, assigned: u64) -> Option<PlateWellAgreement> {
        if mode.is_droplet() {
            return None;
        }
        let reason = |key| self.reasons.get(key).copied().unwrap_or(0);
        Some(PlateWellAgreement {
            all_layouts_one_well: self.matched_all_wells_agree + reason("all_layouts_one_well"),
            best_layouts_one_well: assigned - self.matched_all_wells_agree
                + reason("best_layouts_one_well"),
            best_layouts_multiple_wells: reason("best_layouts_multiple_wells"),
        })
    }
}

pub(super) fn path(report: &Path) -> PathBuf {
    let mut name = report.as_os_str().to_os_string();
    name.push(".ambiguities.jsonl.gz");
    name.into()
}

pub(super) struct Ledger {
    directory: PathBuf,
    encoder: Option<GzEncoder<BufWriter<File>>>,
    previous: Option<(usize, u64)>,
    preserve_backup: bool,
    pub summary: Summary,
}

impl Ledger {
    pub fn open(paths: &OutputPaths) -> Result<Self> {
        let parent = paths.json_report.parent().context("no report directory")?;
        let directory = parent.join(format!(
            ".demux-evidence-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)?
                .as_nanos()
        ));
        fs::create_dir(&directory)?;
        let mut ledger = Self {
            directory,
            encoder: None,
            previous: None,
            preserve_backup: false,
            summary: Summary::default(),
        };
        let file = File::create(ledger.directory.join("rows"))?;
        let mut encoder = GzEncoder::new(BufWriter::new(file), Compression::fast());
        serde_json::to_writer(
            &mut encoder,
            &serde_json::json!({"schema_version":1,"sources":paths.sources,"mode":paths.mode.as_str()}),
        )?;
        encoder.write_all(b"\n")?;
        ledger.encoder = Some(encoder);
        Ok(ledger)
    }

    pub fn append(&mut self, buffer: &AccumulationBuffer, paths: &OutputPaths) -> Result<()> {
        self.summary.matched_all_wells_agree += buffer.matched_all_wells_agree;
        self.summary.rescued.paired += buffer.rescued.paired;
        self.summary.rescued.r1_quality += buffer.rescued.r1_quality;
        let encoder = self.encoder.as_mut().context("closed ambiguity ledger")?;
        for Row {
            source,
            pair,
            observation,
        } in &buffer.boundaries
        {
            anyhow::ensure!(
                *source > 0
                    && *source <= paths.sources.len()
                    && *pair > 0
                    && self.previous.is_none_or(|last| last < (*source, *pair)),
                "invalid source order in ambiguity ledger"
            );
            self.previous = Some((*source, *pair));
            let cell = observation
                .barcode
                .as_deref()
                .map(|bc| paths.cell_sample_id(bc))
                .transpose()?;
            *self.summary.reasons.entry(observation.reason).or_default() += 1;
            self.summary.identified_pairs += u64::from(cell.is_some());
            self.summary.exact_barcode_candidates += u64::from(observation.exact_priority);
            self.summary.low_quality_me_candidates += u64::from(observation.low_q);
            #[derive(Serialize)]
            struct Record<'a> {
                source: usize,
                pair: u64,
                cell: Option<&'a str>,
                #[serde(flatten)]
                evidence: &'a Observation,
            }
            serde_json::to_writer(
                &mut *encoder,
                &Record {
                    source: *source,
                    pair: *pair,
                    cell,
                    evidence: observation,
                },
            )?;
            encoder.write_all(b"\n")?;
        }
        Ok(())
    }

    pub fn publish(
        mut self,
        paths: &OutputPaths,
        rows: &[CellRow],
        stats: &AHashMap<BucketKey, u64>,
        fates: FateCounts,
    ) -> Result<()> {
        let mut file = self
            .encoder
            .take()
            .context("closed ambiguity ledger")?
            .finish()?;
        file.flush()?;
        file.get_ref().sync_all()?;
        let count: u64 = self.summary.reasons.values().sum();
        anyhow::ensure!(
            count <= fates.ambiguous && (paths.mode.is_droplet() || count == fates.ambiguous),
            "ambiguity accounting mismatch"
        );
        let candidate = self.directory.join("report");
        super::output::write_report(paths, rows, stats, fates, &self.summary, &candidate)?;
        File::open(&candidate)?.sync_all()?;
        let target = path(&paths.json_report);
        let backup = self.directory.join("previous");
        let previous = match fs::hard_link(&target, &backup) {
            Ok(()) => true,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => false,
            Err(e) => return Err(e.into()),
        };
        fs::rename(self.directory.join("rows"), &target)?;
        if let Err(error) = fs::rename(candidate, &paths.json_report) {
            if previous {
                self.preserve_backup = true;
                fs::rename(&backup, &target).with_context(|| {
                    format!(
                        "could not restore ambiguity ledger after {error}; backup at {}",
                        backup.display()
                    )
                })?;
                self.preserve_backup = false;
            } else {
                fs::remove_file(target)?;
            }
            return Err(error.into());
        }
        Ok(())
    }
}
impl Drop for Ledger {
    fn drop(&mut self) {
        if !self.preserve_backup {
            let _ = fs::remove_dir_all(&self.directory);
        }
    }
}
