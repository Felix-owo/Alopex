"""Configuration, protocols, data types, and read-only reference contracts."""
from __future__ import annotations

import sys

_LOADED_MODULE_CODE = sys._getframe().f_code

import copy
import gzip
import json
import logging
import math
import os
import re
import stat
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from types import MappingProxyType
from typing import Any, TypedDict

from .io import (
    canonical_json_bytes,
    sha256_bytes,
    sha256_file,
    stable_file_identity,
    stat_if_present,
)
from .paths import CORE_ROOT


logger = logging.getLogger("dna_pipeline")


# Configuration and contracts

@dataclass(frozen=True)
class TagConsensus:
    tag: str
    source: str
    unit: str
    dedup_policy: str
    cph_source: str
    count_field: str
    ambiguous_field: str


DD_CONSENSUS = {
    "DD-MET3": TagConsensus("fragment_tag", "trimmed_r1_insert_prefix12", "cytosine_fragment_tag_consensus",
                            "per_cytosine_fragment_tag_consensus_hamming1", "fragment_tag_consensus_chg_chh",
                            "cpg_fragment_tag_observations", "cpg_ambiguous_fragment_tag_sites"),
    "DD-MET5": TagConsensus("umi", "library_umi12", "cytosine_umi_consensus",
                            "per_cytosine_umi_consensus_hamming1", "droplet_umi_consensus_chg_chh",
                            "cpg_umi_observations", "cpg_ambiguous_umi_sites"),
}
DD_PROTOCOLS = tuple(DD_CONSENSUS)
DD_CONSENSUS_QC_SUFFIX = ".umi_consensus_mqc.json"


DROPLET_DESIGN_RESOURCE = "resources/droplet_ME5_U3CB_methylation.txt.gz"


DROPLET_DESIGN_SHA256 = "67981bee6acda8db275257a54e727d1e0a0bf4b884c10d8e761d04eaa9b53588"


SAMPLE_ID_RE = re.compile(r"^(?!\.{1,2}$)[A-Za-z0-9_.-]+$")


ENVIRONMENT_IDENTITY_SCHEMA = 8


IDENTITY_NAME = ".dna_pipeline_identity.json"


def read_environment_identity(prefix: str | Path) -> Mapping[str, object]:
    """Read and verify a recorded managed environment identity."""

    prefix_path = Path(prefix).expanduser().resolve()
    identity_path = prefix_path / IDENTITY_NAME
    try:
        payload = json.loads(identity_path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"environment record is missing: {identity_path}") from exc
    except json.JSONDecodeError as exc:
        raise ValueError(f"invalid environment record JSON: {identity_path}: {exc}") from exc
    if not isinstance(payload, dict) or payload.get("schema_version") != ENVIRONMENT_IDENTITY_SCHEMA:
        raise ValueError(f"unsupported environment record: {identity_path}")
    if payload.get("complete") is not True:
        raise ValueError(f"environment record is incomplete: {identity_path}")
    if Path(str(payload.get("prefix", ""))).resolve() != prefix_path:
        raise ValueError(f"environment record prefix mismatch: {identity_path}")
    if not str(payload.get("role", "")).strip():
        raise ValueError(f"environment record role is missing: {identity_path}")
    specification = payload.get("specification")
    if not isinstance(specification, Mapping) or not str(specification.get("sha256", "")).strip():
        raise ValueError(f"environment specification identity is missing: {identity_path}")
    return payload


CONFIG_SCHEMA_YAML = r"""$schema: https://json-schema.org/draft/2020-12/schema
type: object
additionalProperties: false
required:
- schema_version
- species
- references
- analysis
- runtime
- slurm
- retention
- common
- cabernet
- taps
- DD-MET3
- DD-MET5
properties:
  schema_version:
    description: "Configuration schema version. Must be 3."
    type: integer
    const: 3
  species:
    description: "Project species, used to choose the default reference and name result directories."
    type: string
    minLength: 1
    pattern: ^[A-Za-z0-9_.-]+$
  references:
    description: "Maps species to standard reference FASTA paths. Build and validate these files with core/doctor.sh reference."
    type: object
    minProperties: 1
    propertyNames:
      pattern: ^[A-Za-z0-9_.-]+$
    additionalProperties:
      type: string
      minLength: 1
  analysis:
    description: "Shared protocol choice and CpG output coordinates."
    type: object
    additionalProperties: false
    required:
    - protocol
    - cpg_coordinate_base
    properties:
      protocol:
        description: "Library protocol (cabernet, taps, DD-MET3, or DD-MET5). The manifest's rna_sample can link an external raw RNA library."
        type: string
        enum:
        - cabernet
        - taps
        - DD-MET3
        - DD-MET5
      cpg_coordinate_base:
        description: "Coordinate base for four-column CpG files and downstream SingleCpG features. Defaults to 1. Set 0 for zero-based output. Native BED, VCF, and BAM coordinates retain their own conventions."
        type: integer
        enum:
        - 0
        - 1
  runtime:
    description: "Executor settings for runtime fault tolerance that preserve biological results."
    type: object
    additionalProperties: false
    required:
    - local_executor_cores
    - latency_wait_seconds
    properties:
      local_executor_cores:
        description: "Total local executor CPU budget (snakemake --cores). This affects throughput."
        type: integer
        minimum: 1
      latency_wait_seconds:
        description: "Number of seconds Snakemake waits for outputs to appear on the filesystem (--latency-wait)."
        type: integer
        minimum: 0
  slurm:
    description: "Slurm scheduling settings for Linux HPC systems."
    type: object
    additionalProperties: false
    required:
    - jobs
    - controller_cores
    - account
    - partition
    - qos
    properties:
      jobs:
        description: "Maximum concurrent Slurm jobs, including whole-library Droplet calling, demux blocks, and per-cell jobs."
        type: integer
        minimum: 1
      controller_cores:
        description: "CPU cores for the local Snakemake controller (--local-cores)."
        type: integer
        minimum: 1
      account:
        description: "Slurm accounting account. Use null to leave the account unspecified."
        oneOf:
        - type: string
          minLength: 1
        - type: 'null'
      partition:
        description: "Default partition for submitted jobs. Use null for the cluster default."
        oneOf:
        - type: string
          minLength: 1
        - type: 'null'
      qos:
        description: "QoS to request for submitted jobs. Use null for the cluster default."
        oneOf:
        - type: string
          minLength: 1
        - type: 'null'

  retention:
    description: "Recovery settings governing retention of expensive intermediate files."
    type: object
    additionalProperties: false
    required:
    - keep_final_bam
    properties:
      keep_final_bam:
        description: "Use true to retain final BAMs under 02_work/. Use false to remove final BAMs and indexes after publication succeeds under the lock. Null or omission uses the protocol default, true for TAPS and false for the others."
        type:
        - boolean
        - 'null'
  cabernet:
    $ref: '#/$defs/plate_protocol'
  taps:
    type: object
    additionalProperties: false
    properties:
      demux:
        $ref: '#/$defs/demux'
  DD-MET3:
    $ref: '#/properties/DD-MET5'
  DD-MET5:
    type: object
    additionalProperties: false
    properties:
      demux:
        type: object
        additionalProperties: false
        properties:
          min_matched_read_pairs:
            $ref: '#/$defs/demux/properties/min_matched_read_pairs'
      high_cph:
        $ref: '#/$defs/high_cph'
      bismark:
        type: object
        additionalProperties: false
        properties:
          local_alignment:
            $ref: '#/$defs/bismark/properties/local_alignment'
          non_conversion_percentage_cutoff:
            $ref: '#/$defs/bismark/properties/non_conversion_percentage_cutoff'
          non_conversion_minimum_count:
            $ref: '#/$defs/bismark/properties/non_conversion_minimum_count'
  common:
    type: object
    additionalProperties: false
    required:
    - demux
    - high_cph
    - bismark
    - biscuit
    properties:
      demux:
        $ref: '#/$defs/demux'
        required:
        - min_matched_read_pairs
        - dna_w_spacer_len
        - plate_rescue
      high_cph:
        $ref: '#/$defs/high_cph'
        required:
        - excluded_contigs
      bismark:
        $ref: '#/$defs/bismark'
        required:
        - library_type
        - local_alignment
        - non_conversion_percentage_cutoff
        - non_conversion_minimum_count
      biscuit:
        $ref: '#/$defs/biscuit'
        required:
        - library_type
        - high_cph_retention_threshold
        - generate_snp
$defs:
  plate_protocol:
    type: object
    additionalProperties: false
    required:
    - methylation_backend
    properties:
      methylation_backend:
        description: "Methylation backend for this protocol."
        type: string
        enum:
        - biscuit
        - bismark
      demux:
        $ref: '#/$defs/demux'
      high_cph:
        $ref: '#/$defs/high_cph'
      bismark:
        $ref: '#/$defs/bismark'
      biscuit:
        $ref: '#/$defs/biscuit'
  demux:
    description: "Rust demultiplexer settings (demux_rs). Omitted settings use built-in defaults."
    type: object
    additionalProperties: false
    properties:
      min_matched_read_pairs:
        description: "Minimum matched read pairs per cell barcode. Cells below the threshold are excluded from the results."
        type: integer
        minimum: 0
        maximum: 18446744073709551615
      plate_rescue:
        description: "Supplement only complete, same-well plate layout ties."
        type: string
        enum: ['off', paired, balanced]
      dna_w_spacer_len:
        description: "Number of W spacer bases between the DNA barcode and ME motif. Match the library preparation."
        type: integer
        minimum: 0
        maximum: 20
  high_cph:
    description: "High-CpH and nonconversion settings for Cabernet and Droplet, where reporting and filtering are always enabled. TAPS has no such filter. Omitted settings use built-in defaults."
    type: object
    additionalProperties: false
    properties:
      excluded_contigs:
        description: "Names of control and mitochondrial contigs excluded from conversion assessment."
        type: array
        minItems: 0
        uniqueItems: true
        items:
          type: string
          pattern: ^[^,\s]+$
  biscuit:
    description: "Settings for the BISCUIT methylation backend."
    type: object
    additionalProperties: false
    properties:
      library_type:
        description: "BISCUIT library directionality, which determines permitted strand models."
        type: string
        enum:
        - directional
        - non_directional
      high_cph_retention_threshold:
        description: "Remove the whole pair by QNAME if an eligible alignment has CpH retention strictly above this threshold."
        type: number
        minimum: 0
        maximum: 1
      generate_snp:
        description: "Publish SNPs with BISCUIT. The same protocol must set this to false when using Bismark."
        type: boolean
  bismark:
    description: "Settings for the Bismark methylation backend."
    type: object
    additionalProperties: false
    properties:
      library_type:
        description: "Bismark library directionality, which determines the bisulfite strands searched."
        type: string
        enum:
        - directional
        - non_directional
        - pbat
      local_alignment:
        description: "False selects combined-index end-to-end alignment by default. True selects native CT/GA indexes with --local. The two modes are mutually exclusive."
        type: boolean
      non_conversion_percentage_cutoff:
        description: "Remove the whole pair if either mate reaches this non-CG retention percentage and meets minimum_count. Lower values are stricter."
        type: integer
        minimum: 0
        maximum: 100
      non_conversion_minimum_count:
        description: "Minimum informative non-CG cytosines required to apply the percentage threshold."
        type: integer
        minimum: 1
        maximum: 9223372036854775807
"""


CONFIG_TEMPLATE_YAML = """schema_version: 3

species: hg38                    # Doctor builds the standard hg38 and mm10 references.

references:
  hg38: resources/hg38_reference/hg38.primary.lambda.puc19.fa  # Primary genome plus lambda and pUC19, relative to the pipeline root.
  mm10: resources/mm10_reference/mm10.primary.lambda.puc19.fa  # Primary genome plus lambda and pUC19. Absolute paths also work.

analysis:
  protocol: cabernet              # cabernet, taps, DD-MET3, or DD-MET5. The manifest can link a raw RNA library with rna_sample.
  cpg_coordinate_base: 1         # CpG positions and SingleCpG features default to 1-based. Set 0 for 0-based output. Native BED, VCF, and BAM coordinates retain their own conventions.

runtime:
  local_executor_cores: 32        # CPU budget for local execution (snakemake --cores), which affects throughput.
  latency_wait_seconds: 120       # Seconds to wait for outputs to appear on the filesystem (snakemake --latency-wait).

retention:
  keep_final_bam: null           # Null uses the protocol default of true for TAPS and false for the others. True or false overrides it.

slurm:
  jobs: 60                        # Global Slurm job cap including Droplet calling, demux blocks, and per-cell jobs.
  controller_cores: 2             # CPU cores for the local Snakemake controller (--local-cores).
  account: null                  # Specify an accounting account only when the cluster requires it.
  partition: null                 # Default job partition. Null uses the cluster default.
  qos: huge                       # Default job QoS. Null uses the cluster default.

common:
  demux:
    plate_rescue: balanced       # Plate only. paired requires an R2 junction; off keeps unique native calls.
    min_matched_read_pairs: 10   # Minimum matched read pairs per cell barcode. Use 0 to disable the cutoff.
    dna_w_spacer_len: 0          # Number of W spacer bases between the DNA barcode and ME motif. Match the library preparation.
  high_cph:
    excluded_contigs: [pUC19, lambda, chrM]  # Contigs excluded from the high-CpH filter. Match reference names. This filter applies to Cabernet and Droplet.
  bismark:
    library_type: non_directional   # directional / non_directional / pbat
    local_alignment: false          # False uses the default combined-index end-to-end mode. True uses native CT/GA indexes with --local.
    non_conversion_percentage_cutoff: 70    # Remove a pair if either mate reaches the non-CG retention threshold and meets minimum_count. Lower values are stricter.
    non_conversion_minimum_count: 5         # Require this many informative non-CG cytosines before applying the percentage threshold to avoid spurious filtering of short CpH spans.
  biscuit:
    library_type: non_directional   # directional / non_directional
    high_cph_retention_threshold: 0.7   # Remove the pair if any eligible alignment has CpH retention strictly above the threshold.
    generate_snp: false             # With BISCUIT, true publishes snps.bed.gz. TAPS publishes VCF by default independently of this option.

cabernet:
  methylation_backend: bismark  # Choose biscuit or bismark. Override leaves from common here for protocol-specific settings.

taps: {}

DD-MET3: {}
DD-MET5: {}
"""


SUPPORTED_BISMARK_LIBRARY_TYPES = ("directional", "non_directional", "pbat")


SUPPORTED_BISCUIT_LIBRARY_TYPES = ("directional", "non_directional")


CONFIG_SECTION_DEFAULTS: dict[str, dict[str, object]] = {
    "analysis": {
        "cpg_coordinate_base": 1,
    },
    "runtime": {
        "local_executor_cores": 32,
        "latency_wait_seconds": 120,
    },
    "slurm": {
        "jobs": 60,
        "controller_cores": 2,
        "account": None,
        "partition": None,
        "qos": "huge",
    },
    "retention": {
        "keep_final_bam": None,
    },
    "common": {
        "demux": {
            "min_matched_read_pairs": 10,
            "dna_w_spacer_len": 0,
            "plate_rescue": "balanced",
        },
        "high_cph": {
            "excluded_contigs": ["pUC19", "lambda", "chrM"],
        },
        "bismark": {
            "library_type": "non_directional",
            "local_alignment": False,
            "non_conversion_percentage_cutoff": 70,
            "non_conversion_minimum_count": 5,
        },
        "biscuit": {
            "library_type": "non_directional",
            "high_cph_retention_threshold": 0.7,
            "generate_snp": False,
        },
    },
    "cabernet": {
        "methylation_backend": "bismark",
    },
    "taps": {},
    "DD-MET3": {},
    "DD-MET5": {},
}


_DD_FIXED_CONFIG = {
    "methylation_backend": "bismark",
    "demux": {"dna_w_spacer_len": 0, "plate_rescue": "off"},
    "bismark": {"library_type": "non_directional"},
}
_PROTOCOL_FIXED_CONFIG = {
    "taps": {"methylation_backend": "rastair"},
    **dict.fromkeys(DD_PROTOCOLS, _DD_FIXED_CONFIG),
}


def apply_config_defaults(config: dict[str, object]) -> dict[str, object]:
    """Fill missing shared and protocol settings recursively, retaining explicit values and isolating mutable defaults for each section."""
    def merge(current, defaults, path):
        if not isinstance(current, dict):
            raise ValueError(f"config section {path!r} must be a mapping")
        for key, value in defaults.items():
            if key not in current:
                current[key] = copy.deepcopy(value)
            elif isinstance(value, dict):
                # YAML anchors can share mappings across sections. Fill defaults exclusively at the current path
                # so another protocol receives only its own permitted settings.
                current[key] = copy.deepcopy(current[key])
                merge(current[key], value, f"{path}.{key}" if path else key)
    merge(config, CONFIG_SECTION_DEFAULTS, "")
    # The template uses null to select a protocol default. Execution and delivery use the resolved Boolean.
    if config["retention"]["keep_final_bam"] is None:
        config["retention"]["keep_final_bam"] = config["analysis"].get("protocol") == "taps"
    for protocol in ("cabernet", "taps", *DD_PROTOCOLS):
        for key, value in config[protocol].items():
            if key in ("demux", "high_cph", "bismark", "biscuit") and not isinstance(value, dict):
                raise ValueError(f"config section {protocol}.{key!s} must be a mapping")
    return config


def get_protocol_config(config: Mapping[str, Any]) -> dict[str, Any]:
    """Merge shared settings and protocol overrides, add fixed protocol values, and return a separate deep copy."""
    analysis = config.get("analysis")
    if not isinstance(analysis, Mapping):
        raise ValueError("analysis must be a mapping")
    protocol = analysis.get("protocol")
    if protocol not in ("cabernet", "taps", *DD_PROTOCOLS):
        raise ValueError(f"Unsupported protocol: {protocol!r}")
    module = config.get(protocol)
    if not isinstance(module, dict) or not isinstance(config.get("common"), dict):
        raise ValueError("common and selected protocol must be mappings")
    groups = ("demux",) if protocol == "taps" else ("demux", "high_cph", "bismark")
    if protocol in ("cabernet",):
        groups += ("biscuit",)
    effective = {key: copy.deepcopy(value) for key, value in config["common"].items() if key in groups}
    for values in (module, _PROTOCOL_FIXED_CONFIG.get(protocol, {})):
        for key, value in values.items():
            if isinstance(value, dict):
                effective.setdefault(key, {}).update(copy.deepcopy(value))
            else:
                effective[key] = copy.deepcopy(value)
    return effective


def finalize_project_config(config: Mapping[str, object]) -> dict[str, object]:
    """Load project configuration through one path that applies defaults and validates schema and cross-field rules."""
    import yaml
    from jsonschema import validate as validate_jsonschema

    if "droplet" in config or (isinstance(config.get("analysis"), Mapping) and config["analysis"].get("protocol") == "droplet"):
        raise ValueError("Update analysis.protocol and the droplet section in config.yaml to DD-MET5 or DD-MET3; update sample_manifest.tsv protocol to match")
    merged = apply_config_defaults(copy.deepcopy(dict(config)))
    schema = yaml.safe_load(CONFIG_SCHEMA_YAML)
    validate_jsonschema(instance=merged, schema=schema)
    validate_config_semantics(merged)
    return merged


def load_project_config(path: Path | str) -> dict[str, object]:
    """Read the project YAML and finalize it through the shared configuration loader."""
    return _parse_project_config(Path(path).read_text(encoding="utf-8"), path=path)


def _parse_project_config(text: str, *, path: Path | str) -> dict[str, object]:
    """Parse one observed configuration payload for normal loading and snapshot creation."""
    import yaml

    class UniqueKeyLoader(yaml.SafeLoader):
        def __init__(self, stream):
            super().__init__(stream)
            self.checked_mappings = set()

        def flatten_mapping(self, node):
            # Validate merge sources before flattening, which may otherwise bypass construct_mapping.
            # YAML anchors reuse nodes. Inherited or explicitly overridden fields after flattening can be valid even with strict duplicate-key checks.
            if node in self.checked_mappings:
                return super().flatten_mapping(node)
            self.checked_mappings.add(node)
            seen = set()
            for key_node, _ in node.value:
                if key_node.tag == "tag:yaml.org,2002:merge":
                    key = "<<"
                else:
                    key = self.construct_object(key_node)
                try:
                    duplicate = key in seen
                    seen.add(key)
                except TypeError as exc:
                    raise ValueError(f"Invalid config mapping key: {path}:{key_node.start_mark.line + 1}") from exc
                if duplicate:
                    raise ValueError(f"Duplicate config key {key!r}: {path}:{key_node.start_mark.line + 1}")
            return super().flatten_mapping(node)

    config = yaml.load(text, Loader=UniqueKeyLoader) or {}
    if not isinstance(config, dict):
        raise ValueError(f"project config root must be a mapping: {path}")
    return finalize_project_config(config)


def get_backend(config: dict[str, Any]) -> str:
    """Return the selected backend and reject unsupported feature combinations."""
    analysis = config.get("analysis")
    if not isinstance(analysis, dict):
        raise ValueError("analysis must be a mapping")
    module = get_protocol_config(config)
    name = str(module.get("methylation_backend", "")).strip().lower()
    if name not in ("biscuit", "bismark", "rastair"):
        raise ValueError(
            f"Unsupported methylation backend {name!r}; choose biscuit, bismark or rastair"
        )
    if (analysis.get("protocol") == "taps") != (name == "rastair"):
        raise ValueError("protocol taps requires rastair; Cabernet requires biscuit or bismark")
    biscuit = module.get("biscuit") or {}
    if bool(biscuit.get("generate_snp")) and name != "biscuit":
        raise ValueError(
            "biscuit.generate_snp=true is currently supported only by the Biscuit backend"
        )
    return name


@dataclass(frozen=True)
class BismarkAlignment:
    """Describe alignment arguments and parallel instances for the selected mode. Rules use only the settings they need."""

    local_alignment: bool
    library_flag: str
    instances: int

    @property
    def local_flag(self) -> str:
        return "--local" if self.local_alignment else ""

    @property
    def index_flag(self) -> str:
        return "" if self.local_alignment else "--combined_index"

    @property
    def score_min(self) -> str:
        return "G,20,8" if self.local_alignment else "L,0,-0.2"


def resolve_bismark_alignment(config: Mapping[str, object]) -> BismarkAlignment:
    """Derive library flags, the alignment mode, and Bowtie2 instance counts from configuration alone."""
    bismark = get_protocol_config(config).get("bismark")
    if not isinstance(bismark, Mapping):
        raise ValueError("bismark must be a mapping")
    value = str(bismark.get("library_type", "")).strip().lower()
    if value not in SUPPORTED_BISMARK_LIBRARY_TYPES:
        raise ValueError(
            "bismark.library_type must be directional, non_directional, or pbat"
        )
    local = bool(bismark.get("local_alignment", False))
    return BismarkAlignment(
        local_alignment=local,
        library_flag={"directional": "", "non_directional": "--non_directional", "pbat": "--pbat"}[value],
        instances=(4 if value == "non_directional" else 2) if local else 1,
    )


def cutadapt_adapter_specs(protocol: str) -> tuple[str, str]:
    """Return both adapter sequences and the minimum overlap for the configured protocol."""
    if get_protocol(protocol).name in DD_PROTOCOLS:
        return "N{9}CTGTCTCTTATACACATCT;min_overlap=12", "N{9}CTRTCTCTTATACACATCT;min_overlap=12"
    return "CTGTCTCTTATACACATCT;min_overlap=3", "N{9}CTGTCTCTTATACACATCT;min_overlap=12"


def biscuit_alignment_args(config: Mapping[str, object]) -> tuple[str, ...]:
    """Keep full reads in segment alignments for native cytosine counting and specify library directionality."""
    biscuit = get_protocol_config(config).get("biscuit")
    if not isinstance(biscuit, Mapping):
        raise ValueError("biscuit must be a mapping")
    value = str(biscuit.get("library_type", "")).strip().lower()
    if value not in SUPPORTED_BISCUIT_LIBRARY_TYPES:
        raise ValueError("biscuit.library_type must be directional or non_directional")
    return ("-Y", "-b", "1" if value == "directional" else "0")


def validate_config_semantics(config: Mapping[str, object]) -> None:
    """Validate semantic relationships that JSON Schema cannot express."""
    cpg_representation(config["analysis"]["cpg_coordinate_base"])
    # JSON Schema can match $ before a trailing newline. Validate identities so downstream stripping cannot change their value.
    identifiers = [("species", config["species"])]
    identifiers.extend(("references key", name) for name in config["references"])
    for field, name in identifiers:
        if re.fullmatch(r"[A-Za-z0-9_.-]+", name) is None:
            raise ValueError(f"{field} must contain only ASCII letters, digits, dot, underscore or hyphen: {name!r}")
    for species, path in config["references"].items():
        if "\x00" in path:
            raise ValueError(f"references.{species} must not contain NUL")
    for section in ("common", "cabernet", *DD_PROTOCOLS):
        for name in config[section].get("high_cph", {}).get("excluded_contigs", ()):
            if re.fullmatch(r"[^,\s]+", name) is None or "\x00" in name:
                raise ValueError(f"{section}.high_cph.excluded_contigs must contain literal names without whitespace, comma or NUL: {name!r}")
    backend = get_backend(dict(config))
    slurm = config["slurm"]
    # Reject NUL bytes before exporting to Bash, where truncation could select another account or QoS.
    for field in ("account", "partition", "qos"):
        value = slurm[field]
        if value is not None and (not value.strip() or any(ord(char) < 32 or ord(char) == 127 for char in value)):
            raise ValueError(f"slurm.{field} must be a non-blank string without control characters or null")

    for section in ("common", "cabernet",):
        biscuit = config[section].get("biscuit", {})
        if "high_cph_retention_threshold" not in biscuit:
            continue
        value = biscuit["high_cph_retention_threshold"]
        if (isinstance(value, bool) or not isinstance(value, (int, float))
                or not math.isfinite(float(value)) or not 0 <= value <= 1):
            raise ValueError(f"{section}.biscuit.high_cph_retention_threshold must be a finite number within [0, 1]")
    if backend == "biscuit":
        biscuit_alignment_args(config)
    elif backend == "bismark":
        resolve_bismark_alignment(config)


@dataclass(frozen=True)
class ProtocolPolicy:
    name: str
    demux_mode: str
    high_cph_role: str


    @property
    def raw_input_columns(self) -> tuple[str, ...]:
        """Return the manifest fields that identify FASTQ inputs for this project. External RNA links serve downstream associations."""
        return ("dna_raw_sample",)


@dataclass(frozen=True)
class RawRoutePolicy:
    route_id: str
    protocol: str
    demux_mode: str
    downstream_dna: bool
    high_cph_role: str


_PROTOCOLS = {
    **{name: ProtocolPolicy(name=name, demux_mode="dna-only-" + name.lower(), high_cph_role="cdna_contamination")
       for name in DD_PROTOCOLS},
    "taps": ProtocolPolicy(
        name="taps", demux_mode="dna-only-taps",
        high_cph_role="not_applicable",
    ),
    "cabernet": ProtocolPolicy(
        name="cabernet", demux_mode="dna-only",
        high_cph_role="cdna_contamination",
    ),
}


def _raw_route(
    route_id: str,
    protocol: str,
    downstream_dna: bool,
) -> RawRoutePolicy:
    policy = _PROTOCOLS[protocol]
    return RawRoutePolicy(
        route_id=route_id,
        protocol=protocol,
        downstream_dna=downstream_dna,
        demux_mode=policy.demux_mode,
        high_cph_role=policy.high_cph_role,
    )


_RAW_ROUTES = {
    **{name.lower() + "_dna": _raw_route(name.lower() + "_dna", name, True) for name in DD_PROTOCOLS},
    "taps_dna_nucleus": _raw_route("taps_dna_nucleus", "taps", True),
    "cabernet_dna_nucleus": _raw_route("cabernet_dna_nucleus", "cabernet", True),
}


def _canonical_protocol_name(name: str) -> str:
    protocol = str(name or "").strip()
    if protocol not in DD_PROTOCOLS:
        protocol = protocol.lower()
    if protocol not in _PROTOCOLS:
        raise ValueError(
            f"Unsupported pipeline protocol={protocol!r}; expected one of: "
            + ", ".join(sorted(_PROTOCOLS))
        )
    return protocol


def get_protocol_policy(config: Mapping[str, object]) -> ProtocolPolicy:
    protocol = _canonical_protocol_name(str(config["analysis"]["protocol"]))
    return _PROTOCOLS[protocol]


def get_protocol(name: str) -> ProtocolPolicy:
    return _PROTOCOLS[_canonical_protocol_name(name)]


def default_dna_route(protocol: str) -> str:
    """Return the single downstream DNA raw-sample route for the protocol."""
    return next(r.route_id for r in _RAW_ROUTES.values() if r.protocol == _canonical_protocol_name(protocol) and r.downstream_dna)


def canonical_raw_route_id(route_name: str) -> str:
    return str(route_name or "").strip().lower()


def get_raw_route(route_name: str, protocol_name: str) -> RawRoutePolicy:
    protocol = _canonical_protocol_name(protocol_name)
    route_id = canonical_raw_route_id(route_name)
    route = _RAW_ROUTES.get(route_id)
    if route is None or route.protocol != protocol:
        valid = sorted(r.route_id for r in _RAW_ROUTES.values() if r.protocol == protocol)
        raise ValueError(
            f"Unsupported raw-sample route={route_name!r} for protocol={protocol!r}; "
            f"expected one of: {', '.join(valid)}"
        )
    return route


_EXPORTED_SCALARS = {
    "CFG_LOCAL_CORES": "runtime.local_executor_cores",
    "CFG_LATENCY_WAIT": "runtime.latency_wait_seconds",
    "CFG_PROTOCOL": "analysis.protocol",
    "CFG_SPECIES": "species",
    "CFG_SLURM_JOBS": "slurm.jobs",
    "CFG_SLURM_CONTROLLER_CORES": "slurm.controller_cores",
    "CFG_SLURM_ACCOUNT": "slurm.account",
    "CFG_SLURM_PARTITION": "slurm.partition",
    "CFG_SLURM_QOS": "slurm.qos",
}


def export_config_scalars(config: Mapping[str, object]) -> dict[str, str]:
    """Export configuration scalars for platform selection. Render None as an empty string and Booleans as true or false."""
    rendered: dict[str, str] = {"CFG_METHYLATION_BACKEND": get_backend(dict(config))}
    for var, dotted in _EXPORTED_SCALARS.items():
        value: object = config
        for key in dotted.split("."):
            if not isinstance(value, Mapping) or key not in value:
                raise ValueError(f"required config field is missing: {dotted}")
            value = value[key]
        if value is None:
            rendered[var] = ""
        elif isinstance(value, bool):
            rendered[var] = "true" if value else "false"
        elif isinstance(value, float):
            # All numeric leaves exported here are integers. Keep the schema semantics of integral values such as 2.0,
            # and normalize valid CLI literals without truncating 2.5 or altering configuration and sealed inputs.
            if not math.isfinite(value) or not value.is_integer():
                raise ValueError(f"config field must be an integer: {dotted}")
            rendered[var] = str(int(value))
        elif isinstance(value, (str, int)):
            rendered[var] = str(value)
        else:
            raise ValueError(f"config field must be a scalar: {dotted}")
    # The default-resources option evaluates expressions and expands environment variables. Preserve literal site names.
    for field in ("ACCOUNT", "PARTITION"):
        value = rendered[f"CFG_SLURM_{field}"]
        rendered[f"CFG_SLURM_{field}_LITERAL"] = json.dumps(value, ensure_ascii=True).replace("$", r"\u0024")
    return rendered


CPG_REPRESENTATIONS = {
    0: "snapatac2_import_values_0based_v1",
    1: "cpg_four_column_1based_v1",
}


def cpg_representation(coordinate_base: int) -> str:
    """Return the four-column CpG representation for an integer coordinate base of 0 or 1."""
    if type(coordinate_base) is not int or coordinate_base not in CPG_REPRESENTATIONS:
        raise ValueError("cpg_coordinate_base must be integer 0 or 1")
    return CPG_REPRESENTATIONS[coordinate_base]


PUBLIC_RESULT_DIR_NAMES: tuple[str, ...] = ("CpG", "QC_Results", "SNP")


@dataclass(frozen=True)
class CellOutputPaths:
    """Resolve one cell's intermediate files and public paths under the selected results root."""

    intermediate_dir: Path
    result_root: Path
    sample_id: str
    backend: str

    @property
    def backend_dir(self) -> Path:
        return self.intermediate_dir / self.backend

    @property
    def cpg(self) -> Path:
        """Published four-column CpG input. Positions follow analysis.cpg_coordinate_base."""
        return self.result_root / "CpG" / f"{self.sample_id}.cpg.tsv.zst"

    @property
    def snp(self) -> Path:
        suffix = "vcf.gz" if self.backend == "rastair" else "bed.gz"
        return self.result_root / "SNP" / f"{self.sample_id}.snps.{suffix}"

    @property
    def snp_index(self) -> Path:
        return Path(f"{self.snp}.tbi")

    @property
    def public_result_files(self) -> dict[str, tuple[Path, ...]]:
        """List main and companion paths by final-manifest field. Route settings determine which files are enabled."""
        return {"cpg_path": (self.cpg,), "snp_path": (self.snp, self.snp_index)}

    @property
    def marked_bam(self) -> Path:
        """TAPS retains every record in the coordinate-sorted BAM and marks duplicates."""
        return self.backend_dir / f"{self.sample_id}.marked.bam"

    @property
    def marked_bam_index(self) -> Path:
        return Path(f"{self.marked_bam}.bai")

    @property
    def rastair_qc(self) -> Path:
        return self.backend_dir / f"{self.sample_id}.rastair_qc.json"

    @property
    def dna_bam(self) -> Path:
        """Temporary BISCUIT DNA BAM after high-CpH filtering, used for pileup."""
        return self.backend_dir / f"{self.sample_id}.dna.bam"

    @property
    def dna_bam_index(self) -> Path:
        return Path(f"{self.dna_bam}.bai")

    @property
    def retained_bam_files(self) -> tuple[Path, ...]:
        """Return the BAM files and indexes produced by the current backend that keep_final_bam retains."""
        if self.backend == "rastair":
            return self.marked_bam, self.marked_bam_index
        if self.backend == "biscuit":
            return self.dna_bam, self.dna_bam_index
        return (self.processed_bam,)


    @property
    def post_alignment_bam(self) -> Path:
        return self.backend_dir / f"{self.sample_id}.post_alignment.bam"

    @property
    def post_alignment_bam_index(self) -> Path:
        return Path(f"{self.post_alignment_bam}.bai")


    @property
    def high_cph_summary(self) -> Path:
        suffix = (
            "bsconv_filter_summary.json"
            if self.backend == "biscuit"
            else "nonconversion_filter_summary.json"
        )
        return self.backend_dir / f"{self.sample_id}.{suffix}"

    @property
    def high_cph_multiqc(self) -> Path:
        suffix = (
            "bsconv_filter_mqc.json"
            if self.backend == "biscuit"
            else "nonconversion_filter_mqc.json"
        )
        return self.intermediate_dir / "multiqc" / self.backend / f"{self.sample_id}.{suffix}"

    @property
    def cutadapt_json(self) -> Path:
        return self.intermediate_dir / "cutadapt" / f"{self.sample_id}.cutadapt.json"

    @property
    def dupsifter_multiqc(self) -> Path:
        return self.intermediate_dir / "biscuit" / f"{self.sample_id}.dupsifter_mqc.json"


    @property
    def processed_bam(self) -> Path:
        return self.backend_dir / f"{self.sample_id}.processed.bam"


    @property
    def biscuit_qc_dir(self) -> Path:
        return self.intermediate_dir / "biscuit" / "qc" / self.sample_id

    def biscuit_qc_source(self, suffix: str) -> Path:
        return self.biscuit_qc_dir / f"{self.sample_id}_{suffix}"

    def biscuit_qc_sources(self, suffixes: Iterable[str]) -> tuple[Path, ...]:
        return tuple(self.biscuit_qc_source(suffix) for suffix in suffixes)

    @property
    def bismark_dir(self) -> Path:
        return self.intermediate_dir / "bismark" / self.sample_id

    @property
    def bismark_align_report(self) -> Path:
        return self.bismark_dir / f"{self.sample_id}_PE_report.txt"

    @property
    def bismark_dedup_report(self) -> Path:
        return self.bismark_dir / f"{self.sample_id}.deduplication_report.txt"

    @property
    def droplet_umi_qc(self) -> Path:
        return self.bismark_dir / (self.sample_id + DD_CONSENSUS_QC_SUFFIX)

    @property
    def droplet_umi_cov(self) -> Path:
        return self.bismark_dir / f"{self.sample_id}.umi.cov.gz"

    @property
    def bismark_extract_report(self) -> Path:
        return self.bismark_dir / f"{self.sample_id}_splitting_report.txt"

    @property
    def bismark_mbias(self) -> Path:
        return self.bismark_dir / f"{self.sample_id}.M-bias.txt"

    @property
    def bismark_cov(self) -> Path:
        return self.bismark_dir / f"{self.sample_id}.bismark.cov.gz"


@dataclass(frozen=True)
class ProjectLayout:
    """Resolve output paths independently of live workflow state."""

    intermediate_dir: Path
    result_root: Path
    backend: str

    def __init__(
        self,
        intermediate_dir: str | Path,
        result_root: str | Path,
        backend: str,
    ) -> None:
        if backend not in {"biscuit", "bismark", "rastair"}:
            raise ValueError(f"Unsupported methylation backend: {backend!r}")
        object.__setattr__(self, "intermediate_dir", Path(intermediate_dir))
        object.__setattr__(self, "result_root", Path(result_root))
        object.__setattr__(self, "backend", backend)

    def cell(self, sample_id: str) -> CellOutputPaths:
        return CellOutputPaths(
            self.intermediate_dir,
            self.result_root,
            str(sample_id),
            self.backend,
        )


MULTIQC_BISCUIT_SOURCE_SUFFIXES = (
    "strand_table.txt",
    "totalReadConversionRate.txt",
    "CpGRetentionByReadPos.txt",
    "mapq_table.txt",
    "totalBaseConversionRate.txt",
    "CpHRetentionByReadPos.txt",
    "isize_table.txt",
    "dup_report.txt",
)


@dataclass(frozen=True)
class CellArtifacts:
    """List artifacts by their role. CellOutputPaths supplies paths, and durable summaries allow regeneration of display files."""

    metrics: Mapping[str, Path]
    deliverables: tuple[Path, ...]
    final_qc: tuple[Path, ...]
    multiqc: tuple[Path, ...]
    retained_bams: tuple[Path, ...]
    high_cph_display: Path | None

    @property
    def final_inputs(self) -> tuple[Path, ...]:
        """List scientific outputs, durable QC files, and retained BAMs needed for summarization. Temporary display files serve other consumers."""
        return tuple(dict.fromkeys((*self.deliverables, *self.final_qc)))

    def multiqc_sources(self) -> tuple[Path, ...]:
        """Rebuild discarded display JSON from retained summaries without rerunning BAM rules."""
        display = self.high_cph_display
        if display is not None and not display.is_file():
            return tuple(self.metrics["high_cph_summary"] if source == display else source
                         for source in self.multiqc)
        return self.multiqc


def cell_artifacts(
    paths: CellOutputPaths, protocol: str, *, generate_snp: bool, keep_final_bam: bool,
) -> CellArtifacts:
    """Return one per-cell artifact list for the DAG, final manifest, and MultiQC while preserving stage completion boundaries."""
    policy = get_protocol(protocol)
    metrics = {"cutadapt_json": paths.cutadapt_json}
    public_files = paths.public_result_files
    deliverables = list(public_files["cpg_path"])
    final_qc = [paths.cutadapt_json]
    multiqc = [paths.cutadapt_json]
    retained = paths.retained_bam_files if keep_final_bam else ()
    final_qc.extend(retained)
    if generate_snp:
        deliverables.extend(public_files["snp_path"])
    if paths.backend == "rastair":
        metrics["rastair_qc"] = paths.rastair_qc
        final_qc.append(paths.rastair_qc)
    else:
        metrics["high_cph_summary"] = paths.high_cph_summary
        final_qc.append(paths.high_cph_summary)
        high_cph_source = paths.high_cph_multiqc
        if paths.backend == "biscuit":
            metrics.update(dupsifter_multiqc=paths.dupsifter_multiqc,
                           mapq_table=paths.biscuit_qc_source("mapq_table.txt"),
                           cph_table=paths.biscuit_qc_source("CpHRetentionByReadPos.txt"))
            final_qc.extend((metrics["dupsifter_multiqc"], metrics["cph_table"]))
            multiqc.extend((metrics["dupsifter_multiqc"], high_cph_source,
                            *paths.biscuit_qc_sources(MULTIQC_BISCUIT_SOURCE_SUFFIXES)))
        else:
            metrics.update(bismark_align_report=paths.bismark_align_report,
                           bismark_extract_report=paths.droplet_umi_qc if policy.name in DD_PROTOCOLS else paths.bismark_extract_report,
                           bismark_dedup_report=paths.droplet_umi_qc if policy.name in DD_PROTOCOLS else paths.bismark_dedup_report)
            reports = [metrics["bismark_align_report"], metrics["bismark_extract_report"], paths.bismark_mbias]
            final_qc.extend(reports)
            multiqc.extend((*reports, high_cph_source))
            if policy.name not in DD_PROTOCOLS:
                final_qc.append(metrics["bismark_dedup_report"])
                multiqc.append(metrics["bismark_dedup_report"])
    return CellArtifacts(MappingProxyType(metrics), tuple(deliverables), tuple(final_qc),
                         tuple(multiqc), retained,
                         paths.high_cph_multiqc if paths.backend != "rastair" else None)


class DemuxRow(TypedDict):
    demux_sample: str
    project_sample_id: str
    raw_sample: str
    pipeline_mode: str
    route_id: str
    demux_mode: str
    downstream_dna: str
    demux_report_schema_version: str
    demux_build_version: str
    demux_source_revision: str
    retention_policy: str
    retention_threshold: str
    high_cph_role: str
    plate_id: str
    cell_order: str
    dna_barcode: str
    dna_reads: str
    input_fastq_pairs: str
    input_read_pairs: str
    usable_read_pairs: str
    matched_reads: str
    unmatched_reads: str
    ambiguous_reads: str
    short_reads: str
    unassigned_rate: str
    dna_r1: str
    dna_r2: str
    dna_status: str


class ProjectSampleRow(TypedDict):
    sample_id: str
    dna_raw_sample: str
    rna_sample: str
    species: str
    protocol: str
    notes: str


class CellIdentityRow(ProjectSampleRow):
    project_sample_id: str
    plate_id: str
    cell_order: str
    dna_barcode: str


class BarcodeRow(TypedDict):
    dna_barcode: str
    plate_id: str
    cell_order: str


class FileIdentity(TypedDict):
    path: str
    size_bytes: int
    sha256: str


class DemuxCompletion(TypedDict, total=False):
    schema_version: int
    status: str
    generation_id: str
    run_id: str
    project_sample_id: str
    cell_count: int
    cell_ids_sha256: str
    manifest: FileIdentity
    report: FileIdentity
    ambiguities: FileIdentity
    multiqc: FileIdentity
    initial_cell_manifest: FileIdentity
    dna_dir: str
    _manifest_path: str
    _cell_manifest_path: str
    _rows: list[DemuxRow]


@dataclass(frozen=True)
class DemuxIndex:
    """Run and cell indexes and an ordered pass list from one completion check. Checkpoint callers manage caching."""

    state_dir: Path
    run_ids: tuple[str, ...]
    by_cell: Mapping[str, tuple[Path, DemuxRow]]
    passing_cells: tuple[str, ...]


class FastqPairFiles(TypedDict):
    r1: list[str]
    r2: list[str]


class MappedDemuxRun(FastqPairFiles):
    raw_sample: str
    sample_id: str
    route_id: str


DiscoveredSamples = dict[str, FastqPairFiles]


MappedDemuxRuns = dict[str, MappedDemuxRun]


def file_identity(path: str | Path) -> FileIdentity:
    source = Path(path).resolve()
    if not source.is_file():
        raise FileNotFoundError(f"Committed demux file is missing: {source}")
    return {
        "path": str(source),
        "size_bytes": source.stat().st_size,
        "sha256": sha256_file(source),
    }


FILTER_SUMMARY_SCHEMA_VERSION = 3


FILTER_SUMMARY_FIELDS = frozenset(
    {
        "schema_version",
        "backend",
        "sample",
        "metric_unit",
        "candidate_read_pairs",
        "flagged_read_pairs",
        "high_cph_fraction",
        "excluded_read_pairs",
        "final_retained_pairs",
        "threshold",
        "minimum_count",
        "filter_applied",
        "protocol",
        "high_cph_role",
    }
)


# Configuration and contracts for reference inputs

MANAGED_SPECIES = frozenset({"hg38", "mm10"})


_PRIMARY_CONTIGS: Mapping[str, tuple[tuple[str, int], ...]] = {
    "hg38": (
        ("chr1", 248956422), ("chr2", 242193529), ("chr3", 198295559),
        ("chr4", 190214555), ("chr5", 181538259), ("chr6", 170805979),
        ("chr7", 159345973), ("chr8", 145138636), ("chr9", 138394717),
        ("chr10", 133797422), ("chr11", 135086622), ("chr12", 133275309),
        ("chr13", 114364328), ("chr14", 107043718), ("chr15", 101991189),
        ("chr16", 90338345), ("chr17", 83257441), ("chr18", 80373285),
        ("chr19", 58617616), ("chr20", 64444167), ("chr21", 46709983),
        ("chr22", 50818468), ("chrX", 156040895), ("chrY", 57227415),
        ("chrM", 16569),
    ),
    "mm10": (
        ("chr1", 195471971), ("chr2", 182113224), ("chr3", 160039680),
        ("chr4", 156508116), ("chr5", 151834684), ("chr6", 149736546),
        ("chr7", 145441459), ("chr8", 129401213), ("chr9", 124595110),
        ("chr10", 130694993), ("chr11", 122082543), ("chr12", 120129022),
        ("chr13", 120421639), ("chr14", 124902244), ("chr15", 104043685),
        ("chr16", 98207768), ("chr17", 94987271), ("chr18", 90702639),
        ("chr19", 61431566), ("chrX", 171031299), ("chrY", 91744698),
        ("chrM", 16299),
    ),
}


SPIKE_CONTIGS: Mapping[str, int] = {"lambda": 48502, "pUC19": 2686}

# SHA-256 values for the uppercase bases of INSDC J02459.1 and L09137.2.
_SPIKE_SEQUENCE_SHA256 = {
    "lambda": "36432a40f602258d19ae7c8152ddbc30390b559f2859c01d7047c77b048c71b3",
    "pUC19": "8a205af08518dae1b0045c7b098986dca18824ef654e75233603602ab89cad04",
}


def validated_spike_bases(name: str, fasta: Path, sequence: bytes) -> bytes:
    """Check bases against the fixed accession and return uppercase sequence for the standard reference."""
    bases = sequence.translate(None, b"\r\n").upper()
    if sha256_bytes(bases) != _SPIKE_SEQUENCE_SHA256[name]:
        raise ValueError(f"{name} FASTA sequence differs from the required accession: {fasta}")
    return bases


MANAGED_CONTIGS = {
    species: [*(primaries), *SPIKE_CONTIGS.items()]
    for species, primaries in _PRIMARY_CONTIGS.items()
}


def managed_alignment_contigs(species: str) -> list[tuple[str, int]]:
    """List primary and native auxiliary or decoy contigs for a fixed assembly. Downstream code defines its primary contigs separately."""
    path = CORE_ROOT / "reference" / f"{species}.alignment_contigs.json"
    records = [(name, int(length)) for name, length in json.loads(path.read_text())]
    return [*records, *SPIKE_CONTIGS.items()]


def primary_analysis_contigs(species: str, *, include_mitochondrial: bool = False) -> tuple[str, ...]:
    """Use the species-specific primary chromosomes for standard assemblies. User-maintained species follow the chr1–22/X/Y naming scope for QC."""
    contigs = _PRIMARY_CONTIGS.get(species, _PRIMARY_CONTIGS["hg38"])
    return tuple(name for name, _length in contigs
                 if include_mitochondrial or name != "chrM")


def read_fasta_index(path: Path) -> list[tuple[str, int, int, int, int]]:
    """Read a five-column faidx index, preserving literal contig names and file geometry."""
    records = []
    seen: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            name = fields[0]
            if (len(fields) != 5 or not name or re.search(r"[\x00\s]", name, re.ASCII)
                    or any(not field.isascii() or not field.isdecimal() for field in fields[1:])):
                raise ValueError(f"invalid reference FAI line {line_number}: {path}")
            if name in seen:
                raise ValueError(f"duplicate reference FAI contig {name!r}: {path}")
            length, offset, line_bases, line_width = map(int, fields[1:])
            if (not 0 < line_bases <= length < 2**63 or offset >= 2**63
                    or not line_bases <= line_width < 2**32):
                raise ValueError(f"invalid reference FAI geometry on line {line_number}: {path}")
            seen.add(name)
            records.append((name, length, offset, line_bases, line_width))
    if not records:
        raise ValueError(f"reference FAI contains no contigs: {path}")
    return records


def verify_fasta_layout(fasta: Path, records: Sequence[tuple[str, int, int, int, int]],
                        *, allow_compressed: bool = False, check_spikes: bool = False) -> None:
    """Check each sequence header, first line, and end against the FAI. Reuse a successful check for the same file state."""
    state = _reference_file_state(fasta)
    try:
        _verify_fasta_layout(fasta, tuple(records), state, allow_compressed, check_spikes)
    except EOFError as exc:
        raise ValueError(f"truncated compressed reference FASTA: {fasta}") from exc
    if _reference_file_state(fasta) != state:
        raise RuntimeError(f"reference changed while checking its index: {fasta}")


@lru_cache(maxsize=32)
def _verify_fasta_layout(fasta: Path, records: tuple, state: tuple, allow_compressed: bool, check_spikes: bool) -> None:
    with fasta.open("rb") as raw, ExitStack() as stack:
        compressed = allow_compressed and raw.peek(2)[:2] == b"\x1f\x8b"
        # A BGZF FAI reports decompressed byte offsets. Verify them in forward physical order without seeking against the index under validation.
        handle = stack.enter_context(gzip.GzipFile(fileobj=raw)) if compressed else raw

        def next_record():
            byte = handle.read(1)
            while byte in (b"\r", b"\n"):
                byte = handle.read(1)
            return byte

        for name, length, offset, bases, width in sorted(records, key=lambda row: row[2]):
            if next_record() != b">":
                raise ValueError(f"invalid FASTA/FAI record boundary for {name!r}: {fasta}")
            header = handle.readline().split(None, 1)
            if not header or header[0] != name.encode() or handle.tell() != offset:
                raise ValueError(f"invalid FASTA/FAI header or offset for {name!r}: {fasta}")
            last = offset + (length - 1) // bases * width + (length - 1) % bases
            if not compressed and last >= state[2]:
                raise ValueError(f"invalid FASTA/FAI length for {name!r}: {fasta}")
            if check_spikes and name in SPIKE_CONTIGS:
                if length != SPIKE_CONTIGS[name]:
                    raise ValueError(f"invalid {name} reference length: {fasta}")
                # Control sequences are short. Check each line and verify the digest in the same forward scan, including BGZF offsets.
                sequence = bytearray()
                remaining = length
                while remaining:
                    count = min(remaining, bases)
                    line = handle.readline(count + 2)
                    content = line.rstrip(b"\r\n")
                    ending = line[len(content):]
                    remaining -= count
                    if len(content) != count or ending not in (b"", b"\n", b"\r\n"):
                        raise ValueError(f"invalid FASTA/FAI line width for {name!r}: {fasta}")
                    if not ending:
                        if remaining or handle.peek(1) or (length == bases and width not in (bases, bases + 1)):
                            raise ValueError(f"invalid FASTA/FAI sequence end for {name!r}: {fasta}")
                    elif (remaining or length == bases) and width != bases + len(ending):
                        raise ValueError(f"invalid FASTA/FAI line width for {name!r}: {fasta}")
                    sequence.extend(content)
                validated_spike_bases(name, fasta, bytes(sequence))
                continue
            remaining = bases
            while remaining:
                part = handle.readline(min(remaining, 65536))
                if not part or b"\n" in part or b"\r" in part:
                    raise ValueError(f"invalid FASTA/FAI line width for {name!r}: {fasta}")
                remaining -= len(part)
            newline = handle.read(1)
            if newline == b"\r":
                newline += handle.read(1)
            # HTSlib may count an omitted final newline toward the FAI line width of the final single-line record.
            if not newline and length == bases and width in (bases, bases + 1):
                continue
            if newline not in (b"\n", b"\r\n") or width != bases + len(newline):
                raise ValueError(f"invalid FASTA/FAI line width for {name!r}: {fasta}")
            if length == bases:
                continue
            handle.seek(last)
            if handle.read(1) in (b"", b"\r", b"\n", b">") or handle.peek(1)[:1] not in (b"", b"\r", b"\n"):
                raise ValueError(f"invalid FASTA/FAI sequence end for {name!r}: {fasta}")
        if next_record():
            raise ValueError(f"unindexed FASTA sequence or trailing data: {fasta}")


@contextmanager
def checked_fasta_index(reference: Path, *, check_spikes: bool = False) -> Iterator[list[tuple[str, int, int, int, int]]]:
    """Keep the same FASTA and FAI across layout validation and identity capture. Publish the receipt only for unchanged inputs."""
    fai = Path(str(reference) + ".fai")
    before = (_reference_file_state(reference), _reference_file_state(fai))
    records = read_fasta_index(fai)
    verify_fasta_layout(reference, records, allow_compressed=True, check_spikes=check_spikes)
    yield records
    if before != (_reference_file_state(reference), _reference_file_state(fai)):
        raise RuntimeError(f"reference FASTA/FAI changed while recording identity: {reference}")


def resolve_fai_contigs(
    requested: Sequence[object],
    fai_path: str | Path,
    *,
    field: str = "high_cph.excluded_contigs",
) -> tuple[str, ...]:
    """Resolve configured contigs to their exact authoritative FAI names.

    Prefer exact names, then accept a unique case-insensitive match.
    Reject missing or ambiguous contigs before starting the job.
    """
    path = Path(fai_path)
    if not path.is_file():
        raise FileNotFoundError(f"Reference FASTA index is missing: {path}")
    contigs = [row[0] for row in read_fasta_index(path)]

    exact = set(contigs)
    folded: dict[str, list[str]] = {}
    for contig in contigs:
        folded.setdefault(contig.casefold(), []).append(contig)
    resolved: list[str] = []
    for raw in requested:
        value = str(raw or "").strip()
        if not value:
            raise ValueError(f"{field} must not contain an empty contig name")
        if value in exact:
            canonical = value
        else:
            matches = folded.get(value.casefold(), [])
            if not matches:
                raise ValueError(
                    f"{field} contains {value!r}, which is absent from reference FAI {path}"
                )
            if len(matches) != 1:
                raise ValueError(
                    f"{field} value {value!r} is ambiguous in reference FAI {path}: {matches}"
                )
            canonical = matches[0]
        if canonical in resolved:
            raise ValueError(
                f"{field} resolves more than once to reference contig {canonical!r}"
            )
        resolved.append(canonical)
    return tuple(resolved)


def _reference_file_present(path: Path) -> bool:
    """Try another root or omit an optional reference only when the path is truly absent."""
    state = stat_if_present(path)
    if state is None:
        return False
    if not stat.S_ISREG(state.st_mode):
        raise ValueError(f"Expected a regular reference file: {path}")
    return True


def resolve_reference(
    config: Mapping[str, object],
    species: str,
    project_dir: Path,
    *,
    pipeline_root: Path,
) -> str:
    """Resolve the configured reference FASTA for a species."""
    refs = config.get("references", {})
    if not isinstance(refs, Mapping) or species not in refs:
        raise ValueError(
            f"Species {species!r} is not configured under references. "
            f"Add references.{species}: /path/to/reference.fa to 00_config/config.yaml."
        )

    # Spaces inside a quoted YAML path are literal. Trimming them could select a different reference.
    ref_path = str(refs[species] or "")
    if not ref_path.strip():
        raise ValueError(f"Reference path for species {species!r} is empty")

    configured = Path(ref_path).expanduser()
    pipeline_root = Path(pipeline_root).expanduser().absolute()
    candidates = (configured,) if configured.is_absolute() else (pipeline_root / configured, project_dir / configured)
    candidates = tuple(dict.fromkeys(candidates))
    for candidate in candidates:
        if _reference_file_present(candidate):
            return str(candidate.resolve(strict=True))

    checked = "\n".join(f"  - {candidate}" for candidate in candidates)
    setup_script = pipeline_root / "core" / "doctor.sh"
    if species in {"hg38", "mm10"}:
        hint = (
            "For standard hg38/mm10 references, place hg38.analysis.fa, mm10.fa, "
            "lambda.fa and pUC19.fa under resources/reference_source/, then run:\n"
            f"  bash \"{setup_script}\" reference"
        )
    else:
        hint = (
            "Custom species are user-managed. Assemble the final FASTA and build "
            "samtools FAI and the selected backend indexes manually, "
            "then point references.<species> to that FASTA."
        )
    raise FileNotFoundError(
        f"Reference genome for species {species!r} was not found.\n"
        f"Configured path: {ref_path}\nChecked:\n{checked}\n\n"
        f"{hint}"
    )


def _reference_file_state(path: Path) -> tuple[int, ...]:
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


@lru_cache(maxsize=512)
def _reference_content_hash(path: str, state: tuple[int, ...]) -> str:
    """Hash each observed file state once. Bind the content only if the file stays stable during the read."""
    p = Path(path)
    if _reference_file_state(p) != state:
        raise RuntimeError(f"reference file changed before hashing: {p}")
    value = sha256_file(p)
    if _reference_file_state(p) != state:
        raise RuntimeError(f"reference file changed while hashing: {p}")
    return value


_NEW_REFERENCE_RECORD = object()


def _require_reference_record(record: object, path: Path) -> None:
    if (not isinstance(record, Mapping) or type(record.get("size_bytes")) is not int or record["size_bytes"] <= 0
            or not isinstance(record.get("sha256"), str) or re.fullmatch(r"[0-9a-f]{64}", record["sha256"]) is None):
        raise ValueError(f"invalid reference content binding: {path}")


def _reference_file_record(path: Path, recorded=_NEW_REFERENCE_RECORD, *, verify_content: bool = False) -> dict:
    # An omitted record permits initial sealing. Reject null, empty, or incomplete records in an existing seal.
    if recorded is not _NEW_REFERENCE_RECORD:
        _require_reference_record(recorded, path)
    state = _reference_file_state(path)
    if not path.is_file() or state[2] <= 0:
        raise ValueError(f"missing/empty reference artifact: {path}")
    if not verify_content and recorded is not _NEW_REFERENCE_RECORD and list(state) == recorded.get("state"):
        value = recorded["sha256"]
    else:
        value = _reference_content_hash(str(path.resolve()), state)
    if recorded is not _NEW_REFERENCE_RECORD and (value != recorded["sha256"] or state[2] != recorded["size_bytes"]):
        raise ValueError(f"reference generation content mismatch: {path}")
    return {"sha256": value, "size_bytes": state[2], "state": list(state)}


def reference_binding_path(reference: Path, kind: str, *, root: Path | None = None) -> Path:
    """Commit each independent component's binding last in its own record."""
    if kind == "fasta":
        return Path(str(reference) + ".reference.json")
    if kind == "rastair":
        return (root or Path(str(reference) + ".bwa")) / "reference.json"
    if kind == "biscuit":
        return Path(str(reference) + ".biscuit.reference.json")
    if kind in {"bismark-local", "bismark-combined"}:
        return (root or Path(str(reference) + ".bismark")) / (kind + ".reference.json")
    raise ValueError(f"unsupported reference component: {kind}")


def _read_reference_binding(path: Path, kind: str) -> dict:
    payload = json.loads(path.read_text())
    if payload.get("schema_version") != 1 or payload.get("kind") != kind:
        raise ValueError(f"invalid reference component binding: {path}")
    return payload


def _check_bound_artifacts(receipt: Path, payload: Mapping) -> None:
    files = payload.get("files")
    if not isinstance(files, dict) or not files:
        raise ValueError(f"empty reference artifact binding: {receipt}")
    for relative, record in files.items():
        _reference_file_record(receipt.parent / relative, record)


def reference_sequence_identity(reference: str | Path, *, verify_content: bool = False) -> dict:
    """Separate content identity from file layout. Touching unchanged content preserves eligibility for reuse. Changed content invalidates earlier derivatives."""
    ref = Path(reference).resolve()
    receipt = reference_binding_path(ref, "fasta")
    paths = (("fasta", ref), ("fai", Path(str(ref) + ".fai")))
    if _reference_file_present(receipt):
        payload = _read_reference_binding(receipt, "fasta")
        recorded = payload["files"]
        if not isinstance(recorded, Mapping) or set(recorded) != {ref.name, ref.name + ".fai"}:
            raise ValueError(f"incomplete FASTA binding: {receipt}")
        records = {role: _reference_file_record(path, recorded[path.name], verify_content=verify_content)
                   for role, path in paths}
    else:
        records = {role: _reference_file_record(path) for role, path in paths}
    return {role: {k: v for k, v in rec.items() if k != "state"} for role, rec in records.items()}


def reference_component_files(reference: Path, kind: str, root: Path | None = None) -> list[Path]:
    if kind == "fasta":
        return [reference, Path(str(reference) + ".fai")]
    if kind == "rastair":
        directory = root or Path(str(reference) + ".bwa")
        return [directory / ("genome" + suffix) for suffix in BWA_INDEX_SUFFIXES]
    if kind == "biscuit":
        return [Path(str(reference) + suffix) for suffix in BISCUIT_INDEX_SUFFIXES]
    if kind in {"bismark-local", "bismark-combined"}:
        directory = root or Path(str(reference) + ".bismark")
        return [directory / "genome.fa", *backend_active_index_paths(
            reference, "bismark", bismark_root=directory,
            bismark_local_alignment=kind == "bismark-local")]
    raise ValueError(f"unsupported reference component: {kind}")


def validate_reference_component(reference: Path, kind: str, *, root: Path | None = None) -> dict:
    receipt = reference_binding_path(reference, kind, root=root)
    payload = _read_reference_binding(receipt, kind)
    expected = {os.path.relpath(p, receipt.parent) for p in reference_component_files(reference, kind, root)}
    if set(payload["files"]) != expected:
        raise ValueError(f"incomplete reference file family: {receipt}")
    if kind != "fasta" and payload["reference"] != reference_sequence_identity(reference):
        raise ValueError(f"reference/component generation mismatch: {receipt}")
    _check_bound_artifacts(receipt, payload)
    return payload


def active_alt_index(reference: Path, backend: str) -> Path | None:
    if backend not in {"biscuit", "rastair"}:
        return None
    prefix = reference if backend == "biscuit" else Path(f"{reference}.bwa") / "genome"
    path = Path(f"{prefix}.alt")
    state = stat_if_present(path)
    if state is None:
        return None
    if not stat.S_ISREG(state.st_mode):
        raise ValueError(f"ALT index must be a regular file: {path}")
    return path


def active_reference_digest(reference: Path, kind: str, expected_reference: Mapping | None = None) -> str:
    """Identify an analysis by validated sequences and the index files actually read by its aligner."""
    component = validate_reference_component(reference, kind)
    if expected_reference is not None and component["reference"] != expected_reference:
        raise ValueError("Reference generation differs from the frozen run snapshot")
    files = {name: record["sha256"] for name, record in component["files"].items()}
    alt = active_alt_index(reference, kind)
    if alt is not None:
        files[alt.name] = _reference_content_hash(str(alt.resolve()), _reference_file_state(alt))
    return sha256_bytes(canonical_json_bytes({"kind": kind, "reference": component["reference"], "files": files}))


def validate_downstream_reference(reference: Path, artifact: Path, kind: str,
                                  annotation: Path | None = None) -> dict:
    receipt = Path(str(artifact) + ".reference.json")
    payload = _read_reference_binding(receipt, kind)
    if set(payload["files"]) != {artifact.name} or payload["reference"] != reference_sequence_identity(reference):
        raise ValueError(f"downstream/reference generation mismatch: {artifact}")
    _check_bound_artifacts(receipt, payload)
    _require_reference_record(payload.get("annotation"), receipt)
    if annotation is not None and _reference_file_present(annotation):
        _reference_file_record(annotation, payload["annotation"])
    return payload


def validate_tss_reference(reference: Path, artifact: Path,
                           annotation: Path | None = None) -> dict:
    """Validate full TSS gene and bin semantics independently of SingleCpG so TSS repairs avoid invalidating matrices."""
    payload = validate_downstream_reference(reference, artifact, "tss", annotation)
    if payload.get("bin_unit") != "protein_coding_gene":
        raise ValueError(f"TSS reference lacks complete gene-bin membership; rebuild downstream references: {artifact}")
    return payload


def reference_identity(
    reference: str | Path,
    *,
    expected_species: str | None = None,
) -> Mapping[str, object]:
    """Return the FASTA and FAI identity shared across backends.

    Check and record backend-specific indexes separately. Only the selected backend affects run startup or recomputation.
    """
    public_ref = Path(reference).expanduser().absolute()
    if not public_ref.is_file() or public_ref.stat().st_size == 0:
        raise FileNotFoundError(f"reference FASTA is missing or empty: {public_ref}")
    resolved_ref = public_ref.resolve()
    fai = Path(f"{resolved_ref}.fai")
    if not fai.is_file() or fai.stat().st_size == 0:
        raise FileNotFoundError(f"reference FAI is missing or empty: {fai}")
    with checked_fasta_index(resolved_ref, check_spikes=expected_species in MANAGED_SPECIES) as records:
        observed = {name: length for name, length, *_ in records}
        if expected_species in MANAGED_SPECIES and any(
            observed.get(name) != length for name, length in MANAGED_CONTIGS[expected_species]
        ):
            raise ValueError(f"{expected_species} reference contig name/length contract mismatch: {resolved_ref}")
        ref_stat = resolved_ref.stat()
        return {
            "content": reference_sequence_identity(resolved_ref),
            "public_path": str(public_ref),
            "resolved_path": str(resolved_ref),
            "size_bytes": ref_stat.st_size,
            "mtime_ns": ref_stat.st_mtime_ns,
            "fai": stable_file_identity(fai, hash_content=False),
        }


BWA_INDEX_SUFFIXES = (".amb", ".ann", ".bwt", ".pac", ".sa")


BISCUIT_INDEX_SUFFIXES = (
    ".bis.pac", ".bis.amb", ".bis.ann", ".par.bwt", ".par.sa", ".dau.bwt", ".dau.sa",
)


BISCUIT_TRANSIENT_SUFFIXES = (".par.pac", ".dau.pac")


def backend_active_index_paths(
    reference: str | Path,
    backend: str,
    *,
    bismark_local_alignment: bool = False,
    bismark_root: str | Path | None = None,
) -> list[Path]:
    """List the complete index family required for the current backend and mode. Builders can pass an alternate Bismark root.

    Bowtie2 prefers .1.bt2 over .1.bt2l when selecting a six-file family. Include expected members even when files are absent.
    """
    reference = Path(reference)
    if backend == "rastair":
        return [Path(f"{reference}.bwa/genome{suffix}") for suffix in BWA_INDEX_SUFFIXES]
    if backend == "biscuit":
        return [Path(f"{reference}{suffix}") for suffix in BISCUIT_INDEX_SUFFIXES]
    if backend == "bismark":
        index_dir = Path(bismark_root or f"{reference}.bismark") / "Bisulfite_Genome"
        prefixes = (
            [index_dir / "CT_conversion" / "BS_CT", index_dir / "GA_conversion" / "BS_GA"]
            if bismark_local_alignment
            else [index_dir / "Combined" / "BS_combined"]
        )
        paths = []
        for prefix in prefixes:
            extension = "bt2"
            if not _reference_file_present(Path(f"{prefix}.1.bt2")) and _reference_file_present(Path(f"{prefix}.1.bt2l")):
                extension = "bt2l"
            paths.extend(Path(f"{prefix}.{part}.{extension}") for part in ("1", "2", "3", "4", "rev.1", "rev.2"))
        return paths
    raise ValueError(f"Unsupported methylation backend: {backend!r}")


def _object(
    value: object, fields: set[str], label: str, source: Path
) -> Mapping[str, object]:
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be a JSON object: {source}")
    missing, extra = sorted(fields - value.keys()), sorted(value.keys() - fields)
    if missing or extra:
        detail = "; ".join(
            part for part in (
                "missing=" + ",".join(missing) if missing else "",
                "unsupported=" + ",".join(extra) if extra else "",
            ) if part
        )
        raise ValueError(f"{label} fields do not match the current contract ({detail}): {source}")
    return value


def _integer(value: object, label: str, source: Path) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"{label} must be a non-negative integer: {source}")
    return value


def _text(value: object, label: str, source: Path, *, empty: bool = False) -> str:
    if not isinstance(value, str) or (not empty and not value):
        raise ValueError(f"{label} must be a{' possibly empty' if empty else ' non-empty'} string: {source}")
    return value


# Doctor maintenance for environment and reference builds

ENVS_SPEC_NAME = "envs.yaml"


def envs_section(envs_path: str | Path, role: str) -> dict[str, object]:
    """Read each role spec with Conda's bundled ruamel.yaml, including in seed environments without PyYAML."""
    from ruamel.yaml import YAML

    payload = YAML(typ="safe", pure=True).load(Path(envs_path).read_text(encoding="utf-8"))
    if not isinstance(payload, dict) or payload.get(role) is None:
        raise ValueError(f"envs.yaml has no section for role {role!r}: {envs_path}")
    section = payload[role]
    if not isinstance(section, dict):
        raise ValueError(f"envs.yaml section {role!r} must be a mapping")
    return section


def envs_section_sha256(envs_path: str | Path, role: str) -> str:
    """Return the canonical SHA-256 for a role section, used for environment identity and reuse decisions."""
    section = envs_section(envs_path, role)
    return sha256_bytes(canonical_json_bytes(section))


def envs_spec_logical_name(role: str) -> str:
    """Return the logical environment spec name independently of the installation path."""
    return f"{ENVS_SPEC_NAME}#{role}"
