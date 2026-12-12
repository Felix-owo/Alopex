#!/usr/bin/env bash

# Runtime environment and per-attempt logs
if [[ -n "${DNA_PIPELINE_ROOT:-}" ]]; then
    export PYTHONPATH="$DNA_PIPELINE_ROOT/core${PYTHONPATH:+:$PYTHONPATH}"
fi

# Calculate the Droplet writer's file descriptor budget in the rule process using its effective limits.
# Rust caps the writer safely if the hard limit cannot rise. Log the effective limit and preserve analysis results.
dna_pipeline_prepare_demux_fds() {
    local before hard after
    before="$(ulimit -Sn)" || return $?
    hard="$(ulimit -Hn)" || return $?
    if [[ "$before" != unlimited ]] && { [[ "$hard" == unlimited ]] || (( before < hard )); }; then
        if ! ulimit -Sn "$hard"; then
            printf 'WARNING: cannot raise demux soft NOFILE to system hard limit %s; bounded writer fallback remains available\n' "$hard" >&2
        fi
    fi
    after="$(ulimit -Sn)" || return $?
    printf 'INFO: demux_nofile soft_before=%s soft_effective=%s hard=%s\n' "$before" "$after" "$hard"
}

# Hardlink each attempt to a numbered log. The first attempt discards the prior run's archives, and retries retain this run's records.
dna_pipeline_init_attempt_logs() {
    local attempt="$1"
    shift
    local live_log runtime_host

    [[ "$attempt" =~ ^[123]$ ]] || {
        echo "ERROR: unsupported attempt number: $attempt" >&2
        return 2
    }
    (( $# > 0 )) || {
        echo "ERROR: at least one live log path is required" >&2
        return 2
    }
    runtime_host="$(hostname)"
    for live_log in "$@"; do
        mkdir -p "$(dirname "$live_log")"
        rm -f -- "$live_log"
        if [[ "$attempt" == "1" ]]; then
            rm -f -- "${live_log}.attempt2" "${live_log}.attempt3"
        fi
        rm -f -- "${live_log}.attempt${attempt}"
        : > "${live_log}.attempt${attempt}"
        ln -- "${live_log}.attempt${attempt}" "$live_log"
        printf '=== resource attempt %s ===\n' "$attempt" >> "$live_log"
        printf 'runtime_host=%s slurm_job_id=%s slurm_partition=%s slurm_qos=%s slurm_cpus_per_task=%s slurm_mem_per_node=%s\n' \
            "$runtime_host" "${SLURM_JOB_ID:-NA}" "${SLURM_JOB_PARTITION:-NA}" \
            "${SLURM_JOB_QOS:-NA}" "${SLURM_CPUS_PER_TASK:-NA}" \
            "${SLURM_MEM_PER_NODE:-NA}" >> "$live_log"
    done
}

# GNU and BSD stat can inspect a path's filesystem without enumerating it. Report unknown if detection fails.
dna_pipeline_scratch_filesystem() {
    local filesystem
    if filesystem="$(stat -f -c %T -- "$1" 2>/dev/null)"; then
        printf '%s\n' "$filesystem"
    elif filesystem="$(stat -f %T "$1" 2>/dev/null)"; then
        printf '%s\n' "$filesystem"
    else
        printf 'unknown\n'
    fi
}

# The exclusive demux staging directory and per-job scratch both write to this project filesystem.
dna_pipeline_check_scratch_space() {
    local candidate="$1" disk_mb="$2" filesystem required_kb available_kb
    [[ "$disk_mb" =~ ^[0-9]+$ ]] || {
        echo "ERROR: invalid scratch request: $disk_mb MiB" >&2
        return 2
    }
    filesystem="$(dna_pipeline_scratch_filesystem "$candidate")" || return $?
    case "$filesystem" in
        tmpfs|ramfs|devtmpfs)
            echo "ERROR: project scratch is memory-backed: path=$candidate filesystem=$filesystem" >&2
            return 2 ;;
    esac
    required_kb=$(((disk_mb * 1024 * 110 + 99) / 100))
    if ! available_kb="$(set -o pipefail; cd -- "$candidate" && df -Pk . | awk 'END{print $4}')" ||
       [[ ! "$available_kb" =~ ^[0-9]+$ ]]; then
        echo "ERROR: cannot determine free space for project scratch: $candidate" >&2
        return 1
    fi
    if (( available_kb < required_kb )); then
        echo "ERROR: project scratch has insufficient free space: path=$candidate available_kb=$available_kb required_with_margin_kb=$required_kb" >&2
        return 1
    fi
    DNA_PIPELINE_SCRATCH_FILESYSTEM="$filesystem"
    DNA_PIPELINE_SCRATCH_REQUIRED_KB="$required_kb"
    DNA_PIPELINE_SCRATCH_AVAILABLE_KB="$available_kb"
}

# Put scratch for all scientific stages under the current project's 05_tmp.
dna_pipeline_allocate_scratch() {
    local namespace="$1" group="$2" cell="$3" disk_mb="$4" project_root="${5:-}"
    local candidate scratch_parent scratch_suffix token
    for token in "$namespace" "$group" "$cell"; do
        [[ -n "$token" && "$token" != . && "$token" != .. && "$token" != *[!A-Za-z0-9_.-]* ]] || {
            echo "ERROR: unsafe scratch path component: $token" >&2
            return 2
        }
    done
    [[ -n "$project_root" && "$project_root" == /* && "$project_root" != / ]] || {
        echo "ERROR: an absolute non-root project path is required for scratch" >&2
        return 2
    }
    candidate="$project_root/05_tmp"
    [[ ! -L "$candidate" && ( ! -e "$candidate" || -d "$candidate" ) ]] || {
        echo "ERROR: project scratch must be a real directory: $candidate" >&2
        return 2
    }
    mkdir -p -- "$candidate" || return $?
    # The sentinel keeps trailing newlines in valid project paths. Bind allocation and cleanup to the same physical root.
    candidate="$(cd -P -- "$candidate" && printf '%s.' "$PWD")" || return $?
    candidate="${candidate%.}"
    dna_pipeline_check_scratch_space "$candidate" "$disk_mb" || return $?
    scratch_parent="$candidate"
    for token in dna_pipeline "$namespace" "$group"; do
        scratch_parent="$scratch_parent/$token"
        [[ ! -L "$scratch_parent" && ( ! -e "$scratch_parent" || -d "$scratch_parent" ) ]] || {
            echo "ERROR: scratch parent must be a real directory: $scratch_parent" >&2
            return 2
        }
        mkdir -p -- "$scratch_parent" || return $?
    done
    scratch_suffix="${SLURM_JOB_ID:-local}.$$"
    [[ "$scratch_suffix" != *[!A-Za-z0-9_.-]* ]] || scratch_suffix="local.$$"
    DNA_PIPELINE_SCRATCH_DIR="$(mktemp -d "$scratch_parent/$cell.$scratch_suffix.XXXXXX")" || return $?
    DNA_PIPELINE_SCRATCH_BASE="$candidate"
    TMPDIR="$DNA_PIPELINE_SCRATCH_DIR"
    export DNA_PIPELINE_SCRATCH_BASE DNA_PIPELINE_SCRATCH_DIR TMPDIR
}

# Create each small work or commit temporary path exclusively without restarting Python or Conda.
dna_pipeline_temporary() {
    local destination="$1" kind="${2:-file}" parent candidate device destination_device
    candidate="${DNA_PIPELINE_PROJECT_DIR:?}/05_tmp"
    [[ ! -L "$candidate" && ( ! -e "$candidate" || -d "$candidate" ) ]] || return 2
    mkdir -p -- "$candidate" || return $?
    parent="$(dirname -- "$destination"; printf '.')"
    parent="${parent%$'\n'.}"
    while [[ ! -e "$parent" ]]; do parent="$(dirname -- "$parent")"; done
    device="$(stat -c %d -- "$candidate" 2>/dev/null)" || device="$(stat -f %d "$candidate")" || return $?
    destination_device="$(stat -c %d -- "$parent" 2>/dev/null)" || destination_device="$(stat -f %d "$parent")" || return $?
    [[ "$device" == "$destination_device" ]] || {
        echo "ERROR: 05_tmp and destination must share a filesystem: $destination" >&2
        return 2
    }
    if [[ "$kind" == directory ]]; then
        mktemp -d "$candidate/dna-work.XXXXXX"
    else
        mktemp "$candidate/dna-publish.XXXXXX"
    fi
}

# Install an EXIT trap to clean scratch on success or failure.
dna_pipeline_install_scratch_cleanup() {
    trap dna_pipeline_cleanup_scratch_on_exit EXIT
}

# Remove this job's scratch directory only within its verified namespace.
dna_pipeline_cleanup_scratch() {
    local base="${DNA_PIPELINE_SCRATCH_BASE:-}"
    local scratch="${DNA_PIPELINE_SCRATCH_DIR:-}"
    local parent relative namespace group leaf extra token
    [[ -n "$scratch" ]] || return 0
    [[ "$base" == /* && "$base" != / ]] || return 2
    case "$scratch" in
        "$base"/dna_pipeline/*/*/*) ;;
        *)
            echo "ERROR: refusing to clean unsafe scratch path: $scratch" >&2
            return 2
            ;;
    esac
    relative="${scratch#"$base/dna_pipeline/"}"
    IFS=/ read -r namespace group leaf extra <<< "$relative"
    [[ -z "$extra" ]] || return 2
    for token in "$namespace" "$group" "$leaf"; do
        [[ -n "$token" && "$token" != . && "$token" != .. && "$token" != *[!A-Za-z0-9_.-]* ]] || return 2
    done
    # Check the real parent before cleanup so a symlink replacement cannot redirect deletion.
    parent="$scratch"
    while [[ "$parent" != / ]]; do
        [[ ! -L "$parent" && ( ! -e "$parent" || -d "$parent" ) ]] || {
            echo "ERROR: refusing to clean scratch through a non-directory or symlink: $parent" >&2
            return 2
        }
        parent="${parent%/*}"
        [[ -n "$parent" ]] || parent=/
    done
    (
        cd -- "${scratch%/*}" || exit $?
        [[ "$(pwd -P)" == "${scratch%/*}" && ! -L "$leaf" ]] || exit 2
        rm -rf -- "$leaf"
    )
}

# Clean scratch on exit and preserve the original exit code.
dna_pipeline_cleanup_scratch_on_exit() {
    local exit_status=$?
    trap - EXIT
    dna_pipeline_cleanup_scratch || true
    exit "$exit_status"
}

# On success, remove the EXIT trap and release scratch immediately.
dna_pipeline_release_scratch() {
    trap - EXIT
    dna_pipeline_cleanup_scratch
}

# Report the host, Slurm job, scratch path, mount, and capacity in the caller's redirected log.
dna_pipeline_log_scratch() {
    printf 'INFO: hostname=%s slurm_job_id=%s\n' "$(hostname)" "${SLURM_JOB_ID:-NA}"
    printf 'INFO: scratch_path=%s scratch_mount=%s\n' \
        "$DNA_PIPELINE_SCRATCH_DIR" \
        "$(df -P "$DNA_PIPELINE_SCRATCH_BASE" | awk 'END{print $6}')"
    printf 'INFO: scratch_filesystem=%s available_kb=%s required_with_margin_kb=%s\n' \
        "$DNA_PIPELINE_SCRATCH_FILESYSTEM" \
        "$DNA_PIPELINE_SCRATCH_AVAILABLE_KB" "$DNA_PIPELINE_SCRATCH_REQUIRED_KB"
    df -h "$DNA_PIPELINE_SCRATCH_BASE"
}

# Tool output discovery
# Require one native file matching a single basename pattern in this isolated directory.
dna_pipeline_find_single_output() {
    local directory="$1"
    shift
    local -a depth=(-maxdepth 1)
    if [[ "${1:-}" == --recursive ]]; then depth=(); shift; fi
    [[ $# == 1 ]] || { echo "ERROR: expected one native output pattern" >&2; return 2; }

    local path match='' count=0 scan_status=2
    # A trailing empty NUL record carries find's exit status even after a partial listing.
    while IFS= read -r -d '' path; do
        if [[ -z "$path" ]]; then
            IFS= read -r -d '' scan_status || scan_status=2
            break
        fi
        match="$path"
        count=$((count + 1))
    done < <(
        scan_status=0
        find "$directory" ${depth[@]+"${depth[@]}"} -type f -name "$1" -print0 || scan_status=$?
        printf '\0%s\0' "$scan_status"
    )
    if (( scan_status != 0 )); then
        printf 'ERROR: native output scan failed in %s (exit %s)\n' "$directory" "$scan_status" >&2
        return "$scan_status"
    fi
    if (( count != 1 )); then
        printf 'ERROR: expected one %s file in %s; found %s\n' "$1" "$directory" "$count" >&2
        return 2
    fi
    printf '%s\n' "$match"
}

# Scientific output statistics and format conversion
# Cutadapt writes JSON itself and reports success by exit status. atomic-publish parses the JSON again before publication.
# Check both gzip streams through EOF. Only rewrite a private trimmed mate if BWA would strip a literal /digit.
dna_pipeline_bwa_mate_names() (
    set -o pipefail
    local gzip_bin="$1" path side=0 needed
    shift
    local suffix='^@[^[:space:]]+/[03-9]([[:space:]]|$)'
    for path in "$@"; do
        side=$((side + 1))
        needed=$("$gzip_bin" -dc -- "$path" | LC_ALL=C awk -v re="$suffix" '
            NR % 4 == 1 && $0 ~ re { found = 1 }
            END { print found + 0 }
        ') || return $?
        if [[ "$needed" == 1 ]]; then
            "$gzip_bin" -dc -- "$path" | LC_ALL=C awk -v re="$suffix" -v side="$side" '
                NR % 4 == 1 && $0 ~ re {
                    match($0, /^[^[:space:]]+/)
                    $0 = substr($0, 1, RLENGTH) "/" side substr($0, RLENGTH + 1)
                }
                { print }
            ' | "$gzip_bin" -1c > "$path.mates.gz" || return $?
            "$gzip_bin" -t "$path.mates.gz" && mv -- "$path.mates.gz" "$path" || return $?
        fi
    done
)

dna_pipeline_run_cutadapt() {
    local cutadapt="$1" gzip_bin="$2" threads="$3" quality="$4" min_length="$5"
    local adapter_r1="$6" adapter_r2="$7" r1_in="$8" r2_in="$9"
    local r1_out="${10}" r2_out="${11}" json_out="${12}" log_file="${13}"
    "$cutadapt" \
        -a "$adapter_r1" -A "$adapter_r2" \
        --error-rate 0.25 \
        -q "$quality" -m "$min_length" -j "$threads" \
        -o "$r1_out" -p "$r2_out" --json "$json_out" \
        "$r1_in" "$r2_in" >> "$log_file" 2>&1 || return $?
    if [[ ${14:-} == bwa ]]; then
        dna_pipeline_bwa_mate_names "$gzip_bin" "$r1_out" "$r2_out" >> "$log_file" 2>&1
    else
        "$gzip_bin" -t "$r1_out" "$r2_out" >> "$log_file" 2>&1
    fi
}

# For a BAM with zero reads, emit an empty high-CpH set. Otherwise stream biscuit bsconv -p to the selected backend Python and propagate native errors.
dna_pipeline_run_bsconv_classification() {
    local samtools="$1" biscuit="$2" ref="$3" bam="$4" log_file="$5" python="${6:?}"
    shift 6
    local pipeline_src="${DNA_PIPELINE_ROOT:?}/core"
    local -a parser_args=("$@")
    local total_reads idxstats_counts
    idxstats_counts="$("$samtools" idxstats "$bam")" || return $?
    total_reads="$(awk '{n += $3 + $4} END {printf "%.0f\n", n}' <<< "$idxstats_counts")" || return $?
    if [[ "$total_reads" -eq 0 ]]; then
        echo "WARNING: BAM contains zero reads; high-CpH classification is empty." >> "$log_file"
        PYTHONPATH="$pipeline_src" "$python" -m alopex extract-bsconv "${parser_args[@]}" < /dev/null >> "$log_file" 2>&1
    else
        (
            set -o pipefail
            "$biscuit" bsconv -p "$ref" "$bam" 2>> "$log_file" | \
                PYTHONPATH="$pipeline_src" "$python" -m alopex extract-bsconv "${parser_args[@]}" >> "$log_file" 2>&1
        )
    fi
}

# Check the redundant percentage while streaming recovered plate or Droplet coverage.
dna_pipeline_check_coverage_percentage() {
    local protocol="${1:?}" source="${2:?}"
    LC_ALL=C awk -F '\t' -v PROTOCOL="$protocol" -v SOURCE="$source" '
        function agrees(field, m, u,    depth, pct, expected, error) {
            depth = m+u;
            if (depth == 0 && (field == "." || field == "")) return 1;
            if (field !~ /^[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$/) return 0;
            pct = field+0;
            if (pct > 100) return 0;
            if (depth <= 0 || m == 0) return pct == 0;
            if (u == 0) return pct == 100;
            expected = m/depth*100;
            if (PROTOCOL == "cabernet") return pct == sprintf("%.15g", expected)+0;
            # Python divides integer 100*m by integer depth and formats the quotient to eight decimals.
            if (100*m <= 9007199254740991 && depth <= 9007199254740991)
                return pct == sprintf("%.8f", 100*m/depth)+0;
            # At larger depths binary rounding can move an eight-decimal halfway point by a few ulps.
            error = pct-expected;
            return pct == sprintf("%.8f", pct)+0 && error >= -5.00003e-9 && error <= 5.00003e-9;
        }
        !agrees($4, $5+0, $6+0) {
            printf "ERROR: invalid coverage percentage at %s:%d: %s with counts %s/%s\n", SOURCE, NR, $4, $5, $6 > "/dev/stderr";
            exit 1;
        }
        { print }
    '
}

# Coverage uses one-based closed intervals and BED uses zero-based half-open intervals. Validate the single-site record before converting public coordinates.
dna_pipeline_emit_canonical_cpg() {
    local zstd="${1:?}" base="${2:?}" format="${3:?}" out_tmp="${4:?}" source="${5:?}" fai="${6:?}"
    [[ -s "$fai" ]] || { echo "ERROR: missing or empty reference FASTA index: $fai" >&2; return 1; }
    {
        printf 'chrom\tpos\tmethyl\tunmethyl\n'
        LC_ALL=C awk -F '\t' -v BASE="$base" -v FMT="$format" -v SOURCE="$source" '
        function invalid(reason) {
            printf "ERROR: invalid CpG record at %s:%d: %s\n", SOURCE, FNR, reason > "/dev/stderr";
            exit 1;
        }
        BEGIN {
            OFS="\t"; OFMT="%.0f";
            if ((FMT != "bed" && FMT != "coverage") || BASE !~ /^[01]$/) invalid("unknown coordinate convention");
            native_base = (FMT == "coverage");
        }
        FILENAME != "-" {
            if (NF != 5 || $1 == "" || $1 ~ /[[:space:]]/ || $2 !~ /^[0-9]+$/ || $2+0 < 1 || ($1 in lengths)) {
                printf "ERROR: invalid reference contig at %s:%d\n", FILENAME, FNR > "/dev/stderr";
                exit 1;
            }
            lengths[$1]=$2+0;
            next;
        }
        {
            if (NF != 6 || $1 == "" || $2 == "" || $3 == "" || $5 == "" || $6 == "") invalid("expected nonempty chromosome, coordinates and counts in six tab-separated columns");
            if ($1 ~ /[[:space:]]/) invalid("whitespace in reference contig name");
            if (($2 $3 $5 $6) ~ /[^0-9]/) invalid("coordinates and counts must be nonnegative integers");
            start=$2+0; end=$3+0; m=$5+0; u=$6+0;
            if (start > 9007199254740991 || end > 9007199254740991 || m > 9007199254740991 || u > 9007199254740991) invalid("integer exceeds exact range");
            if (start < native_base || end-start != 1-native_base) invalid("expected a single cytosine in " FMT " coordinates");
            if (!($1 in lengths) || end > lengths[$1]) invalid("site outside reference: " $1 ":" $2 "-" $3);
            pos=start-native_base+BASE;
            if (($1 in last_pos) && pos <= last_pos[$1]) invalid("duplicate or out-of-order CpG position");
            last_pos[$1]=pos;
            if (m+u>0) print $1, pos, m, u;
        }' "$fai" -
    } | "$zstd" -q -T1 -c > "$out_tmp"
}
