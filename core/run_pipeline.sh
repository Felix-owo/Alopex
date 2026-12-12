#!/usr/bin/env bash
set -euo pipefail

# Entrypoint discovery and CLI
# Locate the pipeline by the script's resolved path, including launcher symlinks.
dna_pipeline_resolve_launcher_source() {
    local source="${BASH_SOURCE[0]}" directory target
    [[ "$source" == /* ]] || source="$PWD/$source"
    while [[ -L "$source" ]]; do
        directory="$(cd -P -- "${source%/*}" && printf '%s.' "$PWD")" || return $?
        directory="${directory%.}"
        target="$(readlink "$source" && printf '.')" || return $?
        target="${target%$'\n'.}"
        if [[ "$target" == /* ]]; then
            source="$target"
        else
            source="$directory/$target"
        fi
    done
    directory="$(cd -P -- "${source%/*}" && printf '%s.' "$PWD")" || return $?
    DNA_PIPELINE_LAUNCHER_SOURCE="${directory%.}/${source##*/}"
}
dna_pipeline_resolve_launcher_source
# Command substitution strips trailing newlines. The sentinel preserves literal path characters.
DNA_PIPELINE_ROOT="$(cd -P -- "${DNA_PIPELINE_LAUNCHER_SOURCE%/*}/.." && printf '%s.' "$PWD")"
DNA_PIPELINE_ROOT="${DNA_PIPELINE_ROOT%.}"
export DNA_PIPELINE_ROOT

source "$DNA_PIPELINE_ROOT/core/doctor.sh"

unset DNA_PIPELINE_RUN_SNAPSHOT DNA_PIPELINE_DELIVERY_ID
DNA_PIPELINE_DATA_MODE="${DNA_PIPELINE_DATA_MODE:-production}"
DNA_PIPELINE_TEST_ROUTE="${DNA_PIPELINE_TEST_ROUTE:-auto}"
DNA_PIPELINE_DOCTOR_LOCAL_CORES="${DNA_PIPELINE_DOCTOR_LOCAL_CORES:-}"
DNA_PIPELINE_INIT_PROJECT=""
DNA_PIPELINE_REFRESH_MANIFEST=0
DNA_PIPELINE_READ_ONLY=0

usage() {
    cat <<'EOF'
Alopex project launcher

Typical workflow from a project directory:
  ./run_pipeline.sh --init-project
  ./run_pipeline.sh --refresh-manifest
  ./run_pipeline.sh --dry-run
  ./run_pipeline.sh

Project discovery:
  Use 00_config/config.yaml from the current directory or search parent directories for it.

Options:
  --init-project [PROJECT]  Create the project structure and exit.
  --refresh-manifest        Refresh the library manifest from paired FASTQ chunks.
  --dry-run, -n             Check the workflow without writing project state.
  -h, --help                Show this help.

Execution by platform:
  macOS                         -> Snakemake local executor.
  Linux on a Slurm login node   -> Run the controller in the current shell and submit rule jobs through the Slurm executor.
  Linux in a Slurm allocation  -> Run the controller on the current compute node and submit rule jobs through the Slurm executor.

Use the options listed here. The launcher rejects unknown arguments and Snakemake targets.
EOF
}

DNA_PIPELINE_LAUNCH_DIR="$(pwd -P && printf '.')"
DNA_PIPELINE_LAUNCH_DIR="${DNA_PIPELINE_LAUNCH_DIR%$'\n'.}"

while (( $# > 0 )); do
    case "$1" in
        --help|-h)
            usage; exit 0 ;;
        --init-project)
            if (( $# >= 2 )) && [[ "$2" != -* ]]; then
                [[ -n "$2" ]] || { echo "ERROR: --init-project requires a non-empty path." >&2; exit 2; }
                DNA_PIPELINE_INIT_PROJECT="$2"; shift 2
            else
                DNA_PIPELINE_INIT_PROJECT="$DNA_PIPELINE_LAUNCH_DIR"; shift
            fi ;;
        --init-project=*)
            DNA_PIPELINE_INIT_PROJECT="${1#--init-project=}"
            [[ -n "$DNA_PIPELINE_INIT_PROJECT" ]] || { echo "ERROR: --init-project requires a non-empty path." >&2; exit 2; }
            shift ;;
        --refresh-manifest)
            DNA_PIPELINE_REFRESH_MANIFEST=1; shift ;;
        --dry-run|-n)
            DNA_PIPELINE_READ_ONLY=1; shift ;;
        -*)
            echo "ERROR: unsupported launcher argument: $1 (see --help)" >&2; exit 2 ;;
        *)
            echo "ERROR: launcher accepts no Snakemake targets or extra arguments: $1 (see --help)" >&2; exit 2 ;;
    esac
done

case "$DNA_PIPELINE_DATA_MODE" in production|test) ;; *) echo "ERROR: DNA_PIPELINE_DATA_MODE must be production or test." >&2; exit 2;; esac
case "$DNA_PIPELINE_TEST_ROUTE" in auto|hg38-cabernet-bismark|mm10-cabernet-biscuit|hg38-taps-rastair) ;; *) echo "ERROR: unsupported DNA_PIPELINE_TEST_ROUTE: $DNA_PIPELINE_TEST_ROUTE" >&2; exit 2;; esac
if [[ "$DNA_PIPELINE_DATA_MODE" == production && "$DNA_PIPELINE_TEST_ROUTE" != auto ]]; then
    echo "ERROR: DNA_PIPELINE_TEST_ROUTE is only valid when DNA_PIPELINE_DATA_MODE=test." >&2; exit 2
fi
if [[ -n "$DNA_PIPELINE_DOCTOR_LOCAL_CORES" ]]; then
    [[ "$DNA_PIPELINE_DATA_MODE" == test && "$DNA_PIPELINE_TEST_ROUTE" != auto ]] || {
        echo "ERROR: DNA_PIPELINE_DOCTOR_LOCAL_CORES is only valid for an internal Doctor test route." >&2; exit 2
    }
    [[ "$DNA_PIPELINE_DOCTOR_LOCAL_CORES" =~ ^[1-9][0-9]*$ ]] || {
        echo "ERROR: DNA_PIPELINE_DOCTOR_LOCAL_CORES must be positive." >&2; exit 2
    }
fi


if (( DNA_PIPELINE_REFRESH_MANIFEST == 1 )); then
    (( DNA_PIPELINE_READ_ONLY == 0 )) || {
        echo "ERROR: --refresh-manifest is a standalone maintenance action and cannot be combined with --dry-run." >&2
        echo "Run './run_pipeline.sh --refresh-manifest' first, then run './run_pipeline.sh --dry-run' separately." >&2
        exit 2
    }
fi

DNA_PIPELINE_CONTROL_ENV="$DNA_PIPELINE_ROOT/conda/current/control"

if [[ -n "$DNA_PIPELINE_INIT_PROJECT" ]]; then
    (( DNA_PIPELINE_REFRESH_MANIFEST == 0 )) || { echo "ERROR: --init-project cannot be combined with --refresh-manifest." >&2; exit 2; }
    (( DNA_PIPELINE_READ_ONLY == 0 )) || { echo "ERROR: --init-project cannot be combined with --dry-run." >&2; exit 2; }
    if [[ -x "$DNA_PIPELINE_CONTROL_ENV/bin/python" ]]; then
        DNA_PIPELINE_INIT_PYTHON="$DNA_PIPELINE_CONTROL_ENV/bin/python"
    else
        DNA_PIPELINE_INIT_PYTHON="$(command -v python3 || command -v python || true)"
        [[ -n "$DNA_PIPELINE_INIT_PYTHON" ]] || {
            echo "ERROR: --init-project requires Python; no control Python, python3 or python was found." >&2
            exit 1
        }
    fi
    PYTHONPATH="$DNA_PIPELINE_ROOT/core" "$DNA_PIPELINE_INIT_PYTHON" -m alopex init-project \
        "$DNA_PIPELINE_INIT_PROJECT" --pipeline-root "$DNA_PIPELINE_ROOT"
    exit $?
fi
# Runtime environment and project discovery
DNA_PIPELINE_BISCUIT_ENV="$DNA_PIPELINE_ROOT/conda/current/biscuit"
DNA_PIPELINE_BISMARK_ENV="$DNA_PIPELINE_ROOT/conda/current/bismark"
DNA_PIPELINE_RASTAIR_ENV="$DNA_PIPELINE_ROOT/conda/current/rastair"
DNA_PIPELINE_RULE_ENV=""

while IFS= read -r variable_name; do
    case "$variable_name" in
        SBATCH_EXCLUDE) ;;
        SBATCH_*|SNAKEMAKE_*)
            unset "$variable_name"
            ;;
    esac
done < <(compgen -e)

require_environment_tools() {
    local prefix="$1" role="$2" relative
    shift 2
    for relative in "$@"; do
        [[ -x "$prefix/$relative" ]] || {
            echo "ERROR: $role environment is missing executable: $prefix/$relative" >&2
            echo "Repair it with: $DNA_PIPELINE_ROOT/core/doctor.sh" >&2
            exit 127
        }
    done
}

require_environment_tools "$DNA_PIPELINE_CONTROL_ENV" control "${CONTROL_RUNTIME_REQUIRED[@]}"
DNA_PIPELINE_CONTROL_ENV="$(cd "$DNA_PIPELINE_CONTROL_ENV" && pwd -P)"
DNA_PIPELINE_PYTHON="$DNA_PIPELINE_CONTROL_ENV/bin/python"
DNA_PIPELINE_SNAKEMAKE="$DNA_PIPELINE_CONTROL_ENV/bin/snakemake"
DNA_PIPELINE_CONDA="$DNA_PIPELINE_CONTROL_ENV/bin/conda"
export DNA_PIPELINE_CONTROL_ENV

# Input discovery owns project resolution. Propagate permission and I/O errors when locating a project.
DNA_PIPELINE_CONFIG="$(PYTHONPATH="$DNA_PIPELINE_ROOT/core" "$DNA_PIPELINE_PYTHON" \
    -m alopex discover-project-config "$DNA_PIPELINE_LAUNCH_DIR")" || {
    echo "ERROR: cannot locate an accessible Alopex project in the current directory or its parents." >&2
    echo "Initialize the current directory with: /path/to/Alopex/core/run_pipeline.sh --init-project" >&2
    exit 2
}
DNA_PIPELINE_PROJECT_DIR="$(cd -P -- "${DNA_PIPELINE_CONFIG%/*}/.." && printf '%s.' "$PWD")"
DNA_PIPELINE_PROJECT_DIR="${DNA_PIPELINE_PROJECT_DIR%.}"
export DNA_PIPELINE_CONFIG DNA_PIPELINE_PROJECT_DIR

# Use the parent display only for the public run entrypoint. Keep Doctor, read-only, and maintenance operations independent.
if (( DNA_PIPELINE_READ_ONLY == 0 && DNA_PIPELINE_REFRESH_MANIFEST == 0 )) && \
    [[ -z "${DNA_PIPELINE_PRESENTATION_CHILD:-}" && -f "$DNA_PIPELINE_ROOT/core/alopex/presentation.py" ]]; then
    exec env PYTHONPATH="$DNA_PIPELINE_ROOT/core" "$DNA_PIPELINE_PYTHON" -m alopex present-command \
        --mode pipeline --title "Alopex · ${DNA_PIPELINE_PROJECT_DIR##*/}" \
        --log-dir "$DNA_PIPELINE_PROJECT_DIR/04_logs/controller" --project "$DNA_PIPELINE_PROJECT_DIR" \
        -- bash "$DNA_PIPELINE_LAUNCHER_SOURCE"
fi

# Hold a shared input lock from snapshot creation through job completion. Manifest refresh waits for this run.
if (( DNA_PIPELINE_READ_ONLY == 0 && DNA_PIPELINE_REFRESH_MANIFEST == 0 )) && \
    [[ "${DNA_PIPELINE_RAW_LOCK_PID:-}" != "$$" ]]; then
    exec env PYTHONPATH="$DNA_PIPELINE_ROOT/core" "$DNA_PIPELINE_PYTHON" -m alopex with-raw-input-lock \
        "$DNA_PIPELINE_PROJECT_DIR" "$DNA_PIPELINE_LAUNCHER_SOURCE"
fi

# Logging, interruption, and launcher temporary files
# Remove the launcher's temporary configuration directory.
cleanup_launcher_tmp() {
    local temporary="${DNA_PIPELINE_RUNTIME_TMP:-}" parent leaf
    [[ -n "$temporary" ]] || return 0
    leaf="${temporary##*/}"
    case "$temporary" in
        /*/dna-pipeline-launch.?*) ;;
        *) printf 'ERROR: refusing to remove unexpected launcher temp path: %s\n' "$temporary" >&2; return 2 ;;
    esac
    # Recheck the real parent before cleanup. rm follows ancestor symlinks even when it removes the final symlink itself.
    parent="$temporary"
    while [[ "$parent" != / ]]; do
        [[ ! -L "$parent" && ( ! -e "$parent" || -d "$parent" ) ]] || {
            printf 'ERROR: refusing to clean launcher temp through a non-directory or symlink: %s\n' "$parent" >&2
            return 2
        }
        parent="${parent%/*}"
        [[ -n "$parent" ]] || parent=/
    done
    if [[ -d "$temporary" ]]; then
        (
            cd -P -- "${temporary%/*}" || exit $?
            [[ "$PWD" == "${temporary%/*}" && ! -L "$leaf" ]] || exit 2
            rm -rf -- "$leaf"
        ) || return $?
    fi
    DNA_PIPELINE_RUNTIME_TMP=""
}

cleanup_launcher_tmp_on_exit() {
    local exit_status=$? cleanup_status=0
    trap - EXIT
    cleanup_launcher_tmp || cleanup_status=$?
    (( exit_status != 0 )) || exit_status=$cleanup_status
    exit "$exit_status"
}

if (( DNA_PIPELINE_REFRESH_MANIFEST == 1 )); then
    unset PYTHONHOME
    export PYTHONNOUSERSITE=1
    export PYTHONPATH="$DNA_PIPELINE_ROOT/core"
    "$DNA_PIPELINE_PYTHON" -m alopex refresh-manifest --project "$DNA_PIPELINE_PROJECT_DIR"
    exit $?
fi

# Run snapshots and public arguments
project_hash8() {
    "$DNA_PIPELINE_PYTHON" -c 'import hashlib,sys;print(hashlib.sha256(sys.argv[1].encode()).hexdigest()[:8])' "$DNA_PIPELINE_PROJECT_DIR"
}

pipeline_interrupt_tracked_run() {
    local exit_code="$1"
    if [[ "$DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID" =~ ^[0-9]+$ ]]; then
        txn_terminate_pid_bounded \
            "$DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID" \
            "Snakemake controller" \
            "${DNA_PIPELINE_TERMINATION_GRACE_SECONDS:-15}"
        DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID=""
    fi
    exit "$exit_code"
}

# Install launcher signal handlers that preserve temporary cleanup and the expected exit status.
install_launcher_signal_traps() {
    trap 'cleanup_launcher_tmp || true; exit 130' INT
    trap 'cleanup_launcher_tmp || true; exit 143' TERM
    trap 'cleanup_launcher_tmp || true; exit 129' HUP
}

# Forward interruption to Snakemake, capture complete controller logs, and use native Snakemake progress.
run_snakemake_tracked() {
    local run_id="$1" rc=0 controller_log
    local progress_interval last="" done_n total_n pct_n
    shift
    local arg is_dry_run=0
    for arg in "$@"; do [[ "$arg" == "--dry-run" ]] && is_dry_run=1; done
    if (( DNA_PIPELINE_READ_ONLY == 1 || is_dry_run == 1 )); then
        "$@"
        return $?
    fi
    trap 'pipeline_interrupt_tracked_run 130' INT
    trap 'pipeline_interrupt_tracked_run 143' TERM
    trap 'pipeline_interrupt_tracked_run 129' HUP
    set +e
    controller_log="$DNA_PIPELINE_PROJECT_DIR/04_logs/controller/${run_id}.log"
    mkdir -p "$(dirname "$controller_log")"
    printf 'Controller log: %s\n' "$controller_log"
    "$@" >> "$controller_log" 2>&1 &
    DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID=$!
    progress_interval=60
    [[ -t 1 ]] || progress_interval=300
    local polled_seconds=0 progress_offset=0 progress_fields new_offset new_done new_total new_pct
    while kill -0 "$DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID" 2>/dev/null; do
        sleep 2
        polled_seconds=$((polled_seconds + 2))
        kill -0 "$DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID" 2>/dev/null || break
        (( polled_seconds % progress_interval == 0 )) || continue
        if progress_fields="$("$DNA_PIPELINE_PYTHON" -m alopex controller-progress --log "$controller_log" --offset "$progress_offset" 2>/dev/null)"; then
            read -r new_offset new_done new_total new_pct <<< "$progress_fields"
            (( new_offset >= progress_offset )) || last=""
            progress_offset="$new_offset"
            if [[ -n "$new_done" ]]; then
                done_n="$new_done"; total_n="$new_total"; pct_n="$new_pct"; last=1
            fi
        fi
        if [[ -n "$last" ]]; then
            printf 'Progress: %s/%s jobs complete (%s%%). Full output: %s\n' \
                "$done_n" "$total_n" "$pct_n" "$controller_log"
        else
            printf 'Progress: Running with no completed jobs after %ss. Full output: %s\n' "$polled_seconds" "$controller_log"
        fi
    done
    wait "$DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID"
    rc=$?
    DNA_PIPELINE_ACTIVE_SNAKEMAKE_PID=""
    install_launcher_signal_traps
    set -e
    if (( rc != 0 )); then
        echo "ERROR: Workflow failed (rc=${rc}). See the log tail below." >&2
        tail -n 40 "$controller_log" >&2 || true
        if grep -q "cannot be locked" "$controller_log" 2>/dev/null; then
            echo "Hint: Snakemake could not acquire the project lock. Check that no other launcher is running in this project." >&2
            echo "Once the project is idle, remove $DNA_PIPELINE_PROJECT_DIR/.snakemake/locks and retry." >&2
        fi
        return "$rc"
    fi
    printf 'INFO: Workflow complete. Results: %s/03_results. Log: %s\n' "$DNA_PIPELINE_PROJECT_DIR" "$controller_log"
    return 0
}


# Effective configuration and standalone maintenance actions
for internal_helper in \
    "$DNA_PIPELINE_ROOT/core/job_runtime.sh" \
    "$DNA_PIPELINE_ROOT/core/alopex/__main__.py"; do
    [[ -f "$internal_helper" ]] || {
        echo "ERROR: Pipeline helper is missing: $internal_helper" >&2
        exit 2
    }
done

DNA_PIPELINE_WORKFLOW_CONFIG="$DNA_PIPELINE_CONFIG"
DNA_PIPELINE_RUNTIME_TMP=""
[[ ! -L "$DNA_PIPELINE_PROJECT_DIR/05_tmp" ]] || { echo "ERROR: 05_tmp must be a real directory" >&2; exit 2; }
if (( DNA_PIPELINE_READ_ONLY == 1 )); then
    system_tmp="$(cd -P -- "${TMPDIR:-/tmp}" && printf '%s.' "$PWD")"
    DNA_PIPELINE_RUNTIME_TMP="$(mktemp -d "${system_tmp%.}/dna-pipeline-launch.XXXXXX")"
elif [[ "$DNA_PIPELINE_DATA_MODE" == test ]]; then
    mkdir -p "$DNA_PIPELINE_PROJECT_DIR/05_tmp"
    DNA_PIPELINE_RUNTIME_TMP="$(mktemp -d "$DNA_PIPELINE_PROJECT_DIR/05_tmp/dna-pipeline-launch.XXXXXX")"
fi
trap cleanup_launcher_tmp_on_exit EXIT
install_launcher_signal_traps

export PATH="$DNA_PIPELINE_CONTROL_ENV/bin:$PATH"
export CONDA_EXE="$DNA_PIPELINE_CONDA"
unset PYTHONHOME
export PYTHONNOUSERSITE=1
export PYTHONPATH="$DNA_PIPELINE_ROOT/core"

if [[ "$DNA_PIPELINE_DATA_MODE" == test ]]; then
    [[ "$DNA_PIPELINE_TEST_ROUTE" != auto ]] || DNA_PIPELINE_TEST_ROUTE="hg38-cabernet-bismark"
    DNA_PIPELINE_WORKFLOW_CONFIG="$DNA_PIPELINE_RUNTIME_TMP/effective-config.yaml"
    DNA_PIPELINE_PROJECT_DIR= "$DNA_PIPELINE_PYTHON" -m alopex synthesize-config \
        --source "$DNA_PIPELINE_CONFIG" \
        --destination "$DNA_PIPELINE_WORKFLOW_CONFIG" \
        --route "$DNA_PIPELINE_TEST_ROUTE"
fi

[[ -d "$DNA_PIPELINE_BISCUIT_ENV" ]] && DNA_PIPELINE_BISCUIT_ENV="$(cd "$DNA_PIPELINE_BISCUIT_ENV" && pwd -P)"
[[ -d "$DNA_PIPELINE_BISMARK_ENV" ]] && DNA_PIPELINE_BISMARK_ENV="$(cd "$DNA_PIPELINE_BISMARK_ENV" && pwd -P)"
[[ -d "$DNA_PIPELINE_RASTAIR_ENV" ]] && DNA_PIPELINE_RASTAIR_ENV="$(cd "$DNA_PIPELINE_RASTAIR_ENV" && pwd -P)"
export DNA_PIPELINE_BISCUIT_ENV DNA_PIPELINE_BISMARK_ENV DNA_PIPELINE_RASTAIR_ENV

# Read status and reason in one call to avoid spawning Python for each field.
pipeline_status_fields() {
    "$DNA_PIPELINE_PYTHON" -c 'import json,sys; d=json.loads(sys.argv[1]); print(d.get("status","")); print(d.get("reason",""))' "$1"
}

if (( DNA_PIPELINE_READ_ONLY == 1 )); then
    XDG_CACHE_HOME="$DNA_PIPELINE_RUNTIME_TMP/xdg_cache"
    TMPDIR="$DNA_PIPELINE_RUNTIME_TMP"
else
    XDG_CACHE_HOME="$DNA_PIPELINE_PROJECT_DIR/05_tmp/xdg_cache"
    TMPDIR="$DNA_PIPELINE_PROJECT_DIR/05_tmp"
fi
mkdir -p "$XDG_CACHE_HOME"
export XDG_CACHE_HOME TMPDIR TMP="$TMPDIR" TEMP="$TMPDIR" TEMPDIR="$TMPDIR"
DNA_PIPELINE_TMP_LITERAL="$("$DNA_PIPELINE_PYTHON" -c 'import sys; print(repr(sys.argv[1]))' "$TMPDIR")"

DNA_PIPELINE_SNAKEMAKE_VERSION="$("$DNA_PIPELINE_SNAKEMAKE" --version 2>/dev/null | head -n1)"
DNA_PIPELINE_SNAKEMAKE_MAJOR="$(printf '%s' "$DNA_PIPELINE_SNAKEMAKE_VERSION" | sed -E 's/^([0-9]+).*/\1/')"
[[ "$DNA_PIPELINE_SNAKEMAKE_MAJOR" =~ ^[0-9]+$ ]] && (( DNA_PIPELINE_SNAKEMAKE_MAJOR >= 9 )) || {
    echo "ERROR: Snakemake >=9 is required; found $DNA_PIPELINE_SNAKEMAKE_VERSION." >&2
    exit 2
}


# Force only the output-free all target so publication retries still enter the locked success callback without rerunning scientific dependencies.
dna_pipeline_prepare_common_args() {
    local latency_wait="$1"
    DNA_PIPELINE_COMMON_ARGS=(
        --profile none
        --workflow-profile none
        --keep-going
        --retries 2
        --rerun-incomplete
        --forcerun all
        --rerun-triggers mtime input params code software-env
        --latency-wait "$latency_wait"
        --show-failed-logs
        --software-deployment-method conda
        --conda-frontend conda
    )
}

dna_pipeline_prepare_run_snapshot() {
    local -a snapshot_args
    snapshot_args=(
        --pipeline-root "$DNA_PIPELINE_ROOT"
        --project "$DNA_PIPELINE_PROJECT_DIR"
        --config "$DNA_PIPELINE_WORKFLOW_CONFIG"
        --control-env "$DNA_PIPELINE_CONTROL_ENV"
        --biscuit-env "$DNA_PIPELINE_BISCUIT_ENV"
        --bismark-env "$DNA_PIPELINE_BISMARK_ENV"
        --rastair-env "$DNA_PIPELINE_RASTAIR_ENV"
    )
    if [[ "$DNA_PIPELINE_DATA_MODE" == test ]]; then
        snapshot_args+=(--allow-external-config)
    fi
    DNA_PIPELINE_RUN_SNAPSHOT="$("$DNA_PIPELINE_PYTHON" -m alopex snapshot-create "${snapshot_args[@]}")"
    [[ -f "$DNA_PIPELINE_RUN_SNAPSHOT" ]] || {
        echo "ERROR: run-start snapshot was not created: $DNA_PIPELINE_RUN_SNAPSHOT" >&2
        exit 2
    }
    SNAPSHOT_CONFIG="$(dirname "$DNA_PIPELINE_RUN_SNAPSHOT")/inputs/config.yaml"
    [[ -f "$SNAPSHOT_CONFIG" ]] || {
        echo "ERROR: run snapshot has no config copy: $SNAPSHOT_CONFIG" >&2
        exit 2
    }
    DNA_PIPELINE_DELIVERY_ID="$(basename "$(dirname "$DNA_PIPELINE_RUN_SNAPSHOT")")"
    export DNA_PIPELINE_DELIVERY_ID
    export DNA_PIPELINE_RUN_SNAPSHOT
}

if (( DNA_PIPELINE_READ_ONLY == 1 )); then
    SNAPSHOT_CONFIG="$DNA_PIPELINE_WORKFLOW_CONFIG"
    export DNA_PIPELINE_DELIVERY_ID="dryrun-$$"
else
    dna_pipeline_prepare_run_snapshot
    cleanup_launcher_tmp
fi

# Use the same sealed configuration for executor settings, rule environments, and Snakemake.
DNA_PIPELINE_CONFIG_SCALARS="$("$DNA_PIPELINE_PYTHON" -m alopex config-scalars --config "$SNAPSHOT_CONFIG")"
eval "$DNA_PIPELINE_CONFIG_SCALARS"
DNA_PIPELINE_METHYLATION_BACKEND="$CFG_METHYLATION_BACKEND"
case "$DNA_PIPELINE_METHYLATION_BACKEND" in
    rastair)
        require_environment_tools "$DNA_PIPELINE_RASTAIR_ENV" rastair "${RASTAIR_REQUIRED[@]}"
        DNA_PIPELINE_RULE_ENV="$DNA_PIPELINE_RASTAIR_ENV"
        ;;
    biscuit)
        require_environment_tools "$DNA_PIPELINE_BISCUIT_ENV" biscuit "${BISCUIT_REQUIRED[@]}"
        DNA_PIPELINE_RULE_ENV="$DNA_PIPELINE_BISCUIT_ENV"
        ;;
    bismark)
        require_environment_tools "$DNA_PIPELINE_BISMARK_ENV" bismark "${BISMARK_RUNTIME_REQUIRED[@]}"
        DNA_PIPELINE_RULE_ENV="$DNA_PIPELINE_BISMARK_ENV"
        ;;
    *)
        echo "ERROR: methylation_backend for this protocol must be biscuit, bismark, or rastair." >&2
        exit 2
        ;;
esac
export DNA_PIPELINE_RULE_ENV

DNA_PIPELINE_STATUS_ARGS=(--project "$DNA_PIPELINE_PROJECT_DIR")
if [[ -n "${DNA_PIPELINE_RUN_SNAPSHOT:-}" ]]; then
    DNA_PIPELINE_STATUS_ARGS+=(--current-snapshot "$DNA_PIPELINE_RUN_SNAPSHOT")
fi
DNA_PIPELINE_STATUS_JSON="$("$DNA_PIPELINE_PYTHON" -m alopex project-status "${DNA_PIPELINE_STATUS_ARGS[@]}")"
DNA_PIPELINE_STATUS_LINES="$(pipeline_status_fields "$DNA_PIPELINE_STATUS_JSON")"
DNA_PIPELINE_PROJECT_STATUS="$(printf '%s\n' "$DNA_PIPELINE_STATUS_LINES" | sed -n 1p)"
DNA_PIPELINE_PROJECT_STATUS_REASON="$(printf '%s\n' "$DNA_PIPELINE_STATUS_LINES" | sed -n 2p)"

if [[ "$DNA_PIPELINE_PROJECT_STATUS" == complete_current ]]; then
    printf 'Alopex delivery is complete and current: %s\n' \
        "$DNA_PIPELINE_PROJECT_DIR/03_results/run_manifest.json"
    printf 'No workflow work is required. Snakemake state was left untouched.\n'
    exit 0
elif [[ "$DNA_PIPELINE_PROJECT_STATUS" == resumable ]]; then
    if (( DNA_PIPELINE_READ_ONLY )); then
        printf 'Planning from existing project state: %s\n' "${DNA_PIPELINE_PROJECT_STATUS_REASON:-Snakemake will show the planned jobs.}"
    else
        printf 'Resuming existing project state: %s\n' "${DNA_PIPELINE_PROJECT_STATUS_REASON:-Snakemake will select reusable outputs.}"
    fi
fi

# Executor arguments and launch
# Select the executor by platform. Submit rule jobs even from an existing Slurm allocation.
detect_executor() {
    local system_name
    system_name="$(uname -s)"

    case "$system_name" in
        Darwin) printf '%s\n' local ;;
        Linux)
            if [[ -n "$DNA_PIPELINE_DOCTOR_LOCAL_CORES" ]]; then
                printf '%s\n' local
            else
                printf '%s\n' slurm
            fi ;;
        *) echo "ERROR: unsupported OS: $system_name" >&2; return 2 ;;
    esac
}
DNA_PIPELINE_EXECUTOR="$(detect_executor)"
DNA_PIPELINE_IN_SLURM_ALLOCATION=0
if [[ "$(uname -s)" == Linux && -n "${SLURM_JOB_ID:-}" ]]; then
    DNA_PIPELINE_IN_SLURM_ALLOCATION=1
fi
export DNA_PIPELINE_EXECUTOR DNA_PIPELINE_IN_SLURM_ALLOCATION DNA_PIPELINE_DATA_MODE DNA_PIPELINE_TEST_ROUTE

# Use allocation or host memory as the local mem_mb budget to limit concurrency of large-memory jobs.
dna_pipeline_local_mem_budget_mib() {
    local budget=""
    if [[ "${SLURM_MEM_PER_NODE:-}" =~ ^[1-9][0-9]*$ ]]; then
        budget="$SLURM_MEM_PER_NODE"
    elif [[ "${SLURM_MEM_PER_CPU:-}" =~ ^[1-9][0-9]*$ && "${SLURM_CPUS_ON_NODE:-}" =~ ^[1-9][0-9]*$ ]]; then
        budget=$(( SLURM_MEM_PER_CPU * SLURM_CPUS_ON_NODE ))
    elif [[ "$(uname -s)" == Darwin ]]; then
        # sysconf can report physical page counts and sizes in restricted processes.
        budget="$("$DNA_PIPELINE_PYTHON" -c '
import os
pages = os.sysconf("SC_PHYS_PAGES")
page_size = os.sysconf("SC_PAGE_SIZE")
print(max(0, pages) * max(0, page_size) // (1024 * 1024))
' 2>/dev/null)" || budget=""
    else
        budget=$(( $(awk '/^MemTotal:/ {print $2}' /proc/meminfo 2>/dev/null || echo 0) / 1024 ))
    fi
    [[ "$budget" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: Could not determine the local mem_mb budget." >&2; return 2; }
    echo "$budget"
}

# Configure local execution budgets for macOS and Doctor's small test routes.
prepare_local_executor() {
    local cores mem_budget
    cores="$CFG_LOCAL_CORES"
    [[ -z "$DNA_PIPELINE_DOCTOR_LOCAL_CORES" ]] || cores="$DNA_PIPELINE_DOCTOR_LOCAL_CORES"
    [[ "$cores" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: runtime.local_executor_cores must be positive." >&2; return 2; }
    cores="$("$DNA_PIPELINE_PYTHON" -c 'import sys; from alopex.runtime import effective_cpu_count; print(effective_cpu_count(int(sys.argv[1])))' "$cores")" || return $?
    mem_budget="$(dna_pipeline_local_mem_budget_mib)" || return $?
    DNA_PIPELINE_EXECUTOR_ARGS=(--executor local --cores "$cores" --resources mem_mb="$mem_budget" --default-resources "tmpdir=$DNA_PIPELINE_TMP_LITERAL")
    # MultiQC is Doctor's only run rule. Reuse the control process to avoid a second Python startup and DAG and dependency scan.
    # Start native tools in their rule environments.
    if [[ "$DNA_PIPELINE_DATA_MODE" == test && -n "$DNA_PIPELINE_DOCTOR_LOCAL_CORES" ]]; then
        DNA_PIPELINE_EXECUTOR_ARGS+=(--force-use-threads)
    fi
    DNA_PIPELINE_EXECUTOR_LABEL="local"
    DNA_PIPELINE_EXECUTOR_SUMMARY=("Cores: $cores" "Mem budget: ${mem_budget} MiB")
    export DNA_PIPELINE_LOCAL_CORES="$cores"
}

# Build Slurm submission arguments. The controller remains in the current shell or allocation.
prepare_slurm_executor() {
    local jobs controller_cores account partition qos project_hash plugin_version logdir
    local -a default_resources plugin_args
    command -v sbatch >/dev/null 2>&1 || { echo "ERROR: sbatch not found." >&2; return 127; }
    command -v squeue >/dev/null 2>&1 || { echo "ERROR: squeue not found." >&2; return 127; }
    if (( DNA_PIPELINE_READ_ONLY == 1 )); then
        logdir="$DNA_PIPELINE_RUNTIME_TMP/slurm"
    else
        logdir="$DNA_PIPELINE_PROJECT_DIR/04_logs/slurm"
    fi
    mkdir -p "$logdir"
    # The plugin expands environment variables in path settings. A project-relative path keeps literal dollar signs in the root.
    logdir="${logdir#"$DNA_PIPELINE_PROJECT_DIR"/}"
    jobs="$CFG_SLURM_JOBS"; controller_cores="$CFG_SLURM_CONTROLLER_CORES"
    account="$CFG_SLURM_ACCOUNT"; partition="$CFG_SLURM_PARTITION"; qos="$CFG_SLURM_QOS"
    [[ "$jobs" =~ ^[1-9][0-9]*$ && "$controller_cores" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: invalid Slurm/runtime numeric settings." >&2; return 2; }
    project_hash="$(project_hash8)"
    plugin_version="$("$DNA_PIPELINE_PYTHON" -c 'from importlib.metadata import version;print(version("snakemake-executor-plugin-slurm"))' 2>/dev/null || true)"
    [[ -n "$plugin_version" ]] || { echo "ERROR: SLURM executor plugin is missing." >&2; return 127; }
    default_resources=("tmpdir=$DNA_PIPELINE_TMP_LITERAL")
    if [[ -n "$partition" ]]; then default_resources+=("slurm_partition=$CFG_SLURM_PARTITION_LITERAL"); fi
    if [[ -n "$account" ]]; then default_resources+=("slurm_account=$CFG_SLURM_ACCOUNT_LITERAL"); fi
    # Pass the worker command through the native script's stdin to prevent submit-time expansion of dollar signs or backticks by --wrap.
    plugin_args=(--slurm-jobname-prefix "Alopex_${project_hash}" --slurm-logdir "$logdir" --slurm-delete-logfiles-older-than 0 --slurm-status-command squeue --slurm-pass-command-as-script)
    if [[ -n "${SBATCH_EXCLUDE:-}" ]]; then plugin_args+=(--slurm-exclude-failed-nodes "$SBATCH_EXCLUDE"); fi
    if [[ -z "$account" ]]; then plugin_args+=(--slurm-no-account); fi
    if [[ -n "$qos" ]]; then plugin_args+=(--slurm-qos "$qos"); fi
    DNA_PIPELINE_EXECUTOR_ARGS=(--executor slurm --max-jobs-per-timespan 30/1s --max-status-checks-per-second 5 --scheduler greedy --jobs "$jobs" --local-cores "$controller_cores")
    if (( ${#default_resources[@]} > 0 )); then DNA_PIPELINE_EXECUTOR_ARGS+=(--default-resources "${default_resources[@]}"); fi
    DNA_PIPELINE_EXECUTOR_ARGS+=("${plugin_args[@]}")
    if (( DNA_PIPELINE_IN_SLURM_ALLOCATION == 1 )); then
        DNA_PIPELINE_EXECUTOR_LABEL="slurm (plugin $plugin_version; controller=current allocation ${SLURM_JOB_ID})"
    else
        DNA_PIPELINE_EXECUTOR_LABEL="slurm (plugin $plugin_version; controller=current login shell)"
    fi
    DNA_PIPELINE_EXECUTOR_SUMMARY=("SLURM jobs: $jobs (controller cores=$controller_cores)")
    if [[ -n "${SBATCH_EXCLUDE:-}" ]]; then DNA_PIPELINE_EXECUTOR_SUMMARY+=("SLURM excluded nodes: $SBATCH_EXCLUDE"); fi
}

# Prepare the workflow, working directory, and launch logs, and propagate Snakemake's exit code.
run_workflow() {
    [[ "$CFG_LATENCY_WAIT" =~ ^[0-9]+$ ]] || { echo "ERROR: runtime.latency_wait_seconds must be >=0." >&2; return 2; }
    case "$DNA_PIPELINE_EXECUTOR" in
        local) prepare_local_executor ;;
        slurm) prepare_slurm_executor ;;
    esac
    dna_pipeline_prepare_common_args "$CFG_LATENCY_WAIT"
    echo "INFO: Alopex started. Executor: $DNA_PIPELINE_EXECUTOR_LABEL"
    echo "Config: $DNA_PIPELINE_WORKFLOW_CONFIG"
    echo "Project: $DNA_PIPELINE_PROJECT_DIR"
    echo "Protocol: $CFG_PROTOCOL | Backend: $DNA_PIPELINE_METHYLATION_BACKEND | Reference: $CFG_SPECIES"
    printf '%s\n' "${DNA_PIPELINE_EXECUTOR_SUMMARY[@]}"
    if (( DNA_PIPELINE_READ_ONLY == 0 )); then echo "Run snapshot: $DNA_PIPELINE_RUN_SNAPSHOT"; fi
    if (( DNA_PIPELINE_READ_ONLY == 1 )); then
        cd "$DNA_PIPELINE_RUNTIME_TMP"
    else
        cd "$DNA_PIPELINE_PROJECT_DIR"
    fi
    DNA_PIPELINE_CMD=("$DNA_PIPELINE_SNAKEMAKE" --snakefile "$DNA_PIPELINE_ROOT/core/Snakefile" "${DNA_PIPELINE_EXECUTOR_ARGS[@]}" "${DNA_PIPELINE_COMMON_ARGS[@]}")
    (( DNA_PIPELINE_READ_ONLY == 0 )) || DNA_PIPELINE_CMD+=(--dry-run)
    DNA_PIPELINE_CMD+=(--configfile "$SNAPSHOT_CONFIG")
    run_snakemake_tracked "$DNA_PIPELINE_DELIVERY_ID" "${DNA_PIPELINE_CMD[@]}"
}

run_workflow
