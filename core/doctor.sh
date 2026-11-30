#!/usr/bin/env bash

DOCTOR_SELF_PATH="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/$(basename "${BASH_SOURCE[0]}")"
PIPELINE_ROOT="$(cd -P -- "${DOCTOR_SELF_PATH%/*}/.." && printf '%s.' "$PWD")"
PIPELINE_ROOT="${PIPELINE_ROOT%.}"
if [[ ! -f "$PIPELINE_ROOT/core/doctor.sh" && -n "${DNA_PIPELINE_ROOT:-}" && -f "$DNA_PIPELINE_ROOT/core/doctor.sh" ]]; then
    PIPELINE_ROOT="$DNA_PIPELINE_ROOT"
fi
export DNA_PIPELINE_ROOT="$PIPELINE_ROOT"


# Shared transaction locks and process cleanup
TXN_LOCK_ID=""

doctor_directory_identity() {
    [[ -d "$1" && ! -L "$1" ]] || return 1
    stat -c '%d:%i' -- "$1" 2>/dev/null || stat -f '%d:%i' "$1"
}

# Read the first matching value from a two-column TSV (key\tvalue). Return nonzero if the file is missing.
txn_read_tsv_field() {
    local file="$1" field="$2"
    [[ -f "$file" ]] || return 1
    awk -F '\t' -v key="$field" '$1 == key {print $2; exit}' "$file"
}

txn_lock_hostname() {
    hostname 2>/dev/null || uname -n
}

txn_read_owner_field() {
    txn_read_tsv_field "$1/owner.tsv" "$2"
}

# Check lock-owner liveness with squeue. Declare the owner dead only when the job ended or its ID was reused. Otherwise, keep the result unknown if evidence is insufficient.
txn_slurm_owner_alive() {
    local job_id="$1" lock_started_epoch="$2"
    local squeue_output row state start_epoch
    command -v squeue >/dev/null 2>&1 || { printf 'unknown'; return 0; }
    if ! squeue_output="$(SLURM_TIME_FORMAT='%s' squeue -h -j "$job_id" -o '%T|%S' 2>&1)"; then
        if [[ "$squeue_output" == *"Invalid job id"* ]]; then
            printf 'dead'
        else
            printf 'unknown'
        fi
        return 0
    fi
    row="$(head -n 1 <<<"$squeue_output")"
    [[ -n "$row" ]] || { printf 'dead'; return 0; }
    state="${row%%|*}"
    start_epoch="${row#*|}"
    case "$state" in
        COMPLETED|FAILED|CANCELLED*|TIMEOUT|OUT_OF_MEMORY|BOOT_FAIL|NODE_FAIL|PREEMPTED*|DEADLINE|REVOKED)
            printf 'dead'
            ;;
        PENDING*|CONFIGURING)
            printf 'unknown'
            ;;
        RUNNING)
            [[ "$start_epoch" =~ ^[0-9]+$ && "$lock_started_epoch" =~ ^[0-9]+$ ]] || { printf 'unknown'; return 0; }
            if (( start_epoch <= lock_started_epoch + 60 )); then
                printf 'alive'
            else
                printf 'dead'
            fi
            ;;
        *)
            printf 'unknown'
            ;;
    esac
    return 0
}

# Pin the original lock directory before exclusive recovery. Quarantine only a proven stale lock, leaving any replacement at the same path intact.
txn_try_remove_stale_lock() (
    local lock_dir="$1" owner_host owner_pid owner_job="" owner_started_epoch alive signal_error quarantine="" entry
    local GLOBIGNORE=
    [[ -d "$lock_dir" && ! -L "$lock_dir" ]] || return 1
    cd -P -- "$lock_dir" || return 1
    lock_dir="$PWD"
    mkdir .reclaim 2>/dev/null || return 1
    trap 'rmdir .reclaim 2>/dev/null || true
          if [[ -n "$quarantine" ]]; then rmdir -- "$quarantine/lock" "$quarantine" 2>/dev/null || true; fi' EXIT
    [[ -f owner.tsv && ! -L owner.tsv ]] || return 1
    owner_host="$(txn_read_owner_field . host 2>/dev/null || true)"
    owner_pid="$(txn_read_owner_field . pid 2>/dev/null || true)"
    [[ -n "$owner_host" && "$owner_pid" =~ ^[0-9]+$ ]] || return 1
    if [[ "$owner_host" == "$(txn_lock_hostname)" ]]; then
        if signal_error="$(LC_ALL=C kill -0 "$owner_pid" 2>&1)"; then return 1; fi
        [[ "$signal_error" == *"No such process"* ]] || return 1
    else
        owner_job="$(txn_read_owner_field . slurm_job 2>/dev/null || true)"
        [[ "$owner_job" =~ ^[0-9]+$ ]] || return 1
        owner_started_epoch="$(txn_read_owner_field . started_epoch 2>/dev/null || true)"
        alive="$(txn_slurm_owner_alive "$owner_job" "$owner_started_epoch")"
        [[ "$alive" == "dead" ]] || return 1
    fi
    # A stale owner does not authorize deleting other entries in the lock directory.
    shopt -s dotglob nullglob
    for entry in *; do
        [[ "$entry" == owner.tsv || "$entry" == .reclaim ]] || return 1
    done
    [[ "$lock_dir" -ef . ]] || return 1
    quarantine="$(mktemp -d "${lock_dir}.reclaim.XXXXXX")" || return $?
    mv -- "$lock_dir" "$quarantine/lock" || return $?
    [[ "$quarantine/lock" -ef . ]] || return 1
    rm -- owner.tsv || return $?
    echo "WARNING: Reclaiming a stale transaction lock: $lock_dir (host=$owner_host pid=$owner_pid${owner_job:+ slurm_job=$owner_job})" >&2
    return 0
)

# Use atomic mkdir to reserve the lock. Claim ownership after writing the complete owner record. On failure, clean up only this attempt's directory. A busy lock returns 75.
txn_acquire_lock() {
    local lock_dir="$1" label="${2:-transaction}" attempt owner_host owner_pid owner_job job_state_line
    local owner_record started_utc started_epoch rc lock_id
    owner_host="$(txn_lock_hostname)" || return $?
    started_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)" || return $?
    started_epoch="$(date +%s)" || return $?
    owner_record="$(printf 'pid\t%s\nhost\t%s\nstarted_utc\t%s\nstarted_epoch\t%s\ncommand\t%s\n' \
        "$$" "$owner_host" "$started_utc" "$started_epoch" "$0")" || return $?
    if [[ "${SLURM_JOB_ID:-}" =~ ^[0-9]+$ ]]; then
        owner_record+=$'\nslurm_job\t'"$SLURM_JOB_ID"
    fi
    mkdir -p "$(dirname "$lock_dir")" || return $?
    for attempt in 1 2; do
        if mkdir "$lock_dir" 2>/dev/null; then
            # Shell conditionals suppress errexit. Pin the directory inode for writes and cleanup, and propagate I/O failures explicitly.
            if lock_id="$(
                cd "$lock_dir" || exit $?
                lock_dir="$PWD"
                if doctor_directory_identity . && printf '%s\n' "$owner_record" > owner.tsv; then exit 0; else rc=$?; fi
                if ! { rm -f -- owner.tsv && [[ "$lock_dir" -ef . ]] && rmdir -- "$lock_dir"; }; then
                    echo "WARNING: Could not write the lock owner record or clean up this transaction lock: $lock_dir" >&2
                fi
                exit "$rc"
            )"; then :; else return $?; fi
            TXN_LOCK_ID="$lock_id"
            return 0
        fi
        if (( attempt == 1 )) && txn_try_remove_stale_lock "$lock_dir"; then
            continue
        fi
        owner_host="$(txn_read_owner_field "$lock_dir" host 2>/dev/null || printf '?')"
        owner_pid="$(txn_read_owner_field "$lock_dir" pid 2>/dev/null || printf '?')"
        owner_job="$(txn_read_owner_field "$lock_dir" slurm_job 2>/dev/null || true)"
        echo "ERROR: Another $label is already running." >&2
        echo "  lock : $lock_dir" >&2
        echo "  owner: host=$owner_host pid=$owner_pid${owner_job:+ slurm_job=$owner_job}" >&2
        if [[ "$owner_job" =~ ^[0-9]+$ ]] && command -v squeue >/dev/null 2>&1; then
            job_state_line="$(squeue -h -j "$owner_job" -o '%T on %N (%M)' 2>/dev/null | head -n 1)"
            [[ -n "$job_state_line" ]] && echo "  job  : $owner_job -> $job_state_line" >&2
        fi
        echo "  Hint: Verify the owner and inspect the lock contents before clearing a stale lock." >&2
        return 75
    done
    return 75
}

# Only an owner on this host with PID equal to $$ can remove the lock directory.
txn_release_lock() {
    local lock_dir="$1" owner_host owner_pid owner_record rc
    [[ -n "$TXN_LOCK_ID" ]] || return 0
    if (
        [[ ! -L "$lock_dir" ]] || exit 1
        cd "$lock_dir" || exit $?
        lock_dir="$PWD"
        [[ "$(doctor_directory_identity .)" == "$TXN_LOCK_ID" && -f owner.tsv && ! -L owner.tsv ]] || exit 1
        owner_host="$(txn_read_owner_field . host 2>/dev/null || true)"
        owner_pid="$(txn_read_owner_field . pid 2>/dev/null || true)"
        if [[ "$owner_host" != "$(txn_lock_hostname)" || "$owner_pid" != "$$" ]]; then
            echo "WARNING: The current process does not own the lock. Leaving it in place: $lock_dir" >&2
            exit 1
        fi
        owner_record="$(cat owner.tsv)" || exit $?
        [[ ! -L "$lock_dir" && "$lock_dir" -ef . ]] || exit 1
        # If rmdir fails, restore the owner so the lock can be released or reclaimed when permissions are restored. Avoid recursive deletion.
        rm -f -- owner.tsv || exit $?
        if rmdir -- "$lock_dir"; then exit 0; else rc=$?; fi
        if ! printf '%s\n' "$owner_record" > owner.tsv; then
            echo "WARNING: Could not restore the transaction lock owner record: $lock_dir" >&2
        fi
        exit "$rc"
    ); then :; else
        rc=$?
        echo "WARNING: Could not release the transaction lock: $lock_dir" >&2
        return "$rc"
    fi
    TXN_LOCK_ID=""
}

txn_pid_is_running() {
    kill -0 "$1" 2>/dev/null
}

# Poll for PID exit until the grace period expires. Reap the process if it is a child of this shell.
txn_wait_for_pid_exit() {
    local pid="$1" grace_seconds="$2" deadline now
    deadline=$(($(date +%s)+grace_seconds))
    while txn_pid_is_running "$pid"; do
        now="$(date +%s)"
        (( now < deadline )) || return 1
        sleep 0.1
    done
    wait "$pid" 2>/dev/null || true
    return 0
}

# Signal a process tree. For KILL, recursively signal descendants before the parent.
txn_signal_process_tree() {
    local pid="$1" signal_name="$2" child
    if [[ "$signal_name" == KILL ]] && command -v pgrep >/dev/null 2>&1; then
        for child in $(pgrep -P "$pid" 2>/dev/null || true); do
            [[ "$child" =~ ^[0-9]+$ ]] || continue
            txn_signal_process_tree "$child" "$signal_name"
        done
    fi
    kill -s "$signal_name" "$pid" 2>/dev/null || true
}

# Bound termination with TERM, a grace period, and KILL. Log to stderr so callers can redirect all output together.
txn_terminate_pid_bounded() {
    local pid="$1" label="$2" grace_seconds="${3:-15}" term_already_sent="${4:-0}"
    [[ "$grace_seconds" =~ ^[1-9][0-9]*$ ]] || grace_seconds=15
    [[ "$pid" =~ ^[0-9]+$ ]] || return 0
    if ! txn_pid_is_running "$pid"; then
        wait "$pid" 2>/dev/null || true
        return 0
    fi
    if (( term_already_sent == 0 )); then
        printf 'Sending TERM to %s (pid=%s)\n' "$label" "$pid" >&2
        txn_signal_process_tree "$pid" TERM
    fi
    if txn_wait_for_pid_exit "$pid" "$grace_seconds"; then
        return 0
    fi
    printf '%s did not exit within %ss. Sending KILL (pid=%s)\n' \
        "$label" "$grace_seconds" "$pid" >&2
    txn_signal_process_tree "$pid" KILL
    if ! txn_wait_for_pid_exit "$pid" 2; then
        printf 'WARNING: %s pid=%s is still running after KILL.\n' "$label" "$pid" >&2
    fi
}

# Environment roles and required tools
CONTROL_RUNTIME_REQUIRED=(
    bin/python
    bin/snakemake
    bin/conda
)

CONTROL_REQUIRED=(
    "${CONTROL_RUNTIME_REQUIRED[@]}"
    bin/cargo
    bin/rustc
)

BISCUIT_REQUIRED=(
    bin/python
    bin/biscuit
    bin/dupsifter
    bin/cutadapt
    bin/samtools
    bin/bgzip
    bin/tabix
    bin/awk
    bin/multiqc
    bin/zstd
    bin/gzip
)

BISMARK_RUNTIME_REQUIRED=(
    bin/python
    bin/bismark
    bin/bowtie2
    bin/cutadapt
    bin/samtools
    bin/awk
    bin/multiqc
    bin/zstd
    bin/gzip
)

BISMARK_REQUIRED=(
    "${BISMARK_RUNTIME_REQUIRED[@]}"
    bin/bismark_genome_preparation
    bin/bowtie2-build
)

RASTAIR_REQUIRED=(bin/python bin/bwa bin/rastair bin/cutadapt bin/samtools bin/awk bin/multiqc bin/zstd bin/gzip)

NOTEBOOK_REQUIRED=(
    bin/python
    bin/jupyter
    bin/jupyter-lab
)

doctor_usage() {
    cat <<'EOF'
Alopex Doctor

Usage:
  bash core/doctor.sh                      Check or repair the installation and run the three-route regression.
  bash core/doctor.sh <conda|reference|demux> [--check]   Build or check one stage.
  bash core/doctor.sh download             Warm the Conda package and Cargo dependency caches (internet access required).
EOF
}


# Conda environment creation and release publication
CONDA_ROOT="$PIPELINE_ROOT/conda"

RELEASE_STORE="$CONDA_ROOT/releases"

CURRENT_RELEASE="$CONDA_ROOT/current"

PACKAGE_CACHE="$CONDA_ROOT/package_cache"

SETUP_HOME="$CONDA_ROOT/setup_home"
SETUP_ENVS="$CONDA_ROOT/setup_envs"
SETUP_CACHE="$CONDA_ROOT/setup_cache"
SETUP_CONFIG="$CONDA_ROOT/setup_config"

CLEAN_ENVIRONMENT=(
    -u CONDA_PREFIX
    -u CONDA_PREFIX_1
    -u CONDA_DEFAULT_ENV
    -u CONDA_PROMPT_MODIFIER
    -u CONDA_SHLVL
    -u CONDA_EXE
    -u CONDA_PYTHON_EXE
    -u CONDA_ROOT_PREFIX
    -u CONDARC

    -u CONDA_SUBDIR
    -u CONDA_OVERRIDE_ARCHSPEC
    -u CONDA_OVERRIDE_CUDA
    -u CONDA_OVERRIDE_GLIBC
    -u CONDA_OVERRIDE_LINUX
    -u _CE_CONDA
    -u _CE_M

    -u PYTHONHOME
    -u PYTHONPATH
    -u PYTHONSTARTUP
    -u PYTHONUSERBASE
    -u VIRTUAL_ENV

    -u LD_LIBRARY_PATH
    -u LD_PRELOAD
    -u LIBRARY_PATH
    -u PKG_CONFIG_PATH
    -u DYLD_LIBRARY_PATH
    -u CMAKE_PREFIX_PATH
    -u CONDA_BUILD_SYSROOT
    -u CONDA_TOOLCHAIN_BUILD
    -u CONDA_TOOLCHAIN_HOST
    -u JAVA_LD_LIBRARY_PATH

    HOME="$SETUP_HOME"
    XDG_CACHE_HOME="$SETUP_CACHE"
    XDG_CONFIG_HOME="$SETUP_CONFIG"

    CONDA_PKGS_DIRS="$PACKAGE_CACHE"
    CONDA_ENVS_PATH="$SETUP_ENVS"
    # Use only the channels exported in the YAML and recheck the freshness of sharded repodata.
    CONDA_CHANNELS=
    CONDA_REPODATA_USE_SHARDS=true
    CONDA_LOCAL_REPODATA_TTL=0
)

ENVIRONMENT_LOCK="$CONDA_ROOT/.locks/environments.lock.d"

ENVS_SPEC="$PIPELINE_ROOT/core/envs.yaml"
ENVS_BUILD_DIR="$CONDA_ROOT/.build/env-specs"

usage_conda() {
    cat <<'USAGE'
Usage:
  bash core/doctor.sh conda [--check]

Environment setup:
  Find an existing working Conda installation to use as Seed Conda.
  Seed Conda creates only the candidate control environment.
  The resulting control environment must include Conda >=26. Its Conda creates the biscuit (including Dupsifter), bismark, rastair, and notebook environments.
  Recreate changed environments and link to unchanged, healthy environments from the new release. Switch conda/current atomically after all checks pass.

Seed Conda search order:
  1. Conda in the pipeline's current/control environment.
  2. The current shell's $CONDA_PREFIX/bin/conda.
  3. The conda executable on PATH.

The command exits with an error if no usable Conda installation is found.
Install Miniforge or Conda separately before running this command.
Conda paths are discovered automatically.

Options:
  --check
      Validate conda/current, the release manifest, all five environment identities,
      the YAML specification SHA, installed package versions, platform, and required executables.
      This check is read-only. Creation and repair run the full import and CLI smoke tests.

  -h, --help
      Show this help.

For environment status, automatic repair, and other system checks, run:
  bash core/doctor.sh
USAGE
}

CHECK_ONLY=0

HOST_PATH="/opt/homebrew/bin:/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin"


run_in_sanitized_environment() {
    local executable_dir="$1"
    shift
    env \
        "${CLEAN_ENVIRONMENT[@]}" \
        PATH="$executable_dir:$HOST_PATH" \
        PYTHONNOUSERSITE=1 \
        "$@"
}

native_conda_subdir() {
    local system machine
    system="$(uname -s)"
    machine="$(uname -m)"

    case "$system/$machine" in
        Linux/x86_64|Linux/amd64)
            printf 'linux-64\n'
            ;;
        Linux/aarch64|Linux/arm64)
            printf 'linux-aarch64\n'
            ;;
        Darwin/arm64)
            printf 'osx-arm64\n'
            ;;
        Darwin/x86_64)
            printf 'osx-64\n'
            ;;
        *)
            echo "ERROR: Unsupported platform: $system/$machine" >&2
            return 2
            ;;
    esac
}
NATIVE_SUBDIR="$(native_conda_subdir)"


# Run env-spec with Python from the new control environment, the existing control environment, or the verified seed. The host PATH is unnecessary.
envs_spec_python() {
    if [[ -x "${CONDA_PYTHON_BIN:-}" ]]; then
        printf '%s\n' "$CONDA_PYTHON_BIN"
    elif [[ -x "$CONDA_ROOT/current/control/bin/python" ]]; then
        printf '%s\n' "$CONDA_ROOT/current/control/bin/python"
    else
        seed_python_path "$SEED_CONDA_DIR"
    fi
}

# Extract one role to a standalone specification for conda env create.
extract_env_spec() {
    local role="$1" dst python_bin
    dst="$ENVS_BUILD_DIR/$role.yaml"
    mkdir -p "$ENVS_BUILD_DIR" || return $?
    python_bin="$(envs_spec_python)" || return $?
    PYTHONPATH="$PIPELINE_ROOT/core" "$python_bin" -m alopex env-spec \
        --envs "$ENVS_SPEC" --role "$role" --destination "$dst" >&2 || return $?
    printf '%s\n' "$dst"
}

require_specification() {
    [[ -f "$1" ]] || {
        echo "ERROR: Missing Conda environment specification: $1" >&2
        return 2
    }
}


prefix_has_tools() {
    local prefix="$1" relative
    shift

    for relative in "$@"; do
        [[ -x "$prefix/$relative" ]] || return 1
    done
}

prefix_python_imports() {
    local prefix="$1"
    shift

    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/python" - "$@" <<'PY' >/dev/null 2>&1
import importlib
import sys

for module_name in sys.argv[1:]:
    importlib.import_module(module_name)
PY
}

# Ignore noarch packages. Fail if any platform-specific package comes from another platform, such as linux-64 or osx-arm64.
prefix_matches_native_platform() {
    local prefix="$1"
    local python="$prefix/bin/python"

    [[ -x "$python" ]] || return 1

    run_in_sanitized_environment "$prefix/bin" "$python" - "$prefix" "$NATIVE_SUBDIR" <<'PY' >/dev/null 2>&1
import json
import pathlib
import sys

prefix = pathlib.Path(sys.argv[1])
expected = sys.argv[2]
meta_dir = prefix / "conda-meta"
seen_native = False

for path in meta_dir.glob("*.json"):
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        raise SystemExit(1)
    subdir = payload.get("subdir")
    if not subdir or subdir == "noarch":
        continue
    seen_native = True
    if subdir != expected:
        raise SystemExit(1)

raise SystemExit(0 if seen_native else 1)
PY
}

# Allow five minutes for Conda cold starts on shared storage. Preserve the probe's exit status.
run_conda_probe() {
    local executable="$1" executable_dir rc
    shift
    executable_dir="$(cd "$(dirname "$executable")" && pwd -P)"

    if command -v timeout >/dev/null 2>&1; then
        if run_in_sanitized_environment "$executable_dir" timeout 300s "$executable" "$@"; then
            return 0
        else
            rc=$?
        fi
    else
        if run_in_sanitized_environment "$executable_dir" "$executable" "$@"; then
            return 0
        else
            rc=$?
        fi
    fi
    printf 'ERROR: Conda probe failed (rc=%s): %s %s\n' "$rc" "$executable" "$*" >&2
    return "$rc"
}

seed_python_path() {
    local conda_dir="$1" python
    python="$conda_dir/python"

    if [[ ! -x "$python" && "$(basename "$conda_dir")" == "condabin" ]]; then
        python="$(cd "$conda_dir/../bin" && pwd -P)/python"
    fi

    [[ -x "$python" ]] || return 1
    printf '%s\n' "$python"
}

validate_seed_conda_path() {
    local candidate="$1" version_output configuration

    [[ "$candidate" == /* ]] || return 1
    [[ "$(basename "$candidate")" == "conda" ]] || return 1
    [[ -f "$candidate" && -x "$candidate" ]] || return 1

    version_output="$(run_conda_probe "$candidate" --version 2>&1)" || return 1
    printf '%s\n' "$version_output" | grep -Eq '^conda[[:space:]]+[0-9]+' || return 1

    # Avoid enumerating all registered environments with info --json when only two resolved configuration values are needed for creation.
    configuration="$(run_conda_probe "$candidate" config --show pkgs_dirs subdir --json)" || return 1
    SEED_CONDA_DIR="$(cd "$(dirname "$candidate")" && pwd -P)" || return $?
    SEED_CONDA="$SEED_CONDA_DIR/$(basename "$candidate")"
    SEED_CONFIG_JSON="$configuration"
}
resolve_seed_conda() {
    local candidate=""
    SEED_CONDA=""
    SEED_CONDA_DIR=""
    SEED_CONFIG_JSON=""

    candidate="$CURRENT_RELEASE/control/bin/conda"
    if validate_seed_conda_path "$candidate" 2>/dev/null; then
        echo "Using the current Pipeline control Conda as the seed: $SEED_CONDA" >&2
        return 0
    fi

    if [[ -n "${CONDA_PREFIX:-}" && -e "$CONDA_PREFIX/bin/conda" ]]; then
        candidate="$CONDA_PREFIX/bin/conda"
        if validate_seed_conda_path "$candidate" 2>/dev/null; then
            echo "Using Conda from the active CONDA_PREFIX as the seed: $SEED_CONDA" >&2
            return 0
        fi
    fi

    candidate="$(type -P conda 2>/dev/null || true)"
    if [[ -n "$candidate" ]]; then
        candidate="$(cd "$(dirname "$candidate")" 2>/dev/null && printf '%s/%s\n' "$(pwd -P)" "$(basename "$candidate")")" || candidate=""
        if [[ -n "$candidate" ]]; then
            if validate_seed_conda_path "$candidate" 2>/dev/null; then
                echo "Using Conda from PATH as the seed: $SEED_CONDA" >&2
                return 0
            fi
        fi
    fi

    echo "ERROR: No working Conda executable found." >&2
    echo "  core/doctor.sh conda checked:" >&2
    echo "    1. conda/current/control/bin/conda" >&2
    echo "    2. \$CONDA_PREFIX/bin/conda (when a Conda environment is active)" >&2
    echo "    3. The Conda executable on PATH" >&2
    echo "  Install or configure a working Conda before retrying." >&2
    return 127
}

validate_seed_context() {
    local seed_python

    seed_python="$(seed_python_path "$SEED_CONDA_DIR")" || {
        echo "ERROR: The seed Conda installation has no Python in its prefix." >&2
        return 1
    }

    printf '%s\n' "$SEED_CONFIG_JSON" | run_in_sanitized_environment "$SEED_CONDA_DIR" \
        "$seed_python" -c '
import json
import sys

expected_cache = sys.argv[1]
expected_subdir = sys.argv[2]
payload = json.load(sys.stdin)

actual_cache = payload.get("pkgs_dirs")
if actual_cache != [expected_cache]:
    raise SystemExit(
        "ERROR: The seed Conda package cache is outside the Pipeline private directory: "
        f"expected={[expected_cache]!r}, actual={actual_cache!r}"
    )

actual_subdir = payload.get("subdir")
if actual_subdir and actual_subdir != expected_subdir:
    raise SystemExit(
        "ERROR: The seed Conda platform does not match: "
        f"expected={expected_subdir!r}, actual={actual_subdir!r}"
    )

print(f"Seed package cache: {expected_cache}", file=sys.stderr)
print(f"Native Conda subdir: {expected_subdir}", file=sys.stderr)
' "$PACKAGE_CACHE" "$NATIVE_SUBDIR"
}
new_release_id() {
    printf '%s-%s\n' "$(date -u +%Y%m%dT%H%M%SZ)" "$$"
}

# Share environment creation logic. The seed bootstraps control, whose libmamba creates the other roles.
create_conda_environment() {
    local target="$1" role="$2" conda_bin conda_dir specification help_text
    local -a create_args=(env create)
    specification="$(extract_env_spec "$role")" || return $?
    if [[ "$role" == control ]]; then
        conda_bin="$SEED_CONDA"
        conda_dir="$SEED_CONDA_DIR"
    else
        conda_bin="$CONTROL_CONDA"
        conda_dir="$CONTROL_CONDA_DIR"
        create_args+=(--solver libmamba)
    fi
    echo "Creating a candidate $role environment with Conda: $target"
    echo "  conda        : $conda_bin"
    echo "  specification: $specification"
    help_text="$(run_conda_probe "$conda_bin" env create --help)" || return $?
    if [[ "$help_text" == *"--format"* ]]; then
        create_args+=(--format environment-yaml)
    fi

    # Apply the native CPU budget only to the environment creation subprocess. compileall's per-file list is unaffected by -j.
    env \
        "${CLEAN_ENVIRONMENT[@]}" \
        CONDA_ALWAYS_YES=true \
        CONDA_DEFAULT_THREADS=1 \
        CONDA_EXECUTE_THREADS=4 \
        CONDA_FETCH_THREADS=1 \
        CONDA_REMOTE_MAX_RETRIES=5 \
        CONDA_REPODATA_THREADS=4 \
        CONDA_VERIFY_THREADS=4 \
        PATH="$conda_dir:$HOST_PATH" \
        PYTHONNOUSERSITE=1 \
        PYTHON_CPU_COUNT=4 \
        "$conda_bin" \
            "${create_args[@]}" \
            --prefix "$target" \
            --file "$specification"
}
validate_control_conda() {
    local prefix="$1" conda_bin="$1/bin/conda" version_output major
    [[ -x "$conda_bin" ]] || return 1
    version_output="$(run_in_sanitized_environment "$prefix/bin" "$conda_bin" --version 2>&1)" || return 1
    major="$(printf '%s\n' "$version_output" | sed -nE 's/^conda[[:space:]]+([0-9]+)(\..*)?$/\1/p' | head -n1)"
    [[ "$major" =~ ^[0-9]+$ ]] && (( major >= 26 )) || return 1
}

smoke_control() {
    local prefix="$1" version major
    prefix_has_tools "$prefix" "${CONTROL_REQUIRED[@]}" || return 1
    prefix_matches_native_platform "$prefix" || return 1
    validate_control_conda "$prefix" || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/python" - <<'PY' >/dev/null || return 1
from importlib.metadata import version
import jsonschema
import yaml
version("snakemake")
version("snakemake-executor-plugin-slurm")
PY
    version="$(run_in_sanitized_environment "$prefix/bin" "$prefix/bin/snakemake" --version | head -n1)" || return 1
    major="$(printf '%s' "$version" | sed -E 's/^([0-9]+).*/\1/')"
    [[ "$major" =~ ^[0-9]+$ ]] && (( major >= 9 )) || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/cargo" --version >/dev/null 2>&1 || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/rustc" --version >/dev/null 2>&1 || return 1
}

smoke_biscuit() {
    local prefix="$1"
    prefix_has_tools "$prefix" "${BISCUIT_REQUIRED[@]}" || return 1
    prefix_matches_native_platform "$prefix" || return 1
    prefix_python_imports "$prefix" yaml || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/biscuit" version >/dev/null 2>&1 || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/dupsifter" --version >/dev/null 2>&1 || return 1
}

smoke_bismark() {
    local prefix="$1"
    prefix_has_tools "$prefix" "${BISMARK_REQUIRED[@]}" || return 1
    prefix_matches_native_platform "$prefix" || return 1
    prefix_python_imports "$prefix" yaml pysam rapidgzip || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/bismark" --version >/dev/null 2>&1 || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/bismark" prepare --help >/dev/null 2>&1 || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/bismark_genome_preparation" --help >/dev/null 2>&1 || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/bowtie2" --version >/dev/null 2>&1 || return 1
}

# Verify the TAPS toolchain and the pinned Rastair version.
smoke_rastair() {
    local prefix="$1"
    prefix_has_tools "$prefix" "${RASTAIR_REQUIRED[@]}" || return 1
    prefix_matches_native_platform "$prefix" || return 1
    prefix_python_imports "$prefix" yaml pysam || return 1
    [[ "$(run_in_sanitized_environment "$prefix/bin" "$prefix/bin/rastair" --version)" == "rastair 2.2.0" ]] || return 1
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/rastair" call --help >/dev/null || return 1
}

smoke_notebook() {
    local prefix="$1"
    prefix_has_tools "$prefix" "${NOTEBOOK_REQUIRED[@]}" || return 1
    prefix_matches_native_platform "$prefix" || return 1
    # Use the same interpreter for the import probe, and run the installed Jupyter entrypoint to check its own exit path.
    run_in_sanitized_environment "$prefix/bin" "$prefix/bin/python" - "$prefix/bin/jupyter" <<'PY' >/dev/null || return 1
import importlib
import runpy
import sys

for module_name in (
    "anndata", "backports.zstd", "IPython", "ipykernel", "jupyterlab", "matplotlib", "numba", "numpy", "packaging",
    "pandas", "h5py", "sklearn", "scipy.sparse", "seaborn", "yaml",
):
    importlib.import_module(module_name)
entry = sys.argv[1]
sys.argv = [entry, "--version"]
runpy.run_path(entry, run_name="__main__")
PY
}

retry_transient_create() {
    local label="$1" target="$2"; shift 2
    local attempt=1 max_attempts=3
    while true; do
        if "$@"; then
            return 0
        fi
        if (( attempt >= max_attempts )); then
            return 1
        fi
        echo "WARNING: Conda failed to create $label. Removing the incomplete prefix and retrying ($attempt/$max_attempts)..." >&2
        rm -rf -- "$target" || return $?
        sleep $(( attempt * 3 ))
        attempt=$((attempt + 1))
    done
}
create_or_reuse_role() {
    local role="$1" target="$2" smoke_fn="$3"
    local current_prefix="$CURRENT_RELEASE/$role"

    if [[ -L "$CURRENT_RELEASE" && -x "$CURRENT_RELEASE/control/bin/python" && -d "$current_prefix" ]]; then
        if run_conda_state_cli "$CURRENT_RELEASE/control/bin/python" env-reusable \
            "$current_prefix" --envs "$ENVS_SPEC" --role "$role" >/dev/null 2>&1 \
            && "$smoke_fn" "$current_prefix" >/dev/null 2>&1; then
            local resolved_current_prefix
            resolved_current_prefix="$(cd "$current_prefix" && pwd -P)" || return $?
            ln -s "$resolved_current_prefix" "$target" || return $?
            echo "Reusing unchanged $role environment: $resolved_current_prefix"
            return 0
        fi
    fi

    echo "Creating or updating $role environment: $target"
    retry_transient_create "$role" "$target" create_conda_environment "$target" "$role" || return $?
    # Check each role once when it is created or reused. A failed check prevents sealing and publication.
    "$smoke_fn" "$target"
}

create_all_other_envs() {
    echo "Creating the remaining Conda environments as needed for BISCUIT, Bismark, Rastair, and notebooks."
    create_or_reuse_role biscuit "$BISCUIT_TARGET" smoke_biscuit || return 1
    create_or_reuse_role bismark "$BISMARK_TARGET" smoke_bismark || return 1
    create_or_reuse_role rastair "$RASTAIR_TARGET" smoke_rastair || return 1
    create_or_reuse_role notebook "$NOTEBOOK_TARGET" smoke_notebook || return 1
}

NEW_RELEASE_PATH=""
CONTROL_TARGET=""
BISCUIT_TARGET=""
BISMARK_TARGET=""
RASTAIR_TARGET=""
NOTEBOOK_TARGET=""
CONTROL_CONDA=""
CONTROL_CONDA_DIR=""
CONDA_PYTHON_BIN=""

# Derive all Conda transaction paths once from the allocated release root.
set_conda_release_targets() {
    [[ -n "${NEW_RELEASE_PATH:-}" ]] || {
        echo "ERROR: No path was assigned to the Conda release." >&2
        return 2
    }
    case "$NEW_RELEASE_PATH" in
        "$RELEASE_STORE/"*) ;;
        *)
            echo "ERROR: Conda release path is outside the managed directory: $NEW_RELEASE_PATH" >&2
            return 2
            ;;
    esac
    CONTROL_TARGET="$NEW_RELEASE_PATH/control"
    BISCUIT_TARGET="$NEW_RELEASE_PATH/biscuit"
    BISMARK_TARGET="$NEW_RELEASE_PATH/bismark"
    RASTAIR_TARGET="$NEW_RELEASE_PATH/rastair"
    NOTEBOOK_TARGET="$NEW_RELEASE_PATH/notebook"
    CONTROL_CONDA="$CONTROL_TARGET/bin/conda"
    CONTROL_CONDA_DIR="$CONTROL_TARGET/bin"
    CONDA_PYTHON_BIN="$CONTROL_TARGET/bin/python"
}

current_points_to_new_release() {
    [[ -n "${NEW_RELEASE_PATH:-}" ]] || return 1
    [[ -L "$CURRENT_RELEASE" ]] || return 1
    [[ "$(readlink "$CURRENT_RELEASE" 2>/dev/null || true)" == "$NEW_RELEASE_PATH" ]]
}

cleanup_setup_transaction() {
    local exit_status=$?
    trap - EXIT

    if [[ -n "${NEW_RELEASE_PATH:-}" ]] && ! current_points_to_new_release; then
        case "$NEW_RELEASE_PATH" in
            "$RELEASE_STORE/"*"-$$")
                if [[ -d "$NEW_RELEASE_PATH" ]]; then
                    echo "Removing the unpublished release: $NEW_RELEASE_PATH" >&2
                    rm -rf -- "$NEW_RELEASE_PATH" || true
                fi
                ;;
            *)
                echo "WARNING: Refusing to remove a release owned by another transaction: $NEW_RELEASE_PATH" >&2
                ;;
        esac
    fi

    txn_release_lock "$ENVIRONMENT_LOCK" || true
    exit "$exit_status"
}

# Run the environment identity and release status CLI with the selected Python in a sanitized environment.
run_conda_state_cli() {
    local python_bin="$1"
    shift
    env \
        -u PYTHONHOME -u PYTHONSTARTUP -u PYTHONUSERBASE -u VIRTUAL_ENV \
        PYTHONPATH="$PIPELINE_ROOT/core" \
        PYTHONNOUSERSITE=1 \
        PYTHONDONTWRITEBYTECODE=1 \
        "$python_bin" -m alopex "$@"
}

check_current_release() {
    local control="$CURRENT_RELEASE/control"
    local biscuit="$CURRENT_RELEASE/biscuit"
    local bismark="$CURRENT_RELEASE/bismark"
    local notebook="$CURRENT_RELEASE/notebook"
    local rastair="$CURRENT_RELEASE/rastair"
    local python_bin="$control/bin/python"

    [[ -L "$CURRENT_RELEASE" ]] || { echo "ERROR: conda/current is missing or is not a symbolic link." >&2; return 1; }
    [[ -x "$python_bin" ]] || { echo "ERROR: Python is missing from current/control." >&2; return 1; }

    run_conda_state_cli "$python_bin" env-validate \
        "$CURRENT_RELEASE" "$NATIVE_SUBDIR" --envs "$ENVS_SPEC" --installed >/dev/null || return 1

    # Creation and repair already run full smoke tests. Read-only checks skip repeat imports and Notebook CLI launches.
    prefix_has_tools "$control" "${CONTROL_REQUIRED[@]}" || return 1
    prefix_has_tools "$biscuit" "${BISCUIT_REQUIRED[@]}" || return 1
    prefix_has_tools "$bismark" "${BISMARK_REQUIRED[@]}" || return 1
    prefix_has_tools "$rastair" "${RASTAIR_REQUIRED[@]}" || return 1
    prefix_has_tools "$notebook" "${NOTEBOOK_REQUIRED[@]}" || return 1
    echo "READY: The current Conda release passed identity, package, executable, and $NATIVE_SUBDIR platform checks."
}

record_new_environment() {
    local prefix="$1" role="$2"
    echo "Recording the $role thin environment identity."
    run_conda_state_cli "$CONDA_PYTHON_BIN" env-record \
        "$prefix" --envs "$ENVS_SPEC" --role "$role" >/dev/null
}


finalize_release() {
    run_conda_state_cli "$CONDA_PYTHON_BIN" env-finalize \
        "$NEW_RELEASE_PATH" "$RELEASE_ID" "$NATIVE_SUBDIR" >/dev/null
}

publish_release() {
    run_conda_state_cli "$CONDA_PYTHON_BIN" env-publish \
        "$CURRENT_RELEASE" "$NEW_RELEASE_PATH" >/dev/null
}


# Keep the current and previous releases and the actual directories for their reused roles, so cleanup leaves no dangling links.
prune_superseded_releases() {
    local previous="$1" candidate release prefix resolved referenced physical_store scan_index=0 remaining_index
    local GLOBIGNORE=
    local -a kept=("$NEW_RELEASE_PATH")
    local -a remaining=()
    [[ -d "$RELEASE_STORE" ]] || return 0
    physical_store="$(cd -P -- "$RELEASE_STORE" && printf '%s.' "$PWD")" || return $?
    physical_store="${physical_store%.}"
    # Get the previous release from the locked publication transaction. An interrupted candidate may also have been sealed, so names alone are insufficient.
    if [[ -n "$previous" && -d "$previous" ]]; then
        previous="$(cd -P -- "$previous" && printf '%s.' "$PWD")" || return $?
        previous="${previous%.}"
        case "$previous" in
            "$physical_store"/*)
                previous="$RELEASE_STORE/${previous#"$physical_store"/}"
                kept+=("$previous")
                ;;
        esac
    fi
    # Avoid line-based find/sort lists. A newline in a path could make cleanup mistake a sibling directory for an old release.
    for candidate in "$RELEASE_STORE"/20*; do
        [[ -d "$candidate" && ! -L "$candidate" && "$candidate" != "$NEW_RELEASE_PATH" ]] || continue
        remaining+=("$candidate")
    done
    while (( scan_index < ${#kept[@]} )); do
        release="${kept[$scan_index]}"
        scan_index=$((scan_index + 1))
        for prefix in "$release"/*; do
            [[ -L "$prefix" && -d "$prefix" ]] || continue
            resolved="$(cd -P -- "$prefix" && printf '%s.' "$PWD")" || return $?
            resolved="${resolved%.}"
            case "$resolved" in
                "$physical_store"/*/*)
                    # Resolve symlinks in the Conda parent directory to establish ownership, then map back to the corresponding path in the candidate.
                    resolved="$RELEASE_STORE/${resolved#"$physical_store"/}"
                    resolved="${resolved%/*}"
                    referenced=0
                    for candidate in "${kept[@]}"; do
                        [[ "$candidate" != "$resolved" ]] || { referenced=1; break; }
                    done
                    (( referenced == 1 )) || kept+=("$resolved")
                    ;;
            esac
        done
    done
    for (( remaining_index=0; remaining_index < ${#remaining[@]}; remaining_index++ )); do
        candidate="${remaining[$remaining_index]}"
        referenced=0
        for release in "${kept[@]}"; do
            [[ "$candidate" != "$release" ]] || { referenced=1; break; }
        done
        (( referenced == 0 )) || continue
        echo "Removing an expired Conda release: $candidate"
        rm -rf -- "$candidate" || true
    done
}


# Conda entrypoint. The dispatcher calls this function, which starts in strict shell mode.
run_conda_section() {
    set -euo pipefail
    local previous_release_path=""
    CHECK_ONLY=0
    NEW_RELEASE_PATH=""
    CONTROL_TARGET=""
    BISCUIT_TARGET=""
    BISMARK_TARGET=""
    RASTAIR_TARGET=""
    NOTEBOOK_TARGET=""
    CONTROL_CONDA=""
    CONTROL_CONDA_DIR=""
    CONDA_PYTHON_BIN=""
    while (( $# > 0 )); do
        case "$1" in
            --check)
                CHECK_ONLY=1
                ;;
            -h|--help|help)
                usage_conda
                return 0
                ;;
            *)
                echo "ERROR: Unknown argument for core/doctor.sh conda: $1" >&2
                echo "core/doctor.sh conda finds the seed Conda automatically. Run core/doctor.sh to check and repair all components." >&2
                usage_conda >&2
                return 2
                ;;
        esac
        shift
    done
    if [[ "$(uname -s)" == Linux && -n "${SLURM_JOB_ID:-}" && "$CHECK_ONLY" != 1 ]]; then
        echo "ERROR: Inside a Slurm compute job, core/doctor.sh conda allows only --check." >&2
        echo "Exit the Slurm job and run the following command on the HPC login node:" >&2
        echo "  bash core/doctor.sh conda" >&2
        return 2
    fi
    unset PYTHONHOME PYTHONPATH PYTHONSTARTUP PYTHONUSERBASE VIRTUAL_ENV || true
    unset LD_LIBRARY_PATH LD_PRELOAD LIBRARY_PATH PKG_CONFIG_PATH || true
    unset DYLD_LIBRARY_PATH CMAKE_PREFIX_PATH || true
    export PYTHONNOUSERSITE=1
    require_specification "$ENVS_SPEC"
    if (( CHECK_ONLY == 1 )); then
        if check_current_release; then
            return 0
        else
            rc=$?
            exit "$rc"
        fi
    fi
    mkdir -p \
        "$CONDA_ROOT" \
        "$PACKAGE_CACHE" \
        "$SETUP_HOME" \
        "$SETUP_ENVS" \
        "$SETUP_CACHE" \
        "$SETUP_CONFIG"
    resolve_seed_conda || return $?
    export PATH="$SEED_CONDA_DIR:$HOST_PATH"
    validate_seed_context
    txn_acquire_lock "$ENVIRONMENT_LOCK" "setup_conda transaction"
    trap cleanup_setup_transaction EXIT
    if [[ -e "$CURRENT_RELEASE" && ! -L "$CURRENT_RELEASE" ]]; then
        echo "ERROR: conda/current exists but is not a symbolic link." >&2
        return 1
    fi
    mkdir -p "$RELEASE_STORE"
    RELEASE_ID="$(new_release_id)"
    NEW_RELEASE_PATH="$RELEASE_STORE/$RELEASE_ID"
    set_conda_release_targets
    if [[ -e "$NEW_RELEASE_PATH" || -L "$NEW_RELEASE_PATH" ]]; then
        echo "ERROR: Conda release path already exists: $NEW_RELEASE_PATH" >&2
        return 1
    fi
    mkdir "$NEW_RELEASE_PATH"
    echo "Creating an incremental Conda release: $NEW_RELEASE_PATH"
    if [[ -L "$CURRENT_RELEASE" && -x "$CURRENT_RELEASE/control/bin/python" ]] \
        && run_conda_state_cli "$CURRENT_RELEASE/control/bin/python" env-reusable \
            "$CURRENT_RELEASE/control" --envs "$ENVS_SPEC" --role control >/dev/null 2>&1 \
        && smoke_control "$CURRENT_RELEASE/control" >/dev/null 2>&1; then
        CURRENT_CONTROL_RESOLVED="$(cd "$CURRENT_RELEASE/control" && pwd -P)"
        ln -s "$CURRENT_CONTROL_RESOLVED" "$CONTROL_TARGET"
        echo "Reusing unchanged control environment: $CURRENT_CONTROL_RESOLVED"
    else
        echo "Creating or updating control: $CONTROL_TARGET"
        retry_transient_create control "$CONTROL_TARGET" create_conda_environment "$CONTROL_TARGET" control
        smoke_control "$CONTROL_TARGET" || {
            echo "ERROR: The new control environment failed its smoke test: $CONTROL_TARGET" >&2
            return 1
        }
    fi
    echo "Control smoke test: PASS"
    echo "The managed environments now use this Conda executable: $CONTROL_CONDA"
    create_all_other_envs || {
        echo "ERROR: Failed to create all required Conda environments." >&2
        return 1
    }
    echo "Remaining Conda environments passed creation and validation checks."
    [[ -L "$CONTROL_TARGET" ]] || record_new_environment "$CONTROL_TARGET" control
    [[ -L "$BISCUIT_TARGET" ]] || record_new_environment "$BISCUIT_TARGET" biscuit
    [[ -L "$BISMARK_TARGET" ]] || record_new_environment "$BISMARK_TARGET" bismark
    [[ -L "$RASTAIR_TARGET" ]] || record_new_environment "$RASTAIR_TARGET" rastair
    [[ -L "$NOTEBOOK_TARGET" ]] || record_new_environment "$NOTEBOOK_TARGET" notebook
    finalize_release
    if [[ -L "$CURRENT_RELEASE" && -d "$CURRENT_RELEASE" ]]; then
        previous_release_path="$(cd -P -- "$CURRENT_RELEASE" && printf '%s.' "$PWD")" || return $?
        previous_release_path="${previous_release_path%.}"
    fi
    publish_release
    echo "Atomically published the Conda release: $NEW_RELEASE_PATH"
    prune_superseded_releases "$previous_release_path"
    txn_release_lock "$ENVIRONMENT_LOCK" || return $?
    trap - EXIT
    echo
    echo "The Alopex Conda release is built and active:"
    echo "  platform     : $NATIVE_SUBDIR"
    echo "  seed         : $SEED_CONDA"
    echo "  control conda: $CONTROL_CONDA"
    echo "  release      : $NEW_RELEASE_PATH"
    echo "  current      : $CURRENT_RELEASE -> $NEW_RELEASE_PATH"
    echo "  control      : $CONTROL_TARGET"
    echo "  biscuit      : $BISCUIT_TARGET"
    echo "  bismark      : $BISMARK_TARGET"
    echo "  rastair      : $RASTAIR_TARGET"
    echo "  notebook     : $NOTEBOOK_TARGET"
    echo
    echo "Run the following command for future checks and repairs:"
    echo "  bash $PIPELINE_ROOT/core/doctor.sh"
}


# Reference builds, validation, and transaction recovery
CONTROL_ENV="$CURRENT_RELEASE/control"
BISCUIT_ENV="$CURRENT_RELEASE/biscuit"
BISMARK_ENV="$CURRENT_RELEASE/bismark"
RASTAIR_ENV="$CURRENT_RELEASE/rastair"

PYTHON_BIN="$CONTROL_ENV/bin/python"
SAMTOOLS_BIN="$BISCUIT_ENV/bin/samtools"
BISCUIT_BIN="$BISCUIT_ENV/bin/biscuit"
BWA_BIN="$RASTAIR_ENV/bin/bwa"
BISMARK_BIN="$BISMARK_ENV/bin/bismark"
BISMARK_GENOME_PREP_BIN="$BISMARK_ENV/bin/bismark_genome_preparation"
BOWTIE2_BUILD_BIN="$BISMARK_ENV/bin/bowtie2-build"

SOURCE_DIR="$PIPELINE_ROOT/resources/reference_source"
HG38_SOURCE="$SOURCE_DIR/hg38.analysis.fa"
MM10_SOURCE="$SOURCE_DIR/mm10.fa"
LAMBDA_SOURCE="$SOURCE_DIR/lambda.fa"
PUC19_SOURCE="$SOURCE_DIR/pUC19.fa"
HG38_GTF_SOURCE="$SOURCE_DIR/hg38.genes.gtf"
MM10_GTF_SOURCE="$SOURCE_DIR/mm10.genes.gtf"

HG38_REFERENCE="$PIPELINE_ROOT/resources/hg38_reference/hg38.primary.lambda.puc19.fa"
MM10_REFERENCE="$PIPELINE_ROOT/resources/mm10_reference/mm10.primary.lambda.puc19.fa"
HG38_TSS_BED="$PIPELINE_ROOT/resources/hg38_reference/tss/hg38_TSS_2000_2000_20.bed"
HG38_SINGLE_CPG="$PIPELINE_ROOT/resources/hg38_reference/cpg/hg38.single_cpg.bed.gz"
MM10_TSS_BED="$PIPELINE_ROOT/resources/mm10_reference/tss/mm10_TSS_2000_2000_20.bed"
MM10_SINGLE_CPG="$PIPELINE_ROOT/resources/mm10_reference/cpg/mm10.single_cpg.bed.gz"


REFERENCE_MIN_CPUS=16
REFERENCE_MIN_MEM_MIB=$((128 * 1024))
REFERENCE_SUBMIT_CPUS=16
REFERENCE_SUBMIT_MEM="128G"
REFERENCE_LOG_ROOT="$PIPELINE_ROOT/logs"
REFERENCE_LOCK="$PIPELINE_ROOT/resources/.locks/reference-build.lock.d"
REFERENCE_BUILD_ROOT="$PIPELINE_ROOT/resources/.build"


REFERENCE_CHILD_PIDS=""

REFERENCE_TEMP_PATHS=()

register_reference_temp() {
    local path="$1"
    case "$path" in
        "$REFERENCE_BUILD_ROOT"/*) ;;
        *) echo "ERROR: Refusing to register a temporary path outside $REFERENCE_BUILD_ROOT: $path" >&2; return 2 ;;
    esac
    REFERENCE_TEMP_PATHS+=("$path")
}

cleanup_reference_temps() {
    local path
    for path in ${REFERENCE_TEMP_PATHS[@]+"${REFERENCE_TEMP_PATHS[@]}"}; do
        case "$path" in
            "$REFERENCE_BUILD_ROOT"/*) rm -rf -- "$path" ;;
        esac
    done
    REFERENCE_TEMP_PATHS=()
}

stop_reference_children() {
    local child_pid
    for child_pid in ${REFERENCE_CHILD_PIDS:-}; do
        [[ "$child_pid" =~ ^[0-9]+$ ]] || continue
        kill -TERM "$child_pid" 2>/dev/null || true
    done
    for child_pid in ${REFERENCE_CHILD_PIDS:-}; do
        [[ "$child_pid" =~ ^[0-9]+$ ]] || continue
        wait "$child_pid" 2>/dev/null || true
    done
    REFERENCE_CHILD_PIDS=""
}

# Reclaim candidate directories only while holding the lock and after the build process exits. Keep the commit journal and recovery backups.
cleanup_stale_reference_builds() {
    mkdir -p "$REFERENCE_BUILD_ROOT"
    find "$REFERENCE_BUILD_ROOT" -mindepth 1 -maxdepth 1 -type d -name 'reference.*' -exec rm -rf {} + 2>/dev/null || true
}

# Call after installation or recovery is complete. Disarm rollback before recursive cleanup can remove the completion marker.
retire_reference_journal() {
    local journal="$1" rollback_marker="$2"
    if [[ -f "$journal/$rollback_marker" ]]; then
        rm -f -- "$journal/$rollback_marker" || return $?
    fi
    rm -rf -- "$journal"
}

reference_transaction_exit() {
    stop_reference_children
    recover_assembled_commit || true
    recover_downstream_transactions || true
    recover_biscuit_commit || true
    recover_bwa_commit || true
    recover_bismark_commit || true
    cleanup_reference_temps
    cleanup_stale_reference_builds
    txn_release_lock "$REFERENCE_LOCK"
}

reference_transaction_signal() {
    local exit_code="$1"
    stop_reference_children
    exit "$exit_code"
}

with_transaction_lock_reference() {
    local rc release_rc
    txn_acquire_lock "$REFERENCE_LOCK" "reference build transaction" || return $?
    cleanup_stale_reference_builds
    recover_assembled_commit && recover_downstream_transactions && recover_biscuit_commit && recover_bismark_commit && recover_bwa_commit || {
        txn_release_lock "$REFERENCE_LOCK"
        return 1
    }
    trap 'reference_transaction_exit' EXIT
    trap 'reference_transaction_signal 130' INT
    trap 'reference_transaction_signal 143' TERM
    trap 'reference_transaction_signal 129' HUP

    if "$@"; then rc=0; else rc=$?; fi
    stop_reference_children
    cleanup_reference_temps
    cleanup_stale_reference_builds
    trap - EXIT INT TERM HUP
    if txn_release_lock "$REFERENCE_LOCK"; then :; else
        release_rc=$?
        (( rc != 0 )) || rc="$release_rc"
    fi
    return "$rc"
}

REFERENCES_READY=0
HG38_ASSEMBLED_READY=0
HG38_BWA_READY=0
HG38_BISCUIT_READY=0
HG38_BISMARK_STANDARD_READY=0
HG38_BISMARK_COMBINED_READY=0
HG38_DOWNSTREAM_READY=0
HG38_BUNDLE_READY=0
MM10_ASSEMBLED_READY=0
MM10_BWA_READY=0
MM10_BISCUIT_READY=0
MM10_BISMARK_STANDARD_READY=0
MM10_BISMARK_COMBINED_READY=0
MM10_DOWNSTREAM_READY=0
MM10_BUNDLE_READY=0

# Look up BISCUIT index suffixes on demand through the index-suffixes CLI so the shell shares the canonical list.
_biscuit_index_suffixes() {
    local suffixes
    suffixes="$(env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex index-suffixes)" || return $?
    [[ -n "$suffixes" ]] || return 1
    printf '.fai\n%s\n' "$suffixes"
}
# BISCUIT work files left by interrupted indexing. Clean them up separately from files that define the READY identity.
_biscuit_transient_suffixes() {
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex index-suffixes --transient
}

usage_reference() {
    cat <<'USAGE'
Usage:
  bash core/doctor.sh reference [--check]

Reference setup:
  Build, verify, and record the standard Alopex hg38 and mm10 references.

Options:
  --check
      Run read-only preflight checks and confirm that both standard bundles are READY.

Source files are required only for components that need rebuilding:
  Assembled FASTA: the corresponding hg38 or mm10 genome plus lambda and pUC19.
  Downstream references: the pinned GENCODE GTF for the species.
  Complete existing FASTA and index files can be imported and reused without source files.

Standard outputs:
  hg38: 218 GIAB v3 sequences plus lambda and pUC19 (220 total).
  mm10: 66 GRCm38 sequences plus lambda and pUC19 (68 total).
  Downstream: protein-coding TSS windows spanning ±2000 bp in 20 bp bins, and a single-CpG BED.gz for primary contigs.

Provide any needed reference downloads before running the command.
For other species, supply the final FASTA and FAI, the selected backend's indexes, and the downstream references.

Preflight:
  Validate the existing reference bundles without writing. For components that need rebuilding, check their source FASTA or GTF.
  Validate the source FAI against required contigs, lengths, and the FASTA layout. Replace rebuilt indexes atomically after validation.
  If both bundles are already READY, preflight exits successfully without submitting a Slurm job.

Linux HPC:
  Build directly inside an active Slurm allocation with at least 16 CPUs and 128 GiB of memory.
  For example, allocations with 32 CPUs and 128 GiB or 16 CPUs and 256 GiB both qualify.
  If an allocation is absent, insufficient, or cannot be verified, request 16 CPUs and 128 GiB.
  The new job reruns this command with the same preflight and resource checks.
  If nested submission is unavailable in an undersized allocation, rerun from a login node.

Concurrency:
  Use one core/doctor.sh reference process per Alopex/reference directory.
  Wait for an existing reference setup to finish before starting another.
  In one locked transaction, independent stages for both species run in parallel when the CPU and memory budget allows.

Failure cleanup:
  Rebuilds run in resources/.build/reference.* and are published after validation.
  Failure, Ctrl+C, TERM, or HUP cleans only uncommitted temporary directories and keeps existing reference and index files out of the rollback workspace.
USAGE
}


check_prerequisites_reference() {
    local mode="${1:-readonly}"
    [[ -x "$PYTHON_BIN" ]] || {
        echo "ERROR: The control Python executable is missing: $PYTHON_BIN" >&2
        echo "Run bash core/doctor.sh first." >&2
        return 127
    }
    [[ "$mode" == readonly ]] && return 0
    [[ "$mode" == build ]] || { echo "ERROR: Invalid preflight mode: $mode" >&2; return 2; }
    [[ -x "$BWA_BIN" ]] || { echo "ERROR: Building references requires bwa from the Rastair environment: $BWA_BIN" >&2; return 127; }
    [[ -x "$SAMTOOLS_BIN" && -x "$BISCUIT_BIN" ]] || {
        echo "ERROR: Building references requires samtools and biscuit from the BISCUIT environment: $BISCUIT_ENV" >&2
        return 127
    }
    [[ -x "$BISMARK_BIN" && -x "$BISMARK_GENOME_PREP_BIN" && -x "$BOWTIE2_BUILD_BIN" ]] || {
        echo "ERROR: Building references requires bismark, bismark_genome_preparation, and bowtie2-build: $BISMARK_ENV" >&2
        return 127
    }
    mkdir -p "$SOURCE_DIR" \
        "$(dirname "$HG38_REFERENCE")" "$(dirname "$MM10_REFERENCE")" \
        "$(dirname "$HG38_TSS_BED")" "$(dirname "$MM10_TSS_BED")" \
        "$(dirname "$HG38_SINGLE_CPG")" "$(dirname "$MM10_SINGLE_CPG")"
}


fai_contract_check() {
    local mode="$1" label="$2" fai="$3" fasta="$4"
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex fai-check \
        --mode "$mode" --label "$label" --fai "$fai" --fasta "$fasta"
}

ensure_source_fai() {
    local label="$1" fasta="$2" fai="${2}.fai" rc
    if [[ ( -e "$fai" || -L "$fai" ) && ! "$fasta" -nt "$fai" ]]; then
        if fai_contract_check source "$label" "$fai" "$fasta"; then return 0; else rc=$?; fi
        # Rebuild only when validation reports invalid content (status 1). Preserve the existing index on access or read errors.
        (( rc == 1 )) || return "$rc"
    fi

    echo "Validating and rebuilding the source FASTA index: $fasta"
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex rebuild-source-fai \
        --label "$label" --fasta "$fasta" --samtools "$SAMTOOLS_BIN"
}

check_sources_for_build_plan() {
    local missing=0

    if (( HG38_ASSEMBLED_READY == 0 )); then
        for path in "$HG38_SOURCE" "$LAMBDA_SOURCE" "$PUC19_SOURCE"; do
            [[ -s "$path" ]] || { echo "Missing or empty: $path" >&2; missing=1; }
        done
        (( missing == 0 )) || return 2
        ensure_source_fai hg38 "$HG38_SOURCE" || return $?
        ensure_source_fai lambda "$LAMBDA_SOURCE" || return $?
        ensure_source_fai pUC19 "$PUC19_SOURCE" || return $?
    fi
    if (( MM10_ASSEMBLED_READY == 0 )); then
        for path in "$MM10_SOURCE" "$LAMBDA_SOURCE" "$PUC19_SOURCE"; do
            [[ -s "$path" ]] || { echo "Missing or empty: $path" >&2; missing=1; }
        done
        (( missing == 0 )) || return 2
        ensure_source_fai mm10 "$MM10_SOURCE" || return $?
        ensure_source_fai lambda "$LAMBDA_SOURCE" || return $?
        ensure_source_fai pUC19 "$PUC19_SOURCE" || return $?
    fi
    if (( HG38_DOWNSTREAM_READY == 0 )); then
        [[ -s "$HG38_GTF_SOURCE" ]] || { echo "Missing or empty: $HG38_GTF_SOURCE" >&2; return 2; }
    fi
    if (( MM10_DOWNSTREAM_READY == 0 )); then
        [[ -s "$MM10_GTF_SOURCE" ]] || { echo "Missing or empty: $MM10_GTF_SOURCE" >&2; return 2; }
    fi
    return 0
}


reference_binding() {
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex reference-binding "$@"
}

assembled_reference_ready() {
    local species="$1" fasta="$2"
    [[ -s "$fasta" ]] || return 1

    [[ -s "$fasta.fai" ]] || return 1
    primary_contigs_ready "$species" "$fasta" && reference_binding check --reference "$fasta" --kind fasta
}

primary_contigs_ready() {
    local species="$1" fasta="$2"
    [[ ! -e "$(assembled_commit_journal "$species")" ]] || return 1
    [[ -s "$fasta.fai" ]] || return 1
    fai_contract_check assembled "$species" "$fasta.fai" "$fasta"
}

clear_reference_derivatives() {
    local fasta="$1" suffix suffixes transient_suffixes
    suffixes="$(_biscuit_index_suffixes)" || return $?
    transient_suffixes="$(_biscuit_transient_suffixes)" || return $?
    while IFS= read -r suffix; do
        [[ -n "$suffix" && "$suffix" != .fai ]] || continue
        rm -f -- "${fasta}${suffix}" || return $?
    done <<< "$suffixes"
    while IFS= read -r suffix; do
        [[ -n "$suffix" && "$suffix" != .fai ]] || continue
        rm -f -- "${fasta}${suffix}" || return $?
    done <<< "$transient_suffixes"
    rm -f -- "$fasta.biscuit.reference.json" || return $?
    rm -rf -- "$fasta.bismark" "$fasta.bwa"
}

# Hold an exclusive assembly transaction per species. Report assembly readiness only after the transaction finishes.
assembled_commit_journal() {
    case "$1" in hg38|mm10) ;; *) return 2 ;; esac
    printf '%s/%s.fasta.COMMITTING\n' "$REFERENCE_BUILD_ROOT" "$1"
}

# Recover the old files before the new FASTA and FAI are installed. After installation, resume cleanup of the old derivatives. Repeated recovery preserves backups yet to be restored.
recover_assembled_commit() {
    local species journal fasta target name existed backup old_fasta old_fai
    (( $# > 0 )) || set -- hg38 mm10
    for species in "$@"; do
        case "$species" in hg38) fasta="$HG38_REFERENCE" ;; mm10) fasta="$MM10_REFERENCE" ;; *) return 2 ;; esac
        journal="$(assembled_commit_journal "$species")" || return $?
        [[ -d "$journal" ]] || continue
        if [[ ! -f "$journal/PREPARED" ]]; then
            retire_reference_journal "$journal" PREPARED || return $?
            continue
        fi
        [[ "$(cat "$journal/TARGET")" == "$fasta" ]] || {
            echo "ERROR: The assembly journal TARGET does not match the managed reference: $journal" >&2
            return 1
        }
        if [[ -f "$journal/INSTALLED" ]]; then
            fai_contract_check assembled "$species" "$fasta.fai" "$fasta" || return $?
            clear_reference_derivatives "$fasta" || return $?
            downstream_reference_paths "$species" || return $?
            rm -f -- "$DOWNSTREAM_TSS" "$DOWNSTREAM_SINGLE_CPG" "$DOWNSTREAM_TSS.reference.json" "$DOWNSTREAM_SINGLE_CPG.reference.json" || return $?
            reference_binding seal --reference "$fasta" --kind fasta || return $?
        else
            old_fasta="$(cat "$journal/fasta.existed")" || return $?
            old_fai="$(cat "$journal/fai.existed")" || return $?
            case "$old_fasta:$old_fai" in 0:0|0:1|1:0|1:1) ;; *) return 1 ;; esac
            for name in fasta fai; do
                target="$fasta"
                existed="$old_fasta"
                [[ "$name" == fasta ]] || { target="$fasta.fai"; existed="$old_fai"; }
                backup="$journal/backup/$name"
                if [[ "$existed" == 1 ]]; then
                    if [[ -e "$backup" || -L "$backup" ]]; then
                        rm -f -- "$target" || return $?
                        mv -- "$backup" "$target" || return $?
                    else
                        [[ -e "$target" || -L "$target" ]] || return 1
                    fi
                else
                    rm -f -- "$target" || return $?
                fi
            done
        fi
        retire_reference_journal "$journal" PREPARED || return $?
    done
}

# Install the complete verified FASTA and FAI before invalidating the old index, TSS, and CpG files. Keep the journal separate from the candidate directory so it survives failure.
commit_assembled_reference() {
    local species="$1" candidate="$2" fasta="$3" journal name target existed rc expected
    case "$species" in hg38) expected="$HG38_REFERENCE" ;; mm10) expected="$MM10_REFERENCE" ;; *) return 2 ;; esac
    [[ "$fasta" == "$expected" ]] || return 2
    journal="$(assembled_commit_journal "$species")" || return $?
    [[ ! -e "$journal" ]] || return 1
    mkdir -p "$journal/backup" || return $?
    printf '%s\n' "$fasta" > "$journal/TARGET" || return $?
    for name in fasta fai; do
        target="$fasta"
        [[ "$name" == fasta ]] || target="$fasta.fai"
        existed=0
        [[ ! -e "$target" && ! -L "$target" ]] || existed=1
        printf '%s\n' "$existed" > "$journal/$name.existed" || return $?
    done
    : > "$journal/PREPARED" || return $?
    for name in fasta fai; do
        target="$fasta"
        [[ "$name" == fasta ]] || target="$fasta.fai"
        [[ "$(cat "$journal/$name.existed")" == 0 ]] || mv -- "$target" "$journal/backup/$name" || return $?
    done
    if mv -f -- "$candidate" "$fasta" && mv -f -- "$candidate.fai" "$fasta.fai"; then
        : > "$journal/INSTALLED" || return $?
        recover_assembled_commit "$species"
    else
        rc=$?
        recover_assembled_commit "$species" || return $?
        return "$rc"
    fi
}

assemble_reference() {
    local species="$1" genome_source="$2" output="$3" build_dir tmp_fasta
    local -a wanted

    local contig_list name
    contig_list="$(env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex reference-contigs --species "$species")" || return $?
    wanted=()
    while IFS= read -r name; do [[ -z "$name" ]] || wanted+=("$name"); done <<< "$contig_list"
    (( ${#wanted[@]} > 0 )) || return 1

    mkdir -p "$REFERENCE_BUILD_ROOT" "$(dirname "$output")"
    build_dir="$(mktemp -d "$REFERENCE_BUILD_ROOT/reference.${species}.fasta.XXXXXX")" || return $?
    register_reference_temp "$build_dir" || return $?
    tmp_fasta="$build_dir/${output##*/}"
    echo "Assembling in a temporary directory for the $species FASTA: $build_dir"

    "$SAMTOOLS_BIN" faidx "$genome_source" "${wanted[@]}" > "$tmp_fasta" || return $?
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex append-spikein \
        --lambda-fasta "$LAMBDA_SOURCE" --puc19-fasta "$PUC19_SOURCE" --target-fasta "$tmp_fasta" || return $?
    "$SAMTOOLS_BIN" faidx "$tmp_fasta" || return $?
    echo "Hard-masking the official $species analysis-set intervals while preserving sequence length and coordinates."
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex mask-analysis-reference \
        --species "$species" --fasta "$tmp_fasta" || return $?
    fai_contract_check assembled "$species" "$tmp_fasta.fai" "$tmp_fasta" || {
        echo "ERROR: The staged $species FASTA failed contig, contig order, length, control sequence, or analysis-set masking checks." >&2
        return 1
    }

    echo "The staged $species FASTA passed validation. Publishing the assembly."
    commit_assembled_reference "$species" "$tmp_fasta" "$output" || return $?
    rm -rf -- "$build_dir"
}


biscuit_index_ready() {
    local fasta="$1" suffix suffixes journal
    [[ -s "$fasta" ]] || return 1
    journal="$(biscuit_commit_journal "$fasta")" || return $?
    [[ ! -d "$journal" ]] || return 1
    suffixes="$(_biscuit_index_suffixes)" || return $?
    [[ -n "$suffixes" ]] || return 1
    while IFS= read -r suffix; do
        [[ -n "$suffix" && -s "${fasta}${suffix}" ]] || return 1
    done <<< "$suffixes"
    reference_binding check --reference "$fasta" --kind biscuit
}

# Use an exclusive sidecar journal per species so hg38 and mm10 can commit in parallel and recover independently.
biscuit_commit_journal() {
    local species
    case "$1" in
        "$HG38_REFERENCE") species=hg38 ;;
        "$MM10_REFERENCE") species=mm10 ;;
        *) echo "ERROR: BISCUIT reference is not a managed species: $1" >&2; return 2 ;;
    esac
    printf '%s/%s.biscuit-sidecar.COMMITTING\n' "$REFERENCE_BUILD_ROOT" "$species"
}

# Before BACKUPS_READY, published files are untouched. After FINISHED, complete journal cleanup and leave the new file set installed.
recover_biscuit_commit() {
    local journal fasta target backup suffix suffixes
    (( $# > 0 )) || set -- "$HG38_REFERENCE" "$MM10_REFERENCE"
    for fasta in "$@"; do
        journal="$(biscuit_commit_journal "$fasta")" || return $?
        [[ -d "$journal" ]] || continue
        if [[ ! -f "$journal/BACKUPS_READY" || -f "$journal/FINISHED" ]]; then
            retire_reference_journal "$journal" BACKUPS_READY || return $?
            continue
        fi
        suffixes="$(_biscuit_index_suffixes)" || return $?
        [[ -n "$suffixes" ]] || return 1
        target="$(cat "$journal/TARGET" 2>/dev/null || true)"
        if [[ "$target" != "$fasta" ]]; then
            echo "ERROR: The BISCUIT sidecar journal TARGET does not match the species. Refusing to recover it: $journal" >&2
            return 1
        fi
        echo "Recovering an interrupted BISCUIT sidecar publication: $fasta"
        backup="$journal/backup"
        # The binding receipt belongs to the old file set. Remove the candidate receipt before recovery, then restore the old receipt after the rest of the files.
        rm -f -- "$fasta.biscuit.reference.json" || return $?
        while IFS= read -r suffix; do
            [[ -n "$suffix" ]] || return 1
            rm -f -- "${fasta}${suffix}" || return $?
            [[ ! -e "$backup/sidecar${suffix}" ]] || cp -p -- "$backup/sidecar${suffix}" "${fasta}${suffix}" || return $?
        done <<< "$suffixes"
        if [[ -e "$backup/binding.json" ]]; then
            cp -p -- "$backup/binding.json" "$fasta.biscuit.reference.json" || return $?
        fi
        retire_reference_journal "$journal" BACKUPS_READY || return $?
    done
}

commit_biscuit_sidecars() {
    local fasta="$1" tmp_fasta="$2" suffix suffixes transient_suffixes
    # Process substitution hides the enumerator's exit status. Read the complete list successfully before touching the existing index.
    suffixes="$(_biscuit_index_suffixes)" || return $?
    transient_suffixes="$(_biscuit_transient_suffixes)" || return $?
    [[ -n "$suffixes" ]] || return 1
    while IFS= read -r suffix; do
        [[ -n "$suffix" ]] || continue
        rm -f -- "${fasta}${suffix}" || return $?
    done <<< "$transient_suffixes"
    while IFS= read -r suffix; do
        [[ -n "$suffix" ]] || return 1
        mv -f -- "${tmp_fasta}${suffix}" "${fasta}${suffix}" || return 1
    done <<< "$suffixes"
    while IFS= read -r suffix; do
        [[ -s "${fasta}${suffix}" ]] || return 1
    done <<< "$suffixes"
}

# Check the complete five-file standard BWA index.
bwa_index_ready() {
    local fasta="$1" root="${2:-$1.bwa}" path paths
    [[ "$root" != "$fasta.bwa" || ! -e "$REFERENCE_BUILD_ROOT/bwa-index.COMMITTING" ]] || return 1
    paths="$(env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex index-paths --backend rastair --reference "$fasta")" || return $?
    [[ -n "$paths" ]] || return 1
    while IFS= read -r path; do
        [[ -s "$root/${path##*/}" ]] || return 1
    done <<< "$paths"
    [[ "$root" != "$fasta.bwa" ]] || reference_binding check --reference "$fasta" --kind rastair
}

# Recover an unfinished standard BWA directory replacement. Remove the old index only after committing the complete candidate.
recover_bwa_commit() {
    local journal="$REFERENCE_BUILD_ROOT/bwa-index.COMMITTING" target
    [[ -d "$journal" ]] || return 0
    if [[ -f "$journal/PREPARED" && ! -f "$journal/FINISHED" ]]; then
        target="$(cat "$journal/TARGET")" || return $?
        case "$target" in "$HG38_REFERENCE.bwa"|"$MM10_REFERENCE.bwa") ;; *) return 1 ;; esac
        if [[ -d "$journal/backup" || -L "$journal/backup" ]]; then
            rm -rf -- "$target" || return $?
            mv -- "$journal/backup" "$target" || return $?
        elif [[ -f "$journal/ABSENT" ]]; then
            rm -rf -- "$target" || return $?
        else
            [[ -d "$target" ]] || return 1
        fi
    fi
    retire_reference_journal "$journal" PREPARED
}

# Build a standard BWA index in a separate directory, then replace the full file set using a recoverable transaction.
build_bwa_index() {
    local fasta="$1" build_dir journal="$REFERENCE_BUILD_ROOT/bwa-index.COMMITTING"
    mkdir -p "$REFERENCE_BUILD_ROOT" || return $?
    build_dir="$(mktemp -d "$REFERENCE_BUILD_ROOT/reference.bwa.XXXXXX")" || return $?
    register_reference_temp "$build_dir" || return $?
    mkdir "$build_dir/new" || return $?
    reference_binding begin --reference "$fasta" --build-input "$build_dir/input.json" || return $?
    "$BWA_BIN" index -p "$build_dir/new/genome" "$fasta" || return $?
    bwa_index_ready "$fasta" "$build_dir/new" || return 1
    [[ ! -e "$journal" ]] || return 1
    mkdir "$journal" || return $?
    printf '%s\n' "$fasta.bwa" > "$journal/TARGET" || return $?
    if [[ ! -e "$fasta.bwa" && ! -L "$fasta.bwa" ]]; then : > "$journal/ABSENT" || return $?; fi
    : > "$journal/PREPARED" || return $?
    if [[ ! -f "$journal/ABSENT" ]]; then mv -- "$fasta.bwa" "$journal/backup" || return $?; fi
    mv -- "$build_dir/new" "$fasta.bwa" || return $?
    reference_binding seal --reference "$fasta" --kind rastair --build-input "$build_dir/input.json" || return $?
    : > "$journal/FINISHED" || return $?
    retire_reference_journal "$journal" PREPARED || return $?
    rm -rf -- "$build_dir"
}

build_biscuit_index() {
    local fasta="$1" species build_dir tmp_fasta journal backup suffix suffixes
    journal="$(biscuit_commit_journal "$fasta")" || return $?
    case "$fasta" in "$HG38_REFERENCE") species=hg38 ;; "$MM10_REFERENCE") species=mm10 ;; esac
    mkdir -p "$REFERENCE_BUILD_ROOT" || return $?
    recover_biscuit_commit "$fasta" || return $?
    suffixes="$(_biscuit_index_suffixes)" || return $?
    [[ -n "$suffixes" ]] || return 1
    build_dir="$(mktemp -d "$REFERENCE_BUILD_ROOT/reference.${species}.biscuit.XXXXXX")" || return $?
    register_reference_temp "$build_dir" || return $?
    tmp_fasta="$build_dir/${fasta##*/}"
    echo "Building in a temporary directory for the BISCUIT index: $build_dir"
    reference_binding begin --reference "$fasta" --build-input "$build_dir/input.json" || return $?
    cp "$fasta" "$tmp_fasta" || return $?
    "$SAMTOOLS_BIN" faidx "$tmp_fasta" || return $?
    "$BISCUIT_BIN" index "$tmp_fasta" || return $?
    while IFS= read -r suffix; do
        [[ -n "$suffix" && -s "${tmp_fasta}${suffix}" ]] || {
            echo "ERROR: The staged BISCUIT index is incomplete. Keeping the published index." >&2
            return 1
        }
    done <<< "$suffixes"

    echo "The staged BISCUIT index passed validation. Publishing its sidecar files."
    [[ ! -e "$journal" ]] || {
        echo "ERROR: The BISCUIT sidecar publication journal still needs recovery: $journal" >&2
        return 1
    }
    mv -- "$build_dir" "$journal" || return $?
    tmp_fasta="$journal/${fasta##*/}"
    backup="$journal/backup"
    mkdir -p "$backup" || return $?
    printf '%s\n' "$fasta" > "$journal/TARGET" || return $?
    while IFS= read -r suffix; do
        [[ ! -e "${fasta}${suffix}" ]] || cp -p -- "${fasta}${suffix}" "$backup/sidecar${suffix}" || return $?
    done <<< "$suffixes"
    if [[ -e "$fasta.biscuit.reference.json" ]]; then cp -p -- "$fasta.biscuit.reference.json" "$backup/binding.json" || return $?; fi
    : > "$journal/BACKUPS_READY" || return $?
    rm -f -- "$fasta.biscuit.reference.json" || return $?

    if ! commit_biscuit_sidecars "$fasta" "$tmp_fasta"; then
        echo "ERROR: BISCUIT sidecar publication failed. Restoring the previous complete file set." >&2
        recover_biscuit_commit "$fasta" || return $?
        return 1
    fi
    reference_binding seal --reference "$fasta" --kind biscuit --build-input "$journal/input.json" || return $?
    : > "$journal/FINISHED" || return $?
    retire_reference_journal "$journal" BACKUPS_READY
}


# Use the shared enumerator to check the complete Bowtie 2 file set for the current mode. Validate the candidate directory during builds.
bismark_component_ready() {
    local fasta="$1" root="$2" mode="$3" fasta_size genome_size paths path
    local -a args=(--reference "$fasta" --backend bismark --bismark-root "$root")
    [[ "$root" != "$fasta.bismark" || ! -d "$(bismark_commit_journal)" ]] || return 1
    [[ -s "$root/genome.fa" ]] || return 1
    fasta_size="$(stat -c %s "$fasta" 2>/dev/null || stat -f %z "$fasta")" || return 1
    genome_size="$(stat -c %s "$root/genome.fa" 2>/dev/null || stat -f %z "$root/genome.fa")" || return 1
    [[ "$fasta_size" == "$genome_size" ]] || return 1
    [[ "$mode" != local ]] || args+=(--bismark-local-alignment)
    paths="$(PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex index-paths "${args[@]}")" || return $?
    [[ -n "$paths" ]] || return 1
    while IFS= read -r path; do [[ -s "$path" ]] || return 1; done <<< "$paths"
    if [[ "$root" == "$fasta.bismark" ]]; then
        local kind=bismark-combined
        [[ "$mode" != local ]] || kind=bismark-local
        reference_binding check --reference "$fasta" --kind "$kind" || return $?
    fi
}

bismark_standard_index_ready() {
    bismark_component_ready "$1" "${2:-$1.bismark}" local
}

bismark_combined_index_ready() {
    bismark_component_ready "$1" "${2:-$1.bismark}" combined
}

bismark_index_ready() {
    local fasta="$1"
    bismark_standard_index_ready "$fasta" && bismark_combined_index_ready "$fasta"
}

# Move only files belonging to the selected Bismark mode. Keep the other mode's files and exclude the journal from temporary directory cleanup.
bismark_commit_journal() {
    printf '%s/bismark-index.COMMITTING\n' "$REFERENCE_BUILD_ROOT"
}

# Treat backups already moved back into place as recovered. A second interruption must leave restored components intact.
recover_bismark_commit() {
    local journal root relative existed backup target
    journal="$(bismark_commit_journal)"
    [[ -d "$journal" ]] || return 0
    if [[ ! -f "$journal/PREPARED" || -f "$journal/FINISHED" ]]; then
        retire_reference_journal "$journal" PREPARED
        return $?
    fi
    root="$(cat "$journal/TARGET")" || return $?
    case "$root" in "$HG38_REFERENCE.bismark"|"$MM10_REFERENCE.bismark") ;;
        *) echo "ERROR: The Bismark journal TARGET does not match a managed reference: $journal" >&2; return 1 ;;
    esac
    [[ -n "$root" && -s "$journal/ENTRIES" ]] || return 1
    while IFS=$'\t' read -r relative existed; do
        case "$relative" in genome.fa|bismark-local.reference.json|bismark-combined.reference.json|Bisulfite_Genome/CT_conversion|Bisulfite_Genome/GA_conversion|Bisulfite_Genome/Combined) ;; *) return 1 ;; esac
        target="$root/$relative"
        backup="$journal/backup/$relative"
        if [[ "$existed" == 1 ]]; then
            if [[ -e "$backup" || -L "$backup" ]]; then
                rm -rf -- "$target" || return $?
                mkdir -p "$(dirname "$target")" || return $?
                mv -- "$backup" "$target" || return $?
            else
                [[ -e "$target" || -L "$target" ]] || return 1
            fi
        elif [[ "$existed" == 0 ]]; then
            rm -rf -- "$target" || return $?
        else
            return 1
        fi
    done < "$journal/ENTRIES"
    : > "$journal/FINISHED" || return $?
    retire_reference_journal "$journal" PREPARED
}

commit_bismark_component() {
    local fasta="$1" candidate="$2" mode="$3" root="$1.bismark" journal relative existed
    local kind=bismark-combined binding
    local -a components=()
    [[ "$mode" != local ]] || kind=bismark-local
    binding="$kind.reference.json"
    # Keep the same inode when genome.fa has identical content, preserving the other mode's valid content binding during a rebuild.
    if [[ ! -s "$root/genome.fa" ]] || ! cmp -s "$candidate/genome.fa" "$root/genome.fa"; then components+=(genome.fa); fi
    case "$mode" in
        local) components+=(Bisulfite_Genome/CT_conversion Bisulfite_Genome/GA_conversion) ;;
        combined) components+=(Bisulfite_Genome/Combined) ;;
        *) return 2 ;;
    esac
    journal="$(bismark_commit_journal)"
    [[ ! -e "$journal" ]] || return 1
    mkdir -p "$journal/backup/Bisulfite_Genome" "$root/Bisulfite_Genome" || return $?
    printf '%s\n' "$root" > "$journal/TARGET" || return $?
    components+=("$binding")
    for relative in "${components[@]}"; do
        [[ "$relative" == "$binding" || -e "$candidate/$relative" ]] || return 1
        existed=0
        [[ ! -e "$root/$relative" && ! -L "$root/$relative" ]] || existed=1
        printf '%s\t%s\n' "$relative" "$existed" >> "$journal/ENTRIES" || return $?
    done
    : > "$journal/PREPARED" || return $?
    for relative in "${components[@]}"; do
        if [[ "$relative" == "$binding" ]]; then
            [[ ! -e "$root/$relative" ]] || mv -- "$root/$relative" "$journal/backup/$relative" || return $?
            continue
        fi
        if { [[ ! -e "$root/$relative" && ! -L "$root/$relative" ]] || mv -- "$root/$relative" "$journal/backup/$relative"; } &&
           mv -- "$candidate/$relative" "$root/$relative"; then
            continue
        fi
        recover_bismark_commit || return $?
        return 1
    done
    if ! reference_binding seal --reference "$fasta" --kind "$kind" --build-input "$candidate/input.json"; then
        recover_bismark_commit || return $?
        return 1
    fi
    : > "$journal/FINISHED" || return $?
    retire_reference_journal "$journal" PREPARED
}

build_bismark_standard_index() {
    local fasta="$1" species build_dir tmp_root
    case "$fasta" in "$HG38_REFERENCE") species=hg38 ;; "$MM10_REFERENCE") species=mm10 ;; *) species=custom ;; esac
    mkdir -p "$REFERENCE_BUILD_ROOT"
    build_dir="$(mktemp -d "$REFERENCE_BUILD_ROOT/reference.${species}.bismark-standard.XXXXXX")" || return $?
    register_reference_temp "$build_dir" || return $?
    tmp_root="$build_dir/genome"
    mkdir -p "$tmp_root" || return $?
    reference_binding begin --reference "$fasta" --build-input "$tmp_root/input.json" || return $?
    cp "$fasta" "$tmp_root/genome.fa" || return $?
    echo "Building in a temporary directory for the standard Bismark CT/GA Bowtie2 indexes: $tmp_root"
    echo "Bismark indexing allows at most $BISMARK_INDEX_THREADS_PER_STRAND bowtie2-build threads per CT/GA strand and $((BISMARK_INDEX_THREADS_PER_STRAND * 2)) in total."
    if (( BISMARK_INDEX_THREADS_PER_STRAND >= 2 )); then
        "$BISMARK_GENOME_PREP_BIN" --bowtie2 --parallel "$BISMARK_INDEX_THREADS_PER_STRAND" --path_to_aligner "$(dirname "$BOWTIE2_BUILD_BIN")" "$tmp_root" || return $?
    else
        "$BISMARK_GENOME_PREP_BIN" --bowtie2 --path_to_aligner "$(dirname "$BOWTIE2_BUILD_BIN")" "$tmp_root" || return $?
    fi
    bismark_standard_index_ready "$fasta" "$tmp_root" || {
        echo "ERROR: The staged Bismark CT/GA indexes are incomplete. Keeping the published indexes." >&2
        return 1
    }

    echo "The staged standard Bismark indexes passed validation. Publishing the CT/GA components."
    commit_bismark_component "$fasta" "$tmp_root" local || return $?
    rm -rf -- "$build_dir"
}

build_bismark_combined_index() {
    local fasta="$1" species build_dir tmp_root
    case "$fasta" in "$HG38_REFERENCE") species=hg38 ;; "$MM10_REFERENCE") species=mm10 ;; *) species=custom ;; esac
    mkdir -p "$REFERENCE_BUILD_ROOT"
    build_dir="$(mktemp -d "$REFERENCE_BUILD_ROOT/reference.${species}.bismark-combined.XXXXXX")" || return $?
    register_reference_temp "$build_dir" || return $?
    tmp_root="$build_dir/genome"
    mkdir -p "$tmp_root" || return $?
    reference_binding begin --reference "$fasta" --build-input "$tmp_root/input.json" || return $?
    cp "$fasta" "$tmp_root/genome.fa" || return $?
    echo "Building in a temporary directory for the Bismark Combined index bundle: $tmp_root"
    local strand_threads=$((BISMARK_COMBINED_INDEX_THREADS / 2))
    (( strand_threads >= 1 )) || strand_threads=1
    echo "Concurrent Bowtie 2 indexers: Combined=$BISMARK_COMBINED_INDEX_THREADS, CT=$strand_threads, GA=$strand_threads threads."
    if (( BISMARK_COMBINED_INDEX_THREADS >= 2 )); then
        "$BISMARK_BIN" prepare --combined_genome --parallel "$BISMARK_COMBINED_INDEX_THREADS" --path_to_aligner "$(dirname "$BOWTIE2_BUILD_BIN")" "$tmp_root" || return $?
    else
        "$BISMARK_BIN" prepare --combined_genome --path_to_aligner "$(dirname "$BOWTIE2_BUILD_BIN")" "$tmp_root" || return $?
    fi
    bismark_combined_index_ready "$fasta" "$tmp_root" || {
        echo "ERROR: The staged Bismark Combined index is incomplete. Keeping the published CT/GA indexes." >&2
        return 1
    }

    commit_bismark_component "$fasta" "$tmp_root" combined || return $?
    rm -rf -- "$build_dir"
    bismark_combined_index_ready "$fasta" || {
        echo "ERROR: The published Bismark Combined index failed validation." >&2
        return 1
    }
    echo "The Bismark Combined index passed validation and is published. The existing CT/GA indexes were reused."
}


downstream_reference_paths() {
    local species="$1"
    case "$species" in
        hg38)
            DOWNSTREAM_GTF="$HG38_GTF_SOURCE"
            DOWNSTREAM_TSS="$HG38_TSS_BED"
            DOWNSTREAM_SINGLE_CPG="$HG38_SINGLE_CPG"
            ;;
        mm10)
            DOWNSTREAM_GTF="$MM10_GTF_SOURCE"
            DOWNSTREAM_TSS="$MM10_TSS_BED"
            DOWNSTREAM_SINGLE_CPG="$MM10_SINGLE_CPG"
            ;;
        *)
            echo "ERROR: Unsupported managed reference species: $species" >&2
            return 2
            ;;
    esac
}

downstream_references_ready() {
    local species="$1" fasta="$2"
    downstream_reference_paths "$species"

    [[ ! -e "$(downstream_commit_journal "$species")" ]] || return 1
    downstream_files_ready "$DOWNSTREAM_TSS" "$DOWNSTREAM_SINGLE_CPG" || return $?
    reference_binding check --reference "$fasta" --kind downstream --tss-bed "$DOWNSTREAM_TSS" \
        --single-cpg-bed "$DOWNSTREAM_SINGLE_CPG" --annotation-gtf "$DOWNSTREAM_GTF" --species "$species"
}

downstream_files_ready() {
    local tss="$1" single_cpg="$2"
    [[ -s "$tss" ]] || return 1
    [[ -s "$single_cpg" ]] || return 1
    gzip -t "$single_cpg" >/dev/null 2>&1 || return 1
}

downstream_commit_journal() {
    local species="$1"
    printf '%s/%s.downstream.COMMITTING\n' "$REFERENCE_BUILD_ROOT" "$species"
}

recover_downstream_commit() {
    local species="$1" journal backup
    journal="$(downstream_commit_journal "$species")"
    [[ -d "$journal" ]] || return 0
    downstream_reference_paths "$species" || return $?

    if [[ ! -f "$journal/BACKUPS_READY" || -f "$journal/FINISHED" ]]; then
        retire_reference_journal "$journal" BACKUPS_READY || return $?
        return 0
    fi

    echo "Recovering an interrupted $species downstream reference publication."
    rm -f -- "$DOWNSTREAM_TSS" "$DOWNSTREAM_SINGLE_CPG" "$DOWNSTREAM_TSS.reference.json" "$DOWNSTREAM_SINGLE_CPG.reference.json" || return $?
    mkdir -p "$(dirname "$DOWNSTREAM_TSS")" "$(dirname "$DOWNSTREAM_SINGLE_CPG")" || return $?
    backup="$journal/backup"
    [[ ! -e "$backup/tss.bed" ]] || cp -p -- "$backup/tss.bed" "$DOWNSTREAM_TSS" || return $?
    [[ ! -e "$backup/single_cpg.bed.gz" ]] || cp -p -- "$backup/single_cpg.bed.gz" "$DOWNSTREAM_SINGLE_CPG" || return $?
    [[ ! -e "$backup/tss.bed.reference.json" ]] || cp -p -- "$backup/tss.bed.reference.json" "$DOWNSTREAM_TSS.reference.json" || return $?
    [[ ! -e "$backup/single_cpg.bed.gz.reference.json" ]] || cp -p -- "$backup/single_cpg.bed.gz.reference.json" "$DOWNSTREAM_SINGLE_CPG.reference.json" || return $?
    retire_reference_journal "$journal" BACKUPS_READY
}

recover_downstream_transactions() {
    recover_downstream_commit hg38 || return $?
    recover_downstream_commit mm10 || return $?
}

build_downstream_references() {
    local species="$1" fasta="$2" build_dir journal new backup
    downstream_reference_paths "$species" || return $?
    mkdir -p "$REFERENCE_BUILD_ROOT" || return $?
    recover_downstream_commit "$species" || return $?
    build_dir="$(mktemp -d "$REFERENCE_BUILD_ROOT/reference.${species}.downstream.XXXXXX")" || return $?
    register_reference_temp "$build_dir" || return $?
    new="$build_dir/new"
    mkdir -p "$new" || return $?

    echo "Building in a temporary directory for the $species downstream TSS and single-CpG references: $build_dir"
    env PYTHONPATH="$PIPELINE_ROOT/core" "$PYTHON_BIN" -m alopex build-downstream \
        --species "$species" \
        --fasta "$fasta" \
        --annotation-gtf "$DOWNSTREAM_GTF" \
        --tss-bed "$new/tss.bed" \
        --single-cpg-bed "$new/single_cpg.bed.gz" || return $?
    downstream_files_ready "$new/tss.bed" "$new/single_cpg.bed.gz" || {
        echo "ERROR: The staged $species downstream references are incomplete. Keeping the published files." >&2
        return 1
    }

    journal="$(downstream_commit_journal "$species")"
    [[ ! -e "$journal" ]] || {
        echo "ERROR: The downstream publication journal still needs recovery: $journal" >&2
        return 1
    }
    mv -- "$build_dir" "$journal" || return $?
    new="$journal/new"
    backup="$journal/backup"
    mkdir -p "$backup" || return $?

    [[ ! -e "$DOWNSTREAM_TSS" ]] || cp -p -- "$DOWNSTREAM_TSS" "$backup/tss.bed" || return $?
    [[ ! -e "$DOWNSTREAM_SINGLE_CPG" ]] || cp -p -- "$DOWNSTREAM_SINGLE_CPG" "$backup/single_cpg.bed.gz" || return $?
    [[ ! -e "$DOWNSTREAM_TSS.reference.json" ]] || cp -p -- "$DOWNSTREAM_TSS.reference.json" "$backup/tss.bed.reference.json" || return $?
    [[ ! -e "$DOWNSTREAM_SINGLE_CPG.reference.json" ]] || cp -p -- "$DOWNSTREAM_SINGLE_CPG.reference.json" "$backup/single_cpg.bed.gz.reference.json" || return $?
    : > "$journal/BACKUPS_READY" || return $?

    mkdir -p "$(dirname "$DOWNSTREAM_TSS")" "$(dirname "$DOWNSTREAM_SINGLE_CPG")" || return $?
    if ! mv -f -- "$new/tss.bed" "$DOWNSTREAM_TSS" ||
       ! mv -f -- "$new/single_cpg.bed.gz" "$DOWNSTREAM_SINGLE_CPG" ||
       ! mv -f -- "$new/tss.bed.reference.json" "$DOWNSTREAM_TSS.reference.json" ||
       ! mv -f -- "$new/single_cpg.bed.gz.reference.json" "$DOWNSTREAM_SINGLE_CPG.reference.json" ||
       ! reference_binding relocate --reference "$fasta" --kind downstream --tss-bed "$DOWNSTREAM_TSS" --single-cpg-bed "$DOWNSTREAM_SINGLE_CPG" ||
       ! reference_binding check --reference "$fasta" --kind downstream --tss-bed "$DOWNSTREAM_TSS" --single-cpg-bed "$DOWNSTREAM_SINGLE_CPG" --annotation-gtf "$DOWNSTREAM_GTF" --species "$species"; then
        echo "ERROR: Publication of the $species downstream files failed. Restoring the previous complete set." >&2
        recover_downstream_commit "$species" || return $?
        return 1
    fi

    : > "$journal/FINISHED" || return $?
    retire_reference_journal "$journal" BACKUPS_READY || return $?
    echo "The $species downstream TSS and single-CpG references passed validation and are published."
}


validate_reference() {
    local species="$1" fasta="$2"

    primary_contigs_ready "$species" "$fasta" || {
        echo "ERROR: The $species assembled FASTA has unexpected primary chromosomes or spike-in sequences: $fasta" >&2
        return 1
    }
    biscuit_index_ready "$fasta" || {
        echo "ERROR: An $species FASTA, FAI, or BISCUIT index file is incomplete: $fasta" >&2
        return 1
    }
    bwa_index_ready "$fasta" || { echo "ERROR: The BWA index is incomplete: $fasta.bwa" >&2; return 1; }
    bismark_index_ready "$fasta" || {
        echo "ERROR: The $species Bismark index is incomplete or genome.fa differs from the reference: $fasta.bismark" >&2
        return 1
    }
    downstream_references_ready "$species" "$fasta" || {
        echo "ERROR: The $species downstream TSS or single-CpG reference is incomplete: $(dirname "$fasta")" >&2
        return 1
    }
}

reference_bundle_ready() {
    local species="$1" fasta="$2"

    assembled_reference_ready "$species" "$fasta" &&
        bwa_index_ready "$fasta" &&
        biscuit_index_ready "$fasta" &&
        bismark_index_ready "$fasta" &&
        downstream_references_ready "$species" "$fasta"
}

evaluate_reference_state() {
    local species="$1" fasta="$2" prefix
    local bwa_ready=0 assembled_ready=0 biscuit_ready=0 bismark_standard_ready=0 bismark_combined_ready=0 downstream_ready=0 bundle_ready=0

    case "$species" in
        hg38) prefix="HG38" ;;
        mm10) prefix="MM10" ;;
        *)
            echo "ERROR: Unsupported managed reference species: $species" >&2
            return 2
            ;;
    esac

    assembled_reference_ready "$species" "$fasta" && assembled_ready=1 || true
    bwa_index_ready "$fasta" && bwa_ready=1 || true
    biscuit_index_ready "$fasta" && biscuit_ready=1 || true
    bismark_standard_index_ready "$fasta" && bismark_standard_ready=1 || true
    bismark_combined_index_ready "$fasta" && bismark_combined_ready=1 || true
    downstream_references_ready "$species" "$fasta" && downstream_ready=1 || true

    if (( assembled_ready == 1 && bwa_ready == 1 && biscuit_ready == 1 && bismark_standard_ready == 1 && bismark_combined_ready == 1 && downstream_ready == 1 )); then
        bundle_ready=1
    fi

    printf -v "${prefix}_BWA_READY" '%d' "$bwa_ready"
    printf -v "${prefix}_ASSEMBLED_READY" '%d' "$assembled_ready"
    printf -v "${prefix}_BISCUIT_READY" '%d' "$biscuit_ready"
    printf -v "${prefix}_BISMARK_STANDARD_READY" '%d' "$bismark_standard_ready"
    printf -v "${prefix}_BISMARK_COMBINED_READY" '%d' "$bismark_combined_ready"
    printf -v "${prefix}_DOWNSTREAM_READY" '%d' "$downstream_ready"
    printf -v "${prefix}_BUNDLE_READY" '%d' "$bundle_ready"
}

prepare_reference_build_plan() {
    evaluate_reference_state hg38 "$HG38_REFERENCE"
    evaluate_reference_state mm10 "$MM10_REFERENCE"

    if (( HG38_BUNDLE_READY == 1 && MM10_BUNDLE_READY == 1 )); then
        echo "Build plan: The hg38 and mm10 reference bundles are READY."
    else
        echo "Build plan: Repair only the components that failed validation."
    fi
}
detect_reference_build_resources() {
    local platform cpus="" mem_mib="" mem_bytes="" detected
    platform="$(uname -s)"

    if [[ "${SLURM_CPUS_ON_NODE:-}" =~ ^[1-9][0-9]*$ ]]; then
        cpus="$SLURM_CPUS_ON_NODE"
    elif [[ "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]]; then
        cpus="$SLURM_CPUS_PER_TASK"
    elif [[ "$platform" == Darwin ]]; then
        cpus="$(/usr/sbin/sysctl -n hw.ncpu 2>/dev/null || true)"
    else
        cpus="$(getconf _NPROCESSORS_ONLN 2>/dev/null || true)"
    fi
    [[ "$cpus" =~ ^[1-9][0-9]*$ ]] || cpus=1
    (( cpus <= 16 )) || cpus=16

    if [[ "${SLURM_MEM_PER_NODE:-}" =~ ^[1-9][0-9]*$ ]]; then
        mem_mib="$SLURM_MEM_PER_NODE"
    elif [[ "${SLURM_MEM_PER_CPU:-}" =~ ^[1-9][0-9]*$ ]]; then
        mem_mib=$((SLURM_MEM_PER_CPU*cpus))
    elif [[ "$platform" == Darwin ]]; then
        mem_bytes="$(/usr/sbin/sysctl -n hw.memsize 2>/dev/null || true)"
        [[ "$mem_bytes" =~ ^[1-9][0-9]*$ ]] && mem_mib=$((mem_bytes/1024/1024)) || true
    elif [[ -r /proc/meminfo ]]; then
        detected="$(awk '$1 == "MemTotal:" {print int($2/1024); exit}' /proc/meminfo 2>/dev/null || true)"
        [[ "$detected" =~ ^[1-9][0-9]*$ ]] && mem_mib="$detected" || true
    fi
    [[ "$mem_mib" =~ ^[0-9]+$ ]] || mem_mib=0

    REFERENCE_BUILD_CPUS="$cpus"
    REFERENCE_BUILD_MEM_MIB="$mem_mib"
    BISMARK_INDEX_THREADS_PER_STRAND=$((cpus/2))
    (( BISMARK_INDEX_THREADS_PER_STRAND >= 1 )) || BISMARK_INDEX_THREADS_PER_STRAND=1
    (( BISMARK_INDEX_THREADS_PER_STRAND <= 8 )) || BISMARK_INDEX_THREADS_PER_STRAND=8
    # Bismark 3.6 builds CT and GA alongside Combined. Each uses half the Combined thread count, minimum one.
    BISMARK_COMBINED_INDEX_THREADS="$BISMARK_INDEX_THREADS_PER_STRAND"

    if (( cpus >= 4 && mem_mib >= 49152 )); then
        REFERENCE_PARALLEL_BISCUIT=1
        REFERENCE_PARALLEL_DOWNSTREAM=1
    else
        REFERENCE_PARALLEL_BISCUIT=0
        REFERENCE_PARALLEL_DOWNSTREAM=0
    fi

    echo "Reference build resources: CPUs=${REFERENCE_BUILD_CPUS}, memory=${REFERENCE_BUILD_MEM_MIB} MiB, Bismark CT/GA threads per strand=${BISMARK_INDEX_THREADS_PER_STRAND}, Combined threads=${BISMARK_COMBINED_INDEX_THREADS}, parallel BISCUIT builds=${REFERENCE_PARALLEL_BISCUIT}, parallel downstream builds=$REFERENCE_PARALLEL_DOWNSTREAM"
}


setup_reference() {
    local species="$1" genome_source="$2" fasta="$3"
    local prefix assembled_ready bundle_ready

    echo
    echo "=== Standard reference: $species ==="

    case "$species" in
        hg38)
            prefix=HG38
            assembled_ready="$HG38_ASSEMBLED_READY"
            bundle_ready="$HG38_BUNDLE_READY"
            ;;
        mm10)
            prefix=MM10
            assembled_ready="$MM10_ASSEMBLED_READY"
            bundle_ready="$MM10_BUNDLE_READY"
            ;;
        *)
            echo "ERROR: Unsupported managed reference species: $species" >&2
            return 2
            ;;
    esac

    if (( bundle_ready == 1 )); then
        echo "The $species reference bundle is READY. The current indexes and manifest are up to date."
        return 0
    fi

    if (( assembled_ready == 1 )); then
        echo "Reusing the $species assembly after validating its structure: $fasta"
    else
        echo "Build plan: The assembled $species FASTA or FAI failed structural validation. Rebuild the FASTA and its dependent indexes."
        assemble_reference "$species" "$genome_source" "$fasta" || return $?
        printf -v "${prefix}_BWA_READY" '%d' 0
        printf -v "${prefix}_BISCUIT_READY" '%d' 0
        printf -v "${prefix}_BISMARK_STANDARD_READY" '%d' 0
        printf -v "${prefix}_BISMARK_COMBINED_READY" '%d' 0
        printf -v "${prefix}_DOWNSTREAM_READY" '%d' 0
    fi

}

build_species_biscuit() {
    local species="$1" fasta prefix ready
    case "$species" in hg38) fasta="$HG38_REFERENCE"; prefix=HG38 ;; mm10) fasta="$MM10_REFERENCE"; prefix=MM10 ;; *) return 2 ;; esac
    eval "ready=\${${prefix}_BISCUIT_READY}"
    if (( ready == 1 )); then
        echo "Reusing the complete BISCUIT indexes: $fasta"
    else
        build_biscuit_index "$fasta"
    fi
}

run_biscuit_phase() {
    local hg_pid mm_pid hg_rc=0 mm_rc=0
    if (( REFERENCE_PARALLEL_BISCUIT == 1 && HG38_BISCUIT_READY == 0 && MM10_BISCUIT_READY == 0 )); then
        echo "Building the hg38 and mm10 BISCUIT indexes in parallel."
        build_species_biscuit hg38 & hg_pid=$!
        build_species_biscuit mm10 & mm_pid=$!
        REFERENCE_CHILD_PIDS="$hg_pid $mm_pid"
        if wait "$hg_pid"; then hg_rc=0; else hg_rc=$?; kill -TERM "$mm_pid" 2>/dev/null || true; fi
        if wait "$mm_pid"; then mm_rc=0; else mm_rc=$?; fi
        REFERENCE_CHILD_PIDS=""
        (( hg_rc == 0 && mm_rc == 0 )) || return 1
    else
        build_species_biscuit hg38 || return $?
        build_species_biscuit mm10 || return $?
    fi
}

build_species_bismark() {
    local species="$1" fasta prefix standard_ready combined_ready
    case "$species" in hg38) fasta="$HG38_REFERENCE"; prefix=HG38 ;; mm10) fasta="$MM10_REFERENCE"; prefix=MM10 ;; *) return 2 ;; esac
    eval "standard_ready=\${${prefix}_BISMARK_STANDARD_READY}"
    eval "combined_ready=\${${prefix}_BISMARK_COMBINED_READY}"

    if (( standard_ready == 1 )); then
        echo "Reusing the standard Bismark CT/GA indexes: $fasta.bismark"
    else
        build_bismark_standard_index "$fasta" || return $?
        printf -v "${prefix}_BISMARK_STANDARD_READY" '%d' 1
    fi

    if (( combined_ready == 1 )); then
        echo "Reusing the Bismark Combined index: $fasta.bismark/Bisulfite_Genome/Combined"
    else
        build_bismark_combined_index "$fasta" || return $?
        printf -v "${prefix}_BISMARK_COMBINED_READY" '%d' 1
    fi
}

run_bismark_phase() {
    build_species_bismark hg38 || return $?
    build_species_bismark mm10 || return $?
}

build_species_downstream() {
    local species="$1" fasta prefix ready
    case "$species" in hg38) fasta="$HG38_REFERENCE"; prefix=HG38 ;; mm10) fasta="$MM10_REFERENCE"; prefix=MM10 ;; *) return 2 ;; esac
    eval "ready=\${${prefix}_DOWNSTREAM_READY}"
    if (( ready == 1 )); then
        echo "Reusing the downstream TSS and single-CpG references: $(dirname "$fasta")"
    else
        build_downstream_references "$species" "$fasta"
    fi
}

run_downstream_phase() {
    local hg_pid mm_pid hg_rc=0 mm_rc=0
    if (( REFERENCE_PARALLEL_DOWNSTREAM == 1 && HG38_DOWNSTREAM_READY == 0 && MM10_DOWNSTREAM_READY == 0 )); then
        echo "Building the hg38 and mm10 downstream references in parallel."
        build_species_downstream hg38 & hg_pid=$!
        build_species_downstream mm10 & mm_pid=$!
        REFERENCE_CHILD_PIDS="$hg_pid $mm_pid"
        if wait "$hg_pid"; then hg_rc=0; else hg_rc=$?; kill -TERM "$mm_pid" 2>/dev/null || true; fi
        if wait "$mm_pid"; then mm_rc=0; else mm_rc=$?; fi
        REFERENCE_CHILD_PIDS=""
        (( hg_rc == 0 && mm_rc == 0 )) || return 1
    else
        build_species_downstream hg38 || return $?
        build_species_downstream mm10 || return $?
    fi
}

finalize_reference_species() {
    local species="$1" genome_source fasta prefix bundle_ready
    case "$species" in
        hg38) genome_source="$HG38_SOURCE"; fasta="$HG38_REFERENCE"; prefix=HG38 ;;
        mm10) genome_source="$MM10_SOURCE"; fasta="$MM10_REFERENCE"; prefix=MM10 ;;
        *) return 2 ;;
    esac
    eval "bundle_ready=\${${prefix}_BUNDLE_READY}"
    if (( bundle_ready == 0 )); then
        if ! validate_reference "$species" "$fasta"; then
            return 1
        fi
    fi
    echo "$species reference: READY"
}


# Reference scheduling under Slurm and stage entrypoints
slurm_resources_sufficient() {
    local cpus mem_mib

    [[ -n "${SLURM_JOB_ID:-}" ]] || {
        echo "No active Slurm allocation found."
        return 1
    }

    cpus="${SLURM_CPUS_ON_NODE:-}"
    if [[ ! "$cpus" =~ ^[1-9][0-9]*$ ]]; then
        cpus="${SLURM_CPUS_PER_TASK:-}"
    fi
    if [[ ! "$cpus" =~ ^[1-9][0-9]*$ ]]; then
        echo "Slurm job ${SLURM_JOB_ID}: Could not determine the allocated CPUs. Submitting a separate reference build job."
        return 1
    fi

    if [[ "${SLURM_MEM_PER_NODE:-}" =~ ^[1-9][0-9]*$ ]]; then
        mem_mib="${SLURM_MEM_PER_NODE}"
    elif [[ "${SLURM_MEM_PER_CPU:-}" =~ ^[1-9][0-9]*$ ]]; then
        mem_mib=$(( SLURM_MEM_PER_CPU * cpus ))
    else
        echo "Slurm job ${SLURM_JOB_ID}: Could not determine the allocated memory. Submitting a separate reference build job."
        return 1
    fi

    echo "Active Slurm allocation: job=${SLURM_JOB_ID}, CPUs=${cpus}, memory=${mem_mib} MiB"
    echo "Minimum reference build resources: CPUs>=${REFERENCE_MIN_CPUS}, memory>=${REFERENCE_MIN_MEM_MIB} MiB"

    if (( cpus >= REFERENCE_MIN_CPUS && mem_mib >= REFERENCE_MIN_MEM_MIB )); then
        echo "The current Slurm allocation meets the reference build requirements. Reusing it."
        return 0
    fi

    echo "The current Slurm allocation falls below the reference build requirements. Submitting a separate build job."
    return 1
}

# Write progress to stdout, captured by run_logged, and to the controlling terminal if stdout was redirected.
progress_tee() {
    local data
    data="$(cat)"
    [[ -n "$data" ]] || return 0
    printf '%s\n' "$data"
    if [[ ! -t 1 && -w /dev/tty ]]; then
        printf '%s\n' "$data" 2>/dev/null > /dev/tty || true
    fi
    return 0
}

# Get final status from the current user's sacct records. Retry empty records and defer to caller-side output validation if accounting is unavailable.
slurm_job_final_status() {
    local job_id="$1" retry_sleep="${2:-5}"
    local attempt row state exit_code
    command -v sacct >/dev/null 2>&1 || {
        echo "WARNING: sacct is unavailable. The final build checks will verify job $job_id."
        return 0
    }
    state=""
    for attempt in 1 2 3 4 5 6; do
        row="$(sacct -j "$job_id" -X -n -P -o 'State,ExitCode' -u "$(id -un)" 2>/dev/null | head -n 1)" || row=""
        IFS='|' read -r state exit_code <<< "$row"
        state="${state//[[:space:]]/}"
        exit_code="${exit_code//[[:space:]]/}"
        [[ -n "$state" ]] && break
        state=""
        sleep "$retry_sleep"
    done
    if [[ -z "$state" ]]; then
        echo "WARNING: Accounting data is pending for job $job_id. The final build checks will verify its output."
        return 0
    fi
    echo "Slurm job $job_id final status: state=$state exit=$exit_code"
    [[ "$state" == COMPLETED && "$exit_code" == 0:0 ]] && return 0
    return 1
}

# Poll the queue and logs, then get the final status from sacct. Ctrl+C ends the wait while leaving the job running.
wait_slurm_job_with_progress() {
    local job_id="$1" log_file="$2" label="$3" poll_seconds="${4:-30}"
    local waited=0 polls=0 last_state_key="" state_key queue_output
    local state runtime node reason last_log_lines=-1 log_lines saved_int_trap
    saved_int_trap="$(trap -p INT)"
    trap 'printf "Stopped waiting for job %s. Use tail -f %s to view its log or scancel %s to cancel it.\n" "$job_id" "$log_file" "$job_id" >&2; exit 130' INT
    while :; do
        if ! queue_output="$(squeue -h -j "$job_id" -o '%T|%M|%N|%r' 2>&1)"; then
            [[ "$queue_output" == *"Invalid job id"* ]] && break
            printf '[%s] squeue unavailable, retrying: %s\n' "$label" "$queue_output" | progress_tee
            sleep "$poll_seconds"
            waited=$((waited + poll_seconds))
            continue
        fi
        IFS='|' read -r state runtime node reason <<< "$queue_output"
        [[ -n "${state:-}" ]] || break
        [[ "${reason:-}" == "None" ]] && reason=""
        state_key="$state|$reason"
        if (( polls == 0 )) || [[ "$state_key" != "$last_state_key" ]] || (( polls % 10 == 0 )); then
            printf '[%s] waited %ss: state=%s runtime=%s node=%s%s' \
                "$label" "$waited" "$state" "$runtime" "$node" "${reason:+ reason=$reason}" | progress_tee
            last_state_key="$state_key"
        fi
        if [[ -f "$log_file" ]]; then
            log_lines="$(wc -l < "$log_file" 2>/dev/null | tr -d '[:space:]')"
            [[ "$log_lines" =~ ^[0-9]+$ ]] || log_lines=0
            if (( log_lines > last_log_lines )); then
                tail -n 2 -- "$log_file" 2>/dev/null | sed 's/^/    | /' | progress_tee
                last_log_lines="$log_lines"
            fi
        fi
        sleep "$poll_seconds"
        waited=$((waited + poll_seconds))
        polls=$((polls + 1))
    done
    if [[ -n "$saved_int_trap" ]]; then
        eval "$saved_int_trap"
    else
        trap - INT
    fi
    slurm_job_final_status "$job_id"
}

# Submit a Slurm reference build and poll until it finishes. On failure, show the end of its log.
submit_slurm_reference_setup() {
    local sbatch_bin job_output job_id ref_log log_pattern

    sbatch_bin="$(command -v sbatch || true)"
    [[ -n "$sbatch_bin" && -x "$sbatch_bin" ]] || {
        echo "ERROR: sbatch is unavailable on this Linux HPC host." >&2
        if [[ -n "${SLURM_JOB_ID:-}" ]]; then
            echo "The current Slurm allocation (job=${SLURM_JOB_ID}) cannot submit new jobs." >&2
        fi
        echo "Run the following command on a login node with sbatch:" >&2
        echo "  bash core/doctor.sh reference" >&2
        return 127
    }

    mkdir -p "$REFERENCE_LOG_ROOT"
    log_pattern="$REFERENCE_LOG_ROOT/reference_setup_%j.log"

    if [[ -n "${SLURM_JOB_ID:-}" ]]; then
        echo "The current Slurm allocation falls short of the reference build requirements, or its resources could not be verified: job=${SLURM_JOB_ID}"
        echo "Submitting a separate reference build job and waiting for it to finish."
    else
        echo "The Linux HPC session has insufficient allocated resources. Submitting a separate reference build job."
    fi
    echo "Slurm resources: ${REFERENCE_SUBMIT_CPUS} CPUs, ${REFERENCE_SUBMIT_MEM} memory"

    job_output="$($sbatch_bin \
        --parsable \
        --job-name=Alopex_reference_setup \
        --nodes=1 \
        --ntasks=1 \
        --cpus-per-task="$REFERENCE_SUBMIT_CPUS" \
        --mem="$REFERENCE_SUBMIT_MEM" \
        --chdir="$PIPELINE_ROOT" \
        --output="$log_pattern" \
        --error="$log_pattern" \
        --export=ALL \
        "$DOCTOR_SELF_PATH" reference)" || {
        echo "ERROR: sbatch failed to submit the reference build." >&2
        return 1
    }
    job_id="${job_output%%;*}"
    job_id="${job_id%%.*}"
    if ! [[ "$job_id" =~ ^[0-9]+$ ]]; then
        echo "ERROR: Could not parse a Slurm job ID from this output: $job_output" >&2
        return 1
    fi
    ref_log="$REFERENCE_LOG_ROOT/reference_setup_${job_id}.log"
    echo "SLURM job    : $job_id"
    echo "SLURM log    : $ref_log"

    if ! wait_slurm_job_with_progress "$job_id" "$ref_log" "reference build"; then
        echo "ERROR: Slurm reference build failed (job ${job_id})." >&2
        if [[ -f "$ref_log" ]]; then
            echo "--- Slurm job log tail: $ref_log ---" >&2
            tail -n 40 -- "$ref_log" >&2 || true
            echo "--- End of Slurm job log ---" >&2
        else
            echo "Slurm job log not found. List candidate logs with: ls -t $REFERENCE_LOG_ROOT/reference_setup_*.log" >&2
        fi
        if [[ -n "${SLURM_JOB_ID:-}" ]]; then
            echo "If this cluster disallows nested sbatch, retry from a login node:" >&2
            echo "  bash core/doctor.sh reference" >&2
        fi
        return 1
    fi
    echo "Slurm reference build finished: job $job_id"
}

run_reference_build() {
    check_prerequisites_reference build || return $?

    prepare_reference_build_plan || return $?

    if (( HG38_ASSEMBLED_READY == 0 || MM10_ASSEMBLED_READY == 0 || HG38_DOWNSTREAM_READY == 0 || MM10_DOWNSTREAM_READY == 0 )); then
        check_sources_for_build_plan || return $?
    else
        echo "Checking the existing reference assembly and indexes without validating the source FASTA and GTF files."
    fi

    detect_reference_build_resources || return $?

    setup_reference hg38 "$HG38_SOURCE" "$HG38_REFERENCE" || return $?
    setup_reference mm10 "$MM10_SOURCE" "$MM10_REFERENCE" || return $?
    run_biscuit_phase || return $?
    run_bismark_phase || return $?
    if (( HG38_BWA_READY == 0 )); then build_bwa_index "$HG38_REFERENCE" || return $?; fi
    if (( MM10_BWA_READY == 0 )); then build_bwa_index "$MM10_REFERENCE" || return $?; fi
    run_downstream_phase || return $?
    finalize_reference_species hg38 || return $?
    finalize_reference_species mm10 || return $?

    echo
    echo "SUCCESS: Verified both reference bundles on disk, including FASTA, BISCUIT/Bismark/BWA indexes, and TSS and single-CpG references."
}


run_preflight_checks() {
    check_prerequisites_reference readonly

    if reference_bundle_ready hg38 "$HG38_REFERENCE" &&
       reference_bundle_ready mm10 "$MM10_REFERENCE"; then
        REFERENCES_READY=1
        echo "Preflight: Both reference bundles are READY. Reusing the existing indexes."
    else
        REFERENCES_READY=0
        echo "Preflight: At least one reference, index, or downstream component needs repair."
    fi
}


main_reference() {
    local platform

    run_preflight_checks

    if (( REFERENCES_READY == 1 )); then
        echo
        echo "SUCCESS: The hg38 and mm10 reference bundles are complete."
        return 0
    fi

    if (( CHECK_ONLY == 1 )); then
        echo "NOT READY: At least one standard reference bundle requires a build or repair." >&2
        return 1
    fi

    platform="$(uname -s)"
    case "$platform" in
        Darwin)
            echo "Platform: macOS"
            with_transaction_lock_reference run_reference_build
            ;;
        Linux)
            echo "Platform: Linux HPC"
            if slurm_resources_sufficient; then
                with_transaction_lock_reference run_reference_build
            else
                submit_slurm_reference_setup || return $?
                run_preflight_checks
                if (( REFERENCES_READY == 1 )); then
                    echo "SUCCESS: The reference bundles passed final validation after the Slurm build."
                else
                    echo "ERROR: The reference bundles failed final validation after the Slurm build." >&2
                    return 1
                fi
            fi
            ;;
        *)
            echo "ERROR: Unsupported operating system: $platform" >&2
            echo "Supported build platforms are macOS (Darwin) and Linux HPC." >&2
            exit 2
            ;;
    esac
}


# Reference entrypoint. The dispatcher calls this function, which starts in strict shell mode.
run_reference_section() {
    set -euo pipefail
    CHECK_ONLY=0
    if (( $# > 1 )); then
        echo "ERROR: core/doctor.sh reference accepts only --check or --help." >&2
        usage_reference >&2
        return 2
    fi
    if (( $# == 1 )); then
        case "$1" in
            --check)
                CHECK_ONLY=1
                ;;
            -h|--help|help)
                usage_reference
                return 0
                ;;
            *)
                echo "ERROR: Unknown argument for core/doctor.sh reference: $1" >&2
                echo "Doctor manages hg38 and mm10. Build references for other species separately." >&2
                usage_reference >&2
                return 2
                ;;
        esac
    fi
    main_reference
}


# Rust demultiplexer build and atomic publication
DEMUX_ROOT="$PIPELINE_ROOT/core/demux_rs"
RUST_STATE_ROOT="$PIPELINE_ROOT/conda/rust"
RUST_LOG_ROOT="$RUST_STATE_ROOT/logs"
CARGO_HOME="$RUST_STATE_ROOT/cargo-home"

DEMUX_LOCK="$PIPELINE_ROOT/conda/.locks/demux-build.lock.d"

DEMUX_BIN="$RUST_STATE_ROOT/bin/demux_rs"

DEMUX_BUILD_CANDIDATE=""
DEMUX_PUBLISH_TEMP=""

cleanup_demux_build_candidate() {
    [[ -z "$DEMUX_PUBLISH_TEMP" ]] || rm -f -- "$DEMUX_PUBLISH_TEMP" 2>/dev/null || true
    DEMUX_PUBLISH_TEMP=""
    DEMUX_BUILD_CANDIDATE=""
}

cleanup_demux_transaction() {
    cleanup_demux_build_candidate
    txn_release_lock "$DEMUX_LOCK"
}

demux_transaction_signal() {
    exit "$1"
}

with_transaction_lock_demux() {
    local rc release_rc
    txn_acquire_lock "$DEMUX_LOCK" "demux build transaction" || return $?

    trap 'cleanup_demux_transaction' EXIT
    trap 'demux_transaction_signal 130' INT
    trap 'demux_transaction_signal 143' TERM
    trap 'demux_transaction_signal 129' HUP

    if "$@"; then
        rc=0
    else
        rc=$?
    fi

    cleanup_demux_build_candidate
    trap - EXIT INT TERM HUP
    if txn_release_lock "$DEMUX_LOCK"; then :; else
        release_rc=$?
        (( rc != 0 )) || rc="$release_rc"
    fi
    return "$rc"
}

SLURM_CPUS=8
SLURM_MEM="16G"

usage_demux() {
    cat <<'USAGE'
Usage:
  bash core/doctor.sh demux [--check]

Options:
  --check
    Check that the recorded Rust source identity matches the published binary without writing.

Build behavior:
  macOS:
    Fetch Rust crates, then test and build demux_rs locally.

  Linux HPC:
    Check whether all Cargo.lock dependencies are in the pipeline's private shared Cargo cache.
    With a complete cache, build offline inside an active Slurm job or submit a build with 8 CPUs and 16 GiB of memory.
    Fetch missing crates from a login node. If the cache is incomplete on a Slurm compute node,
    the command exits and asks you to rerun from a login node.
USAGE
}


CARGO_BIN="$CONTROL_ENV/bin/cargo"
RUSTC_BIN="$CONTROL_ENV/bin/rustc"

# Use the dedicated CLI to compute or check the source identity compiled into demux_rs.
run_demux_identity_cli() {
    env \
        -u PYTHONHOME -u PYTHONPATH -u PYTHONSTARTUP -u PYTHONUSERBASE -u VIRTUAL_ENV \
        PYTHONPATH="$PIPELINE_ROOT/core" \
        PYTHONNOUSERSITE=1 \
        "$PYTHON_BIN" -m alopex demux-identity "$@"
}

# Check the control environment, Rust toolchain, and demux_rs source identity file. Prepare caches in build mode.
check_prerequisites_demux() {
    [[ -x "$PYTHON_BIN" ]] || {
        echo "ERROR: The control environment is missing: $PYTHON_BIN" >&2
        echo "Run core/doctor.sh first. Use core/doctor.sh conda to rebuild the Conda environments." >&2
        return 127
    }

    [[ -x "$CARGO_BIN" ]] || {
        echo "ERROR: Cargo is missing from the control environment: $CARGO_BIN" >&2
        echo "Run core/doctor.sh first. Use core/doctor.sh conda to rebuild the Conda environments." >&2
        return 127
    }

    [[ -x "$RUSTC_BIN" ]] || {
        echo "ERROR: rustc is missing from the control environment: $RUSTC_BIN" >&2
        echo "Run core/doctor.sh first. Use core/doctor.sh conda to rebuild the Conda environments." >&2
        return 127
    }

    [[ -f "$DEMUX_ROOT/Cargo.toml" && -f "$DEMUX_ROOT/Cargo.lock" ]] || {
        echo "ERROR: Cargo.toml or Cargo.lock is missing from: $DEMUX_ROOT" >&2
        return 2
    }
    if [[ "${1:-build}" == "build" ]]; then
        mkdir -p "$RUST_STATE_ROOT" "$RUST_LOG_ROOT" "$CARGO_HOME"
    fi
}

fetch_dependencies() {
    echo "Downloading Rust dependencies to the Pipeline private Cargo cache: $CARGO_HOME"
    "$CARGO_BIN" fetch --manifest-path "$DEMUX_ROOT/Cargo.toml" --locked
}

check_offline_dependencies() {
    echo "Checking Rust dependencies in the shared Cargo cache: $CARGO_HOME"
    echo "On a network filesystem, this check can take several minutes to produce output."
    local started="$SECONDS"
    "$CARGO_BIN" fetch \
        --manifest-path "$DEMUX_ROOT/Cargo.toml" \
        --locked \
        --offline || return $?
    echo "Checked the Rust dependency cache in $((SECONDS - started))s."
}

demux_source_revision() {
    run_demux_identity_cli revision "$DEMUX_ROOT"
}

verify_built_binary() {
    local expected_revision="$1" binary="${2:-$DEMUX_BIN}"
    [[ -x "$binary" ]] || {
        echo "ERROR: The demux binary is missing after the build: $binary" >&2
        return 1
    }
    run_demux_identity_cli verify-binary "$binary" "$expected_revision" >/dev/null
}

# Reuse the build cache under the demux transaction lock, resolving paths from the active RUST_STATE_ROOT to isolate the sandbox.
prepare_demux_build_candidate() {
    mkdir -p "$RUST_STATE_ROOT/candidates" || return $?
    DEMUX_BUILD_CANDIDATE="$RUST_STATE_ROOT/candidates/demux.target"
    export CARGO_TARGET_DIR="$DEMUX_BUILD_CANDIDATE"
}

# Propagate publication failures explicitly because a conditional transaction call can suppress errexit and let execution overwrite the old binary.
publish_demux_binary() {
    local source_binary="$1" expected_revision="$2"
    local destination="$DEMUX_BIN" temporary
    mkdir -p "$(dirname "$destination")" || return $?
    DEMUX_PUBLISH_TEMP="$(mktemp "$destination.tmp.XXXXXX")" || return $?
    temporary="$DEMUX_PUBLISH_TEMP"
    cp "$source_binary" "$temporary" || return $?
    chmod +x "$temporary" || return $?
    verify_built_binary "$expected_revision" "$temporary" || return $?
    mv -f -- "$temporary" "$destination" || return $?
    DEMUX_PUBLISH_TEMP=""
}

# Run cargo test and cargo build in the candidate directory, online or offline as configured. Check the identity before publishing the binary atomically.
build_demux() {
    local offline="$1"
    local jobs="${2:-}"
    local source_revision
    local -a cargo_args=(--release --locked)

    # Use the pinned libz-sys bundled zlib to avoid successful host detection followed by a missing -lz with the Conda linker.
    export LIBZ_SYS_STATIC=1

    if [[ "$offline" == "1" ]]; then
        cargo_args+=(--offline)
    fi
    if [[ -n "$jobs" ]]; then
        cargo_args+=(-j "$jobs")
    fi

    cd "$DEMUX_ROOT" || return $?
    prepare_demux_build_candidate || return $?
    source_revision="$(demux_source_revision)" || return $?
    export DNA_PIPELINE_SOURCE_REVISION="$source_revision"

    echo "demux source identity: $DNA_PIPELINE_SOURCE_REVISION"
    echo "Rust build host: $(hostname)"
    if [[ -n "${SLURM_JOB_ID:-}" ]]; then
        echo "SLURM job: $SLURM_JOB_ID"
    fi

    if [[ "$offline" == "1" ]]; then
        echo "Testing demux_rs offline..."
    else
        echo "Testing demux_rs locally..."
    fi
    if ! "$CARGO_BIN" test "${cargo_args[@]}"; then
        echo "ERROR: cargo test failed for demux_rs. The candidate binary was not published." >&2
        return 1
    fi

    if [[ "$offline" == "1" ]]; then
        echo "Compiling demux_rs offline..."
    else
        echo "Compiling demux_rs locally..."
    fi
    if ! "$CARGO_BIN" build "${cargo_args[@]}"; then
        echo "ERROR: cargo build failed for demux_rs. The candidate binary was not published." >&2
        return 1
    fi

    verify_built_binary "$source_revision" "$DEMUX_BUILD_CANDIDATE/release/demux_rs" || return $?
    publish_demux_binary "$DEMUX_BUILD_CANDIDATE/release/demux_rs" "$source_revision" || return $?
    cleanup_demux_build_candidate
    unset CARGO_TARGET_DIR
    printf 'Built: %s\n' "$DEMUX_BIN"
}

# Submit an offline Slurm build with 8 CPUs and 16 GiB of memory, then poll until it finishes. Verify the binary identity on success or show the log tail on failure.
submit_slurm_build() {
    local sbatch_bin job_output job_id job_log log_pattern
    sbatch_bin="$(command -v sbatch || true)"
    [[ -n "$sbatch_bin" && -x "$sbatch_bin" ]] || {
        echo "ERROR: sbatch is unavailable on this Linux host." >&2
        echo "Run core/doctor.sh demux on an HPC login node with Slurm client commands." >&2
        return 127
    }

    log_pattern="$RUST_LOG_ROOT/demux_build_%j.log"
    echo "Submitting an offline Slurm build for demux_rs with 8 CPUs and 16 GiB of memory."

    job_output="$($sbatch_bin \
        --parsable \
        --job-name=Alopex_demux_build \
        --nodes=1 \
        --ntasks=1 \
        --cpus-per-task="$SLURM_CPUS" \
        --mem="$SLURM_MEM" \
        --chdir="$PIPELINE_ROOT" \
        --output="$log_pattern" \
        --error="$log_pattern" \
        --export=ALL \
        "$DOCTOR_SELF_PATH" demux)" || {
        echo "ERROR: sbatch failed to submit the demux build." >&2
        return 1
    }
    job_id="${job_output%%;*}"
    job_id="${job_id%%.*}"
    if ! [[ "$job_id" =~ ^[0-9]+$ ]]; then
        echo "ERROR: Could not parse a Slurm job ID from this output: $job_output" >&2
        return 1
    fi
    job_log="$RUST_LOG_ROOT/demux_build_${job_id}.log"
    echo "SLURM job: $job_id"
    echo "SLURM log: $job_log"

    if ! wait_slurm_job_with_progress "$job_id" "$job_log" "demux build"; then
        echo "ERROR: Slurm demux build failed (job ${job_id})." >&2
        if [[ -f "$job_log" ]]; then
            echo "--- Slurm job log tail: $job_log ---" >&2
            tail -n 40 -- "$job_log" >&2 || true
            echo "--- End of Slurm job log ---" >&2
        else
            echo "Slurm job log not found. List candidate logs with: ls -t $RUST_LOG_ROOT/demux_build_*.log" >&2
        fi
        return 1
    fi

    verify_built_binary "$(demux_source_revision)" || {
        echo "ERROR: The demux binary failed identity verification after the Slurm build (job ${job_id})." >&2
        return 1
    }
    echo "Slurm demux build finished: job $job_id"
}

demux_fetch_and_build() {
    fetch_dependencies || return $?
    build_demux 0
}
demux_offline_build() {
    build_demux 1 "${SLURM_CPUS_PER_TASK:-$SLURM_CPUS}"
}
demux_fetch_only() {
    fetch_dependencies
}

# With --check, validate without writing. Otherwise, fetch and build offline through the macOS or Linux HPC workflow.
main_demux() {
    local platform revision
    platform="$(uname -s)"

    if (( CHECK_ONLY == 1 )); then
        check_prerequisites_demux check
        revision="$(demux_source_revision)"
        verify_built_binary "$revision"
        echo "READY: The demux_rs binary matches its source identity."
        return 0
    fi

    case "$platform" in
        Darwin)
            echo "Platform: macOS"
            check_prerequisites_demux
            with_transaction_lock_demux demux_fetch_and_build
            ;;

        Linux)
            echo "Platform: Linux HPC"
            check_prerequisites_demux

            if check_offline_dependencies; then
                echo "The shared Cargo cache contains all required Rust dependencies."

                if [[ -n "${SLURM_JOB_ID:-}" ]]; then
                    echo "Detected an active Slurm job. Building demux_rs offline within the existing allocation."
                    with_transaction_lock_demux demux_offline_build
                else
                    echo "Rust dependencies are ready. Submitting an offline build through Slurm."
                    submit_slurm_build
                fi
            else
                echo "The shared Cargo cache lacks required Rust dependencies: $CARGO_HOME" >&2

                if [[ -n "${SLURM_JOB_ID:-}" ]]; then
                    echo "ERROR: A Slurm compute job cannot download missing Rust dependencies." >&2
                    echo "Run the following command on an HPC login node:" >&2
                    echo "  bash core/doctor.sh demux" >&2
                    exit 2
                fi

                echo "On the HPC login node, download missing Rust dependencies."
                with_transaction_lock_demux demux_fetch_only
                submit_slurm_build
            fi
            ;;

        *)
            echo "ERROR: Unsupported operating system: $platform" >&2
            echo "Supported platforms are macOS (Darwin) and Linux HPC." >&2
            exit 2
            ;;
    esac
}


# Dependency cache maintenance
# Download entrypoint. Warm the Conda package cache and Cargo dependency cache without creating or publishing environments, compiling, or submitting jobs.
run_download_section() {
    set -euo pipefail
    CHECK_ONLY=0
    export CARGO_HOME
    if (( $# > 0 )); then
        echo "ERROR: core/doctor.sh download accepts no arguments." >&2
        doctor_usage >&2
        return 2
    fi
    local conda_bin conda_dir role specification warm_root help_text
    local -a specifier_args=()
    require_specification "$ENVS_SPEC"
    mkdir -p "$CONDA_ROOT" "$PACKAGE_CACHE" "$SETUP_HOME" "$SETUP_ENVS" "$SETUP_CACHE" "$SETUP_CONFIG" "$ENVS_BUILD_DIR"
    warm_root="$CONDA_ROOT/.build/warm"
    mkdir -p "$warm_root"
    resolve_seed_conda || return $?
    if [[ -x "$CONDA_ROOT/current/control/bin/conda" ]]; then
        conda_bin="$CONDA_ROOT/current/control/bin/conda"
    else
        conda_bin="$SEED_CONDA"
    fi
    conda_dir="$(cd "$(dirname "$conda_bin")" && pwd -P)"
    help_text="$(run_conda_probe "$conda_bin" create --help)" || return $?
    [[ "$help_text" == *"--download-only"* ]] || {
        echo "ERROR: $conda_bin does not support conda create --download-only and cannot populate the package cache." >&2
        return 127
    }
    if [[ "$help_text" == *"--environment-specifier"* ]]; then
        specifier_args=(--environment-specifier environment-yaml)
    fi
    export PATH="$conda_dir:$HOST_PATH"
    validate_seed_context
    txn_acquire_lock "$ENVIRONMENT_LOCK" "conda cache warm" || return $?
    trap cleanup_setup_transaction EXIT
    for role in control biscuit bismark rastair notebook; do
        specification="$(extract_env_spec "$role")" || return $?
        echo "Populating the Conda package cache for $role"
        env \
            "${CLEAN_ENVIRONMENT[@]}" \
            CONDA_ALWAYS_YES=true \
            CONDA_DEFAULT_THREADS=1 \
            CONDA_EXECUTE_THREADS=1 \
            CONDA_FETCH_THREADS=1 \
            CONDA_REMOTE_MAX_RETRIES=5 \
            CONDA_REPODATA_THREADS=1 \
            CONDA_VERIFY_THREADS=1 \
            PYTHONNOUSERSITE=1 \
            "$conda_bin" create \
                --download-only \
                "${specifier_args[@]}" \
                --prefix "$warm_root/$role" \
                --file "$specification"
    done
    txn_release_lock "$ENVIRONMENT_LOCK" || return $?
    trap - EXIT
    echo "Populating the Rust dependency cache with cargo fetch."
    with_transaction_lock_demux demux_fetch_only
    echo "Cached dependencies in $PACKAGE_CACHE and ${CARGO_HOME}. The Conda and demux stages can now run offline."
}


# Demux entrypoint. The dispatcher calls this function, which starts in strict shell mode.
run_demux_section() {
    set -euo pipefail
    CHECK_ONLY=0
    export CARGO_HOME
    if (( $# > 1 )); then
        echo "ERROR: core/doctor.sh demux accepts only --check or --help." >&2
        usage_demux >&2
        return 2
    fi
    if (( $# == 1 )); then
        case "$1" in
            --check)
                CHECK_ONLY=1
                ;;
            -h|--help|help)
                usage_demux
                return 0
                ;;
            *)
                echo "ERROR: Unknown argument: $1" >&2
                usage_demux >&2
                return 2
                ;;
        esac
    fi
    export RUSTC="$RUSTC_BIN"
    main_demux
}


# Doctor fixtures, logs, and route regression tests
RUN_PIPELINE="$PIPELINE_ROOT/core/run_pipeline.sh"

BENCHMARK_ROOT="$PIPELINE_ROOT/resources/doctor_benchmark"
BENCHMARK_JSON="$BENCHMARK_ROOT/benchmark.json"

DOCTOR_TMP_PARENT="$PIPELINE_ROOT/logs"

# Clean up the current Doctor sandbox if initialization is interrupted.
doctor_early_cleanup() {
    local status=$?
    trap - EXIT INT TERM HUP
    remove_doctor_sandbox || true
    exit "$status"
}

EXECUTOR=""
CURRENT_STEP="initialization"
FINAL_STATUS="NOT READY"
DOCTOR_TOTAL_STEPS=9
DOCTOR_STEP=0
DOCTOR_STEP_STARTED=0
DOCTOR_ACTIVE_COMMAND_PID=""
DOCTOR_ACTIVE_ROUTE_PIDS=""
DOCTOR_ACTIVE_ROUTE_JOB_IDS=""


# Send termination progress and warnings to the detail log.
doctor_terminate_pid_bounded() {
    txn_terminate_pid_bounded "$1" "$2" "${DOCTOR_TERMINATION_GRACE_SECONDS:-15}" "${3:-0}" \
        >> "$DETAIL_LOG" 2>&1
}
stop_active_command() {
    local active_pid="${DOCTOR_ACTIVE_COMMAND_PID:-}"
    DOCTOR_ACTIVE_COMMAND_PID=""
    [[ "$active_pid" =~ ^[0-9]+$ ]] || return 0
    doctor_terminate_pid_bounded "$active_pid" "active Doctor command"
}
stop_active_routes() {
    local active_pid
    local job_id
    for job_id in ${DOCTOR_ACTIVE_ROUTE_JOB_IDS:-}; do
        [[ "$job_id" =~ ^[0-9]+$ ]] || continue
        scancel "$job_id" >> "$DETAIL_LOG" 2>&1 || true
    done
    DOCTOR_ACTIVE_ROUTE_JOB_IDS=""
    for active_pid in ${DOCTOR_ACTIVE_ROUTE_PIDS:-}; do
        [[ "$active_pid" =~ ^[0-9]+$ ]] || continue
        if txn_pid_is_running "$active_pid"; then
            printf 'Sending TERM to the active Doctor route (pid=%s)\n' "$active_pid" >> "$DETAIL_LOG"
            txn_signal_process_tree "$active_pid" TERM
        fi
    done
    for active_pid in ${DOCTOR_ACTIVE_ROUTE_PIDS:-}; do
        [[ "$active_pid" =~ ^[0-9]+$ ]] || continue
        doctor_terminate_pid_bounded "$active_pid" "active Doctor route" 1
    done
    DOCTOR_ACTIVE_ROUTE_PIDS=""
}
doctor_refresh_active_route_pids() {
    DOCTOR_ACTIVE_ROUTE_PIDS=""
    [[ -z "${ROUTE_A_RC:-}" && "${ROUTE_A_PID:-}" =~ ^[0-9]+$ ]] && DOCTOR_ACTIVE_ROUTE_PIDS="$ROUTE_A_PID"
    if [[ -z "${ROUTE_B_RC:-}" && "${ROUTE_B_PID:-}" =~ ^[0-9]+$ ]]; then
        DOCTOR_ACTIVE_ROUTE_PIDS="${DOCTOR_ACTIVE_ROUTE_PIDS:+$DOCTOR_ACTIVE_ROUTE_PIDS }$ROUTE_B_PID"
    fi
}
doctor_fail_fast_routes() {
    local now
    now="$(date +%s)"
    if [[ -n "${ROUTE_A_RC:-}" ]] && (( ROUTE_A_RC != 0 )) && [[ -z "${ROUTE_B_RC:-}" ]]; then
        printf 'Route A failed (rc=%s). Requesting cancellation of Route B.\n' "$ROUTE_A_RC" >> "$DETAIL_LOG"
        [[ "${ROUTE_B_JOB_ID:-}" =~ ^[0-9]+$ ]] && scancel "$ROUTE_B_JOB_ID" >> "$DETAIL_LOG" 2>&1 || true
        doctor_terminate_pid_bounded "$ROUTE_B_PID" "Route B after Route A failure"
        ROUTE_B_RC=143
        ROUTE_B_FINISHED="$now"
        ROUTE_B_CANCELLED=1
    elif [[ -n "${ROUTE_B_RC:-}" ]] && (( ROUTE_B_RC != 0 )) && [[ -z "${ROUTE_A_RC:-}" ]]; then
        printf 'Route B failed (rc=%s). Requesting cancellation of Route A.\n' "$ROUTE_B_RC" >> "$DETAIL_LOG"
        [[ "${ROUTE_A_JOB_ID:-}" =~ ^[0-9]+$ ]] && scancel "$ROUTE_A_JOB_ID" >> "$DETAIL_LOG" 2>&1 || true
        doctor_terminate_pid_bounded "$ROUTE_A_PID" "Route A after Route B failure"
        ROUTE_A_RC=143
        ROUTE_A_FINISHED="$now"
        ROUTE_A_CANCELLED=1
    fi
    doctor_refresh_active_route_pids
}

# Run the small Doctor workflows locally inside an allocation. From a login node, submit one small end-to-end job per workflow.
start_doctor_route() {
    local route="$1" project="$2" route_log="$3" job_var="$4" pid_var="$5"
    local worker job_output job_id worker_mem
    case "$route" in
        hg38-cabernet-bismark) worker_mem=16G ;;
        mm10-cabernet-biscuit|hg38-taps-rastair) worker_mem=24G ;;
        *) return 2 ;;
    esac
    if [[ "$SYSTEM_NAME" == Linux && -z "${SLURM_JOB_ID:-}" ]]; then
        worker="$TMP_ROOT/${route}.worker.sh"
        cat > "$worker" <<EOF
#!/usr/bin/env bash
set -euo pipefail
cd $(printf '%q' "$project")
exec env DNA_PIPELINE_DATA_MODE=test DNA_PIPELINE_TEST_ROUTE=$(printf '%q' "$route") DNA_PIPELINE_DOCTOR_LOCAL_CORES=2 bash $(printf '%q' "$RUN_PIPELINE")
EOF
        chmod +x "$worker"
        job_output="$(sbatch --parsable --job-name="Alopex_doctor_${route}" --nodes=1 --ntasks=1 --cpus-per-task=2 --mem="$worker_mem" --time=00:20:00 --chdir="$PIPELINE_ROOT" --output="$route_log" --error="$route_log" "$worker")" || return $?
        job_id="${job_output%%;*}"; job_id="${job_id%%.*}"
        [[ "$job_id" =~ ^[0-9]+$ ]] || return 1
        printf -v "$job_var" '%s' "$job_id"
        wait_slurm_job_with_progress "$job_id" "$route_log" "$route" >> "$DETAIL_LOG" 2>&1 &
    else
        printf -v "$job_var" '%s' ""
        env DNA_PIPELINE_DATA_MODE=test DNA_PIPELINE_TEST_ROUTE="$route" DNA_PIPELINE_DOCTOR_LOCAL_CORES=2 \
            bash -c 'cd "$1" && exec bash "$2"' _ "$project" "$RUN_PIPELINE" > "$route_log" 2>&1 &
    fi
    printf -v "$pid_var" '%s' "$!"
    if [[ -n "${FINAL_LOG:-}" ]]; then
        summary "[Alopex route] $route running"
        [[ -z "${job_id:-}" ]] || summary "[Alopex job] $job_id $route"
    fi
}
remove_doctor_sandbox() {
    local expected_prefix="$DOCTOR_TMP_PARENT/doctor." current
    [[ -n "${TMP_ROOT:-}" && "$TMP_ROOT" == "$expected_prefix"* && "$TMP_ROOT" != "$DOCTOR_TMP_PARENT" ]] || {
        printf 'Refusing to remove an unsafe Doctor sandbox path: %s\n' "${TMP_ROOT:-<empty>}" >> "$DETAIL_LOG"
        return 2
    }
    [[ -e "$TMP_ROOT" || -L "$TMP_ROOT" ]] || return 0
    current="$(doctor_directory_identity "$TMP_ROOT")" && [[ "$current" == "${DOCTOR_SANDBOX_ID:-}" ]] || {
        printf 'The Doctor sandbox identity changed. Keeping the directory: %s\n' "$TMP_ROOT" >> "$DETAIL_LOG"
        return 2
    }
    # Removing a directory entry only requires the directory to be writable. Leave file permissions intact because other results may share the same inode.
    find "$TMP_ROOT" -type d -exec chmod u+rwx {} + 2>> "$DETAIL_LOG" || true
    rm -rf -- "$TMP_ROOT" >> "$DETAIL_LOG" 2>&1
    [[ ! -e "$TMP_ROOT" ]]
}
summary() {
    printf '%s\n' "$*"
    printf '%s\n' "$*" >> "$FINAL_LOG"
}
detail_section() { printf '\n===== %s =====\n' "$1" >> "$DETAIL_LOG"; }

# Number only complete stages. Record build repairs and manifest refreshes as commands within their stage.
doctor_step_start() {
    DOCTOR_STEP=$((DOCTOR_STEP + 1))
    CURRENT_STEP="$1"
    DOCTOR_STEP_STARTED="$(date +%s)"
    detail_section "$CURRENT_STEP"
    summary "Step $DOCTOR_STEP/$DOCTOR_TOTAL_STEPS START: $CURRENT_STEP"
}
doctor_step_ok() {
    local note="${1:+; $1}"
    summary "Step $DOCTOR_STEP/$DOCTOR_TOTAL_STEPS OK: $CURRENT_STEP ($(( $(date +%s) - DOCTOR_STEP_STARTED ))s$note)"
}

# Collect the ends of failed workflows' controller logs, and report missing logs explicitly.
append_controller_failure_tail() {
    local project="$1" route_label="$2" controller_log found=0
    for controller_log in "$project"/04_logs/controller/*.log; do
        [[ -f "$controller_log" ]] || continue
        found=1
        {
            printf '\n--- %s controller failure log tail: %s ---\n' "$route_label" "$controller_log"
            tail -n 160 "$controller_log" 2>/dev/null || true
        } >> "$DETAIL_LOG"
    done
    (( found == 1 )) || printf '\n--- %s controller produced no failure log ---\n' "$route_label" >> "$DETAIL_LOG"
}

# Record the internal command's native output and exit status in the detail log. Track its PID for interrupt cleanup.
run_logged() {
    local label="$1" rc started; shift
    started="$(date +%s)"; detail_section "$label"
    { printf '+ '; printf '%q ' "$@"; printf '\n'; } >> "$DETAIL_LOG"
    "$@" >> "$DETAIL_LOG" 2>&1 & DOCTOR_ACTIVE_COMMAND_PID=$!
    wait "$DOCTOR_ACTIVE_COMMAND_PID"; rc=$?
    DOCTOR_ACTIVE_COMMAND_PID=""
    printf 'Command finished: %s (rc=%s, %ss)\n' "$label" "$rc" "$(( $(date +%s) - started ))" >> "$DETAIL_LOG"
    return "$rc"
}
# Stop active children, keep or remove the sandbox based on the result, and report final status.
finish_doctor() {
    local status=$? cleanup_status="removed"
    trap - EXIT INT TERM HUP
    stop_active_command
    stop_active_routes
    if (( status != 0 )); then
        summary "Step $DOCTOR_STEP/$DOCTOR_TOTAL_STEPS FAIL: $CURRENT_STEP (rc=${status}. See the detail log.)"
    fi
    if (( status == 0 )); then
        if ! remove_doctor_sandbox; then
            cleanup_status="removal failed (kept at ${TMP_ROOT})"
            summary "[FAIL] Doctor could not remove the completed sandbox: $TMP_ROOT"
            status=1
        fi
    else
        cleanup_status="kept for troubleshooting: $TMP_ROOT"
    fi
    if (( status == 0 )); then FINAL_STATUS=READY; else FINAL_STATUS="NOT READY"; fi
    summary ""
    summary "FINAL STATUS: $FINAL_STATUS"
    summary "Temporary sandbox: $cleanup_status"
    exit "$status"
}
ensure_builder_ready() {
    local label="$1"
    local section="$2"

    doctor_step_start "$label"
    if run_logged "$label check" bash "$DOCTOR_SELF_PATH" "$section" --check; then
        doctor_step_ok
        return 0
    fi

    if [[ "$section" == conda && "$(uname -s)" == Linux && -n "${SLURM_JOB_ID:-}" ]]; then
        summary "[FAIL] The read-only Conda check failed. Run bash core/doctor.sh conda on a login node. Installation and rebuild are disabled on compute nodes."
        return 1
    fi
    summary "[REPAIR] $label needs repair. Building with the $section stage."
    run_logged "$label repair" bash "$DOCTOR_SELF_PATH" "$section" || {
        summary "[FAIL] $label repair failed"
        return 1
    }
    run_logged "$label re-check" bash "$DOCTOR_SELF_PATH" "$section" --check || {
        summary "[FAIL] $label repair completed, but verification failed"
        return 1
    }
    doctor_step_ok "Repaired and verified"
}

CONTROL_PYTHON="$CONTROL_ENV/bin/python"
BISMARK_SAMTOOLS="$BISMARK_ENV/bin/samtools"
BISCUIT_SAMTOOLS="$BISCUIT_ENV/bin/samtools"

# Stage a smoke-test project, FASTQs, barcode map, and workflow config in a temporary sandbox.
stage_smoke_project() {
    local project="$1" route="$2" reference="$3"
    PYTHONPATH="$PIPELINE_ROOT/core" "$CONTROL_PYTHON" -m alopex benchmark-stage \
        --project "$project" --reference "$reference" --route "$route" || return 1
}

run_manifest_refresh() {
    local project="$1"
    (
        unset PYTHONHOME
        export PYTHONNOUSERSITE=1
        export PYTHONPATH="$PIPELINE_ROOT/core"
        exec "$CONTROL_PYTHON" -m alopex refresh-manifest --project "$project"
    )
}

# Check sealed workflow outputs and demux invariants against the benchmark.
verify_route_outputs() {
    local project="$1" route="$2"
    PYTHONPATH="$PIPELINE_ROOT/core" "$CONTROL_PYTHON" -m alopex benchmark-verify \
        --project "$project" --manifest "$BENCHMARK_JSON" --route "$route" || return 1
    cp "$project/04_logs/doctor_verification.json" "$DOCTOR_LOG_ROOT/doctor.$DOCTOR_RUN_ID.$route.json" || return $?
    if [[ -n "${FINAL_LOG:-}" ]]; then summary "[Alopex route] $route verified"; fi
}

# Doctor entrypoint. The dispatcher calls this function, which starts in strict shell mode.
run_doctor_section() {
    set -uo pipefail
    DOCTOR_RUN_ID="$(date '+%Y%m%dT%H%M%S').$$"
    DOCTOR_LOG_ROOT="${DNA_PIPELINE_DOCTOR_LOG_DIR:-$PIPELINE_ROOT/logs/doctor}"
    mkdir -p "$DOCTOR_LOG_ROOT" "$DOCTOR_TMP_PARENT"
    TMP_ROOT="$(mktemp -d "$DOCTOR_TMP_PARENT/doctor.${DOCTOR_RUN_ID}.XXXXXX")" || exit 1
    DOCTOR_SANDBOX_ID="$(doctor_directory_identity "$TMP_ROOT")" || exit 1
    DETAIL_LOG="$DOCTOR_LOG_ROOT/doctor.${DOCTOR_RUN_ID}.detail.log"
    FINAL_LOG="$DOCTOR_LOG_ROOT/doctor.${DOCTOR_RUN_ID}.summary.log"
    LATEST_DETAIL_LOG="$DOCTOR_LOG_ROOT/latest.detail.log"
    LATEST_SUMMARY_LOG="$DOCTOR_LOG_ROOT/latest.summary.log"
    SMOKE_HG38="$TMP_ROOT/smoke_hg38_cabernet_bismark"
    SMOKE_MM10="$TMP_ROOT/smoke_mm10_cabernet_biscuit"
    : > "$DETAIL_LOG"; : > "$FINAL_LOG"
    ln -sfn "$(basename "$DETAIL_LOG")" "$LATEST_DETAIL_LOG"
    ln -sfn "$(basename "$FINAL_LOG")" "$LATEST_SUMMARY_LOG"
    summary "Alopex Doctor"
    summary "Pipeline : $PIPELINE_ROOT"
    summary "Detail log : $DETAIL_LOG"
    summary "Summary log: $FINAL_LOG"
    trap doctor_early_cleanup EXIT
    trap 'exit 130' INT TERM HUP
    SYSTEM_NAME="$(uname -s)"
    MACHINE_NAME="$(uname -m)"
    HOST_NAME="$(hostname 2>/dev/null || uname -n)"
    DOCTOR_TERMINATION_GRACE_SECONDS="${DNA_PIPELINE_TERMINATION_GRACE_SECONDS:-15}"
    [[ "$DOCTOR_TERMINATION_GRACE_SECONDS" =~ ^[1-9][0-9]*$ ]] || DOCTOR_TERMINATION_GRACE_SECONDS=15
    trap finish_doctor EXIT
    printf 'Host: %s\nPlatform: %s/%s\n' "$HOST_NAME" "$SYSTEM_NAME" "$MACHINE_NAME" >> "$DETAIL_LOG"
    summary "Route A  : hg38 / Cabernet / Bismark / real hg38_cabernet reads and synthetic controls"
    summary "Route B  : mm10 / Cabernet / BISCUIT / real Cabernet DNA and synthetic controls"
    summary "Route C  : hg38 / Cabernet-TAPS+ / Rastair / independent synthetic ground truth"
    summary ""
    doctor_step_start "Detect platform and executor"
    case "$SYSTEM_NAME" in
        Darwin)
            EXECUTOR="local"
            ;;
        Linux)
            if ! command -v sbatch >/dev/null 2>&1 || ! command -v squeue >/dev/null 2>&1 || ! command -v scancel >/dev/null 2>&1; then
                summary "[FAIL] Doctor on Linux requires the Slurm commands sbatch, squeue, and scancel."
                return 1
            fi
            EXECUTOR="slurm"
            ;;
        *)
            summary "[FAIL] Unsupported operating system: $SYSTEM_NAME"
            return 1
            ;;
    esac
    doctor_step_ok "$SYSTEM_NAME/${MACHINE_NAME}, production executor=$EXECUTOR"
    ensure_builder_ready "Conda release" conda || exit 1
    ensure_builder_ready "Rust demux_rs" demux || exit 1
    ensure_builder_ready "hg38/mm10 reference bundle" reference || exit 1
    doctor_step_start "Validate benchmark inputs and raw FASTQ integrity"
    for required in "$CONTROL_PYTHON" "$BISMARK_SAMTOOLS" "$BISCUIT_SAMTOOLS" "$RUN_PIPELINE"; do
        [[ -e "$required" ]] || {
            summary "[FAIL] Required runtime component is missing after repair: $required"
            return 1
        }
    done
    for reference in "$HG38_REFERENCE" "$MM10_REFERENCE"; do
        [[ -s "$reference" && -s "$reference.fai" ]] || {
            summary "[FAIL] Doctor smoke test reference is not READY: $reference"
            return 1
        }
    done
    [[ -d "$BENCHMARK_ROOT" && -s "$BENCHMARK_JSON" ]] || {
        summary "[FAIL] Missing required Doctor benchmark: $BENCHMARK_ROOT"
        return 1
    }
    PYTHONPATH="$PIPELINE_ROOT/core" "$CONTROL_PYTHON" -m alopex benchmark-validate \
        --root "$BENCHMARK_ROOT" --manifest "$BENCHMARK_JSON" >> "$DETAIL_LOG" 2>&1 || {
        summary "[FAIL] Doctor benchmark integrity check failed"
        return 1
    }
    doctor_step_ok "Verified SHA256 and pairing for 2,100 read pairs across 4 barcodes"
    doctor_step_start "Prepare Route A/B projects and refresh manifests"
    stage_smoke_project "$SMOKE_HG38" hg38-cabernet-bismark "$HG38_REFERENCE" >> "$DETAIL_LOG" 2>&1 || {
        summary "[FAIL] Could not prepare the hg38/Cabernet/Bismark smoke test project"
        return 1
    }
    stage_smoke_project "$SMOKE_MM10" mm10-cabernet-biscuit "$MM10_REFERENCE" >> "$DETAIL_LOG" 2>&1 || {
        summary "[FAIL] Could not prepare the mm10/Cabernet/BISCUIT smoke test project"
        return 1
    }
    run_logged "Route A manifest refresh" run_manifest_refresh "$SMOKE_HG38" || {
        summary "[FAIL] hg38/Cabernet/Bismark manifest refresh failed"
        return 1
    }
    run_logged "Route B manifest refresh" run_manifest_refresh "$SMOKE_MM10" || {
        summary "[FAIL] mm10/Cabernet/BISCUIT manifest refresh failed"
        return 1
    }
    doctor_step_ok
    doctor_step_start "Route A/B workflow"
    ROUTE_A_LOG="$TMP_ROOT/route_a.hg38-cabernet-bismark.log"
    ROUTE_B_LOG="$TMP_ROOT/route_b.mm10-cabernet-biscuit.log"
    HG38_START_EPOCH="$(date +%s)"
    MM10_START_EPOCH="$HG38_START_EPOCH"
    printf '+ route A: hg38/Cabernet/Bismark\n' >> "$DETAIL_LOG"
    ROUTE_A_JOB_ID=""
    start_doctor_route hg38-cabernet-bismark "$SMOKE_HG38" "$ROUTE_A_LOG" ROUTE_A_JOB_ID ROUTE_A_PID || {
        summary "[FAIL] Could not start Route A"
        return 1
    }
    ROUTE_B_JOB_ID=""; ROUTE_B_PID=""
    : > "$ROUTE_B_LOG"
    DOCTOR_ACTIVE_ROUTE_PIDS="$ROUTE_A_PID"
    DOCTOR_ACTIVE_ROUTE_JOB_IDS="$ROUTE_A_JOB_ID"
    DOCTOR_PARALLEL_ROUTES=0
    if [[ "$SYSTEM_NAME" == Linux && -z "${SLURM_JOB_ID:-}" ]]; then
        DOCTOR_PARALLEL_ROUTES=1
        DOCTOR_ROUTE_EXECUTION_LABEL="two Slurm workers (2 CPU each; Bismark 16 GiB / BISCUIT 24 GiB; local Snakemake with mem-budgeted scheduling)"
    elif [[ "$SYSTEM_NAME" == Linux ]]; then
        DOCTOR_ROUTE_EXECUTION_LABEL="current allocation (sequential routes; up to 2 local cores)"
    else
        DOCTOR_ROUTE_EXECUTION_LABEL="local (sequential routes; up to 2 cores)"
    fi
    ROUTE_A_RC=""; ROUTE_B_RC=""; ROUTE_A_FINISHED=""; ROUTE_B_FINISHED=""
    ROUTE_A_CANCELLED=0; ROUTE_B_CANCELLED=0
    while [[ -z "$ROUTE_A_RC" || -z "$ROUTE_B_RC" ]]; do
        if [[ -z "$ROUTE_B_PID" && -z "$ROUTE_B_RC" ]] && { (( DOCTOR_PARALLEL_ROUTES == 1 )) || [[ "$ROUTE_A_RC" == 0 ]]; }; then
            MM10_START_EPOCH="$(date +%s)"
            printf '+ route B: mm10/Cabernet/BISCUIT\n' >> "$DETAIL_LOG"
            if ! start_doctor_route mm10-cabernet-biscuit "$SMOKE_MM10" "$ROUTE_B_LOG" ROUTE_B_JOB_ID ROUTE_B_PID; then
                if [[ -z "$ROUTE_A_RC" ]]; then
                    [[ "$ROUTE_A_JOB_ID" =~ ^[0-9]+$ ]] && scancel "$ROUTE_A_JOB_ID" >> "$DETAIL_LOG" 2>&1 || true
                    doctor_terminate_pid_bounded "$ROUTE_A_PID" "Route A after Route B launch failure"
                fi
                summary "[FAIL] Could not start Route B"
                return 1
            fi
            DOCTOR_ACTIVE_ROUTE_JOB_IDS="${ROUTE_A_JOB_ID:+$ROUTE_A_JOB_ID }${ROUTE_B_JOB_ID:-}"
            doctor_refresh_active_route_pids
        fi
        ROUTE_NOW="$(date +%s)"
        if [[ -z "$ROUTE_A_RC" ]] && ! kill -0 "$ROUTE_A_PID" 2>/dev/null; then
            wait "$ROUTE_A_PID"; ROUTE_A_RC=$?; ROUTE_A_FINISHED="$ROUTE_NOW"
            printf 'Route A (hg38/Cabernet/Bismark) finished (rc=%s)\n' "$ROUTE_A_RC" >> "$DETAIL_LOG"
            if (( ROUTE_A_RC == 0 )); then summary "[Alopex route] hg38-cabernet-bismark passed"; else summary "[Alopex route] hg38-cabernet-bismark failed"; fi
        fi
        if [[ -z "$ROUTE_B_RC" && -n "$ROUTE_B_PID" ]] && ! kill -0 "$ROUTE_B_PID" 2>/dev/null; then
            wait "$ROUTE_B_PID"; ROUTE_B_RC=$?; ROUTE_B_FINISHED="$ROUTE_NOW"
            printf 'Route B (mm10/Cabernet/BISCUIT) finished (rc=%s)\n' "$ROUTE_B_RC" >> "$DETAIL_LOG"
            if (( ROUTE_B_RC == 0 )); then summary "[Alopex route] mm10-cabernet-biscuit passed"; else summary "[Alopex route] mm10-cabernet-biscuit failed"; fi
        fi
        doctor_fail_fast_routes
        [[ -n "$ROUTE_A_RC" && -n "$ROUTE_B_RC" ]] || sleep 2
    done
    DOCTOR_ACTIVE_ROUTE_JOB_IDS=""
    HG38_WALL_SECONDS=$((ROUTE_A_FINISHED-HG38_START_EPOCH))
    MM10_WALL_SECONDS=$((ROUTE_B_FINISHED-MM10_START_EPOCH))
    {
        printf '\n===== Route A: hg38/Cabernet/Bismark =====\n'
        cat "$ROUTE_A_LOG"
        printf '\n===== Route B: mm10/Cabernet/BISCUIT =====\n'
        cat "$ROUTE_B_LOG"
    } >> "$DETAIL_LOG"
    if (( ROUTE_A_RC != 0 || ROUTE_B_RC != 0 )); then
        (( ROUTE_A_RC == 0 )) || append_controller_failure_tail "$SMOKE_HG38" "Route A"
        (( ROUTE_B_RC == 0 )) || append_controller_failure_tail "$SMOKE_MM10" "Route B"
        if (( ROUTE_A_CANCELLED == 1 )); then
            summary "[CANCELLED] Requested cancellation of Route A after Route B failed"
        elif (( ROUTE_A_RC != 0 )); then
            summary "[FAIL] Route A hg38/Cabernet/Bismark workflow failed (rc=${ROUTE_A_RC})"
        fi
        if (( ROUTE_B_CANCELLED == 1 )); then
            summary "[CANCELLED] Requested cancellation of Route B after Route A failed"
        elif (( ROUTE_B_RC != 0 )); then
            summary "[FAIL] Route B mm10/Cabernet/BISCUIT workflow failed (rc=${ROUTE_B_RC})"
        fi
        return 1
    fi
    doctor_step_ok "A=${HG38_WALL_SECONDS}s; B=${MM10_WALL_SECONDS}s; $DOCTOR_ROUTE_EXECUTION_LABEL"
    doctor_step_start "Validate Route A/B outputs and mapping"
    verify_route_outputs "$SMOKE_HG38" hg38-cabernet-bismark >> "$DETAIL_LOG" 2>&1 || {
        summary "[FAIL] Route A output or demux validation failed"
        return 1
    }
    verify_route_outputs "$SMOKE_MM10" mm10-cabernet-biscuit >> "$DETAIL_LOG" 2>&1 || {
        summary "[FAIL] Route B output or demux validation failed"
        return 1
    }
    doctor_step_ok
    doctor_step_start "Prepare and run Route C TAPS/Rastair and validate it against synthetic ground truth"
    SMOKE_TAPS="$TMP_ROOT/taps"
    ROUTE_TAPS_LOG="$TMP_ROOT/route_c.hg38-taps-rastair.log"
    stage_smoke_project "$SMOKE_TAPS" hg38-taps-rastair "$HG38_REFERENCE" >> "$DETAIL_LOG" 2>&1 || { summary "[FAIL] Could not prepare Route C"; return 1; }
    run_logged "Route C manifest refresh" run_manifest_refresh "$SMOKE_TAPS" || { summary "[FAIL] Route C manifest refresh failed"; return 1; }
    start_doctor_route hg38-taps-rastair "$SMOKE_TAPS" "$ROUTE_TAPS_LOG" ROUTE_TAPS_JOB_ID ROUTE_TAPS_PID || { summary "[FAIL] Could not start Route C"; return 1; }
    DOCTOR_ACTIVE_ROUTE_PIDS="$ROUTE_TAPS_PID"
    DOCTOR_ACTIVE_ROUTE_JOB_IDS="${ROUTE_TAPS_JOB_ID:-}"
    wait "$ROUTE_TAPS_PID"; ROUTE_TAPS_RC=$?
    DOCTOR_ACTIVE_ROUTE_PIDS=""
    DOCTOR_ACTIVE_ROUTE_JOB_IDS=""
    cat "$ROUTE_TAPS_LOG" >> "$DETAIL_LOG"
    (( ROUTE_TAPS_RC == 0 )) || { summary "[FAIL] TAPS workflow failed. See $ROUTE_TAPS_LOG"; return 1; }
    verify_route_outputs "$SMOKE_TAPS" hg38-taps-rastair >> "$DETAIL_LOG" 2>&1 || { summary "[FAIL] TAPS results did not match the expected ground truth"; return 1; }
    doctor_step_ok
    CURRENT_STEP="complete"
    return 0
}

# Library mode and command dispatch
if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    return 0
fi

# Keep native stage output when the toolchain is unavailable. Sourcing the script, --check, and help create no logs or display processes.
if (( $# <= 1 )) && [[ -z "${DNA_PIPELINE_PRESENTATION_CHILD:-}" && -x "$CONTROL_PYTHON" && \
      -f "$PIPELINE_ROOT/core/alopex/presentation.py" && "${1:-}" != --help && "${1:-}" != -h && "$*" != *--check* ]]; then
    case "${1:-doctor}" in
        doctor) DISPLAY_MODE=doctor ;;
        conda|reference|demux|download) DISPLAY_MODE="doctor-$1" ;;
        *) DISPLAY_MODE="" ;;
    esac
    if [[ -n "$DISPLAY_MODE" ]]; then
        exec env PYTHONPATH="$PIPELINE_ROOT/core" "$CONTROL_PYTHON" -m alopex present-command \
            --mode "$DISPLAY_MODE" --title "Alopex Doctor${1:+ · $1}" \
            --log-dir "${DNA_PIPELINE_DOCTOR_LOG_DIR:-$PIPELINE_ROOT/logs/doctor}" \
            -- bash "$DOCTOR_SELF_PATH" "$@"
    fi
fi

SECTION="${1:-doctor}"
case "$SECTION" in
    conda|reference|demux|download)
        shift
        ;;
    doctor)
        ;;
    -h|--help)
        doctor_usage
        exit 0
        ;;
    *)
        echo "ERROR: core/doctor.sh accepts conda|reference|demux|download or no arguments to run the full check." >&2
        doctor_usage >&2
        exit 2
        ;;
esac

case "$SECTION" in
    conda) run_conda_section "$@" ;;
    reference) run_reference_section "$@" ;;
    demux) run_demux_section "$@" ;;
    download) run_download_section "$@" ;;
    doctor) run_doctor_section ;;
esac
exit $?
