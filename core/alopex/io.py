"""Atomic file operations, basic content identity, and native process streams. Clean up only temporary files owned by this run."""
from __future__ import annotations

import sys

_LOADED_MODULE_CODE = sys._getframe().f_code

import csv
import datetime as dt
import hashlib
import io
import json
import os
import errno
import fcntl
import shutil
import stat
import subprocess
import tempfile
import threading
import uuid
from collections.abc import Callable, Collection, Iterable, Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from pathlib import Path


def iter_tree_files(
    root: Path, *, exclude_names: Collection[str] = (), exclude_paths: Collection[Path] = (),
) -> Iterator[Path]:
    """Enumerate nondirectory entries without traversing directory symlinks. Propagate scan failures so incomplete inventories cannot be published.

    rglob can hide scan errors. Identity checks, input discovery, and complete copies must reject unreadable branches.
    Exclude generated directories before entering them and close directory handles before yielding entries.
    """
    pending = [Path(root)]
    excluded = frozenset(exclude_names)
    while pending:
        directory = pending.pop()
        members = []
        with os.scandir(directory) as entries:
            for entry in entries:
                if entry.name in excluded:
                    continue
                path = Path(entry.path)
                if exclude_paths and (path in exclude_paths or any(
                    path.parent == excluded.parent
                    and path.name.casefold() == excluded.name.casefold()
                    and path.samefile(excluded)
                    for excluded in exclude_paths
                )):
                    continue
                if entry.is_dir(follow_symlinks=False):
                    pending.append(path)
                else:
                    members.append(path)
        yield from members


def sha256_bytes(data: bytes) -> str:
    """Return the SHA-256 digest of an in-memory byte string."""

    return hashlib.sha256(data).hexdigest()


def require_distinct_paths(
    paths: Iterable[Path | int], *, label: str, protected: Iterable[Path | int] = (),
) -> None:
    """Reject aliases between named files or open streams and any protected input."""
    def identity(path: Path | int):
        if isinstance(path, int):
            state = os.fstat(path)
        else:
            try:
                state = path.stat()
            except FileNotFoundError:
                return path.resolve()
        return state.st_dev, state.st_ino

    seen = {identity(path) for path in protected}
    for path in paths:
        key = identity(path)
        if key in seen:
            raise ValueError(f"{label} must be distinct: {path}")
        seen.add(key)


@contextmanager
def publication_locks(paths: set[Path]):
    """Acquire locks in inode order. Persistent lock files serialize writes to shared targets only during commit."""
    with ExitStack() as stack:
        descriptors = {}
        for path in paths:
            fd = os.open(path, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW | os.O_NONBLOCK, 0o666)
            stack.callback(os.close, fd)
            state = os.fstat(fd)
            if not stat.S_ISREG(state.st_mode) or state.st_nlink != 1:
                raise ValueError(f"invalid publication lock: {path}")
            descriptors[(state.st_dev, state.st_ino)] = fd
        for key in sorted(descriptors):
            fcntl.flock(descriptors[key], fcntl.LOCK_EX)
        yield


def sha256_file(path: str | Path, *, chunk_size: int = 4 * 1024 * 1024) -> str:
    """Stream one file to compute its SHA-256 digest."""

    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_json_bytes(value: object) -> bytes:
    """Encode canonical JSON for stable content identity using sorted keys and compact separators."""
    return json.dumps(
        value, ensure_ascii=False, sort_keys=True, separators=(",", ":")
    ).encode("utf-8")


def output_file_state(observed: os.stat_result) -> tuple[int, ...]:
    """Identify the file and detect changes, including equal-size replacements with a restored mtime."""
    return observed.st_dev, observed.st_ino, observed.st_size, observed.st_mtime_ns, observed.st_ctime_ns


def stable_file_identity(
    path: str | Path, *, hash_content: bool = True
) -> dict[str, object]:
    """Record path and stat identity. With hash_content, also record SHA-256 and detect changes during the read."""

    source = Path(path)
    before = source.stat()
    identity: dict[str, object] = {
        "path": str(source.resolve()),
        "size_bytes": before.st_size,
        "mtime_ns": before.st_mtime_ns,
    }
    if hash_content:
        identity["sha256"] = sha256_file(source)
        after = source.stat()
        # An equal-length replacement can keep its mtime. Inode and ctime prevent binding an earlier digest to a new file.
        if output_file_state(before) != output_file_state(after):
            raise RuntimeError(f"file changed while recording identity: {source}")
    return identity


def stat_if_present(path: Path) -> os.stat_result | None:
    """Return None only for a truly absent path. Propagate access failures and dangling symlinks, including those in parent directories."""
    candidate = path
    while True:
        try:
            candidate.lstat()
        except FileNotFoundError:
            if candidate == candidate.parent:
                return None
            candidate = candidate.parent
        else:
            state = candidate.stat()
            return state if candidate == path else None


class ExistingFileLocks:
    """Acquire short-lived exclusive access to the producer's existing lock from a separate kernel. Reject access if the lock file disappears."""

    def __init__(self):
        self._guard = threading.Lock()
        self._descriptors: set[int] = set()
        os.register_at_fork(before=self._guard.acquire, after_in_parent=self._guard.release,
                            after_in_child=self._close_inherited)

    def _close_inherited(self):
        # The child closes its own duplicate descriptor. The parent retains ownership of the lock.
        for descriptor in self._descriptors:
            os.close(descriptor)
        self._descriptors.clear()
        self._guard.release()

    @contextmanager
    def hold(self, path: Path):
        owner = os.getpid()
        with self._guard:
            descriptor = os.open(path, os.O_RDWR | os.O_NOFOLLOW)
            self._descriptors.add(descriptor)
        try:
            if not stat.S_ISREG(os.fstat(descriptor).st_mode):
                raise ValueError(f"Expected an existing regular lock file: {path}")
            try:
                fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise RuntimeError(f"Downstream QC is busy: {path.parent}; retry after the current writer finishes") from exc
            yield
        finally:
            if os.getpid() == owner:
                with self._guard:
                    self._descriptors.remove(descriptor)
                    os.close(descriptor)


def project_temporary_parent(destination: str | Path, *, project_dir: str | Path | None = None) -> Path:
    """Put project work and commit staging in 05_tmp. Use the target's parent for installation without a project."""
    destination = Path(destination)
    absolute = Path(os.path.abspath(destination))
    project = Path(project_dir) if project_dir is not None else None
    if project is None:
        configured = os.environ.get("DNA_PIPELINE_PROJECT_DIR")
        if configured:
            candidate = Path(os.path.abspath(configured))
            project = candidate
    if project is None:
        for parent in absolute.parents:
            marker = parent / "00_config"
            state = stat_if_present(marker)
            if state is None:
                continue
            if not stat.S_ISDIR(state.st_mode):
                raise ValueError(f"Project configuration directory is not a directory: {marker}")
            project = parent
            break
    if project is None:
        return destination.parent
    temporary = project / "05_tmp"
    try:
        mode = temporary.lstat().st_mode
    except FileNotFoundError:
        pass
    else:
        if not stat.S_ISDIR(mode):
            raise ValueError(f"Project temporary directory must be a real directory: {temporary}")
    temporary.mkdir(parents=True, exist_ok=True)
    # Reject commits across mount boundaries before any tool can fall back to copying over existing results.
    parent = absolute.parent
    while True:
        try:
            parent_state = parent.stat()
        except FileNotFoundError:
            if parent == parent.parent:
                raise
            parent = parent.parent
        else:
            break
    if parent_state.st_dev != temporary.stat().st_dev:
        raise OSError(errno.EXDEV, "05_tmp and destination must share a filesystem", str(destination))
    return temporary


def atomic_write_bytes(
    path: str | Path, data: bytes, *, mode: int | None = None,
    before_commit: Callable[[], None] | None = None,
) -> None:
    """Write an owned temporary file in project 05_tmp, then atomically replace the target. A cross-filesystem or commit failure preserves the prior file."""

    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = project_temporary_parent(destination) / f".{destination.name}.tmp.{os.getpid()}.{uuid.uuid4().hex}"
    created = False
    try:
        with open(temporary, "xb", opener=lambda name, flags: os.open(
            name, flags, 0o600 if mode is not None else 0o666,
        )) as handle:
            created = True
            if mode is not None:
                # Restrict permissions before writing to keep private manifest contents protected in the temporary file.
                os.fchmod(handle.fileno(), mode)
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        if before_commit is not None:
            before_commit()
        os.replace(temporary, destination)
    finally:
        if created:
            temporary.unlink(missing_ok=True)


def atomic_write_json(
    path: str | Path,
    payload: Mapping[str, object],
    *,
    mode: int | None = None,
) -> None:
    """Write deterministic JSON with sorted keys and ensure_ascii=False, then publish atomically."""

    data = (
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    ).encode("utf-8")
    atomic_write_bytes(path, data, mode=mode)


def _read_json(path: Path, label: str) -> dict[str, object]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError(f"invalid {label} JSON: {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise ValueError(f"{label} must contain a JSON object: {path}")
    return value


def _utc_now() -> str:
    return dt.datetime.now(dt.UTC).isoformat()


def _close_native_stream(process: subprocess.Popen) -> None:
    """Close this run's native reader. On parser failure, terminate and reap the child within a time limit and preserve the original exception."""
    process.stdout.close()
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()


def _safe_relative(text: object, *, label: str) -> Path:
    relative = Path(str(text))
    if (
        not relative.parts
        or relative.is_absolute()
        or ".." in relative.parts
        or relative == Path(".")
    ):
        raise ValueError(f"unsafe {label}: {text!r}")
    return relative


def _remove_path(path: Path) -> None:
    try:
        mode = path.lstat().st_mode
    except FileNotFoundError:
        return
    if stat.S_ISDIR(mode):
        _make_writable(path)
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def _fsync_directory(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _validate_copy(source: Path, partial: Path, *, is_bam: bool, samtools: str) -> None:
    if source.stat().st_size != partial.stat().st_size:
        raise OSError(f"partial-copy size mismatch: {source} -> {partial}")
    if is_bam:
        subprocess.run(
            [samtools, "quickcheck", "-v", str(partial)],
            check=True,
            stdout=subprocess.DEVNULL,
        )
    if source.suffix == ".json":
        with partial.open("r", encoding="utf-8") as handle:
            json.load(handle)


def _commit_partials(partials: dict[Path, Path], commit_last: Path | None) -> None:
    """Withdraw the previous completion file, install verified files and sync the new completion last."""
    ordered = [destination for destination in partials if destination != commit_last]
    if commit_last is not None:
        try:
            commit_last.unlink()
        except FileNotFoundError:
            pass
        else:
            _fsync_directory(commit_last.parent)
        ordered.append(commit_last)

    for destination in ordered:
        partial = partials[destination]
        marker_state = partial.lstat() if destination == commit_last else None
        os.replace(partial, destination)
        del partials[destination]
        try:
            _fsync_directory(destination.parent)
        except OSError as error:
            if marker_state is not None:
                try:
                    if os.path.samestat(destination.lstat(), marker_state):
                        destination.unlink()
                        _fsync_directory(destination.parent)
                except FileNotFoundError:
                    pass
                except OSError as cleanup_error:
                    error.add_note(f"Could not complete withdrawal of the unsynced commit marker {destination}: {cleanup_error}")
            raise


@contextmanager
def staged_native_outputs(inputs: list[Path], outputs: list[Path], *, protected: Sequence[Path | int] = ()):
    """Give native writers private files on the destination volumes. The final output marks a complete group."""
    locks = {path.parent.resolve() / ".alopex-native-output.lock" for path in outputs}
    members = [*inputs, *outputs, *locks]
    label = "Native inputs and outputs"
    require_distinct_paths(members, label=label, protected=protected)
    with ExitStack() as stack:
        directories = {}
        partials = {}
        for destination in outputs:
            destination.parent.mkdir(parents=True, exist_ok=True)
            if destination.exists() and not destination.is_file():
                raise ValueError(f"Expected a file destination: {destination}")
            parent = destination.parent.stat()
            key = parent.st_dev, parent.st_ino
            if key not in directories:
                directories[key] = Path(stack.enter_context(tempfile.TemporaryDirectory(
                    prefix=".native.", dir=project_temporary_parent(destination))))
            path = directories[key] / destination.name
            # Probe the actual filename semantics for two previously absent outputs, including case and Unicode.
            try:
                path.touch(exist_ok=False)
            except FileExistsError as error:
                raise ValueError(f"{label} must be distinct: {destination}") from error
            partials[destination] = path
        yield list(partials.values())
        for path in partials.values():
            with path.open("rb") as handle:
                os.fsync(handle.fileno())
        with publication_locks(locks):
            require_distinct_paths(members, label=label, protected=protected)
            _commit_partials(partials, outputs[-1])


def publish(
    pairs: list[tuple[Path, Path]],
    *,
    commit_last: Path | None,
    bam_destination: Path | None,
    samtools: str,
) -> None:
    """Stage and verify a file group in a private partial directory. Invalidate the old commit marker before replacing outputs, then publish the marker last."""
    destinations = [destination for _source, destination in pairs]
    if len(destinations) != len(set(destinations)):
        raise ValueError("duplicate destination in atomic publish bundle")
    if commit_last is not None and commit_last not in destinations:
        raise ValueError("--commit-last must match one --file destination")
    if bam_destination is not None and bam_destination not in destinations:
        raise ValueError("--bam-destination must match one --file destination")

    partials: dict[Path, Path] = {}
    try:
        for source, destination in pairs:
            if not source.is_file():
                raise FileNotFoundError(f"publish source is missing: {source}")
            destination.parent.mkdir(parents=True, exist_ok=True)

            partial = project_temporary_parent(destination) / f"{destination.name}.partial.{os.getpid()}.{uuid.uuid4().hex}"
            with source.open("rb") as reader, partial.open("xb") as writer:
                partials[destination] = partial
                shutil.copyfileobj(reader, writer, length=8 * 1024 * 1024)
                writer.flush()
                os.fsync(writer.fileno())
            _validate_copy(
                source,
                partial,
                is_bam=bam_destination is not None and destination == bam_destination,
                samtools=samtools,
            )

        _commit_partials(partials, commit_last)
    finally:
        for partial in partials.values():
            try:
                partial.unlink()
            except FileNotFoundError:
                pass


def render_tsv(
    rows: Sequence[Mapping[str, object]], fieldnames: Sequence[str]
) -> str:
    """Serialize TSV under the current schema with deterministic output and Unix line endings."""

    # The CSV writer uses its line terminator to decide which fields require quoting. Protect CR and LF inside fields,
    # then replace only each record's terminating CRLF with LF and retain internal newlines.
    class UnixRecords(io.StringIO):
        def write(self, record: str) -> int:
            super().write(record[:-2] + "\n")
            return len(record)

    buffer = UnixRecords(newline="")
    writer = csv.DictWriter(
        buffer,
        fieldnames=list(fieldnames),
        delimiter="\t",
        lineterminator="\r\n",
        extrasaction="raise",
    )
    writer.writeheader()
    supported = set(fieldnames)
    for row in rows:
        unsupported = sorted(set(row) - supported)
        if unsupported:
            raise ValueError(
                "Manifest row contains unsupported field(s): "
                + ", ".join(str(field) for field in unsupported)
            )
        writer.writerow(
            {
                field: "" if row.get(field) is None else str(row.get(field, ""))
                for field in fieldnames
            }
        )
    return buffer.getvalue()


def write_tsv_atomic(
    path: str | Path,
    rows: Sequence[Mapping[str, object]],
    fieldnames: Sequence[str],
    *,
    mode: int | None = None,
) -> None:
    """Atomically publish the manifest from a private temporary file. A failed write preserves the previous file and removes the temporary file."""
    atomic_write_bytes(path, render_tsv(rows, fieldnames).encode("utf-8"), mode=mode)


def _make_tree_read_only(root: Path) -> None:
    # Snapshot input symlinks point to sealed shared content. Restrict writes and permission changes to this snapshot's own files.
    # Require complete enumeration so a snapshot can be approved only after its manifest is sealed.
    if not stat.S_ISDIR(root.lstat().st_mode):
        raise ValueError(f"Snapshot stage must be a real directory: {root}")
    pending, directories = [root], []
    while pending:
        directory = pending.pop()
        directories.append(directory)
        with os.scandir(directory) as entries:
            for entry in entries:
                path = Path(entry.path)
                mode = path.lstat().st_mode
                if stat.S_ISDIR(mode):
                    pending.append(path)
                elif not stat.S_ISLNK(mode):
                    os.chmod(path, 0o444)
    for directory in reversed(directories):
        os.chmod(directory, 0o755)


def _make_writable(path: Path) -> None:
    # Clean up only real directories owned by this run. Keep symlink targets out of permission changes, including on stat or scan errors.
    pending = [path]
    while pending:
        directory = pending.pop()
        try:
            mode = directory.lstat().st_mode
        except FileNotFoundError:
            continue
        if not stat.S_ISDIR(mode):
            continue
        os.chmod(directory, 0o755)
        with os.scandir(directory) as entries:
            pending.extend(Path(entry.path) for entry in entries)
