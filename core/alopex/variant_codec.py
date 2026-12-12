"""Versioned, lossless encoding of per-allele cell membership in a SNV tile.

The caller owns chromosome and cell identities and publishes its manifest last.
The gzip member begins with MAGIC followed by length-prefixed records and an
explicit zero-length terminator. A payload contains the position delta (from
zero for the first row), a two-base code, seed cell count, informative and ALT
list lengths, gap-coded ordinals for both lists, and an LSB-first bit per ALT
member that also has REF evidence. Numeric fields are unsigned LEB128 except
the base code and bitmask bytes. REF-positive is (informative minus ALT) union
mixed; a missing cell is not an observed REF cell. No template depths are
encoded.
"""

from __future__ import annotations

import sys

_LOADED_MODULE_CODE = sys._getframe().f_code

import gzip
import operator
import os
import tempfile
import zlib
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import BinaryIO


MAGIC = b"ALVXSNV\x01"
_BASES = "ACGT"
_SHIFTS = range(0, 63, 7)
_MAX_INT = (1 << 63) - 1

VariantRow = tuple[int, str, str, int, tuple[int, ...], tuple[int, ...], tuple[int, ...]]


def _integer(value: int, label: str) -> int:
    try:
        number = operator.index(value)
    except TypeError:
        raise ValueError(f"{label} must be an integer") from None
    if isinstance(value, bool) or not 0 <= number <= _MAX_INT:
        raise ValueError(f"{label} must be an unsigned 63-bit integer")
    return number


def _put_uint(buffer: bytearray, number: int) -> None:
    while number >= 128:
        buffer.append((number & 127) | 128)
        number >>= 7
    buffer.append(number)


def _get_uint(buffer: bytes, offset: int) -> tuple[int, int]:
    value = 0
    for shift in _SHIFTS:
        if offset == len(buffer):
            raise ValueError("truncated integer in SNV tile record")
        byte = buffer[offset]
        offset += 1
        value |= (byte & 127) << shift
        if byte < 128:
            if shift and byte == 0:
                raise ValueError("overlong integer in SNV tile record")
            return value, offset
    raise ValueError("integer exceeds 63 bits in SNV tile record")


def _get_record_size(stream: BinaryIO) -> int:
    value = 0
    for shift in _SHIFTS:
        data = stream.read(1)
        if not data:
            raise ValueError("missing record size or explicit SNV tile terminator")
        byte = data[0]
        value |= (byte & 127) << shift
        if byte < 128:
            if shift and byte == 0:
                raise ValueError("overlong record size in SNV tile")
            return value
    raise ValueError("record size exceeds 63 bits in SNV tile")


def _ordinals(values: Iterable[int], label: str) -> tuple[int, ...]:
    result = tuple(_integer(value, label) for value in values)
    if any(left >= right for left, right in zip(result, result[1:])):
        raise ValueError(f"{label} must be strictly increasing")
    return result


def _encode_row(row: VariantRow, previous: tuple[int, str, str]) -> tuple[bytearray, tuple[int, str, str]]:
    position, ref, alt, seeds, informative, alt_cells, mixed_cells = row
    position = _integer(position, "SNV position")
    seeds = _integer(seeds, "seed cell count")
    if not (position and ref in tuple(_BASES) and alt in tuple(_BASES) and ref != alt):
        raise ValueError("SNV row requires a positive position and distinct A/C/G/T REF and ALT")
    key = position, ref, alt
    if key <= previous:
        raise ValueError("SNV allele keys must be strictly increasing within a tile")
    informative = _ordinals(informative, "informative cell ordinals")
    alt_cells = _ordinals(alt_cells, "ALT cell ordinals")
    mixed_cells = _ordinals(mixed_cells, "mixed cell ordinals")
    if not set(alt_cells).issubset(informative):
        raise ValueError("ALT-positive cells must be informative")

    payload = bytearray()
    _put_uint(payload, position - previous[0])
    payload.append((_BASES.index(ref) << 2) | _BASES.index(alt))
    for number in (seeds, len(informative), len(alt_cells)):
        _put_uint(payload, number)
    for cells in (informative, alt_cells):
        prior_cell = 0
        for ordinal in cells:
            _put_uint(payload, ordinal - prior_cell)
            prior_cell = ordinal
    packed = bytearray((len(alt_cells) + 7) // 8)
    cursor = 0
    for i, ordinal in enumerate(alt_cells):
        if cursor < len(mixed_cells) and mixed_cells[cursor] == ordinal:
            packed[i // 8] |= 1 << (i % 8)
            cursor += 1
    if cursor != len(mixed_cells):
        raise ValueError("mixed cells must be ALT-positive")
    payload.extend(packed)

    record = bytearray()
    _put_uint(record, len(payload))
    record.extend(payload)
    return record, key


def write_tile(path: str | Path, rows: Iterable[VariantRow]) -> int:
    """Write a deterministic gzip tile without replacing an existing path.

    Stage on the destination filesystem and close the gzip stream before
    publishing it. The caller owns publication of the full archive. Return
    the number of encoded allele rows, including forced zero-evidence rows.
    """
    destination = Path(path)
    count = 0
    previous = 0, "", ""
    fd, temporary = tempfile.mkstemp(prefix=".snv-tile-", dir=destination.parent)
    try:
        with os.fdopen(fd, "wb") as output:
            with gzip.GzipFile(filename="", mode="wb", fileobj=output, mtime=0, compresslevel=6) as stream:
                stream.write(MAGIC)
                for row in rows:
                    record, previous = _encode_row(row, previous)
                    stream.write(record)
                    count += 1
                stream.write(b"\x00")
            output.flush()
            os.fsync(output.fileno())
        os.link(temporary, destination)
    finally:
        os.unlink(temporary)
    return count


def _read_ordinals(buffer: bytes, offset: int, length: int, n_cells: int) -> tuple[tuple[int, ...], int]:
    values = []
    ordinal = 0
    for i in range(length):
        gap, offset = _get_uint(buffer, offset)
        ordinal += gap
        if (i > 0 and gap == 0) or ordinal >= n_cells:
            raise ValueError("SNV cell ordinals must be increasing and within the archive cohort")
        values.append(ordinal)
    return tuple(values), offset


def _decode_row(buffer: bytes, previous: tuple[int, str, str], n_cells: int) -> VariantRow:
    delta, offset = _get_uint(buffer, 0)
    position = previous[0] + delta
    if offset == len(buffer) or not 0 < position <= _MAX_INT:
        raise ValueError("invalid position or missing base code in SNV tile")
    bases = buffer[offset]
    if bases > 15:
        raise ValueError("invalid base code in SNV tile")
    ref, alt = _BASES[bases >> 2], _BASES[bases & 3]
    if ref == alt or (position, ref, alt) <= previous:
        raise ValueError("SNV alleles must be distinct and strictly increasing")
    seeds, offset = _get_uint(buffer, offset + 1)
    informative_count, offset = _get_uint(buffer, offset)
    alt_count, offset = _get_uint(buffer, offset)
    packed_length = (alt_count + 7) // 8
    if not (seeds <= n_cells and alt_count <= informative_count <= n_cells
            and informative_count + alt_count + packed_length <= len(buffer) - offset):
        raise ValueError("invalid cell counts in SNV tile")
    informative, offset = _read_ordinals(buffer, offset, informative_count, n_cells)
    alt_cells, offset = _read_ordinals(buffer, offset, alt_count, n_cells)
    if not set(alt_cells).issubset(informative):
        raise ValueError("ALT-positive cells must be informative")
    bits = buffer[offset:]
    if len(bits) != packed_length or (alt_count % 8 and bits[-1] >> (alt_count % 8)):
        raise ValueError("invalid mixed-cell bitmask size or padding in SNV tile")
    mixed_cells = tuple(ordinal for i, ordinal in enumerate(alt_cells)
                        if bits[i // 8] & (1 << (i % 8)))
    return position, ref, alt, seeds, informative, alt_cells, mixed_cells


def read_tile(path: str | Path, *, n_cells: int) -> Iterator[VariantRow]:
    """Yield exact allele rows with ordinal and gzip format validation through EOF."""
    n_cells = _integer(n_cells, "cohort cell count")
    # At most nine bytes per bounded integer, including both cell lists.
    max_record = min(_MAX_INT, 37 + 18 * n_cells + (n_cells + 7) // 8)
    previous = 0, "", ""
    try:
        with gzip.open(path, "rb") as stream:
            if stream.read(len(MAGIC)) != MAGIC:
                raise ValueError("invalid SNV tile magic or unsupported codec version")
            while True:
                size = _get_record_size(stream)
                if size == 0:
                    if stream.read(1):
                        raise ValueError("unexpected data after SNV tile terminator")
                    return
                if size > max_record:
                    raise ValueError("SNV tile record exceeds its cohort-specific size bound")
                payload = stream.read(size)
                if len(payload) != size:
                    raise ValueError("truncated SNV tile record")
                row = _decode_row(payload, previous, n_cells)
                previous = row[0], row[1], row[2]
                yield row
    except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise ValueError(f"invalid or truncated gzip SNV tile: {path}") from exc
