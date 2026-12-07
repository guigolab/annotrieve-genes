"""
Posting-list decoder for presence.sqlite (the API must not import ``gene_corpus``).

Mirror of ``gene_corpus/sql/postings.py``; kept in step by ``tests/test_presence_api.py``.
Tag 0x01: LEB128 deltas of ascending ordinals. Tag 0x02: little-endian bitset.
"""
from __future__ import annotations

from collections.abc import Iterable, Iterator

TAG_VARINT = 0x01
TAG_BITSET = 0x02


_BYTE_BITS = tuple(tuple(k for k in range(8) if b >> k & 1) for b in range(256))


def iter_bits(mask: int) -> Iterator[int]:
    """Yield the set bit positions of a non-negative int, ascending (one pass over its bytes)."""
    if not mask:
        return
    base = 0
    for byte in mask.to_bytes((mask.bit_length() + 7) // 8, "little"):
        if byte:
            for k in _BYTE_BITS[byte]:
                yield base + k
        base += 8


def to_bitset(blob: bytes | None) -> int:
    """Return the blob as a Python-int bitset (bit ``o`` set = ordinal ``o``)."""
    if not blob:
        return 0
    tag = blob[0]
    if tag == TAG_BITSET:
        return int.from_bytes(blob[1:], "little")
    if tag != TAG_VARINT:
        raise ValueError(f"unknown posting tag {tag:#x}")
    return ords_to_bitset(_varint_ords(blob))


def _varint_ords(blob: bytes) -> Iterator[int]:
    value = shift = prev = 0
    for byte in blob[1:]:
        value |= (byte & 0x7F) << shift
        if byte & 0x80:
            shift += 7
        else:
            prev += value
            yield prev
            value = shift = 0


def ords_to_bitset(ords: Iterable[int]) -> int:
    """A Python-int bitset of ordinals. Bits go into a bytearray and become an int once:
    ``mask |= 1 << o`` copies the growing int for every ordinal (quadratic)."""
    buf = bytearray()
    for o in ords:
        i = o >> 3
        if i >= len(buf):
            buf.extend(bytes(i + 1 - len(buf)))
        buf[i] |= 1 << (o & 7)
    return int.from_bytes(buf, "little")
