"""Streaming FASTA normalization, deterministic SHA-256 hashing, and canonical writing."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import closing
from dataclasses import dataclass
import gzip
import hashlib
import os
from pathlib import Path
import tempfile
from typing import TextIO

from src.interfaces.evo_2_service_interface import VALID_FASTA_EXTENSIONS


@dataclass(frozen=True)
class NormalizedFastaInfo:
    """Summary metadata and deterministic SHA-256 hash for a normalized FASTA."""

    sequence_hash: str
    contig_count: int
    total_length: int


def _open_fasta(path: Path) -> TextIO:
    if not path.is_file():
        raise FileNotFoundError(f"FASTA file not found: '{path}'")
    if not path.name.lower().endswith(VALID_FASTA_EXTENSIONS):
        raise ValueError(
            f"Unsupported FASTA extension for '{path.name}'; expected one of {VALID_FASTA_EXTENSIONS}"
        )
    if path.suffix.lower() == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8")
    return open(path, mode="rt", encoding="utf-8")


def _normalize_sequence_line(line: str, path: Path) -> str:
    cleaned = "".join(line.split()).upper()
    if not (cleaned.isascii() and cleaned.isprintable()):
        raise ValueError(f"Non-ASCII or invalid sequence content in '{path}'")
    return cleaned


def iter_normalized_contigs(path: Path) -> Iterator[str]:
    """Stream normalized uppercase ASCII contigs from a plain or .gz FASTA file."""
    fasta_path = Path(path)
    saw_header = False
    parts: list[str] = []

    with _open_fasta(fasta_path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if saw_header:
                    if not parts:
                        raise ValueError(f"Empty contig before header '{line}' in '{fasta_path}'")
                    yield "".join(parts)
                    parts.clear()
                saw_header = True
                continue
            if not saw_header:
                raise ValueError(f"Sequence data found before FASTA header in '{fasta_path}'")
            parts.append(_normalize_sequence_line(line, fasta_path))

    if not saw_header:
        raise ValueError(f"No FASTA records found in '{fasta_path}'")
    if not parts:
        raise ValueError(f"Empty contig at end of '{fasta_path}'")
    yield "".join(parts)


def compute_fasta_hash(path: Path) -> NormalizedFastaInfo:
    """Compute SHA-256 over normalized contigs (newline-delimited for multi-contig)."""
    hasher = hashlib.sha256()
    contig_count = 0
    total_length = 0

    for contig in iter_normalized_contigs(path):
        if contig_count > 0:
            hasher.update(b"\n")
        hasher.update(contig.encode("ascii"))
        contig_count += 1
        total_length += len(contig)

    return NormalizedFastaInfo(
        sequence_hash=hasher.hexdigest(),
        contig_count=contig_count,
        total_length=total_length,
    )


def _write_contig(handle: TextIO, header: str, sequence: str, line_width: int) -> None:
    handle.write(f">{header}\n")
    for start in range(0, len(sequence), line_width):
        handle.write(sequence[start : start + line_width])
        handle.write("\n")


def _write_contigs(
    handle: TextIO,
    first: str,
    rest: Iterator[str],
    sequence_id: str,
    line_width: int,
) -> None:
    second = next(rest, None)
    if second is None:
        _write_contig(handle, sequence_id, first, line_width)
        return
    _write_contig(handle, f"{sequence_id}_contig_1", first, line_width)
    _write_contig(handle, f"{sequence_id}_contig_2", second, line_width)
    for idx, contig in enumerate(rest, start=3):
        _write_contig(handle, f"{sequence_id}_contig_{idx}", contig, line_width)


def write_canonical_fasta(
    source_path: Path,
    dest_path: Path,
    sequence_id: str,
    line_width: int = 80,
) -> None:
    """Write normalized contigs to dest_path atomically using canonical headers."""
    clean_id = sequence_id.strip() if isinstance(sequence_id, str) else ""
    if not clean_id:
        raise ValueError("sequence_id must be a non-empty string")
    if line_width <= 0:
        raise ValueError("line_width must be a positive integer")

    dest = Path(dest_path)
    tmp_path: Path | None = None
    with closing(iter_normalized_contigs(Path(source_path))) as contigs:
        first = next(contigs)
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                newline="\n",
                dir=dest.parent,
                prefix=f".{dest.stem}_",
                suffix=".tmp",
                delete=False,
            ) as handle:
                tmp_path = Path(handle.name)
                _write_contigs(handle, first, contigs, clean_id, line_width)
            os.replace(tmp_path, dest)
        except BaseException:
            if tmp_path is not None:
                tmp_path.unlink(missing_ok=True)
            raise
