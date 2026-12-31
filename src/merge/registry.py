"""Unified sequence registry and deduplicated canonical FASTA storage."""

from __future__ import annotations

from collections.abc import Iterable
import os
from pathlib import Path
import re
import tempfile

import pandas as pd

from src.core.config import AppConfig

from .schemas import SEQUENCES_COLUMNS, SEQUENCES_REQUIRED_COLUMNS, to_portable_path
from .sequence_utils import NormalizedFastaInfo, compute_fasta_hash, write_canonical_fasta

_ID_SUFFIX_RE = re.compile(r"(\d+)$")
_ENTITY_FOLDERS = {
    "host": "bacteria",
    "phage": "phages",
}


class SequenceRegistry:
    """Deduplicate DNA sequences by SHA-256 and store canonical FASTAs by type."""

    def __init__(
        self,
        merged_dir: Path,
        id_prefix: str = "SEQ_",
        id_width: int = 5,
        base_dir: Path | None = None,
        preserve_existing: bool = False,
    ) -> None:
        self.merged_dir = Path(merged_dir)
        self.bacteria_dir = self.merged_dir / "bacteria"
        self.phages_dir = self.merged_dir / "phages"
        self.parquet_path = self.merged_dir / "sequences.parquet"
        self.id_prefix = id_prefix
        self.id_width = id_width
        self.base_dir = AppConfig.BASE_DIR if base_dir is None else Path(base_dir)

        self._hash_to_record: dict[str, dict] = {}
        self._next_index = 1

        if preserve_existing and self.parquet_path.is_file():
            self.load_existing()

    def load_existing(self) -> None:
        """Load an existing sequences.parquet and verify its canonical FASTAs."""
        if not self.parquet_path.is_file():
            return

        df = pd.read_parquet(self.parquet_path, engine="fastparquet")
        missing = [c for c in SEQUENCES_REQUIRED_COLUMNS if c not in df.columns]
        if missing:
            raise ValueError(f"Missing required columns in {self.parquet_path}: {missing}")

        has_entity_type = "entity_type" in df.columns
        max_index = 0
        for _, row in df.iterrows():
            seq_id = row["sequence_id"]
            seq_hash = row["sequence_hash"]
            raw_path = row["path"]
            entity_type = (
                self._normalize_entity_type(row["entity_type"])
                if has_entity_type
                else self._infer_entity_type(raw_path)
            )
            fasta_path = self._resolve_fasta_path(raw_path, seq_id, entity_type)
            info = self._verify_fasta(fasta_path, seq_hash)
            self._hash_to_record[seq_hash] = {
                "sequence_id": seq_id,
                "sequence_hash": seq_hash,
                "path": raw_path,
                "entity_type": entity_type,
                "contig_count": info.contig_count,
                "length": info.total_length,
            }
            match = _ID_SUFFIX_RE.search(seq_id)
            if match:
                max_index = max(max_index, int(match.group(1)))

        self._next_index = max_index + 1

    def _normalize_entity_type(self, entity_type: str) -> str:
        kind = str(entity_type).strip().lower()
        if kind not in _ENTITY_FOLDERS:
            raise ValueError(f"Invalid entity_type '{entity_type}'; expected 'host' or 'phage'")
        return kind

    def _infer_entity_type(self, raw_path: str) -> str:
        folder = Path(raw_path).parent.name
        for kind, folder_name in _ENTITY_FOLDERS.items():
            if folder == folder_name:
                return kind
        raise ValueError(f"Cannot infer entity_type from path: {raw_path}")

    def _folder_for(self, entity_type: str) -> Path:
        return self.merged_dir / _ENTITY_FOLDERS[entity_type]

    def _resolve_fasta_path(self, raw_path: str, sequence_id: str, entity_type: str) -> Path:
        path = Path(raw_path)
        candidate = path if path.is_absolute() else self.base_dir / path
        if candidate.is_file():
            return candidate
        return self._folder_for(entity_type) / f"{sequence_id}.fasta"

    def _verify_fasta(self, fasta_path: Path, expected_hash: str) -> NormalizedFastaInfo:
        if not fasta_path.is_file():
            raise ValueError(f"Missing canonical FASTA: {fasta_path}")
        info = compute_fasta_hash(fasta_path)
        if info.sequence_hash != expected_hash:
            raise ValueError(f"Hash mismatch for {fasta_path}")
        return info

    def _check_same_type(self, existing_type: str, new_type: str, seq_hash: str) -> None:
        if existing_type != new_type:
            raise ValueError(
                f"Identical DNA hash {seq_hash} registered as both '{existing_type}' and '{new_type}'"
            )

    def _register_new(
        self, source_path: Path, entity_type: str, info: NormalizedFastaInfo
    ) -> str:
        seq_id = f"{self.id_prefix}{self._next_index:0{self.id_width}d}"
        self._next_index += 1

        dest = self._folder_for(entity_type) / f"{seq_id}.fasta"
        if dest.is_file():
            self._verify_fasta(dest, info.sequence_hash)
        else:
            write_canonical_fasta(source_path, dest, seq_id)

        self._hash_to_record[info.sequence_hash] = {
            "sequence_id": seq_id,
            "sequence_hash": info.sequence_hash,
            "path": to_portable_path(dest, base_dir=self.base_dir),
            "entity_type": entity_type,
            "contig_count": info.contig_count,
            "length": info.total_length,
        }
        return seq_id

    def register_sequence(self, fasta_path: Path, entity_type: str) -> str:
        """Register one FASTA file and return its canonical sequence_id."""
        kind = self._normalize_entity_type(entity_type)
        path = Path(fasta_path)
        info = compute_fasta_hash(path)
        existing = self._hash_to_record.get(info.sequence_hash)
        if existing is not None:
            self._check_same_type(existing["entity_type"], kind, info.sequence_hash)
            return existing["sequence_id"]
        return self._register_new(path, kind, info)

    def register_batch(self, items: Iterable[tuple[Path, str]]) -> dict[Path, str]:
        """Register (fasta_path, entity_type) pairs with deterministic hash-sorted IDs."""
        entries = [(Path(path), self._normalize_entity_type(kind)) for path, kind in items]
        infos = {path: compute_fasta_hash(path) for path in dict.fromkeys(p for p, _ in entries)}

        new_sequences: dict[str, tuple[Path, str, NormalizedFastaInfo]] = {}
        for path, kind in entries:
            info = infos[path]
            seq_hash = info.sequence_hash
            if seq_hash in self._hash_to_record:
                self._check_same_type(
                    self._hash_to_record[seq_hash]["entity_type"], kind, seq_hash
                )
            elif seq_hash in new_sequences:
                self._check_same_type(new_sequences[seq_hash][1], kind, seq_hash)
            else:
                new_sequences[seq_hash] = (path, kind, info)

        for seq_hash in sorted(new_sequences):
            source_path, kind, info = new_sequences[seq_hash]
            self._register_new(source_path, kind, info)

        return {
            path: self._hash_to_record[info.sequence_hash]["sequence_id"]
            for path, info in infos.items()
        }

    def get_sequence_id(self, sequence_hash: str) -> str | None:
        """Return the canonical sequence_id for a SHA-256 hash, or None."""
        record = self._hash_to_record.get(sequence_hash)
        return record["sequence_id"] if record else None

    def get_record(self, sequence_id: str) -> dict | None:
        """Return a copy of the metadata dict for a canonical sequence_id, or None."""
        for record in self._hash_to_record.values():
            if record["sequence_id"] == sequence_id:
                return dict(record)
        return None

    def to_dataframe(self) -> pd.DataFrame:
        """Return registry records ordered by sequence_id with explicit dtypes."""
        records = sorted(self._hash_to_record.values(), key=lambda r: r["sequence_id"])
        df = pd.DataFrame(records, columns=list(SEQUENCES_COLUMNS))
        for col in ("sequence_id", "sequence_hash", "path", "entity_type"):
            df[col] = df[col].astype(str)
        for col in ("contig_count", "length"):
            df[col] = df[col].astype("int64")
        return df

    def save(self) -> Path:
        """Write sequences.parquet atomically inside merged_dir."""
        self.merged_dir.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            dir=self.merged_dir, prefix=".sequences_", suffix=".tmp", delete=False
        ) as handle:
            tmp_path = Path(handle.name)
        try:
            self.to_dataframe().to_parquet(
                tmp_path, index=False, engine="fastparquet", compression="snappy"
            )
            os.replace(tmp_path, self.parquet_path)
        except BaseException:
            tmp_path.unlink(missing_ok=True)
            raise
        return self.parquet_path
