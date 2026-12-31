"""Entity-to-sequence mapping table builder and canonical name resolver."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
import logging
import os
from pathlib import Path
import tempfile

import pandas as pd

from src.core.config import AppConfig

from .schemas import ENTITIES_COLUMNS, PreparedSourceData, to_portable_path

logger = logging.getLogger(__name__)

EntityKey = tuple[str, str, str]  # (experiment, entity_type, name)
SORT_COLUMNS = ["experiment", "entity_type", "name", "sequence_id", "path"]


@dataclass(frozen=True)
class EntityRecord:
    name: str
    sequence_id: str
    experiment: str
    path: str
    entity_type: str

    @property
    def key(self) -> EntityKey:
        return (self.experiment, self.entity_type, self.name)


class EntityResolver:
    """Exact (experiment, entity_type, name) -> sequence_id lookup."""

    def __init__(self, lookup: Mapping[EntityKey, str]) -> None:
        self._lookup = dict(lookup)

    def __len__(self) -> int:
        return len(self._lookup)

    def resolve_or_none(self, experiment: str, entity_type: str, name: str) -> str | None:
        key = (experiment.strip(), entity_type.strip().lower(), name.strip())
        return self._lookup.get(key)

    def resolve(self, experiment: str, entity_type: str, name: str) -> str:
        sequence_id = self.resolve_or_none(experiment, entity_type, name)
        if sequence_id is None:
            raise KeyError(f"Unresolved entity: ({experiment}, {entity_type}, {name})")
        return sequence_id


def _build_record(
    row: pd.Series,
    path_to_sequence_id: Mapping[Path, str],
    base_dir: Path,
) -> EntityRecord:
    fasta_path = Path(row["fasta_path"])
    if fasta_path not in path_to_sequence_id:
        raise ValueError(f"Unregistered FASTA path: {fasta_path}")

    return EntityRecord(
        name=str(row["name"]).strip(),
        sequence_id=path_to_sequence_id[fasta_path],
        experiment=str(row["experiment"]).strip(),
        path=to_portable_path(fasta_path, base_dir=base_dir),
        entity_type=str(row["entity_type"]).strip().lower(),
    )


def _add_record(records: dict[EntityKey, EntityRecord], record: EntityRecord) -> bool:
    """Store record or raise on conflict. Returns True if it was an exact duplicate."""
    existing = records.get(record.key)
    if existing is None:
        records[record.key] = record
        return False

    if existing.sequence_id != record.sequence_id:
        raise ValueError(
            f"Conflicting sequence_ids for {record.key}: "
            f"{existing.sequence_id} vs {record.sequence_id}"
        )
    if existing.path != record.path:
        raise ValueError(
            f"Conflicting paths for {record.key}: {existing.path} vs {record.path}"
        )
    return True


def _to_dataframe(records: Iterable[EntityRecord]) -> pd.DataFrame:
    df = pd.DataFrame(list(records), columns=list(ENTITIES_COLUMNS))
    df = df.sort_values(SORT_COLUMNS).reset_index(drop=True)
    for col in ENTITIES_COLUMNS:
        df[col] = df[col].astype(str)
    return df


def build_entity_mapping(
    sources: Sequence[PreparedSourceData],
    path_to_sequence_id: Mapping[Path, str],
    base_dir: Path | None = None,
) -> tuple[pd.DataFrame, EntityResolver]:
    """Build the unified entities table and exact lookup resolver across sources."""
    if base_dir is None:
        base_dir = AppConfig.BASE_DIR

    records: dict[EntityKey, EntityRecord] = {}
    duplicates = 0

    for source in sources:
        for _, row in source.entities.iterrows():
            record = _build_record(row, path_to_sequence_id, base_dir)
            if _add_record(records, record):
                duplicates += 1

    if duplicates:
        logger.warning("Deduplicated %d exact duplicate entity row(s).", duplicates)

    lookup: dict[EntityKey, str] = {}
    for key, record in records.items():
        lookup[key] = record.sequence_id

    return _to_dataframe(records.values()), EntityResolver(lookup)


def save_entities(df: pd.DataFrame, merged_dir: Path) -> Path:
    """Write entities.parquet atomically inside merged_dir."""
    target_dir = Path(merged_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    target_path = target_dir / "entities.parquet"

    with tempfile.NamedTemporaryFile(
        dir=target_dir, prefix=".entities_", suffix=".tmp", delete=False
    ) as handle:
        tmp_path = Path(handle.name)
    try:
        df.to_parquet(tmp_path, index=False, engine="fastparquet", compression="snappy")
        os.replace(tmp_path, target_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise
    return target_path
