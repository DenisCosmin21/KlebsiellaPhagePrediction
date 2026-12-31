"""Prepared-data schema contract, validation, and source loading for the Merge stage.

Preparation pipelines must emit ``data/<source>/prepared/`` containing
``entities.{csv,parquet}`` and ``interactions.{csv,parquet}``. Existing raw
layouts differ across datasets (``PhageHostLearn`` has raw FASTAs with empty
``metadata/``; ``genoPhi`` uses ``bacterias/``, bundled ``sequence.fasta``, and a
wide matrix; ``BeamudEtAl`` and ``PBIP`` are empty) and are left for Preparation
to normalize before Merge.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from src.core.config import AppConfig
from src.interfaces.evo_2_service_interface import VALID_FASTA_EXTENSIONS

PREPARED_ENTITIES_COLUMNS = ("name", "entity_type", "fasta_path", "experiment")
PREPARED_INTERACTIONS_COLUMNS = (
    "host_name",
    "phage_name",
    "result",
    "experiment_type",
    "experiment",
)
VALID_ENTITY_TYPES = frozenset({"host", "phage"})

SEQUENCES_REQUIRED_COLUMNS = ("sequence_id", "sequence_hash", "path")
SEQUENCES_COLUMNS = (
    "sequence_id",
    "sequence_hash",
    "path",
    "entity_type",
    "contig_count",
    "length",
)

ENTITIES_REQUIRED_COLUMNS = ("name", "sequence_id", "experiment", "path")
ENTITIES_COLUMNS = ("name", "sequence_id", "experiment", "path", "entity_type")

INTERACTIONS_REQUIRED_COLUMNS = (
    "host_id",
    "phage_id",
    "result",
    "experiment_type",
    "experiment",
)
INTERACTIONS_COLUMNS = (
    "host_id",
    "phage_id",
    "result",
    "experiment_type",
    "experiment",
    "source_host_name",
    "source_phage_name",
)


@dataclass
class PreparedSourceData:
    """Validated prepared entity and interaction tables for a single source."""

    source_name: str
    prepared_dir: Path
    entities: pd.DataFrame
    interactions: pd.DataFrame


def to_portable_path(path: Path, base_dir: Path | None = None) -> str:
    """Return a POSIX path string, relative to base_dir when inside it."""
    resolved = Path(path).resolve()
    if base_dir is not None:
        base = Path(base_dir).resolve()
        if resolved.is_relative_to(base):
            return resolved.relative_to(base).as_posix()
    return resolved.as_posix()


def _validate_required_strings(
    df: pd.DataFrame,
    required_columns: tuple[str, ...],
    table_name: str,
    source_label: str,
) -> pd.DataFrame:
    missing = [col for col in required_columns if col not in df.columns]
    if missing:
        raise ValueError(f"[{source_label}] Missing columns in {table_name}: {missing}")

    out = df[list(required_columns)].copy()
    for col in required_columns:
        nulls = out[col].isna()
        stripped = out[col].astype(str).str.strip()
        invalid = nulls | (stripped == "")
        if invalid.any():
            rows = out.index[invalid].tolist()[:5]
            raise ValueError(
                f"[{source_label}] Null or blank value(s) in {table_name}.{col} at row(s) {rows}"
            )
        out[col] = stripped

    return out


def _resolve_fasta_path(
    raw_path: str,
    prepared_dir: Path,
    entity_name: str,
    verify_files: bool,
    source_label: str,
) -> Path:
    candidate = Path(raw_path)
    if candidate.is_absolute():
        resolved = candidate.resolve()
    else:
        search_paths = [
            (prepared_dir / candidate).resolve(),
            (AppConfig.BASE_DIR / candidate).resolve(),
        ]
        resolved = next((p for p in search_paths if p.is_file()), search_paths[0])

    if verify_files:
        if not resolved.is_file():
            raise FileNotFoundError(
                f"[{source_label}] FASTA not found for '{entity_name}': '{resolved}'"
            )
        if resolved.stat().st_size == 0:
            raise ValueError(
                f"[{source_label}] FASTA is empty (0 bytes) for '{entity_name}': '{resolved}'"
            )

    if not resolved.name.lower().endswith(VALID_FASTA_EXTENSIONS):
        raise ValueError(
            f"[{source_label}] Invalid FASTA extension for '{entity_name}' ('{resolved.name}'); "
            f"expected one of {VALID_FASTA_EXTENSIONS}"
        )

    return resolved


def _load_table(prepared_dir: Path, table_name: str) -> pd.DataFrame:
    for ext in (".csv", ".parquet"):
        path = prepared_dir / f"{table_name}{ext}"
        if not path.is_file():
            continue
        if ext == ".csv":
            try:
                return pd.read_csv(path, dtype=str, keep_default_na=True)
            except pd.errors.EmptyDataError as exc:
                raise ValueError(f"Prepared table is empty or has no header: '{path}'") from exc
        return pd.read_parquet(path, engine="fastparquet")

    raise FileNotFoundError(
        f"Missing prepared {table_name} file in '{prepared_dir}' (expected .csv or .parquet)"
    )


def validate_prepared_entities(
    df: pd.DataFrame,
    prepared_dir: Path,
    source_name: str | None = None,
    verify_files: bool = True,
) -> pd.DataFrame:
    """Validate and normalize a prepared entities DataFrame."""
    prepared_dir = Path(prepared_dir)
    source_label = source_name or prepared_dir.resolve().parent.name
    out = _validate_required_strings(df, PREPARED_ENTITIES_COLUMNS, "entities", source_label)

    if out.empty:
        raise ValueError(f"[{source_label}] Prepared entities table cannot be empty.")

    out["entity_type"] = out["entity_type"].str.lower()
    invalid = ~out["entity_type"].isin(VALID_ENTITY_TYPES)
    if invalid.any():
        bad = sorted(out.loc[invalid, "entity_type"].unique().tolist())
        raise ValueError(
            f"[{source_label}] Invalid entity_type {bad}; expected {sorted(VALID_ENTITY_TYPES)}"
        )

    out["fasta_path"] = [
        _resolve_fasta_path(raw_path, prepared_dir, name, verify_files, source_label)
        for name, raw_path in zip(out["name"], out["fasta_path"])
    ]
    return out.reset_index(drop=True)


def validate_prepared_interactions(
    df: pd.DataFrame,
    source_name: str | None = None,
    allow_empty_interactions: bool = False,
) -> pd.DataFrame:
    """Validate and normalize a prepared interactions DataFrame."""
    source_label = source_name or "prepared_source"
    out = _validate_required_strings(df, PREPARED_INTERACTIONS_COLUMNS, "interactions", source_label)

    if out.empty and not allow_empty_interactions:
        raise ValueError(f"[{source_label}] Prepared interactions table cannot be empty.")

    untested = out["result"].str.lower().isin({"na", "nan"})
    if untested.any():
        rows = out.index[untested].tolist()[:5]
        raise ValueError(
            f"[{source_label}] Untested/NA value in interactions.result at row(s) {rows}; "
            "untested pairs must be omitted."
        )

    return out.reset_index(drop=True)


def load_prepared_source(
    prepared_dir: Path,
    source_name: str | None = None,
    verify_files: bool = True,
    allow_empty_interactions: bool = False,
) -> PreparedSourceData:
    """Load and validate prepared entity and interaction tables from a directory."""
    prepared_dir = Path(prepared_dir)
    if not prepared_dir.is_dir():
        raise FileNotFoundError(f"Prepared source directory not found: '{prepared_dir}'")

    resolved_name = source_name or prepared_dir.resolve().parent.name
    entities = validate_prepared_entities(
        _load_table(prepared_dir, "entities"),
        prepared_dir=prepared_dir,
        source_name=resolved_name,
        verify_files=verify_files,
    )
    interactions = validate_prepared_interactions(
        _load_table(prepared_dir, "interactions"),
        source_name=resolved_name,
        allow_empty_interactions=allow_empty_interactions,
    )

    return PreparedSourceData(
        source_name=resolved_name,
        prepared_dir=prepared_dir,
        entities=entities,
        interactions=interactions,
    )
