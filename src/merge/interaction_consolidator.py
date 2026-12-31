"""Interaction consolidation, canonical ID resolution, and duplicate handling."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import logging
import os
from pathlib import Path
import tempfile

import pandas as pd

from .entity_mapper import EntityResolver
from .schemas import INTERACTIONS_COLUMNS, PreparedSourceData

logger = logging.getLogger(__name__)

SORT_COLUMNS = [
    "experiment",
    "experiment_type",
    "host_id",
    "phage_id",
    "source_host_name",
    "source_phage_name",
    "result",
]


@dataclass
class ConsolidationResult:
    interactions: pd.DataFrame
    stats: dict[str, int]


def _clean_text(value: object) -> str:
    return "" if pd.isna(value) else str(value).strip()


def _resolve_rows(
    sources: Sequence[PreparedSourceData],
    resolver: EntityResolver,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []

    for source in sources:
        for _, row in source.interactions.iterrows():
            experiment = _clean_text(row["experiment"])
            experiment_type = _clean_text(row["experiment_type"])
            host_name = _clean_text(row["host_name"])
            phage_name = _clean_text(row["phage_name"])
            result = _clean_text(row["result"])

            if not result or result.lower() in {"na", "nan"}:
                raise ValueError(
                    f"Missing or NA result for ({experiment}, {host_name}, {phage_name}); "
                    "untested pairs must be omitted."
                )

            host_id = resolver.resolve_or_none(experiment, "host", host_name)
            phage_id = resolver.resolve_or_none(experiment, "phage", phage_name)

            if host_id is None or phage_id is None:
                logger.warning(
                    "Skipping unresolved interaction (%s): host='%s' (%s), phage='%s' (%s)",
                    experiment,
                    host_name,
                    host_id,
                    phage_name,
                    phage_id,
                )
                continue

            rows.append({
                "host_id": host_id,
                "phage_id": phage_id,
                "result": result,
                "experiment_type": experiment_type,
                "experiment": experiment,
                "source_host_name": host_name,
                "source_phage_name": phage_name,
            })

    return rows


def deduplicate_interactions(df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """Drop exact repeated-import duplicates while preserving all distinct observations."""
    deduped = df.drop_duplicates(
        subset=list(INTERACTIONS_COLUMNS), keep="first"
    ).reset_index(drop=True)
    return deduped, len(df) - len(deduped)


def consolidate_interactions(
    sources: Sequence[PreparedSourceData],
    resolver: EntityResolver,
) -> ConsolidationResult:
    """Resolve entity names to canonical sequence IDs and deduplicate interactions."""
    total_input = sum(len(s.interactions) for s in sources)
    rows = _resolve_rows(sources, resolver)
    unresolved_rows = total_input - len(rows)

    if not rows:
        raise ValueError("No valid interaction rows remain after consolidation.")

    df = pd.DataFrame(rows, columns=list(INTERACTIONS_COLUMNS)).astype(str)
    df, exact_dups = deduplicate_interactions(df)
    df = df.sort_values(SORT_COLUMNS).reset_index(drop=True)

    experiments_per_pair = df.groupby(["host_id", "phage_id"])["experiment"].nunique()
    rows_per_source_pair = df.groupby(["experiment", "host_id", "phage_id"]).size()

    stats = {
        "total_input_rows": total_input,
        "exact_duplicates_removed": exact_dups,
        "unresolved_rows_skipped": unresolved_rows,
        "final_row_count": len(df),
        "cross_source_shared_pairs": int((experiments_per_pair > 1).sum()),
        "same_source_multi_observation_pairs": int((rows_per_source_pair > 1).sum()),
    }
    logger.info("Consolidated interactions: %s", stats)
    return ConsolidationResult(interactions=df, stats=stats)


def save_interactions(df: pd.DataFrame, merged_dir: Path) -> Path:
    """Write interactions.parquet atomically inside merged_dir."""
    target_dir = Path(merged_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    target_path = target_dir / "interactions.parquet"

    with tempfile.NamedTemporaryFile(
        dir=target_dir, prefix=".interactions_", suffix=".tmp", delete=False
    ) as handle:
        tmp_path = Path(handle.name)
    try:
        df.to_parquet(tmp_path, index=False, engine="fastparquet", compression="snappy")
        os.replace(tmp_path, target_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise
    return target_path
