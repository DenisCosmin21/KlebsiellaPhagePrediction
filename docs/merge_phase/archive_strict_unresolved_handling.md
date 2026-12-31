# Archived Strict Unresolved-Entity Handling (`interaction_consolidator.py`)

This document preserves the earlier `on_unresolved="raise" | "skip"` implementation for
`src/merge/interaction_consolidator.py` in case you want to roll back to strict validation
(failing the merge when any interaction row references a host or phage missing from
`EntityResolver`).

## When to Roll Back

The simplified version in `src/merge/interaction_consolidator.py` logs a `WARNING` and skips
unresolved interaction rows (only raising `ValueError` if **zero** valid rows remain).

Roll back to the strict version below if you want the merge to fail immediately on *any*
unresolved host/phage name (for example, to catch subtle naming mismatches between a source's
prepared `entities.csv` and `interactions.csv`).

## Archived Implementation

```python
from collections.abc import Sequence
import logging
from typing import Literal

import pandas as pd

from .entity_mapper import EntityResolver
from .schemas import INTERACTIONS_COLUMNS, PreparedSourceData


def _resolve_rows(
    sources: Sequence[PreparedSourceData],
    resolver: EntityResolver,
) -> tuple[list[dict[str, str]], list[tuple[str, str, str]]]:
    rows: list[dict[str, str]] = []
    unresolved_refs: list[tuple[str, str, str]] = []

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

            if host_id is None:
                unresolved_refs.append((experiment, "host", host_name))
            if phage_id is None:
                unresolved_refs.append((experiment, "phage", phage_name))
            if host_id is None or phage_id is None:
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

    return rows, unresolved_refs


def _handle_unresolved(
    unresolved_refs: list[tuple[str, str, str]],
    unresolved_rows: int,
    on_unresolved: str,
    max_samples: int = 10,
) -> None:
    if unresolved_rows == 0:
        return

    unique_refs = sorted(set(unresolved_refs))
    samples = ", ".join(
        f"({exp}, {role}, {name})" for exp, role, name in unique_refs[:max_samples]
    )
    if len(unique_refs) > max_samples:
        samples += f", ... (+{len(unique_refs) - max_samples} more)"

    if on_unresolved == "raise":
        raise ValueError(
            f"Found {unresolved_rows} unresolved interaction row(s) "
            f"({len(unique_refs)} unique): {samples}"
        )

    logger.warning(
        "Skipped %d unresolved interaction row(s) (%d unique): %s",
        unresolved_rows,
        len(unique_refs),
        samples,
    )


def consolidate_interactions(
    sources: Sequence[PreparedSourceData],
    resolver: EntityResolver,
    on_unresolved: Literal["raise", "skip"] = "raise",
) -> ConsolidationResult:
    """Resolve entity names to canonical sequence IDs and deduplicate interactions."""
    if on_unresolved not in ("raise", "skip"):
        raise ValueError(
            f"Invalid on_unresolved policy '{on_unresolved}'; expected 'raise' or 'skip'."
        )

    total_input = sum(len(s.interactions) for s in sources)
    rows, unresolved_refs = _resolve_rows(sources, resolver)
    unresolved_rows = total_input - len(rows)
    _handle_unresolved(unresolved_refs, unresolved_rows, on_unresolved)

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
```

## Archived Unit Tests for Strict Mode

```python
def test_unresolved_entities_raise_by_default_and_skip_with_warning(self) -> None:
    resolver = EntityResolver(
        {
            ("genoPhi", "host", "H1"): "SEQ_00001",
            ("genoPhi", "phage", "P1"): "SEQ_00002",
        }
    )
    source = self._make_source(
        "genoPhi",
        [
            _row("H1", "P1", "1"),
            _row("MISSING_HOST", "P1", "0"),
            _row("H1", "MISSING_PHAGE", "2"),
        ],
    )

    with self.assertRaises(ValueError) as ctx:
        consolidate_interactions([source], resolver, on_unresolved="raise")
    self.assertIn("MISSING_HOST", str(ctx.exception))
    self.assertIn("MISSING_PHAGE", str(ctx.exception))

    with self.assertLogs("src.merge.interaction_consolidator", level="WARNING") as logs:
        res = consolidate_interactions([source], resolver, on_unresolved="skip")

    self.assertEqual(len(res.interactions), 1)
    self.assertEqual(res.stats["unresolved_rows_skipped"], 2)
    self.assertTrue(any("Skipped 2" in msg for msg in logs.output))
```
