"""Merge pipeline package for unifying prepared multi-source phage-host datasets."""

from .schemas import (
    ENTITIES_COLUMNS,
    ENTITIES_REQUIRED_COLUMNS,
    INTERACTIONS_COLUMNS,
    INTERACTIONS_REQUIRED_COLUMNS,
    PREPARED_ENTITIES_COLUMNS,
    PREPARED_INTERACTIONS_COLUMNS,
    SEQUENCES_COLUMNS,
    SEQUENCES_REQUIRED_COLUMNS,
    VALID_ENTITY_TYPES,
    PreparedSourceData,
    load_prepared_source,
    to_portable_path,
    validate_prepared_entities,
    validate_prepared_interactions,
)
from .sequence_utils import (
    NormalizedFastaInfo,
    compute_fasta_hash,
    iter_normalized_contigs,
    write_canonical_fasta,
)

__all__ = [
    "ENTITIES_COLUMNS",
    "ENTITIES_REQUIRED_COLUMNS",
    "INTERACTIONS_COLUMNS",
    "INTERACTIONS_REQUIRED_COLUMNS",
    "PREPARED_ENTITIES_COLUMNS",
    "PREPARED_INTERACTIONS_COLUMNS",
    "SEQUENCES_COLUMNS",
    "SEQUENCES_REQUIRED_COLUMNS",
    "VALID_ENTITY_TYPES",
    "NormalizedFastaInfo",
    "PreparedSourceData",
    "compute_fasta_hash",
    "iter_normalized_contigs",
    "load_prepared_source",
    "to_portable_path",
    "validate_prepared_entities",
    "validate_prepared_interactions",
    "write_canonical_fasta",
]
