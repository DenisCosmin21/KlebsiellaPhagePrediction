"""Merge pipeline package for unifying prepared multi-source phage-host datasets."""

from .entity_mapper import EntityResolver, build_entity_mapping, save_entities
from .interaction_consolidator import (
    ConsolidationResult,
    consolidate_interactions,
    deduplicate_interactions,
    save_interactions,
)
from .registry import SequenceRegistry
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
    "ConsolidationResult",
    "EntityResolver",
    "NormalizedFastaInfo",
    "PreparedSourceData",
    "SequenceRegistry",
    "build_entity_mapping",
    "compute_fasta_hash",
    "consolidate_interactions",
    "deduplicate_interactions",
    "iter_normalized_contigs",
    "load_prepared_source",
    "save_entities",
    "save_interactions",
    "to_portable_path",
    "validate_prepared_entities",
    "validate_prepared_interactions",
    "write_canonical_fasta",
]
