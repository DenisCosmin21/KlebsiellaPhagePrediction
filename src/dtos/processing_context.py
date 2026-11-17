from dataclasses import dataclass
from pathlib import Path
from src.core.config import AppConfig


@dataclass
class BioProcessingContext:
    raw_phages_dir: Path
    raw_hosts_dir: Path
    interaction_matrix_path: Path

    proteins_phages_dir: Path | None = None
    proteins_hosts_dir: Path | None = None
    mmseqs_output_dir: Path | None = None
    filtered_clusters_dir: Path | None = None  # <-- Câmp nou
    final_feature_matrix_path: Path | None = None

    @classmethod
    def from_config(cls) -> 'BioProcessingContext':
        return cls(
            raw_phages_dir=AppConfig.PHAGES_DIR,
            raw_hosts_dir=AppConfig.HOSTS_DIR,
            interaction_matrix_path=AppConfig.INTERACTION_MATRIX_FILE,
            proteins_phages_dir=AppConfig.PROTEINS_PHAGES_DIR,
            proteins_hosts_dir=AppConfig.PROTEINS_HOSTS_DIR,
            mmseqs_output_dir=AppConfig.MMSEQS_DIR,
            filtered_clusters_dir=AppConfig.FILTERED_CLUSTERS_DIR
        )