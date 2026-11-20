from dataclasses import dataclass
from pathlib import Path
from src.core.config import AppConfig


@dataclass
class BioProcessingContext:
    raw_phages_dir: Path
    raw_hosts_dir: Path
    interaction_matrix_path: Path
    base_processing_path: Path

    @classmethod
    def from_config(cls) -> 'BioProcessingContext':
        return cls(
            raw_phages_dir=AppConfig.PHAGES_DIR,
            raw_hosts_dir=AppConfig.HOSTS_DIR,
            interaction_matrix_path=AppConfig.INTERACTION_MATRIX_FILE,
            base_processing_path=AppConfig.BASE_PROCESSING_PATH,
        )