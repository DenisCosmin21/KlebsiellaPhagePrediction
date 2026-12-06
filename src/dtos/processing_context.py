from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from src.core.config import AppConfig


class StepTarget(str, Enum):
    BACTERIA = "bacteria"
    PHAGE = "phage"
    BOTH = "both"
    NONE = "none"


@dataclass
class BioProcessingContext:
    raw_phages_dir: Path
    raw_hosts_dir: Path
    interaction_matrix_path: Path
    base_processing_path: Path
    last_phage_folder: Path
    last_bacteria_folder: Path

    @classmethod
    def from_config(cls) -> 'BioProcessingContext':
        return cls(
            raw_phages_dir=AppConfig.PHAGES_DIR,
            raw_hosts_dir=AppConfig.HOSTS_DIR,
            interaction_matrix_path=AppConfig.INTERACTION_MATRIX_FILE,
            base_processing_path=AppConfig.BASE_PROCESSING_PATH,
            last_phage_folder=AppConfig.PHAGES_DIR,
            last_bacteria_folder=AppConfig.HOSTS_DIR,
        )