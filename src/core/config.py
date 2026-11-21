import os
from pathlib import Path


class AppConfig:
    NCBI_EMAIL: str = "cosmin.draghici@student.upt.ro"
    BASE_DIR: Path = Path(__file__).resolve().parent.parent.parent

    # --- DATASET IZOLAT ---
    CURRENT_DATASET: str = "PhageHostLearn"

    # --- DATE BRUTE (RAW) ---
    DATASET_DIR: Path = BASE_DIR / "data" / CURRENT_DATASET
    RAW_DATA_DIR: Path = DATASET_DIR / "raw"
    PHAGES_DIR: Path = RAW_DATA_DIR / "phages"
    HOSTS_DIR: Path = RAW_DATA_DIR / "bacterias"

    # --- METADATE ---
    METADATA_DIR: Path = DATASET_DIR / "metadata"
    PHAGES_METADATA_FILE: Path = METADATA_DIR / "phages.csv"
    HOSTS_METADATA_FILE: Path = METADATA_DIR / "hosts.csv"
    INTERACTION_MATRIX_FILE: Path = METADATA_DIR / "interaction_matrix.csv"
    PHAGE_MAPPING_FILE: Path = METADATA_DIR / "phage_mapping.csv"
    HOST_MAPPING_FILE: Path = METADATA_DIR / "host_mapping.csv"

    PHAGE_COLUMN_NAME: str = "Genome Accession"
    HOST_COLUMN_NAME: str = "NCBI accession"

    # --- DATE PROCESATE ---
    BASE_PROCESSING_PATH: Path = DATASET_DIR / "processed_data"

    # --- RAPORTE ȘI MODELE ---
    REPORTS_DIR: Path = BASE_DIR / "reports" / CURRENT_DATASET

    # Hiperparametri biologici
    MMSEQS_MIN_SEQ_ID: float = 0.4
    MMSEQS_COVERAGE: float = 0.8
    MIN_GENOME_OCCURRENCE: int = 2  # Elimină clusterele prezente într-un singur genom (singletons)

    # --- SETĂRI NCBI ---
    NCBI_NUCLEOTIDE_DB: str = "nucleotide"
    NCBI_ASSEMBLY_DB: str = "assembly"

    @classmethod
    def set_dataset(cls, dataset_name: str) -> None:
        """
        Normalizează numele dataset-ului și recalculează dinamic toate căile dependente.
        Păstrează casing-ul directorului existent din data/ (pentru compatibilitate Linux/Docker).
        """
        cleaned = dataset_name.strip()
        data_root = cls.BASE_DIR / "data"
        resolved = cleaned.lower()

        if (data_root / cleaned).is_dir():
            resolved = cleaned
        elif data_root.is_dir():
            for entry in data_root.iterdir():
                if entry.is_dir() and entry.name.lower() == cleaned.lower():
                    resolved = entry.name
                    break

        cls.CURRENT_DATASET = resolved
        cls._rebuild_paths()

    @classmethod
    def _rebuild_paths(cls) -> None:
        """Recalculează toate căile în funcție de CURRENT_DATASET."""
        cls.DATASET_DIR = cls.BASE_DIR / "data" / cls.CURRENT_DATASET
        cls.RAW_DATA_DIR = cls.DATASET_DIR / "raw"
        cls.PHAGES_DIR = cls.RAW_DATA_DIR / "phages"
        cls.HOSTS_DIR = cls.RAW_DATA_DIR / "bacterias"

        cls.METADATA_DIR = cls.DATASET_DIR / "metadata"
        cls.PHAGES_METADATA_FILE = cls.METADATA_DIR / "phages.csv"
        cls.HOSTS_METADATA_FILE = cls.METADATA_DIR / "hosts.csv"
        cls.INTERACTION_MATRIX_FILE = cls.METADATA_DIR / "interaction_matrix.csv"
        cls.PHAGE_MAPPING_FILE = cls.METADATA_DIR / "phage_mapping.csv"
        cls.HOST_MAPPING_FILE = cls.METADATA_DIR / "host_mapping.csv"

        cls.BASE_PROCESSING_PATH = cls.DATASET_DIR / "processed_data"

        cls.REPORTS_DIR = cls.BASE_DIR / "reports" / cls.CURRENT_DATASET

    @classmethod
    def init_directories(cls) -> None:
        for directory in [
            cls.PHAGES_DIR, cls.HOSTS_DIR, cls.METADATA_DIR,
            cls.BASE_PROCESSING_PATH, cls.REPORTS_DIR
        ]:
            directory.mkdir(parents=True, exist_ok=True)