import os
from pathlib import Path


class AppConfig:
    NCBI_EMAIL: str = "cosmin.draghici@student.upt.ro"
    BASE_DIR: Path = Path(__file__).resolve().parent.parent.parent

    # --- DATASET IZOLAT ---
    CURRENT_DATASET: str = "basel_ecor"

    # --- DATE BRUTE (RAW) ---
    DATASET_DIR: Path = BASE_DIR / "data" / CURRENT_DATASET
    RAW_DATA_DIR: Path = DATASET_DIR / "raw"
    PHAGES_DIR: Path = RAW_DATA_DIR / "phages"
    HOSTS_DIR: Path = RAW_DATA_DIR / "hosts"

    # --- METADATE ---
    METADATA_DIR: Path = DATASET_DIR / "metadata"
    PHAGES_METADATA_FILE: Path = METADATA_DIR / "phages.csv"
    HOSTS_METADATA_FILE: Path = METADATA_DIR / "hosts.csv"
    INTERACTION_MATRIX_FILE: Path = METADATA_DIR / "interaction_matrix.csv"

    PHAGE_COLUMN_NAME: str = "Genome Accession"
    HOST_COLUMN_NAME: str = "NCBI accession"

    # --- DATE PROCESATE ---
    PROCESSED_DATA_DIR: Path = DATASET_DIR / "processed"
    PROTEINS_DIR: Path = PROCESSED_DATA_DIR / "proteins"
    PROTEINS_PHAGES_DIR: Path = PROTEINS_DIR / "phages"
    PROTEINS_HOSTS_DIR: Path = PROTEINS_DIR / "hosts"

    # MMseqs2 & Filtrare
    MMSEQS_DIR: Path = PROCESSED_DATA_DIR / "clusters"
    FILTERED_CLUSTERS_DIR: Path = PROCESSED_DATA_DIR / "filtered_clusters"
    FEATURE_MATRIX_FILE: Path = PROCESSED_DATA_DIR / "binary_feature_matrix.parquet"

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
        """
        cls.CURRENT_DATASET = dataset_name.strip().lower()
        cls._rebuild_paths()

    @classmethod
    def _rebuild_paths(cls) -> None:
        """Recalculează toate căile în funcție de CURRENT_DATASET."""
        cls.DATASET_DIR = cls.BASE_DIR / "data" / cls.CURRENT_DATASET
        cls.RAW_DATA_DIR = cls.DATASET_DIR / "raw"
        cls.PHAGES_DIR = cls.RAW_DATA_DIR / "phages"
        cls.HOSTS_DIR = cls.RAW_DATA_DIR / "hosts"

        cls.METADATA_DIR = cls.DATASET_DIR / "metadata"
        cls.PHAGES_METADATA_FILE = cls.METADATA_DIR / "phages.csv"
        cls.HOSTS_METADATA_FILE = cls.METADATA_DIR / "hosts.csv"
        cls.INTERACTION_MATRIX_FILE = cls.METADATA_DIR / "interaction_matrix.csv"

        cls.PROCESSED_DATA_DIR = cls.DATASET_DIR / "processed"
        cls.PROTEINS_DIR = cls.PROCESSED_DATA_DIR / "proteins"
        cls.PROTEINS_PHAGES_DIR = cls.PROTEINS_DIR / "phages"
        cls.PROTEINS_HOSTS_DIR = cls.PROTEINS_DIR / "hosts"

        cls.MMSEQS_DIR = cls.PROCESSED_DATA_DIR / "clusters"
        cls.FILTERED_CLUSTERS_DIR = cls.PROCESSED_DATA_DIR / "filtered_clusters"
        cls.FEATURE_MATRIX_FILE = cls.PROCESSED_DATA_DIR / "binary_feature_matrix.parquet"

        cls.REPORTS_DIR = cls.BASE_DIR / "reports" / cls.CURRENT_DATASET

    @classmethod
    def init_directories(cls) -> None:
        for directory in [
            cls.PHAGES_DIR, cls.HOSTS_DIR, cls.METADATA_DIR,
            cls.PROTEINS_PHAGES_DIR, cls.PROTEINS_HOSTS_DIR,
            cls.MMSEQS_DIR, cls.FILTERED_CLUSTERS_DIR,
            cls.REPORTS_DIR
        ]:
            directory.mkdir(parents=True, exist_ok=True)