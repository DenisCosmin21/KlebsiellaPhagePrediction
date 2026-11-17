import argparse
from pathlib import Path
from typing import List

import pandas as pd

from dtos.processing_context import BioProcessingContext
from factories.processing_pipeline_factory import ProcessingPipelineFactory
from src.core.config import AppConfig
from src.ingestion.ncbi_service import NCBIDownloadService


def get_accessions_from_file(filepath: Path, column_name: str) -> List[str]:
    try:
        df = pd.read_csv(filepath)
        accessions = df[column_name].dropna().astype(str).str.strip().tolist()
        return list(set(accessions))
    except Exception as e:
        print(f"❌ Eroare la citirea {filepath}: {e}")
        return []


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="GenoPHI Phage-Host Interaction Pipeline Runner"
    )
    parser.add_argument(
        "--dataset",
        type=str,
        default="basel_ecor",
        help="Numele dataset-ului (ex: 'basel_ecor', 'pseudomonas', 'ecoli'). Default: 'basel_ecor'",
    )
    parser.add_argument(
        "--mode",
        type=str,
        choices=["classification", "regression"],
        default="classification",
        help="Model task mode: 'classification' (binary lysis) or 'regression' (quantitative score). Default: classification",
    )
    parser.add_argument(
        "--pipeline-type",
        type=str,
        default="catboost",
        help="Pipeline factory identifier (default: catboost)",
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Skip NCBI FASTA downloads if sequences already exist locally.",
    )
    return parser.parse_args()


def run_ingestion_pipeline(
    dataset: str = "pseudomonas",
    mode: str = "classification",
    pipeline_type: str = "catboost",
    skip_download: bool = False,
):
    AppConfig.set_dataset(dataset)
    AppConfig.init_directories()

    print(f"Running {pipeline_type} pipeline...")

    if not skip_download:
        print("📊 Citim metadatele...")
        real_phages = get_accessions_from_file(
            AppConfig.PHAGES_METADATA_FILE, AppConfig.PHAGE_COLUMN_NAME
        )
        real_hosts = get_accessions_from_file(
            AppConfig.HOSTS_METADATA_FILE, AppConfig.HOST_COLUMN_NAME
        )

        print(f"S-au găsit {len(real_phages)} fagi și {len(real_hosts)} gazde E. coli.")

        ncbi_service = NCBIDownloadService()

        if real_phages:
            print("\n=== Start Ingestie Bacteriofagi ===")
            ncbi_service.download_fasta_sequences(
                real_phages,
                AppConfig.PHAGES_DIR,
                db_name=AppConfig.NCBI_NUCLEOTIDE_DB,
            )

        if real_hosts:
            print("\n=== Start Ingestie Gazde (Bacterii) ===")
            ncbi_service.download_fasta_sequences(
                real_hosts,
                AppConfig.HOSTS_DIR,
                db_name=AppConfig.NCBI_NUCLEOTIDE_DB,
            )
    else:
        print("⏩ Pasul de descărcare NCBI a fost omis (--skip-download activat).")

    print(f"\n🚀 Inițializare pipeline '{pipeline_type}' în modul '{mode.upper()}'...")

    # Trimite modul (classification/regression) către factory
    try:
        processing_pipeline = ProcessingPipelineFactory.make(
            pipeline_type, mode=mode
        )
    except TypeError:
        # Fallback în cazul în care factory-ul acceptă doar modul sau doar tipul
        try:
            processing_pipeline = ProcessingPipelineFactory.make(mode)
        except Exception:
            processing_pipeline = ProcessingPipelineFactory.make(pipeline_type)

    context = processing_pipeline.run(BioProcessingContext.from_config())
    print(" Execuția pipeline-ului a fost finalizată cu succes.")
    return context


if __name__ == "__main__":
    args = parse_arguments()
    run_ingestion_pipeline(
        dataset=args.dataset,
        mode=args.mode,
        pipeline_type=args.pipeline_type,
        skip_download=args.skip_download,
    )