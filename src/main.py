import argparse
import os
import sys
from pathlib import Path
from dtos.processing_context import BioProcessingContext
from factories.data_prepare_pipeline_factory import DataPreparePipelineFactory
from factories.processing_pipeline_factory import ProcessingPipelineFactory
from src.core.config import AppConfig
from dotenv import load_dotenv

load_dotenv()

env_bin = str(Path(sys.executable).parent)
if env_bin not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = f"{env_bin}{os.pathsep}{os.environ.get('PATH', '')}"

def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="GenoPHI Phage-Host Interaction Pipeline Runner"
    )
    parser.add_argument(
        "--dataset",
        type=str,
        default="PhageHostLearn",
        help="Numele dataset-ului (ex: 'basel_ecor', 'pseudomonas', 'ecoli'). Default: 'PhageHostLearn'",
    )

    return parser.parse_args()


def run_ingestion_pipeline(
    dataset: str,
):
    AppConfig.set_dataset(dataset)
    AppConfig.init_directories()


    data_prepare_pipeline = DataPreparePipelineFactory.make(
        dataset=dataset
    )
    processing_pipeline = ProcessingPipelineFactory.make(
        dataset=dataset
    )

    context = data_prepare_pipeline.run(BioProcessingContext.from_config())

    context = processing_pipeline.run(context)

    print(" Execuția pipeline-ului a fost finalizată cu succes.")

    return context

if __name__ == "__main__":
    args = parse_arguments()
    run_ingestion_pipeline(
        dataset=args.dataset,
    )