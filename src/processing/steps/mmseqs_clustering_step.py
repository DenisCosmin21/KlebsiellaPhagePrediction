import os
import shutil
import subprocess
import logging
from pathlib import Path
from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)

class MMseqsClusteringStep(ProcessingStep):
    def __init__(
        self,
        min_identity: float = AppConfig.MMSEQS_MIN_SEQ_ID,
        coverage: float = AppConfig.MMSEQS_COVERAGE
    ):
        self.min_identity = min_identity
        self.coverage = coverage

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        context.mmseqs_output_dir.mkdir(parents=True, exist_ok=True)

        logger.info("Executăm clustering-ul MMseqs2 pentru Gazde...")
        self._cluster_entity(
            input_faa_dir=context.proteins_hosts_dir,
            output_prefix=context.mmseqs_output_dir / "hosts_clusters",
            entity_name="hosts"
        )

        logger.info("Executăm clustering-ul MMseqs2 pentru Fagi...")
        self._cluster_entity(
            input_faa_dir=context.proteins_phages_dir,
            output_prefix=context.mmseqs_output_dir / "phages_clusters",
            entity_name="phages"
        )

        return context

    def _cluster_entity(self, input_faa_dir: Path, output_prefix: Path, entity_name: str) -> None:
        cluster_tsv = Path(f"{output_prefix}_cluster.tsv")
        if cluster_tsv.exists():
            logger.info(f"[SKIP] Clusterele {entity_name} există deja: {cluster_tsv.name}")
            return

        combined_faa = output_prefix.parent / f"combined_{entity_name}.faa"
        tmp_dir = output_prefix.parent / f"tmp_{entity_name}"
        tmp_dir.mkdir(parents=True, exist_ok=True)

        try:
            # Îmbunătățirea 3: Concatenare cu buffer mare de 1MB pentru I/O rapid
            logger.info(f"Concatenăm proteinele pentru {entity_name} cu buffer optimizat...")
            with open(combined_faa, "w", buffering=1024 * 1024) as outfile:
                for faa_file in input_faa_dir.glob("*.faa"):
                    genome_id = faa_file.stem
                    with open(faa_file, "r", buffering=1024 * 1024) as infile:
                        for line in infile:
                            if line.startswith(">"):
                                outfile.write(f">{genome_id}___{line[1:]}")
                            else:
                                outfile.write(line)

            threads = str(os.cpu_count() or 4)
            cmd = [
                "mmseqs", "easy-cluster",
                str(combined_faa),
                str(output_prefix),
                str(tmp_dir),
                "--min-seq-id", str(self.min_identity),
                "-c", str(self.coverage),
                "--cov-mode", "0",
                "--threads", threads,
                "-v", "1"
            ]

            subprocess.run(cmd, check=True)
            logger.info(f"Clustering finalizat cu succes pentru {entity_name}.")

        finally:
            # Îmbunătățirea 2: Curățarea resurselor temporare de pe disc
            if tmp_dir.exists():
                shutil.rmtree(tmp_dir, ignore_errors=True)
            if combined_faa.exists():
                combined_faa.unlink(missing_ok=True)
            logger.info(f"Curățenie finalizată pentru fișierele temporare {entity_name}.")