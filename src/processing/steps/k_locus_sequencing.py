import logging
import shutil
import subprocess
from pathlib import Path

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)

VALID_FASTA_EXTENSIONS = {".fasta", ".fna", ".fa", ".ffn", ".gz"}


class KLocusSequencingStep(ProcessingStep):
    def __init__(self):
        super().__init__()

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        output_fasta = self.step_path / "k_locus_sequences.fasta"
        output_tsv = self.step_path / "k_locus_results.tsv"

        hosts_dir = context.raw_hosts_dir
        files = self.group_files_from_folder(hosts_dir)

        if not files:
            raise FileNotFoundError(
                f"Nu s-au găsit fișiere FASTA pentru Klebsiella în {hosts_dir}."
            )

        logger.info(
            f"Rulăm Kaptive (db=kpsc_k) pentru {len(files)} genomuri Klebsiella..."
        )
        self._run_kaptive(files, output_fasta, output_tsv)

        logger.info(f"Secvențele K-locus au fost salvate în: {self.step_path}")
        return context

    def _run_kaptive(
            self, files: list[Path], output_loci_dir: Path, output_tsv: Path
    ) -> None:
        output_tsv.unlink(missing_ok=True)
        shutil.rmtree(output_loci_dir, ignore_errors=True)
        output_loci_dir.mkdir(parents=True, exist_ok=True)

        cmd = [
            "kaptive",
            "assembly",
            "kpsc_k",
            *[str(f) for f in files],
            "-o",
            str(output_tsv),
            "-l",
            str(output_loci_dir),
        ]

        try:
            subprocess.run(cmd, check=True)
        except subprocess.CalledProcessError as e:
            logger.error(f"❌ Eroare la rularea Kaptive: {e}")
            raise

    def group_files_from_folder(self, folder: Path) -> list[Path]:
        if not folder.exists():
            return []
        return sorted(
            file
            for file in folder.iterdir()
            if file.is_file() and file.suffix.lower() in VALID_FASTA_EXTENSIONS
        )
