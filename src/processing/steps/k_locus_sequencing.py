import logging
import shutil
import subprocess
from pathlib import Path

from dtos.processing_context import BioProcessingContext, StepTarget
from interfaces.processing_step import ProcessingStep

logger = logging.getLogger(__name__)

VALID_FASTA_EXTENSIONS = (
    ".fasta",
    ".fna",
    ".fa",
    ".ffn",
    ".fasta.gz",
    ".fna.gz",
    ".fa.gz",
    ".ffn.gz",
)


class KLocusSequencingStep(ProcessingStep):
    target = StepTarget.BACTERIA

    def __init__(self, database: str = "kpsc_k", threads: int = 4):
        super().__init__()
        self.database = database
        self.threads = threads

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        output_loci_dir = self.step_path
        output_tsv = self.step_path / "k_locus_results.tsv"

        hosts_dir = self.get_input_folder(context)
        files = self.group_files_from_folder(hosts_dir)

        if not files:
            raise FileNotFoundError(
                f"Nu s-au găsit fișiere FASTA pentru Klebsiella în {hosts_dir}."
            )

        logger.info(
            f"Rulăm Kaptive (db={self.database}) pentru {len(files)} genomuri Klebsiella..."
        )
        self._run_kaptive(files, output_loci_dir, output_tsv)

        logger.info(
            f"Rezultatele Kaptive au fost salvate în {output_tsv}, "
            f"iar secvențele K-locus în {output_loci_dir}."
        )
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
            self.database,
            *[str(f) for f in files],
            "-o",
            str(output_tsv),
            "-f",
            str(output_loci_dir),
            "-t",
            str(self.threads),
        ]

        try:
            subprocess.run(cmd, check=True)
        except subprocess.CalledProcessError as e:
            logger.error(f"❌ Eroare la rularea Kaptive: {e}")
            raise

    @staticmethod
    def group_files_from_folder(folder: Path) -> list[Path]:
        if not folder.is_dir():
            return []
        return sorted(
            file
            for file in folder.iterdir()
            if file.is_file() and file.name.lower().endswith(VALID_FASTA_EXTENSIONS)
        )