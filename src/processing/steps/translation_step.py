import subprocess
import logging
from pathlib import Path
from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep


class ProdigalTranslationStep(ProcessingStep):
    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        # Nu mai creăm căi aici! Ne bazăm pe contextul pe care l-am primit.
        logging.info("Începem extragerea proteinelor pentru BACTERII (cu Prodigal)...")
        self._process_bacteria(context.raw_hosts_dir, context.proteins_hosts_dir)

        logging.info("Începem extragerea proteinelor pentru FAGI (cu Pharokka)...")
        self._process_phages(context.raw_phages_dir, context.proteins_phages_dir)

        return context

    def _process_bacteria(self, input_dir: Path, output_dir: Path):
        for fasta_file in input_dir.glob("*.fasta"):
            output_file = output_dir / f"{fasta_file.stem}.faa"

            if output_file.exists():
                continue

            logging.info(f"Rulăm Prodigal pentru bacteria {fasta_file.name}...")
            cmd = ["prodigal", "-i", str(fasta_file), "-a", str(output_file), "-p", "meta", "-q"]
            try:
                subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            except subprocess.CalledProcessError as e:
                logging.error(f"❌ Eroare Prodigal la {fasta_file.name}: {e}")

    def _process_phages(self, input_dir: Path, output_dir: Path):
        for fasta_file in input_dir.glob("*.fasta"):
            output_file = output_dir / f"{fasta_file.stem}.faa"

            if output_file.exists():
                continue

            logging.info(f"Rulăm Pharokka/Prodigal-gv pentru fagul {fasta_file.name}...")
            cmd = ["prodigal", "-i", str(fasta_file), "-a", str(output_file), "-p", "single", "-q"]
            try:
                subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            except subprocess.CalledProcessError as e:
                logging.error(f"❌ Eroare Pharokka la {fasta_file.name}: {e}")