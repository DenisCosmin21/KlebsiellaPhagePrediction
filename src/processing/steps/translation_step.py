import subprocess
import logging
from pathlib import Path
from dtos.processing_context import BioProcessingContext, StepTarget
from interfaces.processing_step import ProcessingStep


class ProdigalTranslationStep(ProcessingStep):
    target = StepTarget.BOTH

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        hosts_out_dir = self.step_path / "hosts"
        phages_out_dir = self.step_path / "phages"
        hosts_out_dir.mkdir(parents=True, exist_ok=True)
        phages_out_dir.mkdir(parents=True, exist_ok=True)

        logging.info("Începem extragerea proteinelor pentru BACTERII (cu Prodigal)...")
        self._process_bacteria(context.last_bacteria_folder, hosts_out_dir)

        logging.info("Începem extragerea proteinelor pentru FAGI (cu Pharokka)...")
        self._process_phages(context.last_phage_folder, phages_out_dir)

        return context

    def _update_context_folders(self, context: BioProcessingContext) -> None:
        context.base_processing_path = self.step_path
        context.last_bacteria_folder = self.step_path / "hosts"
        context.last_phage_folder = self.step_path / "phages"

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