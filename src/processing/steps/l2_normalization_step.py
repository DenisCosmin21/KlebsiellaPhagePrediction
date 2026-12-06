from pathlib import Path

import numpy as np
from sklearn.preprocessing import normalize

from dtos.processing_context import BioProcessingContext, StepTarget
from interfaces.processing_step import ProcessingStep


class L2NormalizationStep(ProcessingStep):
    target = StepTarget.BOTH

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        self._normalize_folder(context.last_bacteria_folder, self.step_path / "bacterias")
        self._normalize_folder(context.last_phage_folder, self.step_path / "phages")
        return context

    def _update_context_folders(self, context: BioProcessingContext) -> None:
        context.base_processing_path = self.step_path
        context.last_bacteria_folder = self.step_path / "bacterias"
        context.last_phage_folder = self.step_path / "phages"

    @staticmethod
    def _normalize_folder(input_dir: Path, output_dir: Path) -> None:
        output_dir.mkdir(parents=True, exist_ok=True)
        for file_path in sorted(input_dir.glob("*.npy")):
            vector = np.load(file_path)
            normalized = normalize(vector.reshape(1, -1), norm="l2").reshape(vector.shape)
            np.save(output_dir / file_path.name, normalized)
