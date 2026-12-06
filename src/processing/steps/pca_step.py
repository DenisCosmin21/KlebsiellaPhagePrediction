from pathlib import Path

import numpy as np
from sklearn.decomposition import PCA

from dtos.processing_context import BioProcessingContext, StepTarget
from interfaces.processing_step import ProcessingStep


class PCAStep(ProcessingStep):
    target = StepTarget.BOTH

    def __init__(self, n_components: int | float = 0.95) -> None:
        super().__init__()
        self.n_components = n_components

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        self._apply_pca(context.last_bacteria_folder, self.step_path / "bacterias")
        self._apply_pca(context.last_phage_folder, self.step_path / "phages")
        return context

    def _update_context_folders(self, context: BioProcessingContext) -> None:
        context.base_processing_path = self.step_path
        context.last_bacteria_folder = self.step_path / "bacterias"
        context.last_phage_folder = self.step_path / "phages"

    def _apply_pca(self, input_dir: Path, output_dir: Path) -> None:
        output_dir.mkdir(parents=True, exist_ok=True)
        files = sorted(input_dir.glob("*.npy"))
        matrix = np.vstack([np.load(f).reshape(1, -1) for f in files])
        reduced = PCA(n_components=self.n_components).fit_transform(matrix)

        for file_path, vector in zip(files, reduced):
            np.save(output_dir / file_path.name, vector)
