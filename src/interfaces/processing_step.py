import logging
from abc import ABC, abstractmethod
from pathlib import Path

from dtos.processing_context import BioProcessingContext, StepTarget
from src.core.config import AppConfig

logger = logging.getLogger(__name__)


class ProcessingStep(ABC):
    step_id: int = 0
    step_path: Path
    target: StepTarget = StepTarget.NONE

    def __init__(self, target: StepTarget | None = None) -> None:
        if target is not None:
            self.target = target

    def set_step_id(self, step_id: int) -> None:
        self.step_id = step_id
        self.set_step_path()

    def set_step_path(self):
        self.step_path = AppConfig.BASE_PROCESSING_PATH / f"step_{self.step_id}"
        self.step_path.mkdir(parents=True, exist_ok=True)

    def has_content(self) -> bool:
        return any(
            entry.is_file() and not entry.name.startswith(".") and entry.stat().st_size > 0
            for entry in self.step_path.rglob("*")
        )

    def get_input_folder(self, context: BioProcessingContext) -> Path:
        if self.target == StepTarget.BACTERIA:
            return context.last_bacteria_folder
        if self.target == StepTarget.PHAGE:
            return context.last_phage_folder
        return context.base_processing_path

    def _update_context_folders(self, context: BioProcessingContext) -> None:
        context.base_processing_path = self.step_path
        if self.target == StepTarget.BACTERIA:
            context.last_bacteria_folder = self.step_path
        elif self.target == StepTarget.PHAGE:
            context.last_phage_folder = self.step_path
        elif self.target == StepTarget.BOTH:
            context.last_bacteria_folder = self.step_path
            context.last_phage_folder = self.step_path

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        if self.has_content():
            logger.info(f"[SKIP] Pasul {self.step_id} are deja conținut în: {self.step_path}")
            self._update_context_folders(context)
            return context

        context = self._execute(context)
        self._update_context_folders(context)
        return context

    @abstractmethod
    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        """Primește starea curentă, face procesarea și returnează starea actualizată."""
        pass