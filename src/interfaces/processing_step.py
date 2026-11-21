import logging
from abc import ABC, abstractmethod
from pathlib import Path

from dtos.processing_context import BioProcessingContext
from src.core.config import AppConfig

logger = logging.getLogger(__name__)


class ProcessingStep(ABC):
    step_id: int = 0
    step_path: Path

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

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        if self.has_content():
            logger.info(f"[SKIP] Pasul {self.step_id} are deja conținut în: {self.step_path}")
            context.base_processing_path = self.step_path
            return context

        context = self._execute(context)
        context.base_processing_path = self.step_path
        return context

    @abstractmethod
    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        """Primește starea curentă, face procesarea și returnează starea actualizată."""
        pass