from abc import ABC, abstractmethod

from dtos.processing_context import BioProcessingContext


class DataPrepareStep(ABC):
    @abstractmethod
    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        """Execută un pas de pregătire a datelor și returnează contextul actualizat."""
        pass
