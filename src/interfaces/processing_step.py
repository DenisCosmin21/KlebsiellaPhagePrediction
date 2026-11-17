from abc import ABC, abstractmethod

from dtos.processing_context import BioProcessingContext

class ProcessingStep(ABC):
    @abstractmethod
    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        """Primește starea curentă, face procesarea și returnează starea actualizată."""
        pass