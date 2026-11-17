from typing import List

from core.config import AppConfig
from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep


class ProcessingPipeline:
    def __init__(self, steps: List[ProcessingStep]):
        self.steps = steps

    def run(self, context: BioProcessingContext) -> BioProcessingContext:
        for step in self.steps:
            context = step.execute(context)

        return context