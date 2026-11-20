from typing import List

from dtos.processing_context import BioProcessingContext
from src.interfaces.data_prepare_step import DataPrepareStep


class DataPreparePipeline:
    def __init__(self, steps: List[DataPrepareStep]):
        self.steps = steps

    def run(self, context: BioProcessingContext) -> BioProcessingContext:
        for step in self.steps:
            context = step.execute(context)
        return context
