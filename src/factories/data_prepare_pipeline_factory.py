from typing import List

from interfaces.data_prepare_step import DataPrepareStep
from preparation.data_prepare_pipeline import DataPreparePipeline


class DataPreparePipelineFactory:
    @classmethod
    def make(
        cls,
        dataset: str = "PhageHostLearn",
    ) -> DataPreparePipeline | None:
        if(pipeline_type == "PhageHostLearn"):
            return DataPreparePipeline(cls.get_phage_host_learn_steps())

    @classmethod
    def get_phage_host_learn_steps(cls) -> List[DataPrepareStep]:
        return [

        ]