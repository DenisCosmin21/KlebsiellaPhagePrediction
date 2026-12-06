from dtos.processing_context import BioProcessingContext, StepTarget
from interfaces.evo_2_service_interface import Evo2ServiceInterface
from interfaces.processing_step import ProcessingStep
from services.remote_evo_2_service import RemoteEvo2Service


class Evo2EmbeddingStep(ProcessingStep):
    def __init__(self, target: StepTarget = StepTarget.BACTERIA) -> None:
        super().__init__(target=target)
        self.evo_2_service: Evo2ServiceInterface = RemoteEvo2Service()

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        self.evo_2_service.get_embedings_for_folder(
            self.get_input_folder(context),
            self.step_path,
        )
        return context
