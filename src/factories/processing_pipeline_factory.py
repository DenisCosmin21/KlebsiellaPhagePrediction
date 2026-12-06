from dtos.processing_context import StepTarget
from interfaces.processing_step import ProcessingStep
from processing.processing_pipeline import ProcessingPipeline
from processing.steps.classifier_training_step import ModelTrainingStep
from processing.steps.cluster_filtering_step import ClusterFilteringStep
from processing.steps.evo_2_embedding_step import Evo2EmbeddingStep
from processing.steps.feature_matrix_file import FeatureMatrixGenerationStep
from processing.steps.feature_selection_step import FeatureSelectionStep
from processing.steps.k_locus_filtering_step import KLocusFilteringStep
from processing.steps.k_locus_sequencing import KLocusSequencingStep
from processing.steps.l2_normalization_step import L2NormalizationStep
from processing.steps.mmseqs_clustering_step import MMseqsClusteringStep
from processing.steps.pca_step import PCAStep
from processing.steps.regresion_feature_selection_step import RegressionFeatureSelectionStep
from processing.steps.regresion_training_step import RegressionTrainingStep
from processing.steps.translation_step import ProdigalTranslationStep


class ProcessingPipelineFactory:
    @classmethod
    def make(cls, dataset: str) -> ProcessingPipeline | None:
        steps: list[ProcessingStep] | None = None

        if dataset == "PhageHostLearn":
            steps = cls.__get_evo2_steps()

        if steps is None:
            return None

        for index, step in enumerate(steps, start=1):
            step.set_step_id(index)

        return ProcessingPipeline(steps)

    @classmethod
    def __get_catboost_steps(cls) -> list[ProcessingStep]:
        return [
            ProdigalTranslationStep(),
            MMseqsClusteringStep(),
            ClusterFilteringStep(),
            FeatureMatrixGenerationStep(),
            FeatureSelectionStep(variance_threshold=0.01, top_percentile=10),
            ModelTrainingStep()
        ]

    @classmethod
    def __get_classifier_steps(cls) -> list[ProcessingStep]:
        return [
            ProdigalTranslationStep(),
            MMseqsClusteringStep(),
            ClusterFilteringStep(),
            FeatureMatrixGenerationStep(),
            RegressionFeatureSelectionStep(),
            RegressionTrainingStep()
        ]

    @classmethod
    def __get_evo2_steps(cls) -> list[ProcessingStep]:
        return [
            KLocusSequencingStep(),
            KLocusFilteringStep(),
            Evo2EmbeddingStep(target=StepTarget.BACTERIA),
            Evo2EmbeddingStep(target=StepTarget.PHAGE),
            L2NormalizationStep(),
            PCAStep(),
        ]