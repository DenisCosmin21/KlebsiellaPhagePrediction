from interfaces.processing_step import ProcessingStep
from processing.processing_pipeline import ProcessingPipeline
from processing.steps.classifier_training_step import ModelTrainingStep
from processing.steps.cluster_filtering_step import ClusterFilteringStep
from processing.steps.feature_matrix_file import FeatureMatrixGenerationStep
from processing.steps.feature_selection_step import FeatureSelectionStep
from processing.steps.mmseqs_clustering_step import MMseqsClusteringStep
from processing.steps.regresion_feature_selection_step import RegressionFeatureSelectionStep
from processing.steps.regresion_training_step import RegressionTrainingStep
from processing.steps.translation_step import ProdigalTranslationStep


class ProcessingPipelineFactory:
    @classmethod
    def make(cls, pipeline_type: str) -> ProcessingPipeline | None:
        if pipeline_type == "classification":
            return ProcessingPipeline(cls.__get_catboost_steps())
        if pipeline_type == "regression":
            return ProcessingPipeline(cls.__get_classifier_steps())
        return None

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