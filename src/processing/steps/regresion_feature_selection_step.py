import logging
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectPercentile, VarianceThreshold, f_regression

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)


class RegressionFeatureSelectionStep(ProcessingStep):
    def __init__(
        self,
        variance_threshold: float = 0.01,
        top_percentile: int = 10,
        input_filename: str = "binary_feature_matrix.parquet",
        output_filename: str = "selected_regression_feature_matrix.parquet",
    ):
        self.variance_threshold = variance_threshold
        self.top_percentile = top_percentile
        self.input_filename = input_filename
        self.output_filename = output_filename

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        input_path = AppConfig.PROCESSED_DATA_DIR / self.input_filename
        output_path = AppConfig.PROCESSED_DATA_DIR / self.output_filename

        if not input_path.exists():
            raise FileNotFoundError(f"Matricea de intrare nu a fost găsită: {input_path}")

        logger.info("Încărcare matrice pentru selecția trăsăturilor de regresie...")
        df = pd.read_parquet(input_path, engine="fastparquet")

        potential_meta = [
            "host_id",
            "phage_id",
            "strain",
            "phage",
            "interaction",
            "interaction_score",
            "target_score",
            "target_binary",
        ]
        meta_cols: List[str] = [c for c in potential_meta if c in df.columns]
        feature_cols: List[str] = [c for c in df.columns if c not in potential_meta]

        X = df[feature_cols]

        if "target_score" in df.columns:
            y = df["target_score"].values.astype(float)
        elif "interaction_score" in df.columns:
            y = df["interaction_score"].values.astype(float)
        elif "interaction" in df.columns:
            y = df["interaction"].values.astype(float)
        else:
            raise KeyError("Nu s-a găsit nicio coloană numerică validă pentru regresie.")

        logger.info(f"Dimensiune brută: {X.shape[0]} eșantioane x {X.shape[1]} clustere genetice.")

        var_filter = VarianceThreshold(threshold=self.variance_threshold)
        X_var = var_filter.fit_transform(X)
        retained_by_var = [col for col, keep in zip(feature_cols, var_filter.get_support()) if keep]
        logger.info(f"După VarianceThreshold (> {self.variance_threshold}): {len(retained_by_var)} clustere reținute.")

        selector = SelectPercentile(score_func=f_regression, percentile=self.top_percentile)
        X_selected = selector.fit_transform(X_var, y)
        final_features = [col for col, keep in zip(retained_by_var, selector.get_support()) if keep]
        logger.info(f"După f_regression (top {self.top_percentile}%): {len(final_features)} trăsături finale selectate.")

        selected_df = pd.concat(
            [
                df[meta_cols].reset_index(drop=True),
                pd.DataFrame(X_selected, columns=final_features),
            ],
            axis=1,
        )

        selected_df.to_parquet(
            output_path,
            index=False,
            engine="fastparquet",
            compression="snappy",
        )
        logger.info(f"Matricea de regresie a fost salvată la: {output_path}")

        return context