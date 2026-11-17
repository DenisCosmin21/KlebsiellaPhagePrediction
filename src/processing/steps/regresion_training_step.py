import json
import logging
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)


class RegressionTrainingStep(ProcessingStep):
    def __init__(
        self,
        n_splits: int = 5,
        iterations: int = 800,
        learning_rate: float = 0.05,
        depth: int = 6,
        input_filename: str = "selected_regression_feature_matrix.parquet",
    ):
        self.n_splits = n_splits
        self.iterations = iterations
        self.learning_rate = learning_rate
        self.depth = depth
        self.input_filename = input_filename

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        input_path = AppConfig.PROCESSED_DATA_DIR / self.input_filename
        reports_dir = AppConfig.REPORTS_DIR
        reports_dir.mkdir(parents=True, exist_ok=True)

        if not input_path.exists():
            raise FileNotFoundError(f"Nu s-a găsit matricea selectată la: {input_path}")

        logger.info("Încărcare matrice de trăsături pentru regresie...")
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
        existing_meta: List[str] = [c for c in potential_meta if c in df.columns]
        feature_cols: List[str] = [c for c in df.columns if c not in potential_meta]

        X = df[feature_cols].values

        if "target_score" in df.columns:
            y = df["target_score"].values.astype(float)
        elif "interaction_score" in df.columns:
            y = df["interaction_score"].values.astype(float)
        elif "interaction" in df.columns:
            y = df["interaction"].values.astype(float)
        else:
            raise KeyError("Nu s-a găsit nicio coloană țintă validă pentru regresie.")

        logger.info(f"Set de date pregătit: {X.shape[0]} eșantioane x {X.shape[1]} trăsături genetice.")

        kf = KFold(n_splits=self.n_splits, shuffle=True, random_state=42)
        oof_predictions = np.zeros(len(df), dtype=float)

        fold_metrics = {
            "rmse": [],
            "mae": [],
            "r2": [],
            "spearman_rho": [],
            "pearson_r": [],
        }

        logger.info(f"Pornire antrenare CatBoostRegressor cu {self.n_splits}-Fold CV...")

        for fold, (train_idx, val_idx) in enumerate(kf.split(X, y), 1):
            X_train, y_train = X[train_idx], y[train_idx]
            X_val, y_val = X[val_idx], y[val_idx]

            model = CatBoostRegressor(
                iterations=self.iterations,
                learning_rate=self.learning_rate,
                depth=self.depth,
                loss_function="RMSE",
                eval_metric="RMSE",
                random_seed=42 + fold,
                verbose=False,
            )

            model.fit(
                X_train,
                y_train,
                eval_set=(X_val, y_val),
                early_stopping_rounds=50,
                verbose=False,
            )

            val_preds = model.predict(X_val)
            oof_predictions[val_idx] = val_preds

            fold_rmse = float(np.sqrt(mean_squared_error(y_val, val_preds)))
            fold_mae = float(mean_absolute_error(y_val, val_preds))
            fold_r2 = float(r2_score(y_val, val_preds))
            fold_rho, _ = spearmanr(y_val, val_preds)
            fold_r, _ = pearsonr(y_val, val_preds)

            fold_metrics["rmse"].append(fold_rmse)
            fold_metrics["mae"].append(fold_mae)
            fold_metrics["r2"].append(fold_r2)
            fold_metrics["spearman_rho"].append(float(fold_rho))
            fold_metrics["pearson_r"].append(float(fold_r))

            logger.info(
                f"[Fold {fold}/{self.n_splits}] RMSE: {fold_rmse:.4f} | MAE: {fold_mae:.4f} | Spearman: {fold_rho:.4f}"
            )

        summary = {
            "rmse_mean": float(np.mean(fold_metrics["rmse"])),
            "rmse_std": float(np.std(fold_metrics["rmse"])),
            "mae_mean": float(np.mean(fold_metrics["mae"])),
            "mae_std": float(np.std(fold_metrics["mae"])),
            "r2_mean": float(np.mean(fold_metrics["r2"])),
            "r2_std": float(np.std(fold_metrics["r2"])),
            "spearman_rho_mean": float(np.mean(fold_metrics["spearman_rho"])),
            "spearman_rho_std": float(np.std(fold_metrics["spearman_rho"])),
            "pearson_r_mean": float(np.mean(fold_metrics["pearson_r"])),
            "pearson_r_std": float(np.std(fold_metrics["pearson_r"])),
        }

        metrics_file = reports_dir / "regression_metrics_summary.json"
        with open(metrics_file, "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=4)

        df_oof = df[existing_meta].copy()
        df_oof["predicted_score"] = oof_predictions
        df_oof.to_csv(reports_dir / "regression_oof_predictions.csv", index=False)

        logger.info("Antrenare model final CatBoostRegressor pe întregul set...")
        final_model = CatBoostRegressor(
            iterations=self.iterations,
            learning_rate=self.learning_rate,
            depth=self.depth,
            loss_function="RMSE",
            random_seed=42,
            verbose=False,
        )
        final_model.fit(X, y, verbose=False)

        model_save_path = reports_dir / "catboost_regression_model.cbm"
        final_model.save_model(str(model_save_path))
        logger.info(f"Modelul de regresie a fost salvat la: {model_save_path}")

        logger.info(
            f"Rezultate finale Regresie -> Spearman rho: {summary['spearman_rho_mean']:.4f} ± {summary['spearman_rho_std']:.4f} | "
            f"RMSE: {summary['rmse_mean']:.4f} ± {summary['rmse_std']:.4f} | R²: {summary['r2_mean']:.4f}"
        )

        return context