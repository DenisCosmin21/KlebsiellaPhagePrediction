import json
import logging
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)


class ModelTrainingStep(ProcessingStep):
    def __init__(
            self,
            n_splits: int = 5,
            iterations: int = 800,
            learning_rate: float = 0.05,
            depth: int = 6,
    ):
        self.n_splits = n_splits
        self.iterations = iterations
        self.learning_rate = learning_rate
        self.depth = depth

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        input_path = AppConfig.PROCESSED_DATA_DIR / "selected_feature_matrix.parquet"
        reports_dir = AppConfig.REPORTS_DIR
        reports_dir.mkdir(parents=True, exist_ok=True)

        if not input_path.exists():
            raise FileNotFoundError(f"Nu s-a găsit matricea selectată la: {input_path}")

        logger.info("Încărcare matrice de trăsături selectate...")
        df = pd.read_parquet(input_path, engine="fastparquet")

        # ==============================================================
        # OPTIMIZARE MEMORIE (Prevenire OOM Error 137)
        # ==============================================================
        logger.info("Optimizare memorie RAM pentru matricea de trăsături...")

        # 1. Identificăm toate posibilele coloane de identificare sau scoruri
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
        existing_meta_cols: List[str] = [c for c in potential_meta if c in df.columns]

        # Selectăm doar coloanele de trăsături genetice
        feature_cols = [c for c in df.columns if c not in potential_meta]

        # Convertim trăsăturile binare (care ocupă 8 bytes ca int64) în int8 (1 byte)
        df[feature_cols] = df[feature_cols].astype(np.int8)
        logger.info("Conversie la int8 finalizată.")
        # ==============================================================

        # 2. X conține STRICT clusterele genetice
        X = df[feature_cols].values

        # 3. y este eticheta binară extrasă în siguranță
        if "target_binary" in df.columns:
            y = df["target_binary"].values.astype(np.int8)
        elif "target_score" in df.columns:
            y = (df["target_score"].values > 0).astype(np.int8)
        elif "interaction" in df.columns:
            y = (df["interaction"].values > 0).astype(np.int8)
        else:
            raise KeyError("Nu s-a găsit nicio coloană țintă validă.")

        logger.info(
            f"Set de date pregătit: {X.shape[0]} eșantioane x {X.shape[1]} trăsături genetice."
        )

        # 4. Inițializare Stratified K-Fold
        skf = StratifiedKFold(n_splits=self.n_splits, shuffle=True, random_state=42)

        oof_predictions = np.zeros(len(df), dtype=np.int8)
        oof_probabilities = np.zeros(len(df), dtype=np.float32)

        fold_metrics = {
            "roc_auc": [],
            "pr_auc": [],
            "balanced_accuracy": [],
            "f1_score": [],
        }

        logger.info(f"Pornire antrenare CatBoost cu {self.n_splits}-Fold Cross-Validation...")

        for fold, (train_idx, val_idx) in enumerate(skf.split(X, y), 1):
            X_train, y_train = X[train_idx], y[train_idx]
            X_val, y_val = X[val_idx], y[val_idx]

            model = CatBoostClassifier(
                iterations=self.iterations,
                learning_rate=self.learning_rate,
                depth=self.depth,
                loss_function="Logloss",
                eval_metric="Logloss",
                auto_class_weights="Balanced",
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

            # Predicții pe setul de validare din fold
            val_probs = model.predict_proba(X_val)[:, 1]
            val_preds = (val_probs >= 0.5).astype(np.int8)

            oof_probabilities[val_idx] = val_probs
            oof_predictions[val_idx] = val_preds

            # Calcul metrici per fold
            fold_roc = roc_auc_score(y_val, val_probs)
            fold_pr = average_precision_score(y_val, val_probs)
            fold_bal_acc = balanced_accuracy_score(y_val, val_preds)
            fold_f1 = f1_score(y_val, val_preds, zero_division=0)

            fold_metrics["roc_auc"].append(fold_roc)
            fold_metrics["pr_auc"].append(fold_pr)
            fold_metrics["balanced_accuracy"].append(fold_bal_acc)
            fold_metrics["f1_score"].append(fold_f1)

            logger.info(
                f"[Fold {fold}/{self.n_splits}] ROC-AUC: {fold_roc:.4f} | PR-AUC: {fold_pr:.4f} | Bal-Acc: {fold_bal_acc:.4f}"
            )

        # 5. Calcul medii și deviații standard pe toate fold-urile
        summary = {
            "roc_auc_mean": float(np.mean(fold_metrics["roc_auc"])),
            "roc_auc_std": float(np.std(fold_metrics["roc_auc"])),
            "pr_auc_mean": float(np.mean(fold_metrics["pr_auc"])),
            "pr_auc_std": float(np.std(fold_metrics["pr_auc"])),
            "balanced_accuracy_mean": float(np.mean(fold_metrics["balanced_accuracy"])),
            "balanced_accuracy_std": float(np.std(fold_metrics["balanced_accuracy"])),
            "f1_score_mean": float(np.mean(fold_metrics["f1_score"])),
            "f1_score_std": float(np.std(fold_metrics["f1_score"])),
        }

        cm = confusion_matrix(y, oof_predictions)
        summary["confusion_matrix"] = {
            "TN": int(cm[0, 0]),
            "FP": int(cm[0, 1]),
            "FN": int(cm[1, 0]),
            "TP": int(cm[1, 1]),
        }

        # Salvare raport metrici în format JSON
        metrics_file = reports_dir / "metrics_summary.json"
        with open(metrics_file, "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=4)

        # 6. Salvare predicții Out-Of-Fold pentru analiză folosind doar coloanele existente
        df_oof = df[existing_meta_cols].copy()
        df_oof["predicted_prob"] = oof_probabilities
        df_oof["predicted_binary"] = oof_predictions
        df_oof.to_csv(reports_dir / "oof_predictions.csv", index=False)

        # 7. Antrenare model final pe toate datele pentru interpretare biologică (SHAP)
        logger.info("Antrenare model final pe întregul set de date...")
        final_model = CatBoostClassifier(
            iterations=self.iterations,
            learning_rate=self.learning_rate,
            depth=self.depth,
            loss_function="Logloss",
            auto_class_weights="Balanced",
            random_seed=42,
            verbose=False,
        )
        final_model.fit(X, y, verbose=False)

        model_save_path = reports_dir / "catboost_model.cbm"
        final_model.save_model(str(model_save_path))
        logger.info(f"Modelul final salvat la: {model_save_path}")

        logger.info(
            f"Rezultate finale CV -> ROC-AUC: {summary['roc_auc_mean']:.4f} ± {summary['roc_auc_std']:.4f} | "
            f"PR-AUC: {summary['pr_auc_mean']:.4f} ± {summary['pr_auc_std']:.4f}"
        )

        return context