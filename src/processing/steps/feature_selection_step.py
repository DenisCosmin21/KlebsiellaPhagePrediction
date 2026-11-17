import gc
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectPercentile, chi2

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)


class FeatureSelectionStep(ProcessingStep):
    def __init__(self, variance_threshold: float = 0.01, top_percentile: int = 10):
        self.variance_threshold = variance_threshold
        self.top_percentile = top_percentile

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        input_path = AppConfig.PROCESSED_DATA_DIR / "binary_feature_matrix.parquet"
        output_path = AppConfig.PROCESSED_DATA_DIR / "selected_feature_matrix.parquet"

        if not input_path.exists():
            raise FileNotFoundError(f"Nu s-a găsit matricea de trăsături la: {input_path}")

        logger.info("Încărcare matrice binară pentru selecția trăsăturilor...")
        df = pd.read_parquet(input_path, engine="fastparquet")

        logger.info("Identificare coloane și optimizare tipuri de date...")
        possible_meta = [
            "host_id", "phage_id", "strain", "phage",
            "interaction", "interaction_score", "target_score", "target_binary",
        ]
        meta_cols = [col for col in possible_meta if col in df.columns]
        feature_cols = [c for c in df.columns if c not in meta_cols]

        if "target_binary" in df.columns:
            y = df["target_binary"].to_numpy(dtype=np.int8)
        elif "target_score" in df.columns:
            y = (df["target_score"] > 0).astype(np.int8)
            df["target_binary"] = y
            meta_cols.append("target_binary")
        elif "interaction" in df.columns:
            y = (df["interaction"] > 0).astype(np.int8)
            df["target_binary"] = y
            meta_cols.append("target_binary")
        else:
            raise KeyError("Nu s-a găsit nicio coloană țintă validă.")

        df_meta = df[meta_cols].copy()

        logger.info("Izolare matrice X (features) și reducere memorie la int8...")
        X = df[feature_cols].to_numpy(dtype=np.int8)

        logger.info("Ștergere DataFrame original și eliberare ~8GB RAM...")
        del df
        gc.collect()

        # ==============================================================
        # 1. Filtrare după varianță (Metodă matematică ultra-low RAM)
        # ==============================================================
        logger.info("Aplicare VarianceThreshold (calcul matematic nativ)...")

        # Numărăm de câte ori apare 1 pe fiecare coloană (rezultat = un vector minuscul)
        counts = X.sum(axis=0, dtype=np.int32)
        # Calculăm probabilitatea p (între 0 și 1)
        p = counts / X.shape[0]
        # Varianța pentru distribuție Bernoulli: p * (1 - p)
        variances = p * (1.0 - p)

        # Găsim indexurile coloanelor care trec testul
        keep_var_mask = variances > self.variance_threshold
        retained_by_var = [col for col, keep in zip(feature_cols, keep_var_mask) if keep]

        logger.info(f"După VarianceThreshold (> {self.variance_threshold}): {len(retained_by_var)} clustere reținute.")

        # Tăiem coloanele inutile direct din X (X devine și mai mic)
        X = X[:, keep_var_mask]
        gc.collect()

        # ==============================================================
        # 2. Selecție Chi2 (Doar fit, fără copy-transform inutil)
        # ==============================================================
        logger.info("Aplicare SelectPercentile (Chi2)...")
        chi2_selector = SelectPercentile(score_func=chi2, percentile=self.top_percentile)

        # Apelăm DOAR fit() ca să nu lăsăm Scikit-Learn să facă o copie masivă
        chi2_selector.fit(X, y)
        keep_chi2_mask = chi2_selector.get_support()
        final_features = [col for col, keep in zip(retained_by_var, keep_chi2_mask) if keep]

        # Tăiem iarăși X (Acum a rămas la o fracțiune din dimensiunea inițială, ex. top 10%)
        X = X[:, keep_chi2_mask]
        gc.collect()

        logger.info(f"După Chi2 (top {self.top_percentile}%): {len(final_features)} trăsături finale selectate.")

        # ==============================================================
        # 3. Reasamblare și Salvare
        # ==============================================================
        logger.info("Reasamblare matrice finală...")
        selected_df = pd.concat(
            [
                df_meta.reset_index(drop=True),
                pd.DataFrame(X, columns=final_features, dtype=np.int8),
            ],
            axis=1,
        )

        # Curățare completă
        del X
        gc.collect()

        logger.info("Salvare matrice filtrată în format parquet...")
        selected_df.to_parquet(
            output_path,
            index=False,
            engine="fastparquet",
            compression="snappy",
        )
        logger.info(f"Matricea filtrată a fost salvată cu succes la: {output_path}")

        return context