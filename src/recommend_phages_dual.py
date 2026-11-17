import argparse
import logging
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, CatBoostRegressor

from src.core.config import AppConfig

logging.basicConfig(level=logging.INFO, format="%(levelname)s - %(message)s")
logger = logging.getLogger(__name__)


def resolve_host_id(query_host: str, df_matrix: pd.DataFrame, host_col: str) -> Optional[str]:
    if query_host in df_matrix[host_col].values:
        return query_host

    metadata_file = AppConfig.HOSTS_METADATA_FILE
    if metadata_file.exists():
        try:
            meta_df = pd.read_csv(metadata_file)
            for col in meta_df.columns:
                matches = meta_df[meta_df[col].astype(str).str.strip().str.lower() == query_host.strip().lower()]
                if not matches.empty:
                    accession = matches[AppConfig.HOST_COLUMN_NAME].values[0]
                    if accession in df_matrix[host_col].values:
                        logger.info(f"Mapat automat '{query_host}' -> ID NCBI: '{accession}'")
                        return accession
        except Exception as e:
            logger.warning(f"Eroare la căutarea în metadate: {e}")

    return None


def print_table(title: str, df_subset: pd.DataFrame, rank_col: str, show_prob: bool = True, show_score: bool = True):
    print("\n" + "=" * 85)
    print(f" {title}")
    print("=" * 85)

    header = f"{'Rang':<5} | {'Bacteriofag':<20}"
    if show_prob and "prob_lysis" in df_subset.columns:
        header += f" | {'P(Liză) [Clasificator]':<22}"
    if show_score and "predicted_score" in df_subset.columns:
        header += f" | {'Scor Predus [Regresor]':<22}"
    if "ground_truth" in df_subset.columns:
        header += f" | {'Scor Real Lab':<13}"
    print(header)
    print("-" * 85)

    for idx, (_, row) in enumerate(df_subset.iterrows(), 1):
        line = f"{idx:<5} | {row['phage_id']:<20}"
        if show_prob and "prob_lysis" in row:
            line += f" | {row['prob_lysis'] * 100:>19.2f}% "
        if show_score and "predicted_score" in row:
            line += f" | {row['predicted_score']:>21.2f} "
        if "ground_truth" in row:
            line += f" | {row['ground_truth']:>12.1f} "
        print(line)
    print("-" * 85)


def recommend_phages_for_host(host_id: str, top_k: int = 5):
    reports_dir = AppConfig.REPORTS_DIR
    processed_dir = AppConfig.PROCESSED_DATA_DIR

    clf_model_path = reports_dir / "catboost_model.cbm"
    reg_model_path = reports_dir / "catboost_regression_model.cbm"
    clf_matrix_path = processed_dir / "selected_feature_matrix.parquet"
    reg_matrix_path = processed_dir / "selected_regression_feature_matrix.parquet"

    potential_meta = [
        "host_id", "phage_id", "strain", "phage",
        "interaction", "interaction_score", "target_score", "target_binary"
    ]

    # 1. Încărcare date Clasificare
    df_clf = pd.read_parquet(clf_matrix_path, engine="fastparquet")
    host_col = "host_id" if "host_id" in df_clf.columns else "strain"
    phage_col = "phage_id" if "phage_id" in df_clf.columns else "phage"

    resolved_host = resolve_host_id(host_id, df_clf, host_col)
    if not resolved_host:
        print(f"\n❌ Bacteria '{host_id}' nu a fost găsită în matricea de date.")
        print(f"Exemple disponibile: {list(df_clf[host_col].unique()[:8])}\n")
        return

    sub_clf = df_clf[df_clf[host_col] == resolved_host].copy()
    clf_features = [c for c in sub_clf.columns if c not in potential_meta]

    clf = CatBoostClassifier()
    clf.load_model(str(clf_model_path))
    probs = clf.predict_proba(sub_clf[clf_features].values)[:, 1]

    # 2. Încărcare date Regresie
    df_reg = pd.read_parquet(reg_matrix_path, engine="fastparquet")
    sub_reg = df_reg[df_reg[host_col] == resolved_host].copy()
    sub_reg = sub_reg.set_index(phage_col).loc[sub_clf[phage_col].values].reset_index()

    reg_features = [c for c in sub_reg.columns if c not in potential_meta]
    reg = CatBoostRegressor()
    reg.load_model(str(reg_model_path))
    scores = reg.predict(sub_reg[reg_features].values)

    # 3. Unificare date
    combined_df = pd.DataFrame({
        "phage_id": sub_clf[phage_col].values,
        "prob_lysis": probs,
        "predicted_score": scores,
    })
#Jev
    if "target_score" in sub_clf.columns:
        combined_df["ground_truth"] = sub_clf["target_score"].values
    elif "interaction" in sub_clf.columns:
        combined_df["ground_truth"] = sub_clf["interaction"].values

    # 4. Clasament I: Top după Clasificator (ordonat după probabilitate)
    top_clf = combined_df.sort_values(by="prob_lysis", ascending=False).head(top_k)
    print_table(
        f"1. TOP {top_k} BACTERIOFAGI DUPĂ CLASIFICATOR (Probabilitate Liză) -> {resolved_host}",
        top_clf,
        rank_col="prob_lysis"
    )

    # 5. Clasament II: Top după Regresor (ordonat după scorul estimat)
    top_reg = combined_df.sort_values(by="predicted_score", ascending=False).head(top_k)
    print_table(
        f"2. TOP {top_k} BACTERIOFAGI DUPĂ REGRESOR (Scor Cantitativ) -> {resolved_host}",
        top_reg,
        rank_col="predicted_score"
    )

    # 6. Analiza de consens
    set_clf = set(top_clf["phage_id"].values)
    set_reg = set(top_reg["phage_id"].values)
    consensus = set_clf.intersection(set_reg)

    print("\n" + "=" * 85)
    print(" 3. COMPARAȚIE ȘI CONSENS DE DECIZIE")
    print("=" * 85)
    print(f"• Fagi recomandați în AMBELE modele: {list(consensus) if consensus else 'Niciunul'}")

    only_clf = set_clf - set_reg
    if only_clf:
        print(f"• Favorizați doar de Clasificator (probabilitate mare, dar scor moderat): {list(only_clf)}")

    only_reg = set_reg - set_clf
    if only_reg:
        print(f"• Favorizați doar de Regresor (scor estimat mare, dar probabilitate mai mică): {list(only_reg)}")
    print("=" * 85 + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Recomandare duală cu clasamente separate.")
    parser.add_argument("--dataset", type=str, default="basel_ecor", help="Numele dataset-ului (ex: 'basel_ecor', 'pseudomonas', 'ecoli'). Default: 'basel_ecor'")
    parser.add_argument("--host", type=str, default="QOWX00000000", help="ID-ul bacteriei")
    parser.add_argument("--top_k", type=int, default=31, help="Numărul de fagi în fiecare top")
    args = parser.parse_args()

    AppConfig.set_dataset(args.dataset)
    recommend_phages_for_host(host_id=args.host, top_k=args.top_k)