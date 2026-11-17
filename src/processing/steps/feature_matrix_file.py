import logging
import pandas as pd
from pathlib import Path

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig
import sys
import subprocess

logger = logging.getLogger(__name__)

class FeatureMatrixGenerationStep(ProcessingStep):
    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        output_matrix_path = AppConfig.FEATURE_MATRIX_FILE
        if output_matrix_path.exists():
            logger.info(f"[SKIP] Matricea de trăsături există deja: {output_matrix_path.name}")
            context.final_feature_matrix_path = output_matrix_path
            return context

        logger.info("=== Start Generare Matrice de Trăsături (Agnostic) ===")

        hosts_tsv = context.filtered_clusters_dir / "hosts_filtered_clusters.tsv"
        phages_tsv = context.filtered_clusters_dir / "phages_filtered_clusters.tsv"

        # 1. Creare profile binare din clusterele MMseqs2
        logger.info("Vectorizăm profilele genomice pentru bacterii...")
        host_profiles = self._create_presence_matrix(hosts_tsv, prefix="host_clu_")

        logger.info("Vectorizăm profilele genomice pentru fagi...")
        phage_profiles = self._create_presence_matrix(phages_tsv, prefix="phage_clu_")

        # 2. Încărcare date experimentale
        logger.info("Încărcăm datele experimentale...")
        interaction_df = self._load_interaction_matrix(context.interaction_matrix_path)

        # 3. Rezolvare dinamică a ID-urilor prin metadate externe (dacă există fișiere de mapare)
        metadata_dir = context.interaction_matrix_path.parent
        host_map = self._load_dynamic_mapping(metadata_dir, "host_mapping.csv")
        phage_map = self._load_dynamic_mapping(metadata_dir, "phage_mapping.csv")

        valid_hosts = set(host_profiles.index)
        valid_phages = set(phage_profiles.index)

        interaction_df["host_id"] = interaction_df["host_id"].apply(
            lambda x: self._resolve_id(x, host_map, valid_hosts)
        )
        interaction_df["phage_id"] = interaction_df["phage_id"].apply(
            lambda x: self._resolve_id(x, phage_map, valid_phages)
        )

        # 4. Filtrare perechi valide
        filtered_interactions = interaction_df[
            interaction_df["host_id"].isin(valid_hosts) &
            interaction_df["phage_id"].isin(valid_phages)
        ].copy()

        if filtered_interactions.empty:
            logger.error(f"Sample hosts găsiți în matrice: {interaction_df['host_id'].unique()[:5].tolist()}")
            logger.error(f"Sample hosts disponibili în clustere: {list(valid_hosts)[:5]}")
            raise ValueError("Nu s-au putut potrivi identificatorii din matricea de interacțiune cu genomurile procesate!")

        logger.info(f"Perechi valide identificate: {len(filtered_interactions)} din {len(interaction_df)}.")

        # 5. Join vectorial rapid
        host_features = host_profiles.loc[filtered_interactions["host_id"]].reset_index(drop=True)
        phage_features = phage_profiles.loc[filtered_interactions["phage_id"]].reset_index(drop=True)

        final_df = pd.concat([host_features, phage_features], axis=1)

        # 6. Atribute țintă duale și metadate de identificare
        raw_scores = filtered_interactions["interaction_score"].values.astype("float32")
        final_df["target_score"] = raw_scores
        final_df["target_binary"] = (raw_scores > 0.0).astype("int8")
        final_df["host_id"] = filtered_interactions["host_id"].values
        final_df["phage_id"] = filtered_interactions["phage_id"].values

        # 7. Salvare Parquet
        logger.info(f"Dimensiune finală: {final_df.shape[0]} instanțe x {final_df.shape[1] - 4} trăsături genetice.")
        final_df.to_parquet(output_matrix_path, index=False, compression="snappy")
        logger.info(f"Matricea a fost salvată cu succes la: {output_matrix_path}")

        context.final_feature_matrix_path = output_matrix_path
        return context

    def _resolve_id(self, val: str, dynamic_map: dict, valid_set: set) -> str:
        """
        Rezolvă identificatorul căutând în valid_set ca atare, prin dicționarul extern
        sau eliminând versiunea dot-notation (.1).
        """
        val_clean = str(val).strip()
        if val_clean in valid_set:
            return val_clean

        target = dynamic_map.get(val_clean, val_clean)
        if target in valid_set:
            return target

        # Trunchiere / potrivire versiune (ex: MZ501051 <-> MZ501051.1)
        for candidate in [val_clean, target]:
            base = candidate.split(".")[0]
            if base in valid_set:
                return base
            for valid_item in valid_set:
                if valid_item.split(".")[0] == base:
                    return valid_item

        return target

    def _load_dynamic_mapping(self, metadata_dir: Path, filename: str) -> dict:
        """
        Încarcă dinamic o mapare alias -> accession dintr-un fișier CSV cu două coloane, dacă acesta există.
        Dacă fișierul nu există, returnează un dicționar gol fără a bloca execuția.
        """
        mapping_file = metadata_dir / filename
        if not mapping_file.exists():
            return {}

        df = pd.read_csv(mapping_file)
        if len(df.columns) >= 2:
            return dict(zip(df.iloc[:, 0].astype(str).str.strip(), df.iloc[:, 1].astype(str).str.strip()))
        return {}

    def _create_presence_matrix(self, cluster_tsv_path: Path, prefix: str) -> pd.DataFrame:
        df = pd.read_csv(cluster_tsv_path, sep="\t", header=None, names=["cluster_rep", "member"])
        df["genome_id"] = df["member"].astype(str).str.split("___").str[0]
        df["cluster_id"] = prefix + df["cluster_rep"].astype(str)
        return (pd.crosstab(df["genome_id"], df["cluster_id"]) > 0).astype("int8")

    def _load_interaction_matrix(self, path: Path) -> pd.DataFrame:
        df = pd.read_csv(path)
        cols_lower = [str(c).lower().strip() for c in df.columns]

        if any(c in ["strain", "host", "host_id"] for c in cols_lower) and \
           any(c in ["phage", "phage_id"] for c in cols_lower):
            rename_map = {}
            for col in df.columns:
                c = str(col).lower().strip()
                if c in ["strain", "host", "host_id"]:
                    rename_map[col] = "host_id"
                elif c in ["phage", "phage_id"]:
                    rename_map[col] = "phage_id"
                elif c in ["interaction", "interaction_score", "score", "target"]:
                    rename_map[col] = "interaction_score"
            df = df.rename(columns=rename_map)[["host_id", "phage_id", "interaction_score"]]
        else:
            raw_df = pd.read_csv(path, index_col=0)
            df = raw_df.reset_index().melt(
                id_vars=raw_df.index.name or raw_df.columns[0],
                var_name="phage_id",
                value_name="interaction_score"
            )
            df.rename(columns={df.columns[0]: "host_id"}, inplace=True)

        df["host_id"] = df["host_id"].astype(str).str.strip()
        df["phage_id"] = df["phage_id"].astype(str).str.strip()
        df["interaction_score"] = pd.to_numeric(df["interaction_score"], errors="coerce")
        return df.dropna(subset=["interaction_score"])