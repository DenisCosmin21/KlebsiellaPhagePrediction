import logging
import pandas as pd
from pathlib import Path
from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep
from src.core.config import AppConfig

logger = logging.getLogger(__name__)

class ClusterFilteringStep(ProcessingStep):
    def __init__(self, min_genomes: int = AppConfig.MIN_GENOME_OCCURRENCE):
        self.min_genomes = min_genomes

    def execute(self, context: BioProcessingContext) -> BioProcessingContext:
        context.filtered_clusters_dir.mkdir(parents=True, exist_ok=True)

        hosts_in = context.mmseqs_output_dir / "hosts_clusters_cluster.tsv"
        hosts_out = context.filtered_clusters_dir / "hosts_filtered_clusters.tsv"

        phages_in = context.mmseqs_output_dir / "phages_clusters_cluster.tsv"
        phages_out = context.filtered_clusters_dir / "phages_filtered_clusters.tsv"

        logger.info("=== Start Filtrare Clustere ===")
        self._filter_singletons(hosts_in, hosts_out, entity_name="Gazde (Bacterii)")
        self._filter_singletons(phages_in, phages_out, entity_name="Fagi")

        return context

    def _filter_singletons(self, input_tsv: Path, output_tsv: Path, entity_name: str) -> None:
        if output_tsv.exists():
            logger.info(f"[SKIP] Fișierul filtrat pentru {entity_name} există deja: {output_tsv.name}")
            return

        # 1. Încărcăm asocierile generate de MMseqs2
        df = pd.read_csv(input_tsv, sep="\t", header=None, names=["cluster_rep", "member"])
        initial_clusters = df["cluster_rep"].nunique()

        # 2. Extragem genome_id din antetul prefixat (GENOME_ID___PROTEIN_ID)
        df["genome_id"] = df["member"].astype(str).str.split("___").str[0]

        # 3. Calculăm în câte genomuri distincte este prezent fiecare cluster
        genome_counts = df.groupby("cluster_rep")["genome_id"].nunique()

        # 4. Selectăm clusterele care depășesc pragul minim
        valid_clusters = genome_counts[genome_counts >= self.min_genomes].index

        filtered_df = df[df["cluster_rep"].isin(valid_clusters)]
        final_clusters = filtered_df["cluster_rep"].nunique()
        removed_clusters = initial_clusters - final_clusters

        # 5. Salvăm rezultatul curățat
        filtered_df[["cluster_rep", "member"]].to_csv(output_tsv, sep="\t", header=False, index=False)

        logger.info(
            f"Filtrare {entity_name}: Reținute {final_clusters} clustere. "
            f"Eliminate {removed_clusters} clustere izolate (singletons) care apăreau în < {self.min_genomes} genomuri."
        )