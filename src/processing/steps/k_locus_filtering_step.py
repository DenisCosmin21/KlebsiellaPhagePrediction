import logging
import shutil

import pandas as pd

from dtos.processing_context import BioProcessingContext, StepTarget
from interfaces.processing_step import ProcessingStep

logger = logging.getLogger(__name__)

MIN_EXPECTED_GENE_PCT = 60.0
MIN_FRAGMENTED_COVERAGE_PCT = 80.0


class KLocusFilteringStep(ProcessingStep):
    target = StepTarget.BACTERIA

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        input_dir = self.get_input_folder(context)
        df = pd.read_csv(
            input_dir / "k_locus_results.tsv", sep="\t", dtype={"Assembly": str}
        )

        expected_gene_pct = pd.to_numeric(
            df["Expected genes in locus"].astype(str).str.extract(r"\(([\d.]+)%\)")[0],
            errors="coerce",
        ).fillna(0.0)
        coverage_pct = pd.to_numeric(
            df["Coverage"].astype(str).str.rstrip("%"),
            errors="coerce",
        ).fillna(0.0)
        is_fragmented = (
            df["Problems"].fillna("").astype(str).str.contains("?", regex=False)
        )

        keep_mask = (expected_gene_pct >= MIN_EXPECTED_GENE_PCT) & (
            ~is_fragmented | (coverage_pct >= MIN_FRAGMENTED_COVERAGE_PCT)
        )

        kept = 0
        for assembly in df.loc[keep_mask, "Assembly"]:
            src = input_dir / f"{assembly}_kaptive_results.fna"
            if src.is_file() and src.stat().st_size > 0:
                shutil.copy2(src, self.step_path / f"{assembly}.fna")
                kept += 1

        logger.info("K-locus filtering: kept %d / %d sequences.", kept, len(df))
        return context