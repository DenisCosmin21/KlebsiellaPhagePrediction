import logging
import shutil
from pathlib import Path

import pandas as pd

from dtos.processing_context import BioProcessingContext
from interfaces.processing_step import ProcessingStep

logger = logging.getLogger(__name__)

SEQ_EXTENSIONS = {".fna", ".fasta", ".fa"}


class KLocusFilteringStep(ProcessingStep):
    def __init__(
        self,
        min_expected_gene_pct: float = 60.0,
        min_fragmented_cov: float = 80.0,
        input_dir: Path | None = None,
    ):
        super().__init__()
        self.min_expected_gene_pct = min_expected_gene_pct
        self.min_fragmented_cov = min_fragmented_cov
        self.input_dir = input_dir

    def _execute(self, context: BioProcessingContext) -> BioProcessingContext:
        source_dir = self.input_dir or context.base_processing_path
        tsv_path = source_dir / "k_locus_results.tsv"
        sequences_dir = self._resolve_sequences_dir(source_dir)

        if self.step_path.resolve() == sequences_dir.resolve():
            raise ValueError(
                f"Output path cannot be the same as input sequences dir: {sequences_dir}"
            )

        df = pd.read_csv(tsv_path, sep="\t", dtype={"Assembly": str})
        df = self._extract_features(df, sequences_dir, context.raw_hosts_dir)

        missing_fna = df["k_locus_fna"].isna()
        low_genes = df["expected_gene_pct"].fillna(0) < self.min_expected_gene_pct
        frag_low_cov = df["is_fragmented"] & (
            df["coverage_pct"].fillna(0) < self.min_fragmented_cov
        )
        drop_mask = missing_fna | low_genes | frag_low_cov
        kept_df = df[~drop_mask]

        self._clean_output_dir()
        for host_id, src_path in zip(kept_df["host_id"], kept_df["k_locus_fna"]):
            shutil.copy2(src_path, self.step_path / f"{host_id}.fna")

        reason_counts = {
            "missing_or_empty_fna": int(missing_fna.sum()),
            "low_expected_gene_pct": int(low_genes.sum()),
            "fragmented_low_coverage": int(frag_low_cov.sum()),
        }
        logger.info(
            "K-locus filtering: total=%d, kept=%d, dropped=%d (rule hits=%s). "
            "Saved .fna files directly to %s",
            len(df),
            len(kept_df),
            int(drop_mask.sum()),
            reason_counts,
            self.step_path,
        )
        return context

    def _extract_features(
        self, df: pd.DataFrame, sequences_dir: Path, raw_hosts_dir: Path
    ) -> pd.DataFrame:
        host_map = self._build_host_id_map(raw_hosts_dir)
        df["host_id"] = df["Assembly"].map(lambda a: host_map.get(a, a))

        df["coverage_pct"] = pd.to_numeric(df["Coverage"].str.rstrip("%"), errors="coerce")
        df["expected_gene_pct"] = pd.to_numeric(
            df["Expected genes in locus"].str.extract(r"\(([\d.]+)%\)")[0],
            errors="coerce",
        )
        df["is_fragmented"] = df["Problems"].fillna("").str.contains("?", regex=False)

        fna_map = self._index_sequence_files(sequences_dir, df["Assembly"].tolist())
        df["k_locus_fna"] = df["Assembly"].map(fna_map)
        return df

    def _clean_output_dir(self) -> None:
        self.step_path.mkdir(parents=True, exist_ok=True)
        for item in self.step_path.iterdir():
            if item.is_file() and (
                item.suffix.lower() in SEQ_EXTENSIONS
                or item.name in {"k_locus_filtered.tsv", "k_locus_dropped.tsv"}
            ):
                item.unlink()
            elif item.is_dir() and item.name == "k_locus_sequences":
                shutil.rmtree(item)

    @staticmethod
    def _resolve_sequences_dir(source_dir: Path) -> Path:
        for candidate in (source_dir / "k_locus_sequences", source_dir):
            if candidate.is_dir() and any(
                p.is_file() and p.suffix.lower() in SEQ_EXTENSIONS
                for p in candidate.iterdir()
            ):
                return candidate
        raise FileNotFoundError(
            f"No sequence files ({', '.join(sorted(SEQ_EXTENSIONS))}) found in "
            f"{source_dir / 'k_locus_sequences'} or {source_dir}."
        )

    @staticmethod
    def _index_sequence_files(
        sequences_dir: Path, assemblies: list[str]
    ) -> dict[str, Path]:
        seq_files = sorted(
            p
            for p in sequences_dir.iterdir()
            if p.is_file() and p.suffix.lower() in SEQ_EXTENSIONS and p.stat().st_size > 0
        )
        assembly_set = set(assemblies)
        ordered_assemblies = sorted(assembly_set, key=len, reverse=True)

        matched: dict[str, Path] = {}
        for path in seq_files:
            stem = path.stem
            if stem in assembly_set:
                matched[stem] = path
                continue
            for asm in ordered_assemblies:
                if stem.startswith(f"{asm}_") or stem.startswith(f"{asm}."):
                    matched.setdefault(asm, path)
                    break

        if assemblies and not matched:
            sample_files = [p.name for p in seq_files[:5]]
            raise RuntimeError(
                f"Found {len(seq_files)} sequence file(s) in {sequences_dir} "
                f"(e.g. {sample_files}), but 0 matched TSV Assembly IDs "
                f"(e.g. {assemblies[:5]})."
            )
        return matched

    @staticmethod
    def _build_host_id_map(raw_hosts_dir: Path) -> dict[str, str]:
        lookup: dict[str, str] = {}
        for path in raw_hosts_dir.iterdir():
            if not path.is_file():
                continue
            base = path.name.removesuffix(".gz")
            stem = Path(base).stem
            mangled = base.rstrip(Path(base).suffix)
            lookup.setdefault(mangled, stem)
            lookup[stem] = stem
        return lookup