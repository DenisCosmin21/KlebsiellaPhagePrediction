from abc import ABC, abstractmethod
from collections.abc import Iterator
import gzip
from pathlib import Path
import numpy as np

VALID_FASTA_EXTENSIONS = (
    ".fasta",
    ".fna",
    ".fa",
    ".ffn",
    ".fasta.gz",
    ".fna.gz",
    ".fa.gz",
    ".ffn.gz",
)


class Evo2ServiceInterface(ABC):
    @abstractmethod
    def process_contig(self, contig: str):
        pass

    def process_file(self, file: Path, output: Path) -> np.ndarray | None:
        file_path = Path(file)
        output_dir = Path(output)
        current_vector: np.ndarray | None = None
        total_size = 0

        for contig, contig_len in self._iter_contigs(file_path):
            print("Preluam un contig nou")
            vector = self.process_contig(contig)
            if vector is None:
                continue

            current_vector = self.merge_vectors(
                current_vector, total_size, vector, contig_len
            )
            total_size += contig_len

        if current_vector is not None:
            output_dir.mkdir(parents=True, exist_ok=True)
            np.save(output_dir / f"{file_path.stem}.npy", current_vector)

        return current_vector

    @staticmethod
    def _iter_contigs(file: Path) -> Iterator[tuple[str, int]]:
        path = Path(file)
        if not path.is_file():
            raise FileNotFoundError(f"FASTA file not found: {path}")

        open_fn = gzip.open if path.suffix.lower() == ".gz" else open
        parts: list[str] = []

        with open_fn(path, mode="rt", encoding="utf-8") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line or line.startswith(";"):
                    continue

                if line.startswith(">"):
                    if parts:
                        seq = "".join(parts)
                        yield seq, len(seq)
                        parts.clear()
                    continue

                if " " in line or "\t" in line:
                    line = "".join(line.split())
                parts.append(line.upper())

        if parts:
            seq = "".join(parts)
            yield seq, len(seq)

    def merge_vectors(
        self,
        current_vector: np.ndarray | None,
        current_chunk_size: int,
        vector: np.ndarray,
        new_chunk_size: int,
    ) -> np.ndarray:
        if current_vector is None:
            return vector

        total_size = current_chunk_size + new_chunk_size

        merged = (
            current_vector.astype(np.float64) * current_chunk_size
            + vector.astype(np.float64) * new_chunk_size
        ) / total_size

        return merged.astype(current_vector.dtype)

    def get_embedings_for_folder(self, input: Path, output: Path) -> None:
        input_dir = Path(input)
        output_dir = Path(output)

        if not input_dir.is_dir():
            raise FileNotFoundError(f"Input folder not found: {input_dir}")

        output_dir.mkdir(parents=True, exist_ok=True)

        for file_path in sorted(input_dir.iterdir()):
            if file_path.is_file() and file_path.name.lower().endswith(VALID_FASTA_EXTENSIONS):
                self.process_file(file_path, output_dir)
