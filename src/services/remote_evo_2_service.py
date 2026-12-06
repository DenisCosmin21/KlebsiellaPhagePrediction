import base64
import io
import os
from time import sleep
import numpy as np
import requests
from pathlib import Path

from interfaces.evo_2_service_interface import Evo2ServiceInterface

class RemoteEvo2Service(Evo2ServiceInterface):
    def process_contig(self, contig: str) -> np.ndarray | None:
        current_vector = None
        last_size = 0

        for size, data in self.chunk_file(contig):
            raw_embeddings = self.make_request(data)
            vector = raw_embeddings[-size:].mean(axis=0)

            current_vector = super().merge_vectors(current_vector, last_size, vector, size)
            last_size += size

        return current_vector


    def make_request(self, chunk: str) -> np.ndarray:
        sleep(1.5)

        response = requests.post(
            url="https://health.api.nvidia.com/v1/biology/arc/evo2-40b/forward",
            headers={
                "Authorization": "Bearer " + os.getenv("EVO_2_API_KEY", "")
            },
            json={
                "sequence": chunk,
                "output_layers": ['blocks.28.mlp']
            }
        )

        if not response.ok:
            print(f"Eroare HTTP {response.status_code}: {response.text}")

        response.raise_for_status()

        raw_bytes = base64.b64decode(response.json()["data"])

        with np.load(io.BytesIO(raw_bytes)) as npz:
            arr = next(iter(npz.values()))

        print("Am finalizat de preluat datele de pe endpoint")

        return np.squeeze(arr, axis=0)


    def chunk_file(self, contig: str) -> list[tuple[int, str]]:
        chunk_size = 16_000
        overlap = 2_000
        step = chunk_size - overlap
        length = len(contig)

        if length == 0:
            return []
        if length <= chunk_size:
            return [(length, contig)]

        chunks: list[tuple[int, str]] = [(chunk_size, contig[:chunk_size])]
        covered = chunk_size

        while covered < length:
            start = covered - overlap
            end = start + chunk_size

            if end < length:
                chunks.append((step, contig[start:end]))
                covered = end
            else:
                chunks.append((length - covered, contig[length - chunk_size : length]))
                covered = length

        return chunks

    def normalize_file(self, file: Path):
        raise NotImplementedError



