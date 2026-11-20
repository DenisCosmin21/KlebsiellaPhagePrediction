import time
import logging
import urllib.request
import gzip
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import List
from Bio import Entrez, SeqIO
from src.core.config import AppConfig

# Configurăm logger-ul
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class NCBISequenceSummary:
    accession: str
    title: str
    length: int


class NCBIDownloadService:
    def __init__(self):
        Entrez.email = AppConfig.NCBI_EMAIL

    def search_nucleotide_summaries(
        self,
        term: str,
        retmax: int = 10,
        db_name: str = AppConfig.NCBI_NUCLEOTIDE_DB,
        request_delay: float = 0.4,
    ) -> List[NCBISequenceSummary]:
        """Caută înregistrări în NCBI și returnează metadatele sumarizate (accession, titlu, lungime)."""
        if request_delay > 0:
            time.sleep(request_delay)
        with Entrez.esearch(db=db_name, term=term, retmax=retmax) as handle:
            search_results = Entrez.read(handle)

        id_list = search_results.get("IdList", [])
        if not id_list:
            return []

        if request_delay > 0:
            time.sleep(request_delay)
        with Entrez.esummary(db=db_name, id=",".join(id_list)) as handle:
            summaries = Entrez.read(handle)

        results: List[NCBISequenceSummary] = []
        for doc in summaries:
            accession = str(doc.get("AccessionVersion", "")).strip()
            title = str(doc.get("Title", "")).strip()
            length = int(doc.get("Length", 0) or 0)
            results.append(
                NCBISequenceSummary(accession=accession, title=title, length=length)
            )
        return results

    def download_fasta_sequences(self, accessions: List[str], output_dir: Path, db_name: str = "nucleotide") -> None:
        """Orchestrează descărcarea. Separă logic virușii de asamblările bacteriene."""
        for accession in accessions:
            filepath = output_dir / f"{accession}.fasta"

            # Dacă l-am descărcat deja, sărim peste. (Util pentru fagii care s-au descărcat deja!)
            if filepath.exists():
                logger.info(f"[SKIP] Genomul {accession} este deja descărcat.")
                continue

            logger.info(f"Se descarcă {accession}...")
            try:
                # Verificăm dacă este un dosar WGS (se termină în 00000000)
                if accession.endswith("00000000"):
                    self._fetch_wgs_assembly(accession, filepath)
                else:
                    self._fetch_single_sequence(accession, filepath, db_name)

                # Pauză de 1 secundă pentru a nu bloca serverele NCBI
                time.sleep(1)
            except Exception as e:
                logger.error(f"Eroare la descărcarea {accession}: {str(e)}")

    def _fetch_single_sequence(self, accession: str, filepath: Path, db_name: str) -> None:
        """Metoda clasică: folosită pentru a prelua ADN-ul virușilor (fagilor)."""
        with Entrez.efetch(db=db_name, id=accession, rettype="fasta", retmode="text") as handle:
            record = SeqIO.read(handle, "fasta")
            SeqIO.write(record, filepath, "fasta")
            logger.info(f"[SUCCESS] Salvat virus: {filepath.name}")

    def _fetch_wgs_assembly(self, accession: str, filepath: Path) -> None:
        """Metoda avansată: găsește link-ul FTP pentru asamblările bacteriene, descarcă și dezarhivează."""
        # 1. Căutăm asamblarea în baza de date 'assembly'
        search_handle = Entrez.esearch(db="assembly", term=accession)
        search_results = Entrez.read(search_handle)
        search_handle.close()

        if not search_results['IdList']:
            raise Exception("Nu s-a găsit o asamblare asociată în NCBI Assembly.")

        assembly_id = search_results['IdList'][0]

        # 2. Preluăm metadatele asamblării pentru a lua link-ul FTP
        summary_handle = Entrez.esummary(db="assembly", id=assembly_id)
        summary_results = Entrez.read(summary_handle)
        summary_handle.close()

        ftp_path = summary_results['DocumentSummarySet']['DocumentSummary'][0].get('FtpPath_GenBank', '')
        if not ftp_path:
            raise Exception("Nu s-a găsit linkul FTP pentru această asamblare.")

        # 3. Construim URL-ul final și descărcăm arhiva
        file_prefix = ftp_path.split("/")[-1]
        download_url = f"{ftp_path}/{file_prefix}_genomic.fna.gz"

        temp_gz = filepath.with_suffix('.fasta.gz')
        urllib.request.urlretrieve(download_url, temp_gz)

        # 4. Dezarhivăm fișierul `.gz` direct într-un fișier `.fasta` pur
        with gzip.open(temp_gz, 'rb') as f_in:
            with open(filepath, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)

        # Curățăm în urmă (ștergem arhiva descărcată)
        temp_gz.unlink()
        logger.info(f"[SUCCESS] Salvat bacterie (WGS): {filepath.name}")