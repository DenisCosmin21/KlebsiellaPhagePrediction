from pathlib import Path

phages_dir = Path("../data/ecoli/raw/phages")
for fna_file in phages_dir.glob("*.fna"):
    fna_file.rename(fna_file.with_suffix(".fasta"))
print("Toți fagii au primit extensia .fasta!")