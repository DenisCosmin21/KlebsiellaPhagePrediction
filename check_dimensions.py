from pathlib import Path
import numpy as np
from sklearn.decomposition import PCA

# PUNE AICI CĂILE CĂTRE FOLDERELE DE DINAINTE DE PCA (ex: output-ul de la L2NormalizationStep)
BACT_INPUT_DIR = Path("data/PhageHostLearn/processed_data/step_5/bacterias")
PHAGE_INPUT_DIR = Path("data/PhageHostLearn/processed_data/step_5/phages")


def diagnose_folder(name: str, folder: Path):
    print(f"=== DIAGNOSTIC {name.upper()} ===")
    files = sorted(folder.glob("*.npy"))
    print(f"1. Număr total de fișiere: {len(files)}")

    if len(files) == 0:
        print("   -> EROARE: Folderul este gol!")
        return

    vectors = [np.load(f).reshape(1, -1) for f in files]
    print(f"2. Forma primului vector înainte de PCA: {vectors[0].shape}")

    matrix = np.vstack(vectors)
    print(f"3. Forma matricei combinate: {matrix.shape}")
    print(f"4. Min: {matrix.min():.6f}, Max: {matrix.max():.6f}, Std mediu: {matrix.std(axis=0).mean():.6f}")

    # Verificăm câți vectori sunt unici (dacă sunt duplicați sau identici)
    unique_rows = np.unique(np.round(matrix, decimals=6), axis=0)
    print(f"5. Număr de vectori unici (non-identici): {len(unique_rows)} din {len(files)}")

    # Simulăm PCA-ul tău actual (0.95) și vedem cum se distribuie varianța
    if len(files) > 1:
        pca = PCA(n_components=0.95)
        reduced = pca.fit_transform(matrix)
        print(f"6. Dimensiune după PCA(0.95): {reduced.shape[1]}")
        print(f"   Varianța explicată de primele 5 componente: {pca.explained_variance_ratio_[:5]}")
    else:
        print("6. CAUZA GĂSITĂ: Ai un singur fișier în folder, deci PCA nu poate scoate decât 1 dimensiune!")
    print()


diagnose_folder("Bacterias", BACT_INPUT_DIR)
diagnose_folder("Phages", PHAGE_INPUT_DIR)