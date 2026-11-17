import pandas as pd
import re


def match_phages_to_contigs(fasta_path, excel_path, output_excel="phages_final_mapping_v2.xlsx", max_diff=200):
    try:
        df = pd.read_excel(excel_path)
    except Exception as e:
        print(f"Eroare la citirea Excel-ului: {e}")
        return

    if 'Genome Size' not in df.columns or 'Phage' not in df.columns:
        raise ValueError("Fisierul Excel trebuie sa contina coloanele 'Genome Size' si 'Phage'.")

    print(f"{'=' * 65}\nATRIBUIRE BACTERIOFAGI & FILTRARE (Prag: {max_diff} bp, Sortat Crescator)\n{'=' * 65}")

    # Parsare nativa a fisierului FASTA
    fasta_records = []
    current_id, current_desc, current_seq = "", "", []

    try:
        with open(fasta_path, "r") as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if current_id:
                        fasta_records.append((current_id, current_desc, "".join(current_seq)))
                    parts = line[1:].split(" ", 1)
                    current_id = parts[0]
                    current_desc = parts[1] if len(parts) > 1 else ""
                    current_seq = []
                else:
                    current_seq.append(line)
        if current_id:
            fasta_records.append((current_id, current_desc, "".join(current_seq)))
    except Exception as e:
        print(f"Eroare la citirea FASTA-ului: {e}")
        return

    results = []

    for accession, desc, seq in fasta_records:
        seq_len = len(seq)
        full_header = f"{accession} {desc}"

        assigned_phage = None
        match_type = "None"
        diff = None

        # 1. Cautare dupa nume in header
        matched_by_name = None
        for phage in df['Phage'].astype(str):
            pattern = rf'(?:^|[^a-zA-Z0-9]){re.escape(phage)}(?:[^a-zA-Z0-9]|$)'
            if re.search(pattern, full_header, re.IGNORECASE):
                matched_by_name = phage
                break

        # 2. Cautare cel mai apropiat dupa lungime
        df_temp = df.copy()
        df_temp['Length_Diff'] = (df_temp['Genome Size'] - seq_len).abs()
        closest_idx = df_temp['Length_Diff'].idxmin()
        closest_row = df_temp.loc[closest_idx]
        closest_phage = str(closest_row['Phage'])
        closest_diff = int(closest_row['Length_Diff'])

        # Aplicare logica cu prag de 200 bp
        if matched_by_name:
            phage_row = df[df['Phage'].astype(str) == matched_by_name].iloc[0]
            name_diff = abs(int(phage_row['Genome Size']) - seq_len)

            if name_diff <= max_diff:
                assigned_phage = matched_by_name
                match_type = "Exact Match (Name + Length)" if name_diff == 0 else "Match by Name (Within Tolerance)"
                diff = name_diff
            else:
                if closest_diff <= max_diff:
                    assigned_phage = closest_phage
                    match_type = f"Match by Length (Name Diff {name_diff} > threshold)"
                    diff = closest_diff
                else:
                    assigned_phage = None
                    match_type = "No Match (Exceeded Length Threshold)"
                    diff = closest_diff
        else:
            if closest_diff <= max_diff:
                assigned_phage = closest_phage
                match_type = "Match by Length Only"
                diff = closest_diff
            else:
                assigned_phage = None
                match_type = "No Match (Exceeded Length Threshold)"
                diff = closest_diff

        results.append({
            'accession_number': accession,
            'ncbi_name': desc,
            'bacteriofag': None if pd.isna(assigned_phage) else assigned_phage,
            'match': match_type,
            'diferenta': diff,
            'length': seq_len
        })

    res_df = pd.DataFrame(results)

    # Sortare crescatoare dupa lungime
    res_df = res_df.sort_values(by='length', ascending=True).reset_index(drop=True)

    # Selectare coloane finale ordonate
    final_columns = ['accession_number', 'ncbi_name', 'bacteriofag', 'match', 'diferenta', 'length']
    res_df_final = res_df[final_columns]

    # Generare fisier Excel final
    res_df_final.to_excel(output_excel, index=False)
    print(f"\n[✓] Rezultatele au fost salvate cu succes in fisierul '{output_excel}'.")


if __name__ == "__main__":
    fasta_file = "sequence.fasta"
    excel_file = "phages.xlsx"
    match_phages_to_contigs(fasta_file, excel_file, output_excel="phages_final_mapping_v2.xlsx", max_diff=200)