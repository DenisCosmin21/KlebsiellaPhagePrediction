import pandas as pd
from catboost import CatBoostClassifier

# 1. Încărcăm matricea cu cele 538 de trăsături
df = pd.read_parquet("data/processed/selected_feature_matrix.parquet")
potential_meta = ["host_id", "phage_id", "strain", "phage", "interaction", "interaction_score", "target_binary"]
feature_cols = [c for c in df.columns if c not in potential_meta]

# 2. Încărcăm modelul antrenat
model = CatBoostClassifier()
model.load_model("reports/catboost_model.cbm")

# 3. Extragem top 10 cele mai importante trăsături
importances = model.get_feature_importance()
top_indices = importances.argsort()[::-1][:10]

print("=== TOP 10 CELE MAI IMPORTANTE TRĂSĂTURI ÎN MODEL ===")
for idx in top_indices:
    print(f"{feature_cols[idx]}: {importances[idx]:.4f}%")