#2 — Clean & Label Data


import pandas as pd
import numpy as np

df = pd.read_csv("hsv1_raw_bioactivity.csv")

# Keep only useful columns
df = df[["molecule_chembl_id", "canonical_smiles", 
         "standard_value", "standard_units"]].copy()

# Drop missing values
df = df.dropna(subset=["canonical_smiles", "standard_value"])
df["standard_value"] = pd.to_numeric(df["standard_value"], errors="coerce")
df = df.dropna(subset=["standard_value"])

# ⭐ Label compounds: IC50 < 1000 nM = ACTIVE, >= 1000 nM = INACTIVE
# This is the standard cutoff used in cheminformatics
df["bioactivity_class"] = df["standard_value"].apply(
    lambda x: "active" if x < 1000 else "inactive"
)

print("📊 Class distribution:")
print(df["bioactivity_class"].value_counts())
print(f"\nTotal compounds: {len(df)}")

df.to_csv("hsv1_labeled.csv", index=False)
print("💾 Saved to hsv1_labeled.csv")