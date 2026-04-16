#3 — Convert Molecules to ML Features (Morgan Fingerprints)


import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")  # suppress warnings

df = pd.read_csv("hsv1_labeled.csv")

def smiles_to_fingerprint(smiles, radius=2, nbits=2048):
    """Convert SMILES string to Morgan fingerprint (circular fingerprint)"""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=nbits)
    return list(fp)

print("  Generate Morgan fingerprints")
df["fingerprint"] = df["canonical_smiles"].apply(smiles_to_fingerprint)
df = df.dropna(subset=["fingerprint"])

# Expand fingerprint into columns
fp_df = pd.DataFrame(df["fingerprint"].tolist(), 
                     columns=[f"bit_{i}" for i in range(2048)])
fp_df["molecule_chembl_id"] = df["molecule_chembl_id"].values
fp_df["bioactivity_class"] = df["bioactivity_class"].values
fp_df["smiles"] = df["canonical_smiles"].values

fp_df.to_csv("hsv1_features.csv", index=False)
print(f"Featurized {len(fp_df)} compounds → 2048 Morgan fingerprint bits")
print("💾 Saved to hsv1_features.csv")