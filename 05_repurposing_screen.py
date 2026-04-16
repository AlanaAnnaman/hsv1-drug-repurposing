#5 — Screen FDA-Approved Drugs for Repurposing


import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
import joblib
RDLogger.DisableLog("rdApp.*")

# Expanded library including nucleoside analogs and antivirals
# These are structurally relevant to HSV-1 TK inhibitors
drug_library = {
    # Known HSV antivirals (should score HIGH - model validation)
    "Acyclovir":          "Nc1nc2c(ncn2COCCO)c(=O)[nH]1",
    "Valacyclovir":       "CC(OC(=O)CN1C=NC2=C1N=CN=C2N)C(=O)O",
    "Ganciclovir":        "Nc1nc2c(ncn2COCC(CO)O)c(=O)[nH]1",
    "Penciclovir":        "Nc1nc2c(ncn2CCC(CO)CO)c(=O)[nH]1",
    "Famciclovir":        "CC(=O)OCc1cnc2c(N)ncnc2n1CC(COC(C)=O)COC(C)=O",
    "Cidofovir":          "Nc1ccn(CC(CO)OCP(=O)(O)O)c(=O)n1",

    # Other antivirals (nucleoside-like, potential repurposing)
    "Ribavirin":          "OCC1OC(C(O)C1O)n1cnc(C(=N)O)c1",
    "Tenofovir":          "Cc1ncnc2c1ncn2[C@@H]1CC[C@H](COP(=O)(O)O)C1",
    "Remdesivir":         "CCC(CC)COC(=O)[C@@H](N)OC1CC(n2cnc3c(N)ncnc23)OC1COP(=O)(O)OCC",
    "Favipiravir":        "NC(=O)c1cnc(F)c(=O)[nH]1",
    "Sofosbuvir":         "CC(C)OC(=O)[C@@H](N)OC1([C@@H](F)C[C@H](n2ccc(=O)[nH]c2=O)O1)C(F)(F)F",
    "Entecavir":          "Nc1nc2c(ncn2[C@@H]2C[C@H](CO)C(=C2)CO)c(=O)[nH]1",
    "Lamivudine":         "Nc1ccn([C@@H]2CS[C@H](CO)O2)c(=O)n1",
    "Zidovudine":         "Cc1cn([C@@H]2C[C@H](N=[N+]=[N-])[C@@H](CO)O2)c(=O)[nH]c1=O",
    "Stavudine":          "Cc1cn([C@@H]2C[C@@H](CO)C=C2O)c(=O)[nH]c1=O",
    "Abacavir":           "Nc1nc2c(ncn2[C@@H]2C[C@@H](CO)C=C2)c(=O)[nH]1",
    "Emtricitabine":      "Nc1ccn([C@@H]2CS[C@@H](CO)O2)c(=O)n1",
    "Trifluridine":       "OC[C@H]1O[C@@H](n2cc(C(F)(F)F)c(=O)[nH]2)[C@H](O)[C@@H]1O",
    "Idoxuridine":        "OC[C@H]1O[C@@H](n2cc(I)c(=O)[nH]2)[C@H](O)[C@@H]1O",
    "Brivudine":          "OC[C@H]1O[C@@H](n2cc(/C=C/Br)c(=O)[nH]2)[C@H](O)[C@@H]1O",

    # Broad spectrum antivirals
    "Chloroquine":        "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",
    "Hydroxychloroquine": "CCN(CCO)CCCC(C)Nc1ccnc2cc(Cl)ccc12",
    "Ivermectin":         "C[C@@H]1O[C@@](CC1)(O[C@H]2CC(=C[C@@H]3O[C@]4(CC[C@@H](C[C@@H]4O[C@@H]3C)O[C@H]5C[C@@H](C[C@@H](O5)C)OC)C2)C)C",

    # Natural compounds with reported antiviral activity
    "Quercetin":          "O=c1c(OC2OC(CO)C(O)C(O)C2O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
    "Resveratrol":        "Oc1ccc(cc1)/C=C/c1cc(O)cc(O)c1",
    "Apigenin":           "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
    "Luteolin":           "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
}

def smiles_to_fp(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
    return list(fp)

model = joblib.load("hsv1_rf_model.pkl")

results = []
for drug_name, smiles in drug_library.items():
    fp = smiles_to_fp(smiles)
    if fp:
        prob = model.predict_proba([fp])[0][1]
        prediction = "ACTIVE" if prob >= 0.3 else "Inactive"
        results.append({
            "Drug": drug_name,
            "Probability_Active": round(prob, 3),
            "Prediction": prediction
        })

results_df = pd.DataFrame(results)
results_df = results_df.sort_values("Probability_Active", ascending=False)

print("\n HSV-1 Drug Repurposing Candidates:")
print("=" * 55)
print(results_df.to_string(index=False))

results_df.to_csv("repurposing_candidates.csv", index=False)

print("\n Top Repurposing Candidates (prob > 0.3):")
top = results_df[results_df["Probability_Active"] > 0.2]
if len(top) > 0:
    print(top.to_string(index=False))
else:
    print("No compounds exceeded 0.3 threshold")
    print("\nTop 5 anyway:")
    print(results_df.head(5).to_string(index=False))