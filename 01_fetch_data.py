from chembl_webresource_client.new_client import new_client
import pandas as pd

activity = new_client.activity

print("HSV-1 Thymidine Kinase bioactivity data (CHEMBL1820)...")

# Use the correct HSV-1 TK target: CHEMBL1820
activities = activity.filter(
    target_chembl_id="CHEMBL1820",
    standard_type="IC50",
    assay_type="B"
)

df = pd.DataFrame.from_records(activities)
print(f" Retrieved {len(df)} compounds")
print(df[["molecule_chembl_id", "canonical_smiles", 
          "standard_value", "standard_units"]].head())

df.to_csv("hsv1_raw_bioactivity.csv", index=False)
print("💾 Saved to hsv1_raw_bioactivity.csv")
