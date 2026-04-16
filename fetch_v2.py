from chembl_webresource_client.new_client import new_client
import pandas as pd

activity = new_client.activity

print("Fetching HSV-1 Thymidine Kinase...")
df1 = pd.DataFrame.from_records(activity.filter(target_chembl_id="CHEMBL1820", standard_type="IC50"))
print("Got " + str(len(df1)) + " compounds")
df1["target_name"] = "TK"

df1 = df1.drop_duplicates(subset=["canonical_smiles"])
print("Total: " + str(len(df1)))
df1.to_csv("hsv1_raw_bioactivity.csv", index=False)
print("Saved!")
