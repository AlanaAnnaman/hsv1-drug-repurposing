from chembl_webresource_client.new_client import new_client
import pandas as pd

activity = new_client.activity

targets = {
    "CHEMBL1820": "HSV-1 Thymidine Kinase",
    "CHEMBL2364675": "HSV-1 DNA Polymerase",
    "CHEMBL612545": "HSV-1 Whole Cell",
}

all_dfs = []

for chembl_id, name in targets.items():
    print(f"Fetching {name} ({chembl_id})...")
    try:
        activities = activity.filter(
            target_chembl_id=chembl_id,
            standard_type="IC50",
            assay_type="B"
        )
        df = pd.DataFrame.from_records(activities)
        if len(df) > 0:
            df["target_name"] = name
            all_dfs.append(df)
            print(f"  Got {len(df)} compounds")
        else:
            print(f"  No data found")
    except Exception as e:
        print(f"  Error: {e}")

combined = pd.concat(all_dfs, ignore_index=True)
combined = combined.drop_duplicates(subset=["canonical_smiles"])
print(f"\nTotal unique compounds: {len(combined)}")

combined.to_csv("hsv1_raw_bioactivity.csv", index=False)
print("Saved to hsv1_raw_bioactivity.csv")from chembl_webresource_client.new_client import new_client
import pandas as pd

activity = new_client.activity

# Multiple HSV-1 relevant targets
targets = {
    "CHEMBL1820": "HSV-1 Thymidine Kinase",
    "CHEMBL2364675": "HSV-1 DNA Polymerase",
    "CHEMBL3797": "HSV-1 Helicase-Primase",
}

all_dfs = []

for chembl_id, name in targets.items():
    print(f"🔍 Fetching {name} ({chembl_id})...")
    try:
        activities = activity.filter(
            target_chembl_id=chembl_id,
            standard_type="IC50",
            assay_type="B"
        )
        df = pd.DataFrame.from_records(activities)
        if len(df) > 0:
            df["target_name"] = name
            all_dfs.append(df)
            print(f"  ✅ {len(df)} compounds")
        else:
            print(f"  ⚠️ No data found")
    except Exception as e:
        print(f"  ❌ Error: {e}")

# Also pull whole-cell antiviral assays against HSV-1
print("🔍 Fetching whole-cprl HSV-1 antiviral assay data...")
activities_cell = activity.filter(activities_cell = activity.filter(activities_cell = activiisactivities_ced_type="IC50",
)
df_cell = pd.DataFrame.df_cell = pd.DataFrame.df_cell = len(df_cell) > 0:
    df_cell["target_name"] = "HSV-1 Whole Cell"
    all_dfs.append(df_cell)
    print(f"  ✅ {len(df_cell)} compounds")

# Combine all
combined = pd.concat(all_dfs, ignore_index=True)
combined = pd.concat(all_dfs, ignore_index=True)
cule_chembl_cule_chembl_culesmiles"])
print(f"\n?rint(f"\n?rint(f"\n?rint(f"\n?red)}")

combined.to_csv("hsv1_raw_bioactivity.csv", index=False)
print("💾 Saved to hsv1_raw_bioactivity.csv")
