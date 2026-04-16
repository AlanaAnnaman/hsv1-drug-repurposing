# HSV-1 ML Drug Repurposing Pipeline 🧬

A machine learning pipeline to identify potential drug repurposing candidates for **Herpes Simplex Virus 1 (HSV-1)** using bioactivity data from ChEMBL.

## Overview
HSV-1 affects ~67% of the global population under 50. Current treatments face resistance issues, making drug repurposing a valuable strategy for finding new therapeutics.

## Pipeline
| Step | Script | Description |
|---|---|---|
| 1 | `fetch_v2.py` | Fetch HSV-1 bioactivity data from ChEMBL |
| 2 | `02_preprocess.py` | Clean data & label active/inactive compounds |
| 3 | `03_featurize.py` | Convert molecules to Morgan Fingerprints |
| 4 | `04_train_model.py` | Train Random Forest classifier |
| 5 | `05_repurposing_screen.py` | Screen FDA-approved drugs |

## Results
- **135 unique compounds** retrieved from ChEMBL
- **ROC-AUC: 0.836** on held-out test data
- **26 FDA-approved drugs** screened as repurposing candidates

## Tech Stack
- Python 3.11
- RDKit (molecular featurization)
- Scikit-learn (Random Forest, model evaluation)
- ChEMBL Web Resource Client (bioactivity data)
- Pandas / NumPy

## Installation
```bash
conda create -n hsv1_repurposing python=3.10 -y
conda activate hsv1_repurposing
pip install chembl-webresource-client rdkit pandas numpy scikit-learn matplotlib seaborn joblib
```

## Usage
```bash
python fetch_v2.py
python 02_preprocess.py
python 03_featurize.py
python 04_train_model.py
python 05_repurposing_screen.py
```

## Author
Alana Annaman — M.S. Bioinformatics