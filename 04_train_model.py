import pandas as pd
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.metrics import classification_report, roc_auc_score, roc_curve
from sklearn.utils import resample
import matplotlib.pyplot as plt
import joblib

df = pd.read_csv("hsv1_features.csv")

feature_cols = [c for c in df.columns if c.startswith("bit_")]
X = df[feature_cols].values
y = (df["bioactivity_class"] == "active").astype(int)

# CORRECT way: split FIRST, then oversample only training data
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)

# Oversample only the training set
train_df = pd.DataFrame(X_train)
train_df["label"] = y_train

active_train = train_df[train_df["label"] == 1]
inactive_train = train_df[train_df["label"] == 0]

active_upsampled = resample(active_train, replace=True,
                            n_samples=len(inactive_train), random_state=42)
train_balanced = pd.concat([inactive_train, active_upsampled]).sample(frac=1, random_state=42)

X_train_bal = train_balanced.drop("label", axis=1).values
y_train_bal = train_balanced["label"].values

print(f"Training set - Active: {y_train_bal.sum()} | Inactive: {(y_train_bal==0).sum()}")
print(f"Test set     - Active: {y_test.sum()} | Inactive: {(y_test==0).sum()}")

# Train with lower threshold sensitivity
rf = RandomForestClassifier(
    n_estimators=500,
    max_depth=8,
    min_samples_leaf=2,
    class_weight="balanced",
    random_state=42,
    n_jobs=-1
)
rf.fit(X_train_bal, y_train_bal)

y_pred = rf.predict(X_test)
y_prob = rf.predict_proba(X_test)[:, 1]

print("\nClassification Report:")
print(classification_report(y_test, y_pred, target_names=["Inactive", "Active"]))
print(f"ROC-AUC: {roc_auc_score(y_test, y_prob):.3f}")

# Lower decision threshold to 0.3 to catch more actives
print("\nWith threshold = 0.3:")
y_pred_30 = (y_prob >= 0.3).astype(int)
print(classification_report(y_test, y_pred_30, target_names=["Inactive", "Active"]))

joblib.dump(rf, "hsv1_rf_model.pkl")
print("Model saved!")

fpr, tpr, _ = roc_curve(y_test, y_prob)
plt.figure(figsize=(8, 6))
plt.plot(fpr, tpr, color="darkorange", lw=2,
         label=f"AUC = {roc_auc_score(y_test, y_prob):.3f}")
plt.plot([0, 1], [0, 1], color="navy", lw=2, linestyle="--")
plt.xlabel("False Positive Rate")
plt.ylabel("True Positive Rate")
plt.title("ROC Curve - HSV-1 Classifier (Corrected)")
plt.legend(loc="lower right")
plt.savefig("roc_curve.png", dpi=150)
print("ROC curve saved!")