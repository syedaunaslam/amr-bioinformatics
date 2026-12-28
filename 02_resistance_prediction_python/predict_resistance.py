"""
Can ciprofloxacin resistance be predicted from the rest of an isolate's record?

Data : isolates.csv, exported from the AMR package for R
       (1,387 bacterial isolates, one per patient per episode)
Tools: Python, pandas, scikit-learn, matplotlib

The point is not to replace laboratory testing. It is to ask whether the
information a laboratory already holds - the patient, the organism, and the
results for other antibiotics - carries a usable signal about ciprofloxacin.
"""

import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve, confusion_matrix, classification_report
from sklearn.dummy import DummyClassifier

RANDOM_STATE = 42
df = pd.read_csv("isolates.csv")

# STEP 1 -- define the target.
# "I" (intermediate) is grouped with susceptible, following EUCAST, which is
# the convention the AMR package uses as well. Isolates never tested for
# ciprofloxacin cannot be used.
df = df[df["CIP"].notna()].copy()
y = (df["CIP"] == "R").astype(int)
print(f"Isolates tested for ciprofloxacin : {len(df)}")
print(f"Resistant                         : {y.sum()} ({100*y.mean():.1f}%)")

# STEP 2 -- features. Ciprofloxacin itself is dropped, or the task is trivial.
other_abx = ["AMX","AMC","GEN","SXT","TMP","NIT","CTX","CAZ","TZP","MEM","TOB","AMK"]
X = df[["age","gender","ward","genus","gramstain"] + other_abx].copy()
X["age"] = X["age"].fillna(X["age"].median())
# Missing antibiotic results are kept as their own category: whether a
# laboratory chose to test a drug is itself informative.
for c in other_abx + ["gender","ward","genus","gramstain"]:
    X[c] = X[c].fillna("not tested").astype(str)
X = pd.get_dummies(X, drop_first=False)
print(f"Features after encoding           : {X.shape[1]}")

# STEP 3 -- split before fitting anything, so the test set stays unseen.
Xtr, Xte, ytr, yte = train_test_split(
    X, y, test_size=0.30, random_state=RANDOM_STATE, stratify=y)

# STEP 4 -- a baseline first. Always predicting "susceptible" is already
# right about 83% of the time, so accuracy alone would be misleading.
base = DummyClassifier(strategy="most_frequent").fit(Xtr, ytr)
print(f"\nBaseline (always susceptible) accuracy : {base.score(Xte, yte):.3f}")

# STEP 5 -- the model. class_weight='balanced' stops the model from simply
# learning to say "susceptible" to everything.
clf = RandomForestClassifier(
    n_estimators=400, min_samples_leaf=3, class_weight="balanced",
    random_state=RANDOM_STATE, n_jobs=-1).fit(Xtr, ytr)

proba = clf.predict_proba(Xte)[:, 1]
pred = (proba >= 0.5).astype(int)
auc = roc_auc_score(yte, proba)
print(f"Random forest accuracy                 : {clf.score(Xte, yte):.3f}")
print(f"Random forest ROC AUC                  : {auc:.3f}")
print("\nConfusion matrix (rows = truth, cols = predicted):")
print(pd.DataFrame(confusion_matrix(yte, pred),
                   index=["truly S/I","truly R"], columns=["pred S/I","pred R"]))
print("\n" + classification_report(yte, pred, target_names=["S/I","R"], digits=3))

# STEP 6 -- which features carried the signal?
imp = pd.Series(clf.feature_importances_, index=X.columns).sort_values(ascending=False)
print("Ten most informative features:")
for name, v in imp.head(10).items():
    print(f"  {name:<28} {v:.4f}")

# STEP 7 -- plot.
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
fpr, tpr, _ = roc_curve(yte, proba)
ax[0].plot(fpr, tpr, lw=2, label=f"Random forest (AUC = {auc:.3f})")
ax[0].plot([0,1],[0,1],"--",color="grey",lw=1,label="Chance")
ax[0].set_xlabel("False positive rate"); ax[0].set_ylabel("True positive rate")
ax[0].set_title("Predicting ciprofloxacin resistance"); ax[0].legend(loc="lower right")
imp.head(10)[::-1].plot.barh(ax=ax[1], color="#4C72B0")
ax[1].set_title("Ten most informative features"); ax[1].set_xlabel("Importance")
plt.tight_layout(); plt.savefig("cip_prediction.png", dpi=150)
print("\nSaved plot: cip_prediction.png")
