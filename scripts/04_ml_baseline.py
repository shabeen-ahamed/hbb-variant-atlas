import re
import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, ConfusionMatrixDisplay
import matplotlib.pyplot as plt

df = pd.read_csv('data/hbb_hba_grch38.csv')
WANT = {'HBB', 'HBA1', 'HBA2'}

# 1. Keep only clear answers (drop VUS and Conflicting)
def label(sig):
    s = str(sig).lower()
    if 'conflict' in s or 'uncertain' in s: return None
    if 'pathogenic' in s and 'benign' in s: return None
    if 'pathogenic' in s: return 'P/LP'
    if 'benign' in s: return 'B/LB'
    return None

df['label'] = df['ClinicalSignificance'].map(label)
d = df.dropna(subset=['label']).copy()

# 2. Extract simple features from HGVS Name using regex
def consequence(name):
    name = str(name)
    m = re.search(r'\(p\.([^)]+)\)', name)
    p = m.group(1) if m else ''
    if 'fs' in p: return 'frameshift'
    if 'Ter' in p or '*' in p: return 'stop'
    if p.endswith('='): return 'synonymous'
    if re.search(r'^[A-Z][a-z]{2}\d+[A-Z][a-z]{2}$', p): return 'missense'
    c = re.search(r':(c\.[^ )]+)', name)
    c = c.group(1) if c else ''
    if c.startswith('c.-'): return "5'UTR"
    if c.startswith('c.*'): return "3'UTR"
    if re.search(r'[+-]\d', c.split('_')[0]): return 'intronic/splice'
    return 'other'

def cpos(name):
    m = re.search(r'c\.(-?\d+|\*\d+)', str(name))
    if not m: return 0
    s = m.group(1)
    return int(s[1:]) + 1000 if s.startswith('*') else int(s)

d['conseq'] = d['Name'].map(consequence)
d['gene'] = d['GeneSymbol'].map(lambda s: next(g.strip() for g in str(s).split(';') if g.strip() in WANT))
d['cpos'] = d['Name'].map(cpos)

# 3. Convert features to numeric matrix
X = pd.get_dummies(d[['gene', 'conseq', 'Type']])
X['cpos'] = d['cpos'].values
y = (d['label'] == 'P/LP').astype(int).values

# 4. Train on 70%, test on hidden 30% (All clear variants)
X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=0.3, stratify=y, random_state=0)

forest = RandomForestClassifier(n_estimators=300, random_state=0, class_weight='balanced').fit(X_tr, y_tr)
pred_rf = forest.predict(X_te)

logreg = LogisticRegression(max_iter=1000, class_weight='balanced', random_state=0).fit(X_tr, y_tr)
pred_lr = logreg.predict(X_te)

baseline_all = max(y_te.mean(), 1 - y_te.mean())

print(f"=== ML Baseline Results ({len(d)} clear variants: {len(X_tr)} train / {len(X_te)} test) ===")
print(f"Majority-class baseline (all):   {baseline_all:.1%}")
print(f"Random Forest accuracy (all):    {accuracy_score(y_te, pred_rf):.1%} (balanced: {balanced_accuracy_score(y_te, pred_rf):.1%})")
print(f"Logistic Reg accuracy (all):     {accuracy_score(y_te, pred_lr):.1%} (balanced: {balanced_accuracy_score(y_te, pred_lr):.1%})")

# 5. The Honest Test: Missense variants only
mis = (d['conseq'] == 'missense').values
Xm_tr, Xm_te, ym_tr, ym_te = train_test_split(X[mis], y[mis], test_size=0.3, stratify=y[mis], random_state=0)
f2 = RandomForestClassifier(n_estimators=300, random_state=0, class_weight='balanced').fit(Xm_tr, ym_tr)
pred_mis = f2.predict(Xm_te)
baseline_mis = max(ym_te.mean(), 1 - ym_te.mean())

print(f"\n=== Honest Test: Missense Only ({mis.sum()} total missense variants) ===")
print(f"Majority-class baseline (mis):   {baseline_mis:.1%}")
print(f"Random Forest accuracy (mis):    {accuracy_score(ym_te, pred_mis):.1%} (balanced: {balanced_accuracy_score(ym_te, pred_mis):.1%})")

# Save Confusion Matrix plot
ConfusionMatrixDisplay.from_predictions(y_te, pred_rf, display_labels=['B/LB', 'P/LP'], colorbar=False)
plt.title('Variant atlas: random forest, test set')
plt.tight_layout()
plt.savefig('results/figures/ml_confusion.png', dpi=150)
plt.close()
print("\nSaved confusion matrix to results/figures/ml_confusion.png")
