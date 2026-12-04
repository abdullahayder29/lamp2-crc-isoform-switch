"""Verification 4 (code/statistics review of the organoid analysis):
 a. are SRP181198 and SRP181859 distinct samples (not re-uploads)?
 b. WNT / APC effects with a stricter test: within-study permutation (labels shuffled only inside
    each study) and a binomial GLM on junction reads with study fixed effects
 c. purified-epithelium vs organoid comparison restricted to like-for-like samples
    (paediatric only; fetal samples excluded) and split by segment

Usage: python -I scripts/verify_organoid_stats.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
o = pd.read_csv(ROOT / "results/lamp2a/organoids/organoid_lamp2_junctions.tsv", sep="\t", index_col=0, dtype={"study_acc": str})
rng = np.random.default_rng(0)

# ---------------------------------------------------------------- a. duplicates
m = o[o.study_acc.isin(["SRP181859", "SRP181198"])].copy()
key = m.A.astype(int).astype(str) + "/" + m.B.astype(int).astype(str) + "/" + m["star.number_of_input_reads"].astype(str)
print("a. SRP181198 vs SRP181859: runs", m.groupby("study_acc").size().to_dict(),
      "| identical (A,B,input reads) across studies:", int(key.duplicated(keep=False).sum()))
print("   run accessions shared:", len(set(m[m.study_acc == "SRP181198"].run_acc) & set(m[m.study_acc == "SRP181859"].run_acc)))

# ---------------------------------------------------------------- b. stricter tests
a = m.sample_attributes.str.lower()
m["wnt"] = a.str.extract(r"wnt in medium;;([^|]*)")[0]
m["apc"] = a.str.contains("mutation status;;apc").astype(int)
m = m[m.AB >= 10]


def perm(df, g1, g0, n=20000):
    d = df[g1 | g0].copy()
    d["g"] = g1[g1 | g0].astype(int)
    obs = d[d.g == 1].logBA.mean() - d[d.g == 0].logBA.mean()
    null = np.empty(n)
    for i in range(n):
        gs = d.groupby("study_acc").g.transform(lambda s: rng.permutation(s.values))
        null[i] = d[gs == 1].logBA.mean() - d[gs == 0].logBA.mean()
    return obs, (np.sum(np.abs(null) >= abs(obs)) + 1) / (n + 1)


def glm(df, g1, g0):
    """Binomial GLM (B out of A+B) with study fixed effect + quasi-binomial overdispersion; Newton-Raphson."""
    d = df[g1 | g0]
    x = g1[g1 | g0].astype(float).values
    st = pd.get_dummies(d.study_acc, drop_first=True).astype(float).values
    X = np.column_stack([np.ones(len(d)), x, st])
    y, nn = d.B.values, d.AB.values
    b = np.zeros(X.shape[1])
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ b))
        W = nn * p * (1 - p)
        b = b + np.linalg.solve(X.T @ (X * W[:, None]), X.T @ (y - nn * p))
    p = 1 / (1 + np.exp(-X @ b))
    phi = max(1.0, np.sum((y - nn * p) ** 2 / (nn * p * (1 - p))) / (len(y) - X.shape[1]))
    cov = np.linalg.inv(X.T @ (X * (nn * p * (1 - p))[:, None])) * phi
    z = b[1] / np.sqrt(cov[1, 1])
    return b[1] / np.log(2), 2 * stats.t.sf(abs(z), len(y) - X.shape[1]), phi


print("\nb. WNT/APC effects (log2 odds of B vs A)")
for lab, g1, g0 in [("WT: high vs no WNT", (m.apc == 0) & (m.wnt == "high"), (m.apc == 0) & (m.wnt == "no")),
                    ("no WNT: APC vs WT", (m.apc == 1) & (m.wnt == "no"), (m.apc == 0) & (m.wnt == "no")),
                    ("high WNT: APC vs WT", (m.apc == 1) & (m.wnt == "high"), (m.apc == 0) & (m.wnt == "high"))]:
    obs, pp = perm(m, g1, g0)
    eff, pg, phi = glm(m, g1, g0)
    per = {s: round(m[g1 & (m.study_acc == s)].logBA.mean() - m[g0 & (m.study_acc == s)].logBA.mean(), 2)
           for s in ["SRP181198", "SRP181859"]}
    print(f"   {lab:22s} mean diff {obs:+.2f}  within-study permutation p={pp:.4f} | quasi-binomial GLM "
          f"{eff:+.2f}, p={pg:.4f} (overdispersion {phi:.1f}) | per study {per}")

# ---------------------------------------------------------------- c. like-for-like purified vs organoid
e = o[(o.study_acc == "ERP016816") & (o.AB >= 10)].copy()
al = e.sample_attributes.str.lower()
e["kind"] = np.where(al.str.contains("biosource type;;organoid"), "organoid", "purified")
e["alias"] = al.str.extract(r"alias;;e-mtab-5015:([^|]*)")[0]
# use the depositor's developmental-stage field (an earlier alias-based rule misclassified samples)
e["fetal"] = al.str.extract(r"developmental stage;;([^|]*)")[0].eq("fetal stage")
e["seg"] = np.where(e.alias.str.contains("ti|px|prox"), "small int / proximal", "colon / distal")
print("\nc. ERP016816 purified vs organoid")
print(e.groupby(["fetal", "kind", "seg"]).agg(n=("B_share", "size"), B_share=("B_share", "median")).round(3).to_string())
p = e[~e.fetal]
for seg in [None, "colon / distal", "small int / proximal"]:
    q = p if seg is None else p[p.seg == seg]
    x, y = q[q.kind == "purified"].logBA, q[q.kind == "organoid"].logBA
    if len(x) >= 3 and len(y) >= 3:
        print(f"   paediatric only {seg or 'all segments'}: purified n={len(x)} vs organoid n={len(y)}, "
              f"median B share {q[q.kind=='purified'].B_share.median():.3f} vs {q[q.kind=='organoid'].B_share.median():.3f}, "
              f"MWU p={stats.mannwhitneyu(x, y).pvalue:.3g}")
