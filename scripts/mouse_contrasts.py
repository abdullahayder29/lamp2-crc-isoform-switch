"""Mouse replication of 'Apc loss / WNT activation raises the Lamp2b share'.
Every Apc-loss-vs-Apc-intact (or WNT-on-vs-off) contrast available in the retrieved studies is
reported, including ones that do not support the hypothesis. Samples need >=10 A+B junction reads.
Test: Mann-Whitney on log2(B/A) per sample + quasi-binomial GLM on read counts.

Usage: python -I scripts/mouse_contrasts.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
D = pd.read_csv(ROOT / "results/verification/mouse_lamp2_junctions.tsv", sep="\t", index_col=0, dtype=str)
for c in ["A", "B", "AB", "B_share", "logBA"]:
    D[c] = D[c].astype(float)
D = D[D.AB >= 10]
a = D.sample_attributes.fillna("").str.lower()


def has(s):
    return a.str.contains(s, regex=False)


def qb(x1, x0):
    d = pd.concat([x1.assign(g=1.0), x0.assign(g=0.0)])
    X = np.column_stack([np.ones(len(d)), d.g.values])
    y, n = d.B.values, d.AB.values
    b = np.zeros(2)
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ b))
        b = b + np.linalg.solve(X.T @ (X * (n * p * (1 - p))[:, None]), X.T @ (y - n * p))
    p = 1 / (1 + np.exp(-X @ b))
    phi = max(1.0, np.sum((y - n * p) ** 2 / (n * p * (1 - p))) / (len(y) - 2))
    se = np.sqrt(np.linalg.inv(X.T @ (X * (n * p * (1 - p))[:, None]))[1, 1] * phi)
    return b[1] / np.log(2), 2 * stats.t.sf(abs(b[1] / se), len(y) - 2)


S = D.study
C = [
    ("SRP044220", "ApcMin adenoma vs ApcMin crypts (in vivo, SI)",
     (S == "SRP044220") & has("apc min small intestinal adenoma"), (S == "SRP044220") & has("apc min small intestinal crypts")),
    ("SRP044220", "ApcMin;Rad21 adenoma vs crypts (in vivo, SI)",
     (S == "SRP044220") & has("double mutant small intestinal adenomas"), (S == "SRP044220") & has("double mutant small intestinal crypts")),
    ("ERP113260", "Villin-CreER Apc fl/fl vs wild type (in vivo, SI)",
     (S == "ERP113260") & has("genotype;;villincreer apcfl/fl|"), (S == "ERP113260") & has("genotype;;wild type")),
    ("ERP113260", "Apc fl/fl + Bcl9/9l KO vs Apc fl/fl (blocks WNT output)",
     (S == "ERP113260") & has("apcfl/fl bcl9fl/fl"), (S == "ERP113260") & has("genotype;;villincreer apcfl/fl|")),
    ("ERP113260", "Ctnnb1 ex3 (stable beta-catenin) vs wild type",
     (S == "ERP113260") & has("genotype;;villincreer ctnnb1ex3/ex3|"), (S == "ERP113260") & has("genotype;;wild type")),
    ("SRP105299", "Apc del/del organoids (EN) vs WT organoids (ENR)",
     (S == "SRP105299") & has("apc delta/delta"), (S == "SRP105299") & has("(wt)")),
    ("SRP187419", "Apc-mutant/shApc organoids vs WT, both in E medium (no R-spondin)",
     (S == "SRP187419") & has("growth_media;;e|") & (has("mutation;;apc") | has("mutation;;shapc")),
     (S == "SRP187419") & has("growth_media;;e|") & has("mutation;;wt")),
    ("SRP187419", "Ctnnb1 S33F organoids vs WT, E medium",
     (S == "SRP187419") & has("growth_media;;e|") & has("mutation;;ctnnb1"),
     (S == "SRP187419") & has("growth_media;;e|") & has("mutation;;wt")),
    ("SRP187419", "WT organoids: ENR (WNT agonist R-spondin) vs E",
     (S == "SRP187419") & has("growth_media;;enr") & has("mutation;;wt"),
     (S == "SRP187419") & has("growth_media;;e|") & has("mutation;;wt")),
    ("SRP226828", "ApcMin/Min vs WT organoids (untreated)",
     (S == "SRP226828") & has("apc min/min") & has("untreated"), (S == "SRP226828") & has("wild type") & has("untreated")),
    ("SRP056447", "shApc ON vs Apc restored (OFF), colon polyps",
     (S == "SRP056447") & has("dox treatment;;on") & has("shapc"), (S == "SRP056447") & has("dox treatment;;off") & has("shapc")),
]
rows = []
for st, lab, g1, g0 in C:
    x1, x0 = D[g1], D[g0]
    if len(x1) < 2 or len(x0) < 2:
        print("skip (too few samples):", lab, len(x1), len(x0))
        continue
    eff, pq = qb(x1, x0)
    pm = stats.mannwhitneyu(x1.logBA, x0.logBA).pvalue
    rows.append(dict(study=st, contrast=lab, n1=len(x1), n0=len(x0), B_share_1=x1.B_share.median(),
                     B_share_0=x0.B_share.median(), log2_odds=eff, p_quasibinomial=pq, p_mwu=pm))
R = pd.DataFrame(rows)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 70)
print(R.round(3).to_string(index=False))
R.to_csv(ROOT / "results/verification/mouse_contrasts.tsv", sep="\t", index=False)
