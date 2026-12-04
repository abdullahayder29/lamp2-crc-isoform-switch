"""Is the LAMP2B-over-LAMP2A shift specific to colorectal cancer? Paired tumour vs adjacent
normal across TCGA cancer types (UCSC Xena Toil isoform TPM). Cancer types with >=10 pairs.

Usage: python -I scripts/lamp2_pancancer.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
X = ROOT / "data/raw/xena"
iso = pd.read_csv(X / "lamp2_isoforms_tpm.tsv", sep="\t", index_col=0)
ph = pd.read_csv(X / "phenotype.tsv.gz", sep="\t", encoding="latin-1").set_index("sample")
d = iso.join(ph, how="inner")
d = d[d._study == "TCGA"]
d["B_minus_A"] = d.LAMP2B - d.LAMP2A
d["patient"] = d.index.str[:12]
d["type"] = d["_sample_type"].map({"Primary Tumor": "T", "Solid Tissue Normal": "N"})
d = d.dropna(subset=["type"])

rows = []
for dis, g in d.groupby("primary disease or tissue"):
    if g.type.nunique() < 2:
        continue
    w = g.groupby(["patient", "type"])[["LAMP2A", "LAMP2B", "B_minus_A"]].mean().unstack("type").dropna()
    if len(w) < 10:
        continue
    r = {"cancer": dis, "pairs": len(w)}
    for f in ["LAMP2A", "LAMP2B", "B_minus_A"]:
        diff = w[(f, "T")] - w[(f, "N")]
        r[f"{f}_median_diff"] = round(diff.median(), 2)
        r[f"{f}_p"] = stats.wilcoxon(diff).pvalue
    rows.append(r)
R = pd.DataFrame(rows).sort_values("B_minus_A_median_diff", ascending=False)
o = np.argsort(R.B_minus_A_p.values)
q = np.empty(len(R))
q[o] = np.minimum.accumulate((R.B_minus_A_p.values[o] * len(R) / np.arange(1, len(R) + 1))[::-1])[::-1]
R["B_minus_A_q"] = np.minimum(q, 1)
out = ROOT / "results/lamp2a/validation/pancancer_paired.tsv"
R.to_csv(out, sep="\t", index=False)
pd.set_option("display.width", 250)
print(R.round(4).to_string(index=False))
sig = R[R.B_minus_A_q < 0.05]
print(f"\nShift toward LAMP2B (q<0.05): {int((sig.B_minus_A_median_diff > 0).sum())} cancer types; "
      f"toward LAMP2A: {int((sig.B_minus_A_median_diff < 0).sum())}; of {len(R)} tested")
