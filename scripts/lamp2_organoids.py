"""Pure-epithelium test of the LAMP2B shift: LAMP2 exon8->9A/9B junction reads in public
colon organoid RNA-seq (Snaptron srav3h = recount3 human SRA).

 1. SRP111061  tumour vs normal organoids from the same 6 CRC patients (vehicle / calcitriol)
 2. SRP181859 + SRP181198  normal colon organoids at no/low/high WNT, wild-type vs APC-mutant
 3. ERP016816  freshly purified intestinal epithelium vs organoids (culture effect)
 4. SRP115575  normal vs ulcerative-colitis organoids (extra normal reference)

Usage: python -I scripts/lamp2_organoids.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/lamp2a/organoids"
OUT.mkdir(parents=True, exist_ok=True)
SNAP = "https://snaptron.cs.jhu.edu/srav3h/snaptron"
DONOR_END = 120441729
JX = {120439294: "B", 120431463: "A", 120428627: "C"}
pd.set_option("display.width", 220)
pd.set_option("display.max_colwidth", 70)
pd.set_option("display.max_rows", 200)

# ---------------------------------------------------------------- junction counts
r = requests.get(SNAP, params={"regions": "chrX:120426000-120442000", "rfilter": "strand:-"}, timeout=900)
r.raise_for_status()
lines = r.text.split("\n")
hdr = lines[0].split("\t")
iS, iE, iSm = hdr.index("start"), hdr.index("end"), hdr.index("samples")
counts = {}
for ln in lines[1:]:
    f = ln.split("\t")
    if len(f) <= iSm or not f[iE].isdigit():
        continue
    if int(f[iE]) != DONOR_END or int(f[iS]) not in JX:
        continue
    iso = JX[int(f[iS])]
    for tok in f[iSm].strip(",").split(","):
        if ":" in tok:
            sid, c = tok.split(":")
            counts.setdefault(sid, {}).setdefault(iso, 0)
            counts[sid][iso] += int(c)
J = pd.DataFrame(counts).T.fillna(0)
for k in "ABC":
    if k not in J:
        J[k] = 0
J.index.name = "rail_id"
print("srav3h samples with any LAMP2 exon8 junction:", len(J))

meta = pd.read_csv(ROOT / "data/raw/snaptron/srav3h_colon_organoid_samples.tsv.gz", sep="\t", dtype=str)
meta = meta.set_index("rail_id")
D = meta.join(J, how="left").fillna({"A": 0, "B": 0, "C": 0})
D["AB"] = D.A + D.B
D["B_share"] = D.B / D.AB.replace(0, np.nan)
D["logBA"] = np.log2((D.B + 0.5) / (D.A + 0.5))
attr = D.sample_attributes.fillna("").str.lower()


def get(key):
    return attr.str.extract(rf"{key};;([^|]*)")[0]


D.to_csv(OUT / "organoid_lamp2_junctions.tsv", sep="\t")
rows = []

# ---------------------------------------------------------------- 1. paired tumour vs normal organoids
d = D[D.study_acc == "SRP111061"].copy()
d["patient"] = d.sample_title.str.extract(r"P\s*(\d+)")[0]
d["tissue"] = np.where(get("tissue")[d.index].str.contains("tumor"), "tumour", "normal")
d["treatment"] = get("treatment")[d.index]
print("\n=== 1. SRP111061: paired tumour vs normal colon organoids ===")
print(d[["patient", "tissue", "treatment", "A", "B", "AB", "B_share", "logBA"]].sort_values(["treatment", "patient", "tissue"]).round(3).to_string())
for tr in sorted(d.treatment.dropna().unique()):
    w = d[(d.treatment == tr) & (d.AB >= 10)].pivot_table(index="patient", columns="tissue", values="logBA").dropna()
    diff = w.tumour - w.normal
    p = stats.wilcoxon(diff).pvalue if len(diff) >= 5 else np.nan
    tt = stats.ttest_1samp(diff, 0).pvalue if len(diff) >= 3 else np.nan
    print(f"  {tr}: pairs={len(w)}  normal B share median={d[(d.treatment==tr)&(d.tissue=='normal')].B_share.median():.3f}  "
          f"tumour={d[(d.treatment==tr)&(d.tissue=='tumour')].B_share.median():.3f}  "
          f"median log2(B/A) T-N={diff.median():+.2f}  up {int((diff>0).sum())}/{len(diff)}  Wilcoxon p={p:.3f}  t-test p={tt:.3f}")
    rows.append(dict(test=f"SRP111061 tumour-normal organoids ({tr})", n=len(w), median_diff=diff.median(),
                     frac_up=(diff > 0).mean(), p_wilcoxon=p, p_ttest=tt))
# both treatments: average per patient & tissue
w = d[d.AB >= 10].groupby(["patient", "tissue"]).logBA.mean().unstack().dropna()
diff = w.tumour - w.normal
print(f"  averaged over treatment: pairs={len(w)}  median T-N={diff.median():+.2f}  up {int((diff>0).sum())}/{len(diff)}  "
      f"t-test p={stats.ttest_1samp(diff, 0).pvalue:.3f}")
rows.append(dict(test="SRP111061 tumour-normal organoids (avg treatments)", n=len(w), median_diff=diff.median(),
                 frac_up=(diff > 0).mean(), p_wilcoxon=stats.wilcoxon(diff).pvalue, p_ttest=stats.ttest_1samp(diff, 0).pvalue))

# ---------------------------------------------------------------- 2. WNT / APC in normal colon organoids
d = D[D.study_acc.isin(["SRP181859", "SRP181198"])].copy()
d["wnt"] = get("wnt in medium")[d.index]
d["apc"] = np.where(get("mutation status")[d.index].str.contains("apc"), "APC-mutant", "wild-type")
print("\n=== 2. Normal colon organoids: WNT dose and APC mutation (Michels et al.) ===")
g = d[d.AB >= 10].groupby(["study_acc", "apc", "wnt"]).agg(n=("AB", "size"), reads=("AB", "median"),
                                                           B_share=("B_share", "median"), logBA=("logBA", "median"))
print(g.round(3).to_string())
dd = d[d.AB >= 10]
for lab, a, b in [("WT: high vs no WNT", dd[(dd.apc == "wild-type") & (dd.wnt == "high")], dd[(dd.apc == "wild-type") & (dd.wnt == "no")]),
                  ("no WNT: APC-mutant vs WT", dd[(dd.apc == "APC-mutant") & (dd.wnt == "no")], dd[(dd.apc == "wild-type") & (dd.wnt == "no")]),
                  ("high WNT: APC-mutant vs WT", dd[(dd.apc == "APC-mutant") & (dd.wnt == "high")], dd[(dd.apc == "wild-type") & (dd.wnt == "high")])]:
    # adjust for study (batch): centre on study means of the pooled pair of groups
    both = pd.concat([a.assign(g=1), b.assign(g=0)])
    both["y"] = both.logBA - both.groupby("study_acc").logBA.transform("mean")
    diff = a.logBA.median() - b.logBA.median()
    p = stats.mannwhitneyu(both.y[both.g == 1], both.y[both.g == 0]).pvalue
    print(f"  {lab}: n={len(a)} vs {len(b)}  median log2(B/A) diff={diff:+.2f}  MWU p (study-centred)={p:.3g}")
    rows.append(dict(test=lab, n=f"{len(a)} vs {len(b)}", median_diff=diff, p_mwu=p))

# ---------------------------------------------------------------- 3. purified epithelium vs organoids
d = D[D.study_acc == "ERP016816"].copy()
d["kind"] = get("biosource type")[d.index]
alias = get("alias")[d.index].fillna("")
d["alias"] = alias
print("\n=== 3. ERP016816: freshly purified intestinal epithelium vs organoids ===")
print(d[d.AB >= 10][["alias", "kind", "A", "B", "B_share", "logBA"]].sort_values(["kind", "alias"]).round(3).to_string())
g = d[d.AB >= 10].groupby("kind").agg(n=("AB", "size"), B_share=("B_share", "median"), logBA=("logBA", "median"))
print(g.round(3).to_string())
k = d[d.AB >= 10]
if k.kind.nunique() == 2:
    a, b = [k[k.kind == x].logBA for x in sorted(k.kind.unique())]
    print(f"  MWU p={stats.mannwhitneyu(a, b).pvalue:.3g}")

# ---------------------------------------------------------------- 4. other organoid references
print("\n=== 4. All colon/intestinal organoid studies: median LAMP2B junction share ===")
s = D[D.AB >= 10].groupby("study_acc").agg(n=("AB", "size"), reads=("AB", "median"), B_share=("B_share", "median"),
                                           title=("study_title", "first"))
print(s.sort_values("B_share").round(3).to_string())

# reference values from tissue (already computed)
ref = pd.read_csv(ROOT / "results/lamp2a/junctions/junction_summary.tsv", sep="\t", index_col=0)
print("\nReference (tissue, junction B share median):")
print(ref[["n", "median_B_share", "median_logBA"]].round(3).to_string())
pd.DataFrame(rows).to_csv(OUT / "organoid_tests.tsv", sep="\t", index=False)
