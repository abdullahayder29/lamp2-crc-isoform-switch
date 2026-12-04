"""Do APC-mutant TCGA colorectal tumours use more LAMP2B? (follow-up to the organoid result
that APC loss / WNT keeps LAMP2B high in pure epithelium)

Outcome: junction log2(B/A) (exon8->9B vs exon8->9A reads, Snaptron tcgav2).
Groups: APC truncating (nonsense/frameshift/splice) vs none; dose = number of truncating hits;
CTNNB1 exon-3 hotspot as an alternative WNT activator.
Confounders: MSI/hypermutation (APC-wild-type tumours are enriched for MSI/right-sided),
tumour site, composition (EPCAM, COL1A1, DES, ACTG2, PTPRC). Mediation check: WNT-target score.

Usage: python -I scripts/lamp2_apc.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/lamp2a/apc"
OUT.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 220)
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"}
COMP = ["EPCAM", "COL1A1", "DES", "ACTG2", "PTPRC"]
WNT = ["AXIN2", "NKD1", "LGR5", "RNF43", "ZNRF3", "NOTUM", "APCDD1", "SP5"]

# ---------------------------------------------------------------- mutations
m = pd.read_csv(ROOT / "data/raw/tcga_coadread_mutations.tsv", sep="\t", low_memory=False)
seq = sorted(m["sample"].unique())
apc_tr = m[(m.gene == "APC") & m.type.isin(TRUNC)].groupby("sample").size()
ctn = m[(m.gene == "CTNNB1") & m.protein_change.astype(str).str.match(r"^[DSGT](3[2-9]|4[0-5])")]["sample"].unique()
mut = pd.DataFrame(index=seq)
mut["APC_trunc_n"] = apc_tr.reindex(seq).fillna(0).astype(int)
mut["APC"] = np.where(mut.APC_trunc_n > 0, "APC-truncated", "APC-wt")
mut["CTNNB1_hot"] = mut.index.isin(ctn)

clin = pd.read_csv(ROOT / "data/raw/tcga_coadread_clinical.tsv", sep="\t").set_index("sampleId")
mut = mut.join(clin[["SUBTYPE", "MSI_SENSOR_SCORE", "TMB_NONSYNONYMOUS", "TUMOR_TISSUE_SITE", "CANCER_TYPE_ACRONYM"]])
mut["hyper"] = (mut.MSI_SENSOR_SCORE.astype(float) > 10) | mut.SUBTYPE.astype(str).str.contains("MSI|POLE")

# ---------------------------------------------------------------- junction ratio + expression
jt = pd.read_csv(ROOT / "results/lamp2a/junctions/tcga_crc_lamp2_junctions.tsv", sep="\t", index_col=0)
jt = jt[(jt.group == "TCGA tumour") & (jt.AB >= 10)].copy()
jt["sid"] = jt.barcode.astype(str).str[:15]
jt = jt.drop_duplicates("sid").set_index("sid")
G = pd.read_csv(ROOT / "data/raw/xena/crc_gene_tpm.tsv.gz", sep="\t", index_col=0)
d = mut.join(jt[["A", "B", "AB", "B_share_jx", "logBA_jx"]], how="inner")
d = d[d.index.isin(G.columns)]
for g in COMP:
    d[g] = G.loc[g, d.index].values
Z = G.loc[WNT, d.index]
d["WNT_score"] = Z.sub(Z.mean(1), axis=0).div(Z.std(1), axis=0).mean().values
icd = clin.ICD_O_3_SITE.reindex(d.index).astype(str)
d["side"] = np.where(icd.isin(["C18.0", "C18.2", "C18.3", "C18.4"]), "right",
                     np.where(icd.isin(["C18.5", "C18.6", "C18.7", "C19.9", "C20.9"]), "left", "unknown"))
d["right"] = d.side == "right"
print(f"Tumours with mutation calls + >=10 junction reads + expression: {len(d)}")
print(pd.crosstab(d.APC, d.hyper.map({True: "MSI/POLE", False: "MSS"})))


def summary(sub, label):
    a = sub[sub.APC == "APC-truncated"].logBA_jx
    b = sub[sub.APC == "APC-wt"].logBA_jx
    p = stats.mannwhitneyu(a, b).pvalue
    print(f"  {label:32s} APC-trunc n={len(a):3d} B share {sub[sub.APC=='APC-truncated'].B_share_jx.median():.3f} | "
          f"APC-wt n={len(b):3d} B share {sub[sub.APC=='APC-wt'].B_share_jx.median():.3f} | "
          f"median log2(B/A) diff {a.median()-b.median():+.2f}  MWU p={p:.2e}")
    return dict(subset=label, n_trunc=len(a), n_wt=len(b), diff=a.median() - b.median(), p=p)


print("\n=== Unadjusted ===")
rows = [summary(d, "all tumours"), summary(d[~d.hyper], "MSS only"), summary(d[d.hyper], "MSI/POLE only"),
        summary(d[~d.hyper & (d.side == "left")], "MSS, left-sided"), summary(d[~d.hyper & d.right], "MSS, right-sided")]

# dose: 0 / 1 / 2+ truncating hits, MSS
print("\n=== Dose (MSS tumours): number of APC truncating mutations ===")
s = d[~d.hyper].copy()
s["dose"] = s.APC_trunc_n.clip(upper=2)
print(s.groupby("dose").agg(n=("logBA_jx", "size"), B_share=("B_share_jx", "median"), logBA=("logBA_jx", "median"),
                             WNT_score=("WNT_score", "median")).round(3).to_string())
print(f"  Spearman dose vs log2(B/A): rho={stats.spearmanr(s.dose, s.logBA_jx)[0]:.3f} p={stats.spearmanr(s.dose, s.logBA_jx)[1]:.2e}")

# CTNNB1 hotspot within APC-wt
w = d[d.APC == "APC-wt"]
if w.CTNNB1_hot.sum() >= 3:
    print(f"\nAPC-wt tumours with CTNNB1 exon-3 hotspot: n={w.CTNNB1_hot.sum()}, median B share "
          f"{w[w.CTNNB1_hot].B_share_jx.median():.3f} vs {w[~w.CTNNB1_hot].B_share_jx.median():.3f} (no hotspot)")

# ---------------------------------------------------------------- adjusted OLS
def ols(df, cols, label):
    X = np.column_stack([np.ones(len(df))] + [df[c].astype(float).values for c in cols])
    y = df.logBA_jx.values
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    dof = len(y) - X.shape[1]
    se = np.sqrt(np.diag(r @ r / dof * np.linalg.inv(X.T @ X)))
    t = b[1] / se[1]
    p = 2 * stats.t.sf(abs(t), dof)
    print(f"  {label:55s} APC coef {b[1]:+.3f} (SE {se[1]:.3f}) p={p:.2e}")
    return dict(model=label, coef=b[1], se=se[1], p=p, n=len(y))


d["apc1"] = (d.APC == "APC-truncated").astype(float)
d["hyper1"] = d.hyper.astype(float)
d["right1"] = d.right.astype(float)
d["logTMB"] = np.log10(d.TMB_NONSYNONYMOUS.astype(float) + 0.1)
print("\n=== Linear models: log2(B/A) ~ APC-truncated + covariates ===")
k = d[d.side != "unknown"]
mods = [ols(d, ["apc1"], "APC only"),
        ols(d, ["apc1", "hyper1", "logTMB"], "+ MSI/POLE, TMB"),
        ols(k, ["apc1", "hyper1", "logTMB", "right1"], "+ MSI/POLE, TMB, side (known side)"),
        ols(k, ["apc1", "hyper1", "logTMB", "right1"] + COMP, "+ MSI/POLE, TMB, side, composition"),
        ols(k[~k.hyper], ["apc1", "right1"] + COMP, "MSS only: + side, composition"),
        ols(k, ["apc1", "hyper1", "logTMB", "right1"] + COMP + ["WNT_score"], "full + WNT-target score (mediation)")]
print("\nWNT-target score vs log2(B/A), within tumours: Spearman "
      f"{stats.spearmanr(d.WNT_score, d.logBA_jx)[0]:.3f} (p={stats.spearmanr(d.WNT_score, d.logBA_jx)[1]:.1e})")
print("\nWNT-target score, APC-truncated vs wt (sanity): "
      f"{d[d.apc1==1].WNT_score.median():+.2f} vs {d[d.apc1==0].WNT_score.median():+.2f}, "
      f"MWU p={stats.mannwhitneyu(d[d.apc1==1].WNT_score, d[d.apc1==0].WNT_score).pvalue:.1e}")

pd.DataFrame(rows).to_csv(OUT / "apc_group_tests.tsv", sep="\t", index=False)
pd.DataFrame(mods).to_csv(OUT / "apc_models.tsv", sep="\t", index=False)
d.to_csv(OUT / "apc_lamp2_samples.tsv", sep="\t")
