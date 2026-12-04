"""What tracks the LAMP2B-over-LAMP2A shift (alternative last exon: LAMP2B = proximal
terminal exon/polyA site, LAMP2A = distal)?

Ratio = log2 LAMP2B TPM - log2 LAMP2A TPM (Xena Toil isoforms).
 1. Hypothesis-driven programme scores (mean z): proliferation, stemness, differentiation,
    WNT targets, MYC targets, hypoxia, 3'-end processing / APA factors (individually)
    -> partial Spearman with the ratio within (a) TCGA tumours, (b) normal colon,
       adjusting for epithelial / immune / stromal content (EPCAM, PTPRC, COL1A1)
 2. Paired tumour-normal: does the change in ratio track the change in each programme?
 3. Unbiased genome-wide screen in tumours (partial Spearman, BH FDR); top genes and how
    curated RNA-processing factors rank.

Usage: python -I scripts/lamp2_switch_drivers.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
X = ROOT / "data/raw/xena"
OUT = ROOT / "results/lamp2a/drivers"
OUT.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 220)

SETS = {
    "proliferation": ["MKI67", "TOP2A", "CCNB1", "BUB1", "CDK1", "MCM2", "PCNA", "E2F1", "AURKA", "CENPF", "TYMS", "MYBL2"],
    "stemness": ["LGR5", "OLFM4", "ASCL2", "SOX9", "SMOC2", "EPHB2", "PROM1"],
    "differentiation": ["KRT20", "CA1", "CA2", "SLC26A3", "CEACAM7", "AQP8", "GUCA2A", "GUCA2B", "MS4A12", "CLCA4"],
    "WNT_targets": ["AXIN2", "NKD1", "LGR5", "RNF43", "ZNRF3", "NOTUM", "APCDD1", "SP5"],
    "MYC_targets": ["NPM1", "NCL", "NOP56", "NOP16", "CDK4", "ODC1", "LDHA", "SRM", "PA2G4", "MYC"],
    "hypoxia": ["VEGFA", "SLC2A1", "PGK1", "CA9", "BNIP3", "ADM", "NDRG1", "P4HA1", "ANKRD37"],
}
APA = ["CSTF2", "CSTF2T", "CSTF1", "CSTF3", "CPSF1", "CPSF2", "CPSF3", "CPSF4", "CPSF6", "CPSF7",
       "NUDT21", "FIP1L1", "WDR33", "SYMPK", "PCF11", "CLP1", "PABPN1", "CDK12", "SNRNP70",
       "SNRPA", "ELAVL1", "PAPOLA", "RBBP6"]
SPLICE = ["SRSF1", "SRSF2", "SRSF3", "SRSF5", "SRSF6", "SRSF7", "SRSF10", "HNRNPA1", "HNRNPA2B1",
          "HNRNPC", "HNRNPH1", "HNRNPK", "HNRNPL", "HNRNPU", "PTBP1", "PTBP2", "RBFOX2", "QKI",
          "ESRP1", "ESRP2", "MBNL1", "MBNL2", "CELF1", "TRA2B", "U2AF1", "U2AF2", "SF3B1", "SF1",
          "KHDRBS1", "RBM4", "RBM10", "RBM47", "CELF2", "NOVA1", "TIA1", "TIAL1"]

iso = pd.read_csv(X / "lamp2_isoforms_tpm.tsv", sep="\t", index_col=0)
G = pd.read_csv(X / "crc_gene_tpm.tsv.gz", sep="\t", index_col=0)
ph = pd.read_csv(X / "phenotype.tsv.gz", sep="\t", encoding="latin-1").set_index("sample")
S = G.columns
ratio = (iso.LAMP2B - iso.LAMP2A).reindex(S)
grp = ph.reindex(S).apply(lambda r: "tumour" if r["_sample_type"] == "Primary Tumor" else
                          ("tcga_normal" if r["_sample_type"] == "Solid Tissue Normal" else "gtex_normal"), axis=1)
expr = G[(G > 1).mean(1) > 0.2]  # log2(TPM+0.001) scale; keep genes expressed in >20% samples
print("genes kept:", len(expr), "| samples:", grp.value_counts().to_dict())


def zrows(M):
    return M.sub(M.mean(1), axis=0).div(M.std(1), axis=0)


def resid(y, C):
    X_ = np.column_stack([np.ones(len(y))] + list(C))
    b, *_ = np.linalg.lstsq(X_, y, rcond=None)
    return y - X_ @ b


def pspear(a, b, C):
    ra = resid(stats.rankdata(a), [stats.rankdata(c) for c in C])
    rb = resid(stats.rankdata(b), [stats.rankdata(c) for c in C])
    return stats.pearsonr(ra, rb)


rows = []
for label, mask in [("tumours", grp == "tumour"), ("normal colon (TCGA+GTEx)", grp != "tumour")]:
    Z = zrows(expr.loc[:, mask])
    C = [expr.loc[g, mask].values for g in ["EPCAM", "PTPRC", "COL1A1"]]
    r_ = ratio[mask].values
    feats = {k: Z.loc[[g for g in v if g in Z.index]].mean().values for k, v in SETS.items()}
    feats.update({g: Z.loc[g].values for g in APA if g in Z.index})
    for name, v in feats.items():
        rho, p = pspear(r_, v, C)
        rows.append(dict(context=label, feature=name, kind="programme" if name in SETS else "APA factor",
                         rho=round(rho, 3), p=p))
H = pd.DataFrame(rows)
H.to_csv(OUT / "hypothesis_correlations.tsv", sep="\t", index=False)
print("\n=== Partial Spearman with LAMP2 B/A ratio (adjusted for EPCAM, PTPRC, COL1A1) ===")
print(H.pivot_table(index=["kind", "feature"], columns="context", values="rho").round(3).to_string())
print("(p-values in hypothesis_correlations.tsv)")
sigH = H[(H.p < 0.001)].sort_values("rho")
print("\nRows with p<0.001:")
print(sigH.to_string(index=False))

# ------------------------------------------------------------------ paired T-N
pat = pd.Series(S.str[:12], index=S)
T = [s for s in S if grp[s] == "tumour"]
N = [s for s in S if grp[s] == "tcga_normal"]
tp = {pat[s]: s for s in T}
pairs = [(tp[pat[n]], n) for n in N if pat[n] in tp]
print(f"\n=== Paired tumour-normal ({len(pairs)} pairs): change in ratio vs change in programme ===")
Zall = zrows(expr)
dratio = np.array([ratio[t] - ratio[n] for t, n in pairs])
prow = []
for name, genes in list(SETS.items()) + [(g, [g]) for g in APA]:
    gg = [g for g in genes if g in Zall.index]
    if not gg:
        continue
    sc = Zall.loc[gg].mean()
    dv = np.array([sc[t] - sc[n] for t, n in pairs])
    rho, p = stats.spearmanr(dratio, dv)
    prow.append(dict(feature=name, median_change_T_minus_N=round(np.median(dv), 2), rho_with_ratio_change=round(rho, 3), p=p))
Pp = pd.DataFrame(prow).sort_values("p")
Pp.to_csv(OUT / "paired_change_correlations.tsv", sep="\t", index=False)
print(Pp.head(15).to_string(index=False))

# ------------------------------------------------------------------ genome-wide screen in tumours
m = grp == "tumour"
E = expr.loc[:, m]
C = [stats.rankdata(expr.loc[g, m].values) for g in ["EPCAM", "PTPRC", "COL1A1"]]
ry = resid(stats.rankdata(ratio[m].values), C)
ry = (ry - ry.mean()) / ry.std()
R = np.apply_along_axis(stats.rankdata, 1, E.values)
Xc = np.column_stack([np.ones(m.sum())] + C)
beta, *_ = np.linalg.lstsq(Xc, R.T, rcond=None)
Rr = R.T - Xc @ beta
Rr = (Rr - Rr.mean(0)) / Rr.std(0)
rho = (Rr * ry[:, None]).mean(0)
n = m.sum()
t = rho * np.sqrt((n - 5) / np.maximum(1 - rho ** 2, 1e-12))
p = 2 * stats.t.sf(np.abs(t), n - 5)
gw = pd.DataFrame({"gene": E.index, "rho": rho, "p": p}).dropna()
gw = gw[~gw.gene.isin(["LAMP2"])]
o = np.argsort(gw.p.values)
q = np.empty(len(gw))
q[o] = np.minimum.accumulate((gw.p.values[o] * len(gw) / np.arange(1, len(gw) + 1))[::-1])[::-1]
gw["q"] = np.minimum(q, 1)
gw = gw.sort_values("rho")
gw.to_csv(OUT / "genomewide_tumour_correlations.tsv.gz", sep="\t", index=False)
print(f"\n=== Genome-wide (tumours, n={n}): genes with q<0.05: {(gw.q < 0.05).sum()} of {len(gw)}")
print("Most NEGATIVE (higher -> more LAMP2A):")
print(gw.head(20).round(4).to_string(index=False))
print("Most POSITIVE (higher -> more LAMP2B):")
print(gw.tail(20).iloc[::-1].round(4).to_string(index=False))
gw["pct_rank"] = gw.rho.rank(pct=True)
print("\nRNA-processing factors in the genome-wide ranking (pct_rank 1 = most LAMP2B-associated):")
print(gw[gw.gene.isin(APA + SPLICE)].sort_values("rho").round(4).to_string(index=False))
