"""Drivers of the LAMP2B shift, re-tested on the junction-based ratio (log2 B/A exon8 junction
reads, immune to pre-mRNA), plus tissue-composition checks.

 1. Which normal tissues use LAMP2B? (GTEx, all tissues, junction B share)
 2. Paired tumour-normal: does the change in log2(B/A) survive adjustment for changes in
    epithelial (EPCAM), stromal (COL1A1), smooth-muscle (DES, ACTG2) and immune (PTPRC) content?
 3. Within tumours: programme scores and RNA-processing factors vs junction ratio
    (partial Spearman adjusted for composition), and a genome-wide screen compared with the
    RSEM-based screen (does the long-gene / pre-mRNA axis disappear?).
Requires scripts/lamp2_junctions.py and scripts/fetch_xena_crc_genes.py outputs.

Usage: python -I scripts/lamp2_jx_drivers.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
J = ROOT / "results/lamp2a/junctions"
X = ROOT / "data/raw/xena"
OUT = ROOT / "results/lamp2a/drivers"
pd.set_option("display.width", 220)
COMP = ["EPCAM", "COL1A1", "DES", "ACTG2", "PTPRC"]
SETS = {
    "proliferation": ["MKI67", "TOP2A", "CCNB1", "BUB1", "CDK1", "MCM2", "PCNA", "E2F1", "AURKA", "CENPF", "TYMS", "MYBL2"],
    "stemness": ["LGR5", "OLFM4", "ASCL2", "SOX9", "SMOC2", "EPHB2", "PROM1"],
    "differentiation": ["KRT20", "CA1", "CA2", "SLC26A3", "CEACAM7", "AQP8", "GUCA2A", "GUCA2B", "MS4A12", "CLCA4"],
    "WNT_targets": ["AXIN2", "NKD1", "LGR5", "RNF43", "ZNRF3", "NOTUM", "APCDD1", "SP5"],
    "MYC_targets": ["NPM1", "NCL", "NOP56", "NOP16", "CDK4", "ODC1", "LDHA", "SRM", "PA2G4", "MYC"],
    "hypoxia": ["VEGFA", "SLC2A1", "PGK1", "CA9", "BNIP3", "ADM", "NDRG1", "P4HA1", "ANKRD37"],
}
FACTORS = ["CSTF2", "CSTF2T", "CSTF1", "CSTF3", "CPSF1", "CPSF2", "CPSF3", "CPSF4", "CPSF6", "CPSF7",
           "NUDT21", "FIP1L1", "WDR33", "SYMPK", "PCF11", "CLP1", "PABPN1", "CDK12", "SNRNP70",
           "ELAVL1", "RBBP6", "HNRNPU", "SF3B1", "KHDRBS1", "HNRNPA2B1", "HNRNPA1", "RBM47", "ESRP2",
           "SRSF2", "SRSF10", "MBNL2", "CELF1", "PTBP1", "RBFOX2", "QKI"]


def resid(y, C):
    X_ = np.column_stack([np.ones(len(y))] + list(C))
    b, *_ = np.linalg.lstsq(X_, y, rcond=None)
    return y - X_ @ b


def pspear(a, b, C):
    ra = resid(stats.rankdata(a), [stats.rankdata(c) for c in C])
    rb = resid(stats.rankdata(b), [stats.rankdata(c) for c in C])
    return stats.pearsonr(ra, rb)


# ------------------------------------------------------------------ 1. GTEx tissues
gx = pd.read_csv(J / "gtex_all_lamp2_junctions.tsv.gz", sep="\t", index_col=0)
gx = gx[gx.AB >= 10]
tis = (gx.groupby("tissue").agg(n=("AB", "size"), B_share=("B_share_jx", "median"))
       .query("n >= 20").sort_values("B_share", ascending=False))
tis.to_csv(OUT / "gtex_tissue_B_share.tsv", sep="\t")
print("=== GTEx: median LAMP2B junction share by tissue (top 12 / bottom 8) ===")
print(pd.concat([tis.head(12), tis.tail(8)]).round(3).to_string())

# ------------------------------------------------------------------ data join
jt = pd.read_csv(J / "tcga_crc_lamp2_junctions.tsv", sep="\t", index_col=0)
jt = jt[jt.AB >= 10].copy()
jt["xena_id"] = jt.barcode.astype(str).str[:15]
jt = jt.drop_duplicates("xena_id").set_index("xena_id")
G = pd.read_csv(X / "crc_gene_tpm.tsv.gz", sep="\t", index_col=0)
common = [s for s in G.columns if s in jt.index]
G = G[common]
jt = jt.loc[common]
expr = G[(G > 1).mean(1) > 0.2]
Z = expr.sub(expr.mean(1), axis=0).div(expr.std(1), axis=0)
print(f"\nTCGA CRC samples with junction ratio + expression: {len(common)}")

# ------------------------------------------------------------------ 2. paired, composition-adjusted
jt["patient"] = jt.index.str[:12]
T = jt[jt.group == "TCGA tumour"]
N = jt[jt.group == "TCGA adjacent normal"]
pairs = [(T.index[T.patient == p][0], n) for n, p in N.patient.items() if p in set(T.patient)]
dy = np.array([jt.logBA_jx[t] - jt.logBA_jx[n] for t, n in pairs])
dC = np.column_stack([[expr.loc[g, t] - expr.loc[g, n] for t, n in pairs] for g in COMP])
Xd = np.column_stack([np.ones(len(dy)), dC])
b, *_ = np.linalg.lstsq(Xd, dy, rcond=None)
res = dy - Xd @ b
se = np.sqrt(np.diag(res @ res / (len(dy) - Xd.shape[1]) * np.linalg.inv(Xd.T @ Xd)))
print(f"\n=== Paired tumour-normal ({len(pairs)} pairs) ===")
print(f"unadjusted median change in log2(B/A): {np.median(dy):+.3f}")
print(f"intercept after adjusting for change in {COMP} (= shift not explained by composition): "
      f"{b[0]:+.3f} (SE {se[0]:.3f}, t={b[0]/se[0]:.2f}, p={2*stats.t.sf(abs(b[0]/se[0]), len(dy)-Xd.shape[1]):.2e})")
for g, bb, s in zip(COMP, b[1:], se[1:]):
    print(f"   {g:7s} coef {bb:+.3f} (t={bb/s:.2f})")

# ------------------------------------------------------------------ 3. within tumours
m = jt.group == "TCGA tumour"
C = [expr.loc[g, m.values].values for g in COMP]
y = jt.logBA_jx[m].values
rows = []
feats = {k: Z.loc[[g for g in v if g in Z.index], m.values].mean().values for k, v in SETS.items()}
feats.update({g: Z.loc[g, m.values].values for g in FACTORS if g in Z.index})
for k, v in feats.items():
    r, p = pspear(y, v, C)
    rows.append(dict(feature=k, kind="programme" if k in SETS else "RNA-processing factor", rho=round(r, 3), p=p))
H = pd.DataFrame(rows).sort_values("p")
H.to_csv(OUT / "jx_hypothesis_correlations_tumours.tsv", sep="\t", index=False)
print(f"\n=== Tumours (n={m.sum()}): junction log2(B/A) vs programmes/factors, composition-adjusted ===")
print(H.round(4).to_string(index=False))

# genome-wide on junction ratio, compare to RSEM-based screen
E = expr.loc[:, m.values]
Cr = [stats.rankdata(c) for c in C]
ry = resid(stats.rankdata(y), Cr)
ry = (ry - ry.mean()) / ry.std()
R = np.apply_along_axis(stats.rankdata, 1, E.values)
Xc = np.column_stack([np.ones(len(y))] + Cr)
beta, *_ = np.linalg.lstsq(Xc, R.T, rcond=None)
Rr = R.T - Xc @ beta
Rr = (Rr - Rr.mean(0)) / Rr.std(0)
rho = (Rr * ry[:, None]).mean(0)
n = len(y)
p = 2 * stats.t.sf(np.abs(rho * np.sqrt((n - 7) / np.maximum(1 - rho ** 2, 1e-12))), n - 7)
gw = pd.DataFrame({"gene": E.index, "rho_jx": rho, "p": p}).dropna()
gw = gw[gw.gene != "LAMP2"]
o = np.argsort(gw.p.values)
q = np.empty(len(gw))
q[o] = np.minimum.accumulate((gw.p.values[o] * len(gw) / np.arange(1, len(gw) + 1))[::-1])[::-1]
gw["q"] = np.minimum(q, 1)
old = pd.read_csv(OUT / "genomewide_tumour_correlations.tsv.gz", sep="\t").set_index("gene").rho
gw["rho_rsem"] = gw.gene.map(old)
gw.sort_values("rho_jx").to_csv(OUT / "genomewide_tumour_correlations_junction.tsv.gz", sep="\t", index=False)
print(f"\n=== Genome-wide on junction ratio: genes q<0.05 = {(gw.q < 0.05).sum()} of {len(gw)} "
      f"(RSEM-based screen had 3856)")
print(f"Agreement of gene correlations, junction vs RSEM screen: Spearman "
      f"{stats.spearmanr(gw.rho_jx, gw.rho_rsem, nan_policy='omit')[0]:.3f}")
gs = gw.sort_values("rho_jx")
print("Top LAMP2A-associated:", ", ".join(f"{g}({r:.2f})" for g, r in gs.head(15)[["gene", "rho_jx"]].values))
print("Top LAMP2B-associated:", ", ".join(f"{g}({r:.2f})" for g, r in gs.tail(15)[::-1][["gene", "rho_jx"]].values))

# lncRNA / long-gene axis check: fraction of RP11-/AC/AP lncRNA names among top 200 positive
def lnc(s):
    return s.str.match(r"^(RP\d+-|AC\d|AP\d|AL\d|LINC|CTD-|CTC-|CTA-)").mean()
print(f"lncRNA-like names among top-200 LAMP2B-associated genes: junction {lnc(gs.tail(200).gene):.2f} vs "
      f"RSEM {lnc(old.sort_values().tail(200).index.to_series()):.2f}")
