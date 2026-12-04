"""Option C: LAMP2A (the CMA receptor isoform) in colorectal cancer, isoform-resolved.

Data: UCSC Xena Toil (TCGA + GTEx, uniform RSEM), TCGA PanCancer clinical (cBioPortal).
 1. LAMP2A/B/C in GTEx normal colon, TCGA adjacent normal, TCGA tumour;
    paired tumour-vs-normal; LAMP2A share of total LAMP2 (isoform switching)
 2. Composition confound: correlation with epithelial (EPCAM) / immune (PTPRC) content
 3. Molecular subtype (CIN/MSI/GS/POLE) and stage
 4. Survival: Cox PH (OS, DSS, PFS) for LAMP2A vs gene-level LAMP2 vs LAMP2B,
    adjusted for age, stage, MSI and epithelial/immune content

Usage: python -I scripts/lamp2a_isoform_crc.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(sys.argv[1])
X = ROOT / "data/raw/xena"
OUT = ROOT / "results/lamp2a"
OUT.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 220)

iso = pd.read_csv(X / "lamp2_isoforms_tpm.tsv", sep="\t", index_col=0)
gen = pd.read_csv(X / "genes_tpm.tsv", sep="\t", index_col=0)
ph = pd.read_csv(X / "phenotype.tsv.gz", sep="\t", encoding="latin-1").set_index("sample")
lin = (2 ** iso - 0.001).clip(lower=0)  # back to TPM
df = iso.join(gen, how="inner").join(ph, how="inner")
df["LAMP2A_share"] = (lin.LAMP2A / lin.sum(1)).reindex(df.index)
df["LAMP2_iso_total"] = np.log2(lin.sum(1) + 0.001).reindex(df.index)

def grp(r):
    t, s = r["primary disease or tissue"], r["_sample_type"]
    if t == "Colon - Transverse":
        return "GTEx colon transverse"
    if t == "Colon - Sigmoid":
        return "GTEx colon sigmoid"
    if t in ("Colon Adenocarcinoma", "Rectum Adenocarcinoma"):
        return {"Primary Tumor": "TCGA tumour", "Solid Tissue Normal": "TCGA adjacent normal"}.get(s)
    return None
df["group"] = df.apply(grp, axis=1)
crc = df[df.group.notna()].copy()

# ------------------------------------------------------------------ 1. levels
cols = ["LAMP2A", "LAMP2B", "LAMP2C", "LAMP2A_share", "LAMP2"]
summ = crc.groupby("group")[cols].median().round(3)
summ["n"] = crc.groupby("group").size()
print("=== Median expression, log2(TPM+0.001); LAMP2A_share = fraction of LAMP2 TPM ===")
print(summ.to_string())

crc["patient"] = crc.index.str[:12]
t = crc[crc.group == "TCGA tumour"].groupby("patient")[cols].mean()
n = crc[crc.group == "TCGA adjacent normal"].groupby("patient")[cols].mean()
pairs = t.join(n, lsuffix="_T", rsuffix="_N", how="inner")
rows = []
for c in cols:
    d = pairs[f"{c}_T"] - pairs[f"{c}_N"]
    rows.append(dict(feature=c, n_pairs=len(d), median_T_minus_N=round(d.median(), 3),
                     frac_up=round((d > 0).mean(), 2), wilcoxon_p=stats.wilcoxon(d).pvalue))
tn = pd.DataFrame(rows)
print("\n=== Paired tumour vs adjacent normal (TCGA) ===")
print(tn.to_string(index=False))
gt = crc[crc.group == "GTEx colon transverse"]
tu = crc[crc.group == "TCGA tumour"]
print("\nTumour vs GTEx transverse colon (unpaired, Mann-Whitney):")
for c in cols:
    print(f"  {c}: diff of medians {tu[c].median() - gt[c].median():+.3f}, "
          f"p={stats.mannwhitneyu(tu[c].dropna(), gt[c].dropna()).pvalue:.2e}")

# ------------------------------------------------------------------ 2. composition
print("\n=== Within tumours: Spearman with tissue-composition markers ===")
for c in ["LAMP2A", "LAMP2B", "LAMP2C", "LAMP2A_share", "LAMP2"]:
    r1 = stats.spearmanr(tu[c], tu.EPCAM)[0]
    r2 = stats.spearmanr(tu[c], tu.PTPRC)[0]
    print(f"  {c:13s} EPCAM rho={r1:+.2f}   PTPRC rho={r2:+.2f}")

# ------------------------------------------------------------------ 3. subtype / stage
clin = pd.read_csv(ROOT / "data/raw/tcga_coadread_clinical.tsv", sep="\t").set_index("sampleId")
tu = tu.join(clin[["SUBTYPE", "AGE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "MSI_SENSOR_SCORE",
                   "OS_STATUS", "OS_MONTHS", "DSS_STATUS", "DSS_MONTHS", "PFS_STATUS", "PFS_MONTHS",
                   "SEX"]], how="left")
tu["subtype"] = tu.SUBTYPE.astype(str).str.split("_").str[-1].replace("nan", np.nan)
print("\n=== LAMP2A by molecular subtype (tumours) ===")
print(tu.groupby("subtype")[["LAMP2A", "LAMP2B", "LAMP2A_share"]].agg(["median", "size"]).round(3))
ok = tu.subtype.isin(["CIN", "MSI", "GS"])
print("Kruskal LAMP2A across CIN/MSI/GS: p=%.2e" % stats.kruskal(*[g.LAMP2A for _, g in tu[ok].groupby("subtype")]).pvalue)
st = tu.AJCC_PATHOLOGIC_TUMOR_STAGE.astype(str).str.extract(r"STAGE (IV|III|II|I)")[0]
tu["stage_num"] = st.map({"I": 1, "II": 2, "III": 3, "IV": 4})
print("Spearman LAMP2A vs stage: rho=%.3f p=%.3f" % stats.spearmanr(tu.LAMP2A, tu.stage_num, nan_policy="omit"))


# ------------------------------------------------------------------ 4. survival (Cox PH, Breslow)
def cox(T, E, Xm, iters=50):
    order = np.argsort(-T)
    T, E, Xm = T[order], E[order], Xm[order]
    b = np.zeros(Xm.shape[1])
    for _ in range(iters):
        eta = Xm @ b
        w = np.exp(eta - eta.max())
        cw = np.cumsum(w)
        cwx = np.cumsum(w[:, None] * Xm, 0)
        cwxx = np.cumsum(w[:, None, None] * Xm[:, :, None] * Xm[:, None, :], 0)
        # handle ties: use last index of each tied time block (risk set = T >= t)
        last = np.searchsorted(-T, -T, side="right") - 1
        g = np.zeros_like(b)
        H = np.zeros((len(b), len(b)))
        for i in np.where(E == 1)[0]:
            j = last[i]
            m = cwx[j] / cw[j]
            g += Xm[i] - m
            H -= cwxx[j] / cw[j] - np.outer(m, m)
        step = np.linalg.solve(H, g)
        b = b - step
        if np.abs(step).max() < 1e-8:
            break
    se = np.sqrt(np.diag(np.linalg.inv(-H)))
    return b, se


def status(s):
    return s.astype(str).str.startswith("1").astype(int)


res = []
for ep in ["OS", "DSS", "PFS"]:
    d = tu.dropna(subset=[f"{ep}_MONTHS", f"{ep}_STATUS", "AGE", "stage_num"]).copy()
    d["msi"] = (d.subtype == "MSI").astype(float)
    T = d[f"{ep}_MONTHS"].astype(float).values
    E = status(d[f"{ep}_STATUS"]).values
    for feat in ["LAMP2A", "LAMP2B", "LAMP2", "LAMP2A_share"]:
        z = (d[feat] - d[feat].mean()) / d[feat].std()
        for model, covs in [("unadjusted", []),
                            ("adjusted", ["AGE", "stage_num", "msi", "EPCAM", "PTPRC"])]:
            Xm = np.column_stack([z] + [(d[c].astype(float) - d[c].astype(float).mean()) /
                                        d[c].astype(float).std() for c in covs])
            b, se = cox(T, E, Xm)
            p = 2 * stats.norm.sf(abs(b[0] / se[0]))
            res.append(dict(endpoint=ep, feature=feat, model=model, n=len(d), events=int(E.sum()),
                            HR_per_SD=round(np.exp(b[0]), 3),
                            CI95=f"{np.exp(b[0]-1.96*se[0]):.2f}-{np.exp(b[0]+1.96*se[0]):.2f}", p=p))
S = pd.DataFrame(res)
print("\n=== Cox proportional hazards, HR per 1 SD ===")
print(S.to_string(index=False))

summ.to_csv(OUT / "lamp2_isoforms_by_group.tsv", sep="\t")
tn.to_csv(OUT / "lamp2_isoforms_paired_TN.tsv", sep="\t", index=False)
S.to_csv(OUT / "lamp2_isoforms_survival_cox.tsv", sep="\t", index=False)
tu.to_csv(OUT / "tcga_crc_lamp2_isoforms_clinical.tsv", sep="\t")
