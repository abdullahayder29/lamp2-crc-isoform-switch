"""Independent validation of the LAMP2 isoform switch in colorectal cancer on Affymetrix
U133 Plus 2.0 arrays, using isoform-specific probesets (Ensembl BioMart mapping):
  226671_at -> LAMP2A only      200821_at -> LAMP2B only
Isoform balance = 200821_at - 226671_at (log2 B/A ratio; probe affinities cancel in
group comparisons within a dataset).

Tumour vs normal:
  GSE32323  Tokyo, 17 PAIRED tumour/normal (homogenised)   [shares patients with
            GSE18105/GSE21510, so the Tokyo series count as one cohort]
  GSE21510  Tokyo, laser-captured cancer cells vs normal mucosa (cancer-cell intrinsic?)
  GSE39582  France (CIT), 566 tumours vs 19 non-tumoural mucosa
  GSE9348   70 early-stage tumours vs 12 healthy mucosa
Survival (Cox PH per SD, adjusted):
  GSE39582  RFS and OS; adjusted for age, stage, MMR status, adjuvant chemotherapy
  GSE17536  DFS and DSS; adjusted for age, stage

Usage: python -I scripts/validate_lamp2_isoform_switch.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geo_series  # noqa: E402

ROOT = Path(sys.argv[1])
G = ROOT / "data/raw/geo_arrays"
OUT = ROOT / "results/lamp2a/validation"
OUT.mkdir(parents=True, exist_ok=True)
PROBES = {"226671_at": "LAMP2A", "200821_at": "LAMP2B"}
pd.set_option("display.width", 220)


def load(gse):
    m, e, _ = geo_series.load(G / gse / f"{gse}_series_matrix.txt.gz", PROBES)
    e = e.rename(index=PROBES).T
    if e.max().max() > 50:  # MAS5-scale data -> log2
        e = np.log2(e.clip(lower=1))
    e["B_minus_A"] = e.LAMP2B - e.LAMP2A
    return m.join(e)


FEATS = ["LAMP2A", "LAMP2B", "B_minus_A"]
rows = []


def unpaired(name, tum, nor, note):
    for f in FEATS:
        d = tum[f].median() - nor[f].median()
        p = stats.mannwhitneyu(tum[f].dropna(), nor[f].dropna()).pvalue
        rows.append(dict(cohort=name, design=note, feature=f, n_tumour=len(tum), n_normal=len(nor),
                         tumour_minus_normal=round(d, 3), frac_up="", p=p))


# --- GSE32323 paired
m = load("GSE32323")
m = m[m.ch_tissue.isin(["normal, homogenized", "cancer, homogenized"])].copy()
m["patient"] = m.title.str.extract(r"patient (\d+)")[0]
w = m.pivot_table(index="patient", columns="ch_tissue", values=FEATS)
for f in FEATS:
    d = (w[(f, "cancer, homogenized")] - w[(f, "normal, homogenized")]).dropna()
    rows.append(dict(cohort="GSE32323 (Tokyo)", design="paired", feature=f, n_tumour=len(d), n_normal=len(d),
                     tumour_minus_normal=round(d.median(), 3), frac_up=round((d > 0).mean(), 2),
                     p=stats.wilcoxon(d).pvalue))

# --- GSE21510 LCM cancer cells vs normal mucosa (homogenised)
m = load("GSE21510")
unpaired("GSE21510 (Tokyo, LCM)", m[m.ch_tissue == "cancer, LCM"], m[m.ch_tissue == "normal, homogenized"],
         "LCM cancer cells vs normal")

# --- GSE39582
cit = load("GSE39582")
unpaired("GSE39582 (France)", cit[cit.ch_dataset != "Non Tumoral"], cit[cit.ch_dataset == "Non Tumoral"],
         "unpaired")

# --- GSE9348
m = load("GSE9348")
unpaired("GSE9348", m[m.source_name_ch1.str.startswith("tumor")], m[m.source_name_ch1.str.startswith("mucosa")],
         "unpaired")

TN = pd.DataFrame(rows)
TN.to_csv(OUT / "tumour_vs_normal.tsv", sep="\t", index=False)
print("=== Tumour vs normal: isoform-specific probesets ===")
print(TN.to_string(index=False))


# ------------------------------------------------------------------ survival
def cox(T, E, Xm, iters=60):
    o = np.argsort(-T)
    T, E, Xm = T[o], E[o], Xm[o]
    b = np.zeros(Xm.shape[1])
    last = np.searchsorted(-T, -T, side="right") - 1
    for _ in range(iters):
        w = np.exp(Xm @ b - (Xm @ b).max())
        cw, cwx = np.cumsum(w), np.cumsum(w[:, None] * Xm, 0)
        cwxx = np.cumsum(w[:, None, None] * Xm[:, :, None] * Xm[:, None, :], 0)
        g, H = np.zeros_like(b), np.zeros((len(b), len(b)))
        for i in np.where(E == 1)[0]:
            j = last[i]
            mu = cwx[j] / cw[j]
            g += Xm[i] - mu
            H -= cwxx[j] / cw[j] - np.outer(mu, mu)
        step = np.linalg.solve(H, g)
        b -= step
        if np.abs(step).max() < 1e-9:
            break
    return b, np.sqrt(np.diag(np.linalg.inv(-H)))


def z(x):
    x = pd.to_numeric(x, errors="coerce")
    return (x - x.mean()) / x.std()


surv = []


def run(cohort, d, time, event, covs):
    d = d.copy()
    d["T"] = pd.to_numeric(d[time], errors="coerce")
    d["E"] = pd.to_numeric(d[event], errors="coerce")
    d = d.dropna(subset=["T", "E"] + covs)
    d = d[d["T"] > 0]
    for f in FEATS:
        for model, cv in [("unadjusted", []), ("adjusted", covs)]:
            Xm = np.column_stack([z(d[f])] + [z(d[c]) for c in cv])
            b, se = cox(d["T"].values, d["E"].values.astype(int), Xm)
            surv.append(dict(cohort=cohort, endpoint=f"{time}", feature=f, model=model, n=len(d),
                             events=int(d.E.sum()), HR_per_SD=round(np.exp(b[0]), 3),
                             CI95=f"{np.exp(b[0] - 1.96 * se[0]):.2f}-{np.exp(b[0] + 1.96 * se[0]):.2f}",
                             p=2 * stats.norm.sf(abs(b[0] / se[0]))))


t = cit[cit.ch_dataset != "Non Tumoral"].copy()
t["age"] = pd.to_numeric(t["ch_age.at.diagnosis (year)"], errors="coerce")
t["stage"] = pd.to_numeric(t["ch_tnm.stage"], errors="coerce")
t["dmmr"] = (t["ch_mmr.status"] == "dMMR").astype(float)
t["chemo"] = (t["ch_chemotherapy.adjuvant"] == "Y").astype(float)
t["rfs_months"], t["rfs_event"] = t["ch_rfs.delay"], t["ch_rfs.event"]
t["os_months"], t["os_event"] = t["ch_os.delay (months)"], t["ch_os.event"]
run("GSE39582", t, "rfs_months", "rfs_event", ["age", "stage", "dmmr", "chemo"])
run("GSE39582", t, "os_months", "os_event", ["age", "stage", "dmmr", "chemo"])

m = load("GSE17536")
m["age"] = pd.to_numeric(m.ch_age, errors="coerce")
m["stage"] = pd.to_numeric(m.ch_ajcc_stage, errors="coerce")
m["dfs_event"] = m["ch_dfs_event (disease free survival; cancer recurrence)"].map({"recurrence": 1, "no recurrence": 0})
m["dfs_months"] = m.ch_dfs_time
m["dss_event"] = m["ch_dss_event (disease specific survival; death from cancer)"].map({"death": 1, "no death": 0})
m["dss_months"] = m.ch_dss_time
run("GSE17536", m, "dfs_months", "dfs_event", ["age", "stage"])
run("GSE17536", m, "dss_months", "dss_event", ["age", "stage"])

S = pd.DataFrame(surv)
S.to_csv(OUT / "survival_cox.tsv", sep="\t", index=False)
print("\n=== Survival: Cox PH, HR per SD ===")
print(S.to_string(index=False))
