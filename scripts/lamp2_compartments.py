"""Which tumour compartment carries LAMP2B, and is tumour epithelium shifted vs normal epithelium?

 GSE39396  CRC tumours (6 patients) FACS-sorted into EPCAM+ epithelial, CD45+ leukocytes,
           FAP+ fibroblasts, CD31+ endothelial cells (Affymetrix HT HG-U133+ PM, GPL13158)
           probes 226671_(PM_)at = LAMP2A, 200821_(PM_)at = LAMP2B
 GSE35602  laser-microdissected epithelium and stroma from 13 CRC + 4 normal colons
           (Agilent 4x44K, GPL6480) probes A_24_P396231 = LAMP2A, A_23_P416608 = LAMP2B

Readout: log2(B) - log2(A) per sample (probe affinities cancel when comparing groups within a
dataset; absolute values are not comparable between platforms).
Composition model: share of the bulk tumour-normal shift explained by cell mix, using the
compartment-specific B and A levels and the stroma fraction difference.

Usage: python -I scripts/lamp2_compartments.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geo_series  # noqa: E402

ROOT = Path(sys.argv[1])
G = ROOT / "data/raw/geo_arrays"
OUT = ROOT / "results/lamp2a/compartments"
OUT.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 220)
pd.set_option("display.max_colwidth", 60)


def fetch(gse, fname):
    d = G / gse
    d.mkdir(parents=True, exist_ok=True)
    f = d / fname
    if not f.exists():
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/matrix/{fname}"
        r = requests.get(url, timeout=900)
        r.raise_for_status()
        f.write_bytes(r.content)
    return f


def iso(gse, fname, probes):
    m, e, plat = geo_series.load(fetch(gse, fname), list(probes))
    print(f"{gse} ({plat}): probes found {list(e.index)}; samples {e.shape[1]}")
    e = e.rename(index=probes).T
    if e.max().max() > 50:
        e = np.log2(e.clip(lower=1))
    e["B_minus_A"] = e.LAMP2B - e.LAMP2A
    return m.join(e)


# ---------------------------------------------------------------- GSE39396 sorted populations
P1 = {"226671_at": "LAMP2A", "200821_at": "LAMP2B", "226671_PM_at": "LAMP2A", "200821_PM_at": "LAMP2B"}
s = iso("GSE39396", "GSE39396_series_matrix.txt.gz", P1)
lab = (s.get("title", pd.Series("", index=s.index)).astype(str) + " " +
       s.filter(like="ch_").astype(str).agg(" ".join, axis=1)).str.lower()
s["pop"] = np.select([lab.str.contains("epcam|epithel"), lab.str.contains("cd45|leuko"),
                      lab.str.contains("fap|fibrob"), lab.str.contains("cd31|endoth")],
                     ["epithelial (EPCAM+)", "leukocytes (CD45+)", "fibroblasts (FAP+)", "endothelial (CD31+)"], "?")
s["patient"] = s.source_name_ch1
print(s[["title", "patient", "pop", "LAMP2A", "LAMP2B", "B_minus_A"]].round(2).to_string())
print("\n=== GSE39396: LAMP2 isoforms by sorted tumour compartment (median over 6 patients) ===")
g = s.groupby("pop")[["LAMP2A", "LAMP2B", "B_minus_A"]].median()
print(g.round(2).to_string())
# within-patient contrasts vs epithelium (paired)
rows = []
for p in g.index:
    if p.startswith("epithelial") or p == "?":
        continue
    w = s[s["pop"].isin([p, "epithelial (EPCAM+)"])].pivot_table(index="patient", columns="pop", values="B_minus_A").dropna()
    d = w[p] - w["epithelial (EPCAM+)"]
    rows.append(dict(compartment=p, pairs=len(d), median_diff_vs_epith=d.median(), n_higher=int((d > 0).sum()),
                     p_paired_t=stats.ttest_1samp(d, 0).pvalue))
R1 = pd.DataFrame(rows)
print("\nPaired (same patient) log2(B/A) difference vs cancer epithelial cells:")
print(R1.round(4).to_string(index=False))
s.to_csv(OUT / "GSE39396_sorted_lamp2.tsv", sep="\t")
R1.to_csv(OUT / "GSE39396_vs_epithelium.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- GSE35602 microdissected
P2 = {"A_24_P396231": "LAMP2A", "A_23_P416608": "LAMP2B"}
t = iso("GSE35602", "GSE35602-GPL6480_series_matrix.txt.gz", P2)
src = t.source_name_ch1.astype(str).str.lower()
t["tissue"] = np.where(src.str.contains("crc|cancer|tumo"), "tumour", "normal")
t["comp"] = np.where(src.str.contains("epith"), "epithelium", "stroma")
t["id"] = src.str.extract(r"^([a-z]+-?\d+)")[0]
print("\n", t[["source_name_ch1", "tissue", "comp", "LAMP2A", "LAMP2B", "B_minus_A"]].round(2).to_string())
print("\n=== GSE35602: microdissected epithelium / stroma ===")
print(t.groupby(["tissue", "comp"])[["LAMP2A", "LAMP2B", "B_minus_A"]].agg(["median", "size"]).round(2).to_string())


def mwu(a, b, label):
    p = stats.mannwhitneyu(a, b).pvalue
    print(f"  {label:45s} {len(a)} vs {len(b)}  median diff {np.median(a) - np.median(b):+.2f}  MWU p={p:.3g}")
    return dict(test=label, n1=len(a), n0=len(b), median_diff=np.median(a) - np.median(b), p=p)


R2 = []
for feat in ["B_minus_A", "LAMP2B", "LAMP2A"]:
    print(f" {feat}:")
    R2.append(dict(mwu(t[(t.tissue == "tumour") & (t.comp == "epithelium")][feat], t[(t.tissue == "normal") & (t.comp == "epithelium")][feat],
                       "tumour epithelium vs normal epithelium"), feature=feat))
    R2.append(dict(mwu(t[(t.tissue == "tumour") & (t.comp == "stroma")][feat], t[(t.tissue == "normal") & (t.comp == "stroma")][feat],
                       "tumour stroma vs normal stroma"), feature=feat))
    w = t[t.tissue == "tumour"].pivot_table(index="id", columns="comp", values=feat).dropna()
    d = w.stroma - w.epithelium
    print(f"  {'tumour stroma vs epithelium (paired)':45s} {len(d)} pairs  median diff {d.median():+.2f}  "
          f"higher in stroma {int((d > 0).sum())}/{len(d)}  Wilcoxon p={stats.wilcoxon(d).pvalue:.3g}")
    R2.append(dict(test="tumour stroma vs epithelium (paired)", feature=feat, n1=len(d), median_diff=d.median(),
                   p=stats.wilcoxon(d).pvalue))
t.to_csv(OUT / "GSE35602_lcm_lamp2.tsv", sep="\t")
pd.DataFrame(R2).to_csv(OUT / "GSE35602_tests.tsv", sep="\t", index=False)
