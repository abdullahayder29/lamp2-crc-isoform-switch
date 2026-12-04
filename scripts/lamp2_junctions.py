"""Splice-junction test of the LAMP2 isoform switch (rules out unspliced pre-mRNA).

LAMP2 (chrX, minus strand, GRCh38). The exon 8 donor sits at 120441730; the three
alternative last exons give three distinct exon8 -> exon9 junctions (intron coordinates):
  B: 120439294-120441729   (proximal exon 9B, lies inside the A intron)
  A: 120431463-120441729   (distal exon 9A, the CMA receptor)
  C: 120428627-120441729
Only spliced mRNA produces these reads, so B/(A+B) from junctions is immune to intronic
pre-mRNA reads that can inflate exon-9B quantification.

Data: Snaptron (recount3-style compilations) tcgav2 and gtexv2.
Usage: python -I scripts/lamp2_junctions.py <project_root>
"""
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/lamp2a/junctions"
OUT.mkdir(parents=True, exist_ok=True)
RAW = ROOT / "data/raw/snaptron"
RAW.mkdir(parents=True, exist_ok=True)
SNAP = "https://snaptron.cs.jhu.edu"
DONOR_END = 120441729
JX = {120439294: "B", 120431463: "A", 120428627: "C"}
pd.set_option("display.width", 220)


def junctions(comp):
    r = requests.get(f"{SNAP}/{comp}/snaptron", params={"regions": "chrX:120426000-120442000",
                                                         "rfilter": "strand:-"}, timeout=600)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text), sep="\t")
    df = df[(df.end == DONOR_END) & df.start.isin(JX)]
    counts = {}
    for _, row in df.iterrows():
        iso = JX[row.start]
        for tok in str(row.samples).strip(",").split(","):
            if ":" in tok:
                sid, c = tok.split(":")
                counts.setdefault(int(sid), {}).setdefault(iso, 0)
                counts[int(sid)][iso] += int(c)
    return pd.DataFrame(counts).T.fillna(0)


def samples(comp):
    f = RAW / f"{comp}_samples.tsv.gz"
    if not f.exists():
        r = requests.get(f"{SNAP}/{comp}/samples", params={"all": "1"}, timeout=1200)
        r.raise_for_status()
        f.write_bytes(__import__("gzip").compress(r.content))
    return pd.read_csv(f, sep="\t", low_memory=False, compression="gzip")


# ------------------------------------------------------------------ TCGA
jt = junctions("tcgav2")
st = samples("tcgav2")
idcol = "rail_id"
bc = [c for c in st.columns if "samples.submitter_id" in c][0]
proj = [c for c in st.columns if c.endswith("project.project_id")][0]
stype = [c for c in st.columns if c.endswith("samples.sample_type")][0]
st = st.set_index(idcol)[[bc, proj, stype]]
st.columns = ["barcode", "project", "sample_type"]
T = jt.join(st, how="inner")
print("TCGA samples with LAMP2 exon8 junctions:", len(T))

# ------------------------------------------------------------------ GTEx
jg = junctions("gtexv2")
sg = samples("gtexv2")
tis = "SMTSD" if "SMTSD" in sg.columns else [c for c in sg.columns if "SMTSD" in c][0]
sg = sg.set_index("rail_id")[[tis]].rename(columns={tis: "tissue"})
Gx = jg.join(sg, how="inner")

for d in (T, Gx):
    for k in "ABC":
        if k not in d:
            d[k] = 0
    d["AB"] = d.A + d.B
    d["B_share_jx"] = d.B / d.AB.replace(0, np.nan)
    d["logBA_jx"] = np.log2((d.B + 0.5) / (d.A + 0.5))

crcT = T[T.project.isin(["TCGA-COAD", "TCGA-READ"])].copy()
crcT["group"] = crcT.sample_type.map({"Primary Tumor": "TCGA tumour", "Solid Tissue Normal": "TCGA adjacent normal"})
crcT = crcT.dropna(subset=["group"])
col = Gx[Gx.tissue.astype(str).str.contains("Colon")].copy()
col["group"] = "GTEx " + col.tissue.astype(str)
both = pd.concat([crcT[["group", "A", "B", "C", "AB", "B_share_jx", "logBA_jx"]],
                  col[["group", "A", "B", "C", "AB", "B_share_jx", "logBA_jx"]]])
both = both[both.AB >= 10]  # need enough junction reads
summ = both.groupby("group").agg(n=("AB", "size"), median_AB_reads=("AB", "median"),
                                 median_B_share=("B_share_jx", "median"), median_logBA=("logBA_jx", "median"))
print("\n=== Junction-based isoform balance (samples with >=10 exon8->9A/9B reads) ===")
print(summ.round(3).to_string())

crcT["patient"] = crcT.barcode.astype(str).str[:12]
w = crcT[crcT.AB >= 10].groupby(["patient", "group"]).logBA_jx.mean().unstack().dropna()
d = w["TCGA tumour"] - w["TCGA adjacent normal"]
print(f"\nPaired tumour - normal, log2(B/A) junction reads: n={len(d)}, median diff={d.median():+.3f}, "
      f"frac up={(d > 0).mean():.2f}, Wilcoxon p={stats.wilcoxon(d).pvalue:.2e}")

# agreement with RSEM isoform ratio
iso = pd.read_csv(ROOT / "data/raw/xena/lamp2_isoforms_tpm.tsv", sep="\t", index_col=0)
iso["rsem_logBA"] = iso.LAMP2B - iso.LAMP2A
crcT["xena_id"] = crcT.barcode.astype(str).str[:15]
m = crcT.join(iso[["rsem_logBA"]], on="xena_id", how="inner")
m = m[m.AB >= 10]
print(f"Junction vs RSEM log2(B/A) across {len(m)} TCGA CRC samples: Spearman "
      f"rho={stats.spearmanr(m.logBA_jx, m.rsem_logBA)[0]:.3f}")

# pan-cancer paired with junctions
rows = []
T["patient"] = T.barcode.astype(str).str[:12]
T["tn"] = T.sample_type.map({"Primary Tumor": "T", "Solid Tissue Normal": "N"})
for pj, g in T[(T.AB >= 10) & T.tn.notna()].groupby("project"):
    w = g.groupby(["patient", "tn"]).logBA_jx.mean().unstack()
    if not {"T", "N"} <= set(w.columns):
        continue
    w = w.dropna()
    if len(w) < 10:
        continue
    dd = w["T"] - w["N"]
    rows.append(dict(project=pj, pairs=len(w), median_diff=round(dd.median(), 3),
                     frac_up=round((dd > 0).mean(), 2), p=stats.wilcoxon(dd).pvalue))
P = pd.DataFrame(rows).sort_values("median_diff", ascending=False)
print("\n=== Pan-cancer paired tumour - normal, junction log2(B/A) ===")
print(P.to_string(index=False))

T.to_csv(OUT / "tcga_all_lamp2_junctions.tsv.gz", sep="\t")
Gx.to_csv(OUT / "gtex_all_lamp2_junctions.tsv.gz", sep="\t")
crcT.to_csv(OUT / "tcga_crc_lamp2_junctions.tsv", sep="\t")
col.to_csv(OUT / "gtex_colon_lamp2_junctions.tsv", sep="\t")
summ.to_csv(OUT / "junction_summary.tsv", sep="\t")
P.to_csv(OUT / "pancancer_junction_paired.tsv", sep="\t", index=False)
