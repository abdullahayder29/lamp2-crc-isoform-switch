"""Mouse replication: Lamp2 exon8 -> 9A / 9B junction reads (Snaptron srav1m = recount3 mouse, GRCm38)
for selected Apc / Wnt perturbation studies; sample metadata from recount3 (duffel.rail.bio).

Lamp2 GRCm38 (minus strand; from Ensembl GRCm39 transcripts mapped to GRCm38, tails checked):
  A (...GLKRHHTGYEQF) intron 38405572-38424266 ; B (...GRRKTYAGYQTL) intron 38421852-38424266
Usage: python -I scripts/mouse_lamp2_junctions.py <project_root>
"""
import gzip
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/verification"
RAW = ROOT / "data/raw/recount3_mouse"
RAW.mkdir(parents=True, exist_ok=True)
STUDIES = ["SRP056447", "SRP226828", "SRP187419", "ERP014176", "SRP044220", "SRP106321",
           "SRP165219", "ERP113260", "SRP105299", "SRP114695", "SRP108279"]
JX = {(38405572, 38424266): "A", (38421852, 38424266): "B"}

metas = []
for s in STUDIES:
    f = RAW / f"{s}.MD.gz"
    if not f.exists():
        url = f"http://duffel.rail.bio/recount3/mouse/data_sources/sra/metadata/{s[-2:]}/{s}/sra.sra.{s}.MD.gz"
        r = requests.get(url, timeout=300)
        if r.status_code != 200:
            print(s, "metadata not in recount3:", r.status_code)
            continue
        f.write_bytes(r.content)
    m = pd.read_csv(f, sep="\t", compression="gzip", dtype=str)
    metas.append(m)
    print(s, len(m), "runs")
M = pd.concat(metas)
idcol = "rail_id" if "rail_id" in M.columns else [c for c in M.columns if "rail" in c][0]
M = M.set_index(idcol)

r = requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron", params={"regions": "chrX:38400000-38426000"}, timeout=900)
r.raise_for_status()
L = [l.split("\t") for l in r.text.strip().split("\n")]
H = L[0]
iS, iE, iSm = H.index("start"), H.index("end"), H.index("samples")
cnt = {}
for x in L[1:]:
    k = (int(x[iS]), int(x[iE]))
    if k in JX:
        for tok in x[iSm].split(","):
            if tok:
                sid, c = tok.split(":")
                cnt.setdefault(sid, {"A": 0, "B": 0})[JX[k]] += int(c)
C = pd.DataFrame(cnt).T
print("srav1m samples with Lamp2 A/B junction reads:", len(C), "| found junctions:",
      sorted({(int(x[iS]), int(x[iE])) for x in L[1:] if int(x[iE]) == 38424266})[:8])
D = M.join(C, how="left").fillna({"A": 0, "B": 0})
D["AB"] = D.A + D.B
D["B_share"] = D.B / D.AB.replace(0, np.nan)
D["logBA"] = np.log2((D.B + 0.5) / (D.A + 0.5))
D.to_csv(OUT / "mouse_lamp2_junctions.tsv", sep="\t")
pd.set_option("display.width", 260)
pd.set_option("display.max_colwidth", 150)
pd.set_option("display.max_rows", 400)
cols = [c for c in ["study", "sample_title", "sample_attributes"] if c in D.columns]
for s, g in D.groupby("study" if "study" in D.columns else "project"):
    print(f"\n===== {s}  (n={len(g)}, median A+B reads {g.AB.median():.0f})")
    print(g[[c for c in ["sample_title", "sample_attributes"] if c in g.columns] + ["A", "B", "B_share"]]
          .assign(sample_attributes=lambda d: d.sample_attributes.str.slice(0, 110)).round(3).to_string())
