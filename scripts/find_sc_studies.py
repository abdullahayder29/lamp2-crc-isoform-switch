"""Find full-length single-cell RNA-seq of human colorectal tissue in Snaptron srav3h (junction
reads per cell are only informative for full-length protocols: Smart-seq2, Fluidigm C1, etc.).
Attaches LAMP2 exon8->9A/9B junction counts per cell.

Usage: python -I scripts/find_sc_studies.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/lamp2a/singlecell"
OUT.mkdir(parents=True, exist_ok=True)
SNAP = "https://snaptron.cs.jhu.edu/srav3h"
KEEP = ["rail_id", "run_acc", "study_acc", "study_title", "study_abstract", "sample_title", "sample_attributes",
        "library_construction_protocol", "library_layout", "star.number_of_input_reads"]
JX = {(120431463, 120441729): "A", (120439294, 120441729): "B"}


def parse(text):
    lines = text.split("\n")
    header = lines[0].rstrip("\r").split("\t")
    recs, cur = [], None
    for ln in lines[1:]:
        if ln.startswith("srav3h:"):
            if cur is not None:
                recs.append(cur)
            cur = ln
        elif cur is not None:
            cur += " " + ln
    if cur is not None:
        recs.append(cur)
    rows = [r.rstrip("\r").split("\t")[:len(header)] for r in recs]
    return pd.DataFrame([r for r in rows if len(r) == len(header)], columns=header)


frames = []
for term in ["colorectal", "colon", "rectal", "intestinal", "single-cell", "single cell", "cells"]:
    r = requests.get(f"{SNAP}/samples", params={"sfilter": f"study_title:{term}"}, timeout=900)
    if r.status_code == 200 and len(r.text) > 5000:
        d = parse(r.text)
        frames.append(d[[c for c in KEEP if c in d.columns]])
        print(term, len(d), flush=True)
S = pd.concat(frames).drop_duplicates("rail_id")
f = lambda c: S[c].fillna("").astype(str)
txt = (f("study_title") + " " + f("study_abstract") + " " + f("sample_attributes") + " " + f("library_construction_protocol")).str.lower()
S = S[txt.str.contains(r"colorectal|colon|rectal|rectum|intestin") &
      txt.str.contains(r"single[- ]cell|scrna|smart-?seq|fluidigm|\bc1\b")]

r = requests.get(f"{SNAP}/snaptron", params={"regions": "chrX:120426000-120442000", "rfilter": "strand:-"}, timeout=900)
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
S = S.set_index("rail_id").join(C, how="left").fillna({"A": 0, "B": 0})
S["AB"] = S.A + S.B
S.to_csv(OUT / "srav3h_crc_singlecell_candidates.tsv.gz", sep="\t")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
st = S.groupby("study_acc").agg(cells=("AB", "size"), cells_ge1=("AB", lambda v: int((v >= 1).sum())),
                                cells_ge5=("AB", lambda v: int((v >= 5).sum())), total_AB=("AB", "sum"),
                                title=("study_title", "first"))
print(st.sort_values("cells", ascending=False).to_string())
