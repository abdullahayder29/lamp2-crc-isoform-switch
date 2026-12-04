"""Verification 5 (replication in mouse): find mouse intestinal RNA-seq studies that perturb
Apc / Wnt / beta-catenin in Snaptron srav1m (recount3 mouse, GRCm38), and attach Lamp2
exon8 -> 9A / 9B junction counts.

Mouse Lamp2 (GRCm38, minus strand; mapped from Ensembl GRCm39 transcripts, protein tails checked):
  A (…GLKRHHTGYEQF) intron 38405572-38424266
  B (…GRRKTYAGYQTL) intron 38421852-38424266
Usage: python -I scripts/mouse_lamp2_search.py <project_root>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/verification"
SNAP = "https://snaptron.cs.jhu.edu/srav1m"
JX = {(38405572, 38424266): "A", (38421852, 38424266): "B"}
KEEP = ["rail_id", "run_acc", "study_acc", "study_title", "study_abstract", "sample_title", "sample_attributes"]


def parse(text):
    lines = text.split("\n")
    header = lines[0].rstrip("\r").split("\t")
    recs, cur = [], None
    for ln in lines[1:]:
        if ln.startswith("srav1m:"):
            if cur is not None:
                recs.append(cur)
            cur = ln
        elif cur is not None:
            cur += " " + ln
    if cur is not None:
        recs.append(cur)
    rows = [r.rstrip("\r").split("\t")[:len(header)] for r in recs]
    rows = [r for r in rows if len(r) == len(header)]
    return pd.DataFrame(rows, columns=header)


frames = []
for term in ["intestinal", "intestine", "colon", "colonic", "organoid", "organoids", "crypt", "Wnt", "catenin",
             "Lgr5", "adenoma", "colorectal", "APC", "tumorigenesis", "enterocyte", "epithelium"]:
    r = requests.get(f"{SNAP}/samples", params={"sfilter": f"study_title:{term}"}, timeout=900)
    if r.status_code == 200 and len(r.text) > 5000:
        df = parse(r.text)
        frames.append(df[[c for c in KEEP if c in df.columns]])
        print(term, len(df), flush=True)
S = pd.concat(frames).drop_duplicates("rail_id")
f = lambda c: S[c].fillna("").astype(str)
txt = (f("study_title") + " " + f("study_abstract") + " " + f("sample_attributes") + " " + f("sample_title")).str.lower()
S = S[txt.str.contains(r"intestin|colon|crypt|enteroid|organoid|gut") &
      txt.str.contains(r"\bapc\b|apc[ -]?(min|fl|ko|del|mut|loss|-/-)|\bwnt|catenin|ctnnb1|lgr5|rspo|r-spondin|porcupine|lgk974|wnt-c59")]

# junction counts
r = requests.get(f"{SNAP}/snaptron", params={"regions": "chrX:38400000-38426000"}, timeout=900)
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
print("mouse samples with Lamp2 A/B junction reads:", len(C))
S = S.set_index("rail_id").join(C, how="left").fillna({"A": 0, "B": 0})
S["AB"] = S.A + S.B
S["B_share"] = S.B / S.AB.replace(0, np.nan)
S["logBA"] = np.log2((S.B + 0.5) / (S.A + 0.5))
S.to_csv(OUT / "mouse_wnt_lamp2_samples.tsv.gz", sep="\t")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
st = S.groupby("study_acc").agg(n=("AB", "size"), n10=("AB", lambda v: int((v >= 10).sum())),
                                B_share=("B_share", "median"), title=("study_title", "first"))
print(st.sort_values("n10", ascending=False).to_string())
