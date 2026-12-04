"""Find public SRA (Snaptron srav3h) RNA-seq studies of human colorectal organoids,
ideally with tumour and normal organoids. Saves the matching sample metadata.

Usage: python -I scripts/find_organoid_studies.py <project_root>
"""
import io
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(sys.argv[1])
RAW = ROOT / "data/raw/snaptron"
RAW.mkdir(parents=True, exist_ok=True)
SNAP = "https://snaptron.cs.jhu.edu/srav3h/samples"
KEEP = ["rail_id", "run_acc", "study_acc", "sample_acc", "study_title", "study_abstract",
        "sample_title", "sample_attributes", "library_strategy", "library_layout", "star.number_of_input_reads"]

def parse(text):
    """Metadata fields can contain raw newlines: rebuild records that start with 'srav3h:S'."""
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
    rows = [r.rstrip("\r").split("\t") for r in recs]
    # data rows carry 12 extra trailing fields vs the header; leading fields align
    rows = [r[:len(header)] for r in rows if len(r) >= len(header)]
    print(f"  parsed {len(rows)}/{len(recs)} records", flush=True)
    return pd.DataFrame(rows, columns=header)


frames = []
# only study_title is full-text indexed in srav3h; pull broad title hits, filter text locally
for term in ["organoid", "organoids", "tumoroid", "tumoroids", "colonoid", "colonoids", "colorectal",
             "colon", "intestinal", "rectal"]:
    r = requests.get(SNAP, params={"sfilter": f"study_title:{term}"}, timeout=900)
    if r.status_code != 200 or len(r.text) < 100:
        continue
    df = parse(r.text)
    frames.append(df[[c for c in KEEP if c in df.columns]])
    print(term, len(df), flush=True)
S = pd.concat(frames).drop_duplicates("rail_id")
f = lambda c: S[c].fillna("").astype(str)
txt = (f("study_title") + " " + f("study_abstract") + " " + f("sample_attributes") + " " + f("sample_title")).str.lower()
crc = (txt.str.contains(r"colon|colorectal|rectal|rectum|\bcrc\b|intestin|adenoma")
       & txt.str.contains(r"organoid|tumoroid|colonoid|enteroid"))
S = S[crc & (S.library_strategy == "RNA-Seq")]
S.to_csv(RAW / "srav3h_colon_organoid_samples.tsv.gz", sep="\t", index=False)

stud = S.groupby("study_acc").agg(n=("rail_id", "size"), title=("study_title", "first")).sort_values("n", ascending=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 140)
print(f"\nColorectal/intestinal organoid RNA-seq: {len(S)} runs in {len(stud)} studies")
print(stud.to_string())
