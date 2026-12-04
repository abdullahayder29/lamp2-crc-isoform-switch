"""Verification 2: re-derive the TCGA colorectal LAMP2B shift with independently written code.

Differences from the original pipeline (scripts/lamp2_junctions.py):
  * junctions selected by Ensembl-derived coordinates (results/verification/lamp2_coordinates.json),
    queried by a wider region with no strand filter (strand then checked explicitly)
  * sample type and patient taken from the per-file CGC fields (cgc_sample_sample_type,
    cgc_file_aliquot / gdc_submitter_id), not the case-level gdc_cases.samples.* fields,
    and the two label sources are compared (catches samples mislabelled tumour/normal)
  * pairing by GDC case UUID
  * robustness: read thresholds 5/10/20/40, sign test, one aliquot per patient chosen in two ways

Usage: python -I scripts/verify_tcga_rederive.py <project_root>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/verification"
coords = json.loads((OUT / "lamp2_coordinates.json").read_text())["human"]
pick = {"ENST00000200639": "A", "ENST00000371335": "B"}
J = {(c["intron_start"], c["intron_end"]): pick[c["transcript"]] for c in coords if c["transcript"] in pick}
print("junctions used (from Ensembl):", J)

r = requests.get("https://snaptron.cs.jhu.edu/tcgav2/snaptron", params={"regions": "chrX:120420000-120450000"}, timeout=900)
r.raise_for_status()
lines = [l.split("\t") for l in r.text.strip().split("\n")]
H = lines[0]
ix = {k: H.index(k) for k in ["chromosome", "start", "end", "strand", "samples"]}
cnt = {}
for f in lines[1:]:
    key = (int(f[ix["start"]]), int(f[ix["end"]]))
    if key not in J:
        continue
    assert f[ix["strand"]] == "-", f"unexpected strand for {key}"
    for tok in f[ix["samples"]].split(","):
        if tok:
            sid, c = tok.split(":")
            cnt.setdefault(int(sid), {"A": 0, "B": 0})[J[key]] += int(c)
C = pd.DataFrame(cnt).T
print("samples with A or B junction reads:", len(C))

S = pd.read_csv(ROOT / "data/raw/snaptron/tcgav2_samples.tsv.gz", sep="\t", low_memory=False).set_index("rail_id")
S = S[S["gdc_cases.project.project_id"].isin(["TCGA-COAD", "TCGA-READ"])]
S = S[["gdc_cases.case_id", "gdc_cases.samples.portions.analytes.aliquots.submitter_id", "cgc_file_aliquot", "cgc_sample_sample_type",
       "gdc_cases.samples.sample_type", "gdc_cases.samples.submitter_id", "cgc_sample_is_ffpe"]].copy()
S.columns = ["case", "aliquot_gdc", "aliquot_cgc", "type_cgc", "type_case", "barcode_case", "ffpe"]

# label consistency check between file-level and case-level fields
code = S.aliquot_gdc.astype(str).str[13:15]
mism_type = (S.type_cgc.astype(str) != S.type_case.astype(str)).sum()
mism_bar = (S.aliquot_gdc.astype(str).str[:15] != S.barcode_case.astype(str).str[:15]).sum()
print(f"\nLabel check over {len(S)} CRC files: sample-type field disagreements = {mism_type}; "
      f"barcode disagreements (file vs case-level) = {mism_bar}")
print("barcode sample code (chars 14-15) vs CGC sample type:")
print(pd.crosstab(code, S.type_cgc.astype(str)).to_string())

D = S.join(C, how="inner")
D["type"] = code.reindex(D.index).map({"01": "T", "11": "N"})
D = D.dropna(subset=["type"])
D["ffpe"] = D.ffpe.astype(str).str.lower().isin(["true", "yes", "1"])
D["AB"] = D.A + D.B
D["share"] = D.B / D.AB
D["lr"] = np.log2((D.B + 0.5) / (D.A + 0.5))
D.to_csv(OUT / "tcga_rederived_junctions.tsv", sep="\t")

old = pd.read_csv(ROOT / "results/lamp2a/junctions/tcga_crc_lamp2_junctions.tsv", sep="\t", index_col=0)
both = D.join(old[["A", "B"]], rsuffix="_old", how="inner")
print(f"\nPer-sample read counts identical to original pipeline: A {(both.A == both.A_old).mean():.3f}, "
      f"B {(both.B == both.B_old).mean():.3f} (n={len(both)})")

rows = []
print("\n=== Re-derived paired tumour vs normal (pairs by GDC case UUID) ===")
for thr in [5, 10, 20, 40]:
    for how in ["mean", "deepest"]:
        d = D[(D.AB >= thr) & ~D.ffpe]
        if how == "mean":
            w = d.groupby(["case", "type"]).lr.mean().unstack()
        else:
            w = d.sort_values("AB").groupby(["case", "type"]).lr.last().unstack()
        w = w.dropna()
        diff = w["T"] - w["N"]
        k = int((diff > 0).sum())
        row = dict(min_reads=thr, aliquot=how, pairs=len(w), median_N=np.median(2 ** w.N / (1 + 2 ** w.N)),
                   median_T=np.median(2 ** w["T"] / (1 + 2 ** w["T"])), median_diff=diff.median(),
                   n_up=k, sign_p=stats.binomtest(k, len(diff)).pvalue, wilcoxon_p=stats.wilcoxon(diff).pvalue)
        rows.append(row)
R = pd.DataFrame(rows)
print(R.round(4).to_string(index=False))
R.to_csv(OUT / "tcga_rederived_paired.tsv", sep="\t", index=False)
print("\nOriginal result: 49 pairs, median diff +1.04, 86% up, p = 6e-10")

# unpaired groups
d = D[(D.AB >= 10) & ~D.ffpe]
print(f"\nUnpaired (>=10 reads): tumour n={(d.type=='T').sum()} median B share {d[d.type=='T'].share.median():.3f}; "
      f"normal n={(d.type=='N').sum()} {d[d.type=='N'].share.median():.3f}; "
      f"MWU p={stats.mannwhitneyu(d[d.type=='T'].lr, d[d.type=='N'].lr).pvalue:.1e}")

