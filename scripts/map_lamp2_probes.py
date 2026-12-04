"""Map microarray probes/probesets to LAMP2 transcripts via Ensembl BioMart.
LAMP2A = ENST00000200639, LAMP2B = ENST00000371335 (+NMD ENST00000486593), LAMP2C = ENST00000434600.
Output: data/raw/lamp2_probe_map.tsv
"""
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(sys.argv[1])
ISO = {"ENST00000200639": "LAMP2A", "ENST00000371335": "LAMP2B", "ENST00000486593": "LAMP2B",
       "ENST00000434600": "LAMP2C"}
Q = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" '
     'formatter="TSV" header="1" uniqueRows="1"><Dataset name="hsapiens_gene_ensembl" interface="default">'
     '<Filter name="hgnc_symbol" value="LAMP2"/><Attribute name="ensembl_transcript_id"/>'
     '<Attribute name="{a}"/></Dataset></Query>')
rows = []
for a in ["affy_hg_u133_plus_2", "affy_hg_u219", "affy_hugene_1_0_st_v1", "affy_hta_2_0",
          "agilent_wholegenome_4x44k_v2", "illumina_humanht_12_v4"]:
    r = requests.get("https://www.ensembl.org/biomart/martservice", params={"query": Q.format(a=a)}, timeout=300)
    for line in r.text.strip().splitlines()[1:]:
        tx, probe = (line.split("\t") + [""])[:2]
        if probe:
            rows.append((a, probe, tx, ISO.get(tx, "other")))
m = pd.DataFrame(rows, columns=["platform", "probe", "transcript", "isoform"])
summary = (m.groupby(["platform", "probe"])["isoform"]
           .apply(lambda s: ",".join(sorted(set(s)))).reset_index())
summary.to_csv(ROOT / "data/raw/lamp2_probe_map.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
