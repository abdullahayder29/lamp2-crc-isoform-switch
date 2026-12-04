"""Genome-wide gene TPM (Xena Toil, GENCODE v23) for colorectal samples only:
TCGA COAD/READ primary tumour + adjacent normal, GTEx colon transverse/sigmoid.
Output: data/raw/xena/crc_gene_tpm.parquet-like TSV.gz (genes x samples, gene symbols)
"""
import json
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(sys.argv[1])
X = ROOT / "data/raw/xena"
HUB = "https://toil.xenahubs.net/data/"
DS = "TcgaTargetGtex_rsem_gene_tpm"


def q(expr):
    r = requests.post(HUB, data=expr, headers={"Content-Type": "text/plain"}, timeout=900)
    r.raise_for_status()
    return r.json()


ph = pd.read_csv(X / "phenotype.tsv.gz", sep="\t", encoding="latin-1")
keep = ph[ph["primary disease or tissue"].isin(["Colon Adenocarcinoma", "Rectum Adenocarcinoma",
                                                "Colon - Transverse", "Colon - Sigmoid"])
          & ph["_sample_type"].isin(["Primary Tumor", "Solid Tissue Normal", "Normal Tissue"])]
avail = set(pd.read_csv(X / "genes_tpm.tsv", sep="\t", index_col=0).index)
smp = [s for s in keep["sample"] if s in avail]
print("samples:", len(smp))

names = q('(map :name (query {:select [:field.name] :from [:dataset] '
          ':join [:field [:= :dataset.id :dataset_id]] '
          f':where [:= :dataset.name {json.dumps(DS)}]}}))')
names = [n for n in names if n.startswith("ENSG")]
print("genes:", len(names))

pm = requests.get("https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap",
                  timeout=600)
pm.raise_for_status()
(X / "gencode.v23.gene.probemap").write_text(pm.text)
probemap = pd.read_csv(X / "gencode.v23.gene.probemap", sep="\t")
sym = dict(zip(probemap.iloc[:, 0], probemap.iloc[:, 1]))

parts = []
for k in range(0, len(names), 3000):
    chunk = names[k:k + 3000]
    vals = q(f'(fetch [{{:table {json.dumps(DS)} :columns {json.dumps(chunk)} :samples {json.dumps(smp)}}}])')
    parts.append(pd.DataFrame(vals, index=chunk, columns=smp))
    print(k, flush=True)
M = pd.concat(parts)
M.index = [sym.get(i, i) for i in M.index]
M = M.groupby(level=0).max()
M.to_csv(X / "crc_gene_tpm.tsv.gz", sep="\t", float_format="%.3f")
print("matrix:", M.shape)
