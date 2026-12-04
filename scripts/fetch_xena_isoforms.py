"""Fetch LAMP2 isoform expression (and selected genes) for TCGA + GTEx from the UCSC Xena
Toil hub (uniformly re-processed RSEM, GENCODE v23), without downloading the full matrices.

LAMP2A = ENST00000200639 (cytosolic tail ...GLKHHHAGYEQF, verified via Ensembl)
LAMP2B = ENST00000371335, LAMP2C = ENST00000434600

Outputs data/raw/xena/: lamp2_isoforms_tpm.tsv, genes_tpm.tsv, phenotype.tsv
"""
import json
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(sys.argv[1])
OUT = ROOT / "data/raw/xena"
OUT.mkdir(parents=True, exist_ok=True)
HUB = "https://toil.xenahubs.net/data/"
ISO_DS = "TcgaTargetGtex_rsem_isoform_tpm"
GENE_DS = "TcgaTargetGtex_rsem_gene_tpm"
PHENO_DS = "TcgaTargetGTEX_phenotype.txt"
TX = {"LAMP2A": "ENST00000200639", "LAMP2B": "ENST00000371335", "LAMP2C": "ENST00000434600"}
GENES = {"LAMP2": "ENSG00000005893", "LAMP1": "ENSG00000185896", "HSPA8": "ENSG00000109971",
         "CTSD": "ENSG00000117984", "PTPRC": "ENSG00000081237", "EPCAM": "ENSG00000119888"}


def q(expr):
    r = requests.post(HUB, data=expr, headers={"Content-Type": "text/plain"}, timeout=600)
    r.raise_for_status()
    return r.json()


def s(x):
    return json.dumps(x)


def samples(ds):
    return q('(map :value (query {:select [:value] :from [:dataset] '
             ':join [:field [:= :dataset.id :dataset_id] :code [:= :field.id :field_id]] '
             f':where [:and [:= :dataset.name {s(ds)}] [:= :field.name "sampleID"]]}}))')


def fields(ds, prefixes):
    names = q('(map :name (query {:select [:field.name] :from [:dataset] '
              ':join [:field [:= :dataset.id :dataset_id]] '
              f':where [:= :dataset.name {s(ds)}]}}))')
    return {p: [n for n in names if n.split(".")[0] == p] for p in prefixes}


def fetch(ds, probes, smp):
    vals = q(f'(fetch [{{:table {s(ds)} :columns {s(probes)} :samples {s(smp)}}}])')
    return pd.DataFrame(dict(zip(probes, vals)), index=smp)


smp = samples(ISO_DS)
print("isoform samples:", len(smp))
f = fields(ISO_DS, TX.values())
probes = [f[t][0] for t in TX.values()]
iso = fetch(ISO_DS, probes, smp)
iso.columns = list(TX)
iso.to_csv(OUT / "lamp2_isoforms_tpm.tsv", sep="\t")

gsmp = samples(GENE_DS)
gf = fields(GENE_DS, GENES.values())
gp = [gf[g][0] for g in GENES.values()]
gene = fetch(GENE_DS, gp, gsmp)
gene.columns = list(GENES)
gene.to_csv(OUT / "genes_tpm.tsv", sep="\t")

r = requests.get(f"https://toil.xenahubs.net/download/{PHENO_DS}.gz", timeout=600)
r.raise_for_status()
(OUT / "phenotype.tsv.gz").write_bytes(r.content)
ph = pd.read_csv(OUT / "phenotype.tsv.gz", sep="\t", encoding="latin-1")
print(ph.columns.tolist())
print(iso.describe().round(2))
