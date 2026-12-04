"""Size check of candidate single-cell CRC studies on ENA (how much FASTQ would need streaming).
Usage: python -I scripts/ena_size_check.py
"""
import io

import pandas as pd
import requests

API = "https://www.ebi.ac.uk/ena/portal/api"
for title in ["GSE81861", "GSE108989", "GSE146771"]:
    r = requests.get(f"{API}/search", params={"result": "read_study", "query": f'study_alias="{title}"', "limit": 20,
                                              "fields": "study_accession,secondary_study_accession,study_title", "format": "tsv"}, timeout=300)
    print("==", title, r.status_code)
    if r.text.strip():
        st = pd.read_csv(io.StringIO(r.text), sep="\t")
        print(st.to_string(index=False)[:1500])
        for acc in st.study_accession[:3]:
            f = requests.get(f"{API}/filereport", params={"accession": acc, "result": "read_run", "format": "tsv",
                                                          "fields": "run_accession,read_count,fastq_bytes,library_strategy,sample_title"}, timeout=300)
            d = pd.read_csv(io.StringIO(f.text), sep="\t")
            gb = d.fastq_bytes.astype(str).str.split(";").apply(lambda v: sum(int(x) for x in v if x.isdigit())).sum() / 1e9
            print(f"  {acc}: {len(d)} runs, {d.read_count.sum()/1e9:.2f} G reads, {gb:.0f} GB fastq.gz")
