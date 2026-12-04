"""Find mouse intestinal Apc/Wnt RNA-seq studies via the ENA portal API (pre-2020, so likely in recount3).
Usage: python -I scripts/ena_mouse_wnt_studies.py <project_root>
"""
import io
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(sys.argv[1])
rows = []
for t in ["Apc", "Wnt", "catenin", "Lgr5", "R-spondin", "Rspo", "Porcupine", "adenoma"]:
    q = f'tax_eq(10090) AND study_title="*{t}*"'
    r = requests.get("https://www.ebi.ac.uk/ena/portal/api/search",
                     params={"result": "read_study", "query": q, "limit": 0, "format": "tsv",
                             "fields": "study_accession,secondary_study_accession,study_title,first_public"}, timeout=300)
    print(t, r.status_code, len(r.text))
    if r.status_code == 200 and r.text.strip():
        d = pd.read_csv(io.StringIO(r.text), sep="\t")
        d["term"] = t
        rows.append(d)
D = pd.concat(rows).drop_duplicates("study_accession")
D = D[D.study_title.str.contains("intestin|colon|crypt|gut|organoid|enteroid|adenoma|colorectal", case=False)]
D = D[D.first_public.astype(str) < "2020"]
D.to_csv(ROOT / "data/raw/snaptron/ena_mouse_wnt_studies.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 130)
pd.set_option("display.max_rows", 300)
print(len(D))
print(D[["secondary_study_accession", "first_public", "study_title"]].to_string(index=False))
