"""Parse GEO series matrix files: sample metadata + selected probe values.

load(path, probes) -> (meta DataFrame [samples x fields], expr DataFrame [probes x samples], platform)
Characteristics are split into "key: value" columns.
"""
import gzip
from collections import defaultdict

import pandas as pd


def load(path, probes):
    meta = defaultdict(list)
    expr, platform = {}, None
    probes = set(probes)
    in_table = False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Series_platform_id"):
                platform = line.split("\t")[1].strip().strip('"')
            elif line.startswith("!Sample_"):
                key, *vals = line.rstrip("\n").split("\t")
                vals = [v.strip('"') for v in vals]
                key = key[len("!Sample_"):]
                if key.startswith("characteristics"):
                    for i, v in enumerate(vals):
                        if ":" in v:
                            k, val = v.split(":", 1)
                            meta[f"ch_{k.strip()}"].append((i, val.strip()))
                else:
                    meta[key].append(vals)
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                header = [h.strip('"') for h in header]
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                p, rest = line.split("\t", 1)
                p = p.strip('"')
                if p in probes:
                    expr[p] = [float(x) if x.strip('"') not in ("", "null", "NA") else float("nan")
                               for x in rest.rstrip("\n").split("\t")]
    n = len(meta["geo_accession"][0])
    m = {}
    for k, v in meta.items():
        if k.startswith("ch_"):
            col = [None] * n
            for i, val in v:
                col[i] = val
            m[k] = col
        elif len(v) == 1 and len(v[0]) == n:
            m[k] = v[0]
        elif len(v[0]) == n:
            for j, row in enumerate(v):
                m[f"{k}_{j}"] = row
    meta = pd.DataFrame(m).set_index("geo_accession")
    ex = pd.DataFrame(expr, index=header[1:]).T
    return meta, ex, platform
