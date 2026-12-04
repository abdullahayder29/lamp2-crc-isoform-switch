"""Print processing notes and value distribution of a GEO series matrix (first sample), plus
selected probes. Usage: python -I scripts/check_array_scale.py <matrix.gz> [probe ...]"""
import gzip
import sys

import numpy as np

f, probes = sys.argv[1], set(sys.argv[2:])
vals, hits, inb = [], {}, False
for line in gzip.open(f, "rt", errors="replace"):
    if line.startswith(("!Series_platform_id", "!Sample_data_processing", "!Sample_label_ch")):
        print(line[:250].strip())
    if line.startswith("!series_matrix_table_begin"):
        inb = True
        continue
    if line.startswith("!series_matrix_table_end"):
        break
    if inb and not line.startswith('"ID_REF'):
        p = line.rstrip("\n").split("\t")
        try:
            v = float(p[1])
        except ValueError:
            continue
        vals.append(v)
        pid = p[0].strip('"')
        if pid in probes:
            hits[pid] = [round(float(x), 2) for x in p[1:6] if x not in ("", "null")]
v = np.array(vals)
print("n probes", len(v), "percentiles 1/25/50/75/99:", np.percentile(v, [1, 25, 50, 75, 99]).round(2))
for k, x in hits.items():
    print(" ", k, x)
