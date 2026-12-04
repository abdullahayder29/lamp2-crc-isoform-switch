"""Print title and raw-data relations (SRA / EGA) of GEO series from their series-matrix headers.
Usage: python -I scripts/geo_raw_links.py GSE81861 GSE108989 ...
"""
import gzip
import re
import sys

import requests

for g in sys.argv[1:]:
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/"
    r = requests.get(u, timeout=120)
    fs = re.findall(r'href="([^"]+series_matrix[^"]*)"', r.text)
    print("==", g, r.status_code, fs[:3])
    if not fs:
        continue
    t = gzip.decompress(requests.get(u + fs[0], timeout=600).content).decode("latin-1")
    n = 0
    for line in t.splitlines():
        if line.startswith(("!Series_title", "!Series_relation", "!Series_overall_design", "!Series_platform_id")):
            print("  ", line[:300])
        if line.startswith(("!Sample_relation", "!Sample_source_name_ch1", "!Sample_library_strategy", "!Sample_extract_protocol_ch1")):
            print("  ", line[:300])
            n += 1
        if line.startswith("!series_matrix_table_begin"):
            break
