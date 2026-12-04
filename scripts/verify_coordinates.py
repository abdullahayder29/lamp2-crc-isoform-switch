"""Verification 1: recompute LAMP2 exon8 -> last-exon junction coordinates from Ensembl
(human GRCh38 and mouse GRCm38/GRCm39) instead of trusting hard-coded values, and identify
each isoform by its protein C-terminus (LAMP2A tail ends ...GYEQF; LAMP2B ...VQAY? checked live).

Usage: python -I scripts/verify_coordinates.py <project_root>
"""
import json
import sys
from pathlib import Path

import requests

ROOT = Path(sys.argv[1])
OUT = ROOT / "results/verification"
OUT.mkdir(parents=True, exist_ok=True)
HARD = {"B": (120439294, 120441729), "A": (120431463, 120441729), "C": (120428627, 120441729)}


def ens(server, path, **params):
    r = requests.get(server + path, params=params, headers={"Content-Type": "application/json"}, timeout=120)
    r.raise_for_status()
    return r.json()


def junctions(species, server):
    g = ens(server, f"/lookup/symbol/{species}/{'LAMP2' if species == 'homo_sapiens' else 'Lamp2'}", expand=1)
    out = []
    for t in g["Transcript"]:
        if t.get("biotype") != "protein_coding":
            continue
        ex = sorted(t["Exon"], key=lambda e: -e["start"])  # minus strand: 5'->3' = descending
        if t["strand"] != -1 or len(ex) < 2:
            continue
        last, prev = ex[-1], ex[-2]
        intron = (last["end"] + 1, prev["start"] - 1)  # Snaptron-style intron start/end (1-based, inclusive)
        seq = ens(server, f"/sequence/id/{t['id']}", type="protein")["seq"]
        out.append(dict(transcript=t["id"], name=t.get("display_name"), chrom=g["seq_region_name"],
                        intron_start=intron[0], intron_end=intron[1], last_exon=(last["start"], last["end"]),
                        c_term=seq[-12:], length=len(seq)))
    return g["assembly_name"], out


res = {}
asm, hs = junctions("homo_sapiens", "https://rest.ensembl.org")
print(f"Human ({asm}) protein-coding LAMP2 transcripts:")
for r in hs:
    print(f"  {r['transcript']} {r['name']:12s} intron {r['intron_start']}-{r['intron_end']}  C-term ...{r['c_term']}  len {r['length']}")
res["human"] = hs

# match hard-coded junctions to Ensembl
ok = True
for iso, (s, e) in HARD.items():
    hit = [r for r in hs if r["intron_start"] == s and r["intron_end"] == e]
    print(f"  hard-coded {iso} {s}-{e}: {'MATCH ' + ', '.join(h['transcript'] + ' ...' + h['c_term'] for h in hit) if hit else 'NO MATCH'}")
    ok &= bool(hit)
# LAMP2A identity by its known lysosomal tail (GLKHHHAGYEQF) -> must be the 'A' junction
a_tx = [r for r in hs if r["c_term"].endswith("GYEQF")]
print("  transcripts with the LAMP2A tail (…GYEQF):", [(r["transcript"], r["intron_start"]) for r in a_tx])

# mouse: recount3 mouse (srav1m) is on GRCm38 -> use the GRCm38 archive server
for label, server in [("mouse_GRCm38", "https://nov2020.rest.ensembl.org"), ("mouse_GRCm39", "https://rest.ensembl.org")]:
    try:
        asm, mm = junctions("mus_musculus", server)
    except Exception as ex:  # archive servers are sometimes down
        print(label, "failed:", ex)
        continue
    print(f"\nMouse ({asm}) protein-coding Lamp2 transcripts:")
    for r in mm:
        print(f"  {r['transcript']} {r['name']:12s} chr{r['chrom']} intron {r['intron_start']}-{r['intron_end']}  C-term ...{r['c_term']}")
    res[label] = mm
(OUT / "lamp2_coordinates.json").write_text(json.dumps(res, indent=1, default=str))
print("\nHuman hard-coded coordinates all verified:", ok)
