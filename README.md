# LAMP2 isoform switching in colorectal cancer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24846457.svg)](https://doi.org/10.5281/zenodo.24846457)

Code and result tables for the manuscript:

> **Colorectal cancer shifts LAMP2 away from the chaperone-mediated autophagy receptor: a WNT-linked isoform switch hidden from isoform-blind analyses**
> Abdullah Hayder Flaih (ORCID [0009-0000-9003-7840](https://orcid.org/0009-0000-9003-7840)), Department of Biology, College of Sciences, Salahaddin University-Erbil, Erbil, Iraq

All analyses are computational and use public data only (TCGA, GTEx, GEO, PRIDE, recount3/Snaptron). No CMA flux or protein measurements were made.

**Cite:** please cite the Zenodo record for this repository, [doi:10.5281/zenodo.24846457](https://doi.org/10.5281/zenodo.24846457), and the manuscript once published. See `CITATION.cff`.

**Licence:** code MIT (`LICENSE`); result tables and figures CC BY 4.0.

---

## Scripts and results

All analyses are in Python 3 (pandas, NumPy, SciPy, requests, matplotlib). Every script takes the project root as its argument and is run with isolated mode, e.g.:

```
python -I scripts/lamp2_junctions.py .
```

Raw downloads go to `data/raw/` (not included; the scripts re-download them from public sources). Results go to `results/`.

## Run order and what each script does

| Step | Script | What it does | Main outputs |
|---|---|---|---|
| 1 | `fetch_xena_isoforms.py` | UCSC Xena (Toil) isoform TPM for LAMP2A/B/C, marker genes, phenotype | `data/raw/xena/` |
| 2 | `lamp2a_isoform_crc.py` | TCGA CRC isoform levels: groups, paired tumour-normal, survival | `results/lamp2a/*.tsv` |
| 3 | `map_lamp2_probes.py` | Ensembl BioMart: array probes specific to LAMP2A / LAMP2B | `data/raw/lamp2_probe_map.tsv` |
| 4 | `geo_series.py` | Helper: parse GEO series-matrix files (imported by others) | - |
| 5 | `validate_lamp2_isoform_switch.py` | Array replication (GSE32323, GSE21510, GSE39582, GSE9348) and survival (GSE39582, GSE17536) | `results/lamp2a/validation/` |
| 6 | `lamp2_pancancer.py` | Paired tumour-normal isoform shift across TCGA cancer types | `results/lamp2a/validation/pancancer_paired.tsv` |
| 7 | `lamp2_junctions.py` | Snaptron splice-junction counts (exon 8 to 9A/9B/9C), TCGA + GTEx, paired and pan-cancer | `results/lamp2a/junctions/` |
| 8 | `fetch_xena_crc_genes.py` | Genome-wide gene TPM for CRC samples (for driver screens) | `data/raw/xena/crc_gene_tpm.tsv.gz` |
| 9 | `lamp2_switch_drivers.py` | Driver screen on the RSEM isoform ratio | `results/lamp2a/drivers/` |
| 10 | `lamp2_jx_drivers.py` | GTEx tissue LAMP2B share, composition-adjusted paired shift, driver screen on junction ratio | `results/lamp2a/drivers/` |
| 11 | `find_organoid_studies.py` | Find colorectal organoid RNA-seq in Snaptron (srav3h) | `data/raw/snaptron/` |
| 12 | `lamp2_organoids.py` | Organoid tests: paired tumour/normal, WNT/APC, purified epithelium vs organoids | `results/lamp2a/organoids/` |
| 13 | `lamp2_apc.py` | TCGA: LAMP2B by APC status, adjusted models | `results/lamp2a/apc/` |
| 14 | `find_sc_studies.py` | Search for full-length single-cell CRC data in Snaptron | `results/lamp2a/singlecell/` |
| 15 | `geo_raw_links.py`, `ena_size_check.py`, `check_array_scale.py` | Helpers: check raw-data availability and array value scales | printed only |
| 16 | `lamp2_compartments.py` | Microdissected epithelium/stroma (GSE35602) and sorted compartments (GSE39396) | `results/lamp2a/compartments/` |
| 17 | `fig_lamp2_story.py` | Figure 1 (six panels) | `results/figures/lamp2_story.png/.pdf` |
| 18 | `fig_compartments.py` | Figure 2 + Supplementary Figure S1; GSE21510 tests | `results/figures/`, `results/lamp2a/compartments/GSE21510_tests.tsv` |

## Verification scripts

| Script | What it checks | Outputs |
|---|---|---|
| `verify_coordinates.py` | LAMP2 junction coordinates and isoform identity from Ensembl (human, mouse) | `results/verification/lamp2_coordinates.json` |
| `verify_tcga_rederive.py` | Independent re-derivation of the TCGA paired shift; label checks | `results/verification/tcga_rederived_*.tsv` |
| `read_xlsx.py` | Helper: read depositor metadata (.xlsx) without extra packages | printed only |
| `verify_organoid_stats.py` | Stricter organoid statistics (permutation, quasi-binomial), like-for-like culture comparison | printed only |
| `ena_mouse_wnt_studies.py` | Find mouse intestinal Apc/Wnt studies on ENA | `data/raw/snaptron/ena_mouse_wnt_studies.tsv` |
| `mouse_lamp2_search.py` | Attempted Snaptron mouse metadata search (endpoint unreliable; superseded by the next two) | - |
| `mouse_lamp2_junctions.py` | Mouse Lamp2 junction counts + recount3 metadata | `results/verification/mouse_lamp2_junctions.tsv` |
| `mouse_contrasts.py` | All 11 mouse Apc/Wnt contrasts | `results/verification/mouse_contrasts.tsv` |

The full verification write-up is `results/verification/VERIFICATION.md`.

## Key definitions

- LAMP2B share = B / (A + B) junction reads; ratio = log2((B + 0.5) / (A + 0.5)); samples need at least 10 A+B reads.
- Human (GRCh38) junction introns: B 120439294-120441729, A 120431463-120441729, C 120428627-120441729.
- Mouse (GRCm38): A 38405572-38424266, B 38421852-38424266.
- Array probes: LAMP2A = 226671_at / A_24_P396231; LAMP2B = 200821_at / A_23_P416608 (HT PM arrays use the `_PM_at` suffix).
