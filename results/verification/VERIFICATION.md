# Verification pass: LAMP2 isoform analysis

Date: 2026-12-04. All checks are computational; scripts are in `scripts/verify_*.py`, `scripts/mouse_*.py`.

## Summary

| # | Check | Result |
|---|---|---|
| 1 | Junction coordinates vs Ensembl | **Pass.** A/B/C introns match Ensembl GRCh38; protein tails confirm identity (A …GLKHHHAGYEQF, B …GRRKSYAGYQTL, C …GRRKSRTGYQSV) |
| 2 | Independent re-derivation of TCGA shift | **Pass.** Per-sample counts identical (719/719); paired shift +0.95 to +1.04 log2 at every read threshold (5–40), 41–42/49 pairs up |
| 3 | Sample labels | **Pass.** TCGA tumour/normal labels consistent across 3 metadata fields (0 disagreements); MuSC proteomics groups match depositor metadata exactly; GNS166 groups from depositor names, LAMP2 down in knockdown |
| 4 | Statistics review (organoids) | **Pass, with one correction.** WNT/APC effects hold under within-study permutation and quasi-binomial GLM; the two Michels studies are distinct samples. Culture comparison holds like-for-like. One weaker result (APC effect under high WNT) |
| 5 | Mouse replication | **Mostly replicates.** 7 of 11 Apc/WNT contrasts show a clear effect in the predicted direction (p < 0.05, about ±1 log2); the other 4 are small or flat, none reversed. Apc restoration in polyps showed no change |

## Details

### 1. Coordinates (`verify_coordinates.py`)
Ensembl human LAMP2 transcripts were fetched live and the exon8→last-exon intron recomputed.
All three hard-coded junctions match the canonical transcripts (ENST00000200639 = A,
ENST00000371335 = B, ENST00000434600 = C). Mouse Lamp2 junctions were derived the same way
(GRCm39) and lifted to GRCm38 via Ensembl's map endpoint: A 38405572–38424266, B 38421852–38424266.

### 2. TCGA re-derivation (`verify_tcga_rederive.py`)
New code using Ensembl-derived coordinates, an unfiltered region query with strand checked,
file-level sample labels, and pairing by GDC case UUID.
- Per-sample A and B counts identical to the original pipeline for all 719 overlapping samples.
- Paired shift: +1.03 log2 (≥10 reads, 49 pairs), stable from ≥5 to ≥40 reads and with either
  aliquot choice.
- Minor note: originally reported "86% up" (42/49) includes 14 FFPE samples; excluding FFPE gives
  41/49 (84%). Same conclusion.
- Unpaired: tumour median B share 0.278 (n=651) vs normal 0.173 (n=51), p = 5e-12.

### 3. Labels
- TCGA: barcode sample code (01/11) vs CGC sample type: 0 disagreements over 723 files.
- PXD069565 (MuSC): depositor metadata (`CMA213_Metadata.xlsx`): WT = A01–F01, Lamp2a-KO = G01, H01,
  A02–D02, which is identical to the inferred grouping. Note: total LAMP2 protein group is *up* in KO
  (+0.65 log2) while the LAMP2A-specific group disappears, consistent with compensation by other
  isoforms; this does not affect the cargo analysis.
- PXD027069 (GNS166): LAMP2 protein −0.54, mRNA −1.36 in shLAMP2A, consistent with knockdown.

### 4. Organoid statistics (`verify_organoid_stats.py`)
| Contrast (normal colon organoids) | Original | Within-study permutation | Quasi-binomial GLM (study fixed effect) |
|---|---|---|---|
| WT: high vs no WNT | +1.21, p=0.02 | +1.00, p=0.015 | +1.11, p=0.003 |
| No WNT: APC-mutant vs WT | +1.54, p=0.0004 | +1.39, p=0.0007 | +1.24, p=0.002 |
| High WNT: APC-mutant vs WT | +0.47, p=0.19 | +0.54, p=0.05 | +0.34, p=0.13 |

Both studies show the same direction separately. Culture comparison restricted to paediatric
samples (fetal excluded): purified epithelium 0.267 vs organoids 0.150 (p=0.004); sigmoid colon
0.379 vs 0.155 (p=0.013). An alias-based fetal/segment rule in the first draft of this check was
wrong; it was replaced by the depositor's developmental-stage field.

### 5. Mouse replication (`mouse_lamp2_junctions.py`, `mouse_contrasts.py`)
Every Apc/WNT contrast available in 11 recount3 mouse studies (found via ENA search) is reported:

| Study | Contrast | B share (1 vs 0) | log2 odds | p (GLM) |
|---|---|---|---|---|
| SRP044220 | ApcMin adenoma vs ApcMin crypts | 0.36 vs 0.18 | +1.11 | 0.045 |
| SRP044220 | ApcMin;Rad21 adenoma vs crypts | 0.44 vs 0.26 | +1.10 | 0.005 |
| ERP113260 | Villin-CreER Apc fl/fl vs WT (in vivo) | 0.36 vs 0.17 | +1.48 | 0.005 |
| ERP113260 | Apc fl/fl + Bcl9/9l KO vs Apc fl/fl | 0.25 vs 0.36 | −0.82 | 0.021 |
| ERP113260 | Ctnnb1 ex3 vs WT | 0.15 vs 0.17 | +0.29 | 0.63 |
| SRP105299 | Apc Δ/Δ organoids (EN) vs WT (ENR) | 0.55 vs 0.36 | +1.09 | <0.001 |
| SRP187419 | Apc-mutant vs WT organoids, E medium | 0.62 vs 0.46 | +0.22 | 0.74 |
| SRP187419 | Ctnnb1 S33F vs WT organoids, E medium | 0.69 vs 0.46 | +1.06 | 0.006 |
| SRP187419 | WT organoids ENR vs E | 0.63 vs 0.46 | +0.50 | 0.20 |
| SRP226828 | ApcMin/Min vs WT organoids | 0.79 vs 0.63 | +1.29 | 0.003 |
| SRP056447 | shApc ON vs Apc restored, colon polyps | 0.47 vs 0.46 | +0.05 | 0.79 |

Reading: Apc loss raises Lamp2b in vivo and in organoids, and blocking WNT transcriptional output
(Bcl9/9l deletion) lowers it again. The most direct causal test, Apc restoration in established polyps
(Dow et al.), showed **no change**, so the shift may not reverse quickly, or may need more than WNT.
Caveats: n=3 per group in several studies; SRP105299 compares different media (bias runs against
the hypothesis, since ENR contains R-spondin); absolute shares differ between studies (library prep),
so only within-study contrasts are meaningful. Contrasts were chosen after seeing the sample tables,
but all available Apc/WNT contrasts in the retrieved studies are listed, including nulls.

## What remains unverified
- Any functional consequence (CMA activity, metabolism) of the isoform shift: needs experiments.
- The APC association inside human tumours: only significant after composition adjustment (p≈0.02);
  treat as exploratory.
- Cell-composition contribution in bulk tumours: still not separated (needs single-cell isoform data).
