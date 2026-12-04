"""Main figure: LAMP2 isoforms in isolated tumour epithelium.
  A  GSE35602 microdissected epithelium: LAMP2B and LAMP2A, tumour vs normal
  B  GSE35602 isoform balance by compartment (epithelium / stroma)
  C  GSE21510 laser-captured cancer cells vs whole tumour vs whole normal mucosa
Supplementary: GSE39396 sorted tumour compartments (LAMP2A probe near background).

Usage: python -I scripts/fig_compartments.py <project_root>
Outputs: results/figures/lamp2_compartments.png, results/figures/supp_sorted_compartments.png,
         results/lamp2a/compartments/GSE21510_tests.tsv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geo_series  # noqa: E402

ROOT = Path(sys.argv[1])
C = ROOT / "results/lamp2a/compartments"
FIG = ROOT / "results/figures"
BLUE, ORANGE, GREY, AQUA, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#cccccc", "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})
rng = np.random.default_rng(2)
YL = "log2 LAMP2B - log2 LAMP2A"


def strip(ax, x, v, c, s=22):
    v = np.asarray(v, float)
    ax.scatter(x + rng.uniform(-0.12, 0.12, len(v)), v, s=s, color=c, alpha=0.6, lw=0)
    ax.plot([x - 0.25, x + 0.25], [np.median(v)] * 2, color=INK, lw=2)


def note(ax, txt):
    ax.text(0.5, 0.98, txt, transform=ax.transAxes, ha="center", va="top", fontsize=8, color=INK2)


t = pd.read_csv(C / "GSE35602_lcm_lamp2.tsv", sep="\t", index_col=0)
s = pd.read_csv(C / "GSE39396_sorted_lamp2.tsv", sep="\t", index_col=0)

# GSE21510
m, e, _ = geo_series.load(ROOT / "data/raw/geo_arrays/GSE21510/GSE21510_series_matrix.txt.gz", ["226671_at", "200821_at"])
e = e.rename(index={"226671_at": "A", "200821_at": "B"}).T
if e.max().max() > 50:
    e = np.log2(e.clip(lower=1))
g = m.join(e)
g["BA"] = g.B - g.A
grp = {"normal, homogenized": "Normal mucosa\n(whole)", "cancer, LCM": "Cancer cells\n(laser-captured)",
       "cancer, homogenized": "Tumour\n(whole)"}
tests = []
for a_, b_ in [("cancer, LCM", "normal, homogenized"), ("cancer, homogenized", "normal, homogenized"),
               ("cancer, homogenized", "cancer, LCM")]:
    x, y = g[g.ch_tissue == a_].BA, g[g.ch_tissue == b_].BA
    tests.append(dict(group1=a_, group0=b_, n1=len(x), n0=len(y), median_diff=x.median() - y.median(),
                      p_mwu=stats.mannwhitneyu(x, y).pvalue))
T = pd.DataFrame(tests)
T.to_csv(C / "GSE21510_tests.tsv", sep="\t", index=False)
print(T.round(4).to_string(index=False))

fig, axs = plt.subplots(1, 3, figsize=(14, 4.8))
ax = axs[0]
for i, feat in enumerate(["LAMP2B", "LAMP2A"]):
    strip(ax, i * 2.4, t[(t.tissue == "normal") & (t.comp == "epithelium")][feat], BLUE)
    strip(ax, i * 2.4 + 1, t[(t.tissue == "tumour") & (t.comp == "epithelium")][feat], ORANGE)
ax.set_xticks([0, 1, 2.4, 3.4], ["Normal\nepith. (4)", "Tumour\nepith. (13)", "Normal\nepith. (4)", "Tumour\nepith. (13)"])
ax.text(0.5, 1.02, "LAMP2B  (p = 0.0008)", transform=ax.get_xaxis_transform(), ha="center", fontsize=8.5, color=INK)
ax.text(2.9, 1.02, "LAMP2A  (p = 0.10)", transform=ax.get_xaxis_transform(), ha="center", fontsize=8.5, color=INK)
ax.set_ylabel("log2 expression (array-normalised)")
ax.set_title("A  Microdissected epithelium (GSE35602)", pad=18)

ax = axs[1]
order = [("normal", "epithelium"), ("tumour", "epithelium"), ("normal", "stroma"), ("tumour", "stroma")]
for i, (ti, co) in enumerate(order):
    strip(ax, i, t[(t.tissue == ti) & (t.comp == co)].B_minus_A, BLUE if ti == "normal" else ORANGE)
ax.axhline(0, color="#dddddd", lw=1, zorder=0)
ax.set_xticks(range(4), ["Normal\nepith. (4)", "Tumour\nepith. (13)", "Normal\nstroma (4)", "Tumour\nstroma (13)"])
ax.set_ylabel(YL)
ax.set_ylim(-1.9, 1.9)
ax.set_title("B  Isoform balance by compartment (GSE35602)")
note(ax, "tumour vs normal epithelium +0.74 (p = 0.16; 4 normals)\nstroma leans further toward B than epithelium")

ax = axs[2]
lab = ["normal, homogenized", "cancer, LCM", "cancer, homogenized"]
for i, k in enumerate(lab):
    strip(ax, i, g[g.ch_tissue == k].BA, [BLUE, ORANGE, "#b34a12"][i], s=14)
ax.set_xticks(range(3), [f"{grp[k]}\n(n={int((g.ch_tissue == k).sum())})" for k in lab])
ax.set_ylabel(YL)
ax.set_ylim(g.BA.min() - 0.3, g.BA.max() + 1.1)
ax.set_title("C  Cancer cells vs whole tissue (GSE21510)")
r = T.set_index(["group1", "group0"])
note(ax, f"cancer cells vs normal: {r.loc[('cancer, LCM','normal, homogenized'),'median_diff']:+.2f} "
         f"(p = {r.loc[('cancer, LCM','normal, homogenized'),'p_mwu']:.0e})\n"
         f"whole tumour vs cancer cells: {r.loc[('cancer, homogenized','cancer, LCM'),'median_diff']:+.2f} "
         f"(p = {r.loc[('cancer, homogenized','cancer, LCM'),'p_mwu']:.0e})")
fig.tight_layout(w_pad=3)
fig.savefig(FIG / "lamp2_compartments.png", dpi=170, facecolor="white")

# supplementary
fig, ax = plt.subplots(1, 2, figsize=(10, 4.4))
pops = ["epithelial (EPCAM+)", "fibroblasts (FAP+)", "endothelial (CD31+)", "leukocytes (CD45+)"]
for i, p in enumerate(pops):
    strip(ax[0], i, s[s["pop"] == p].B_minus_A, [ORANGE, AQUA, AQUA, GREY][i])
ax[0].axhline(0, color="#dddddd", lw=1, zorder=0)
ax[0].set_xticks(range(4), ["Cancer\nepith.", "Fibro-\nblasts", "Endo-\nthelial", "Immune"])
ax[0].set_ylabel(YL)
ax[0].set_ylim(-0.7, 2.5)
ax[0].set_title("A  Sorted tumour compartments (GSE39396)")
note(ax[0], "6 patients; no normal tissue; differences n.s.")
for i, p in enumerate(pops):
    strip(ax[1], i * 2.4, s[s["pop"] == p].LAMP2A, GREY)
    strip(ax[1], i * 2.4 + 1, s[s["pop"] == p].LAMP2B, BLUE)
ax[1].set_xticks([i * 2.4 + 0.5 for i in range(4)], ["Cancer epith.", "Fibroblasts", "Endothelial", "Immune"])
ax[1].axhspan(0, 2.18, color="#f4f4f4", zorder=0)
ax[1].set_ylabel("log2 RMA signal")
ax[1].set_title("B  Probe signal: LAMP2A (grey), LAMP2B (blue)")
note(ax[1], "shaded = below the array's 25th percentile (2.2; median 3.1)\nLAMP2A sits in the lowest-signal range in every sample")
fig.tight_layout(w_pad=3)
fig.savefig(FIG / "supp_sorted_compartments.png", dpi=170, facecolor="white")
print("saved")
