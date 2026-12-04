"""Six-panel summary figure of the LAMP2 isoform analysis (junction-based LAMP2B share).

Usage: python -I scripts/fig_lamp2_story.py <project_root>
Output: results/figures/lamp2_story.png (+ .pdf)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(sys.argv[1])
FIG = ROOT / "results/figures"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#9c9c9c"
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#cccccc", "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
                     "axes.titlecolor": INK})
rng = np.random.default_rng(1)


def jitter(n, w=0.12):
    return rng.uniform(-w, w, n)


def strip(ax, x, vals, color, label=None):
    vals = np.asarray(vals, float)
    ax.scatter(x + jitter(len(vals)), vals, s=14, color=color, alpha=0.55, lw=0, label=label)
    ax.plot([x - 0.25, x + 0.25], [np.median(vals)] * 2, color=INK, lw=2, solid_capstyle="round")


def pct(ax):
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.grid(axis="y", color="#eeeeee", lw=0.8)
    ax.set_axisbelow(True)


fig, axs = plt.subplots(2, 3, figsize=(14, 8.6))
J = ROOT / "results/lamp2a/junctions"

# ---- A: tissue paired tumour vs normal
ax = axs[0, 0]
t = pd.read_csv(J / "tcga_crc_lamp2_junctions.tsv", sep="\t", index_col=0)
t = t[t.AB >= 10]
t["patient"] = t.barcode.astype(str).str[:12]
w = t.groupby(["patient", "group"]).B_share_jx.mean().unstack().dropna()
for _, r in w.iterrows():
    up = r["TCGA tumour"] > r["TCGA adjacent normal"]
    ax.plot([0, 1], [r["TCGA adjacent normal"], r["TCGA tumour"]], color=ORANGE if up else BLUE, alpha=0.45, lw=1)
ax.plot([0, 1], [w["TCGA adjacent normal"].median(), w["TCGA tumour"].median()], color=INK, lw=2.5, marker="o")
ax.set_xticks([0, 1], ["Adjacent normal", "Tumour"])
ax.set_xlim(-0.3, 1.3)
ax.set_ylabel("LAMP2B share of LAMP2 (junction reads)")
ax.set_title("A  Colorectal tumours shift toward LAMP2B")
ax.text(0.5, 0.97, f"TCGA, {len(w)} matched pairs; {int((w['TCGA tumour'] > w['TCGA adjacent normal']).sum())} go up\n"
        "orange = up, blue = down, black = median", transform=ax.transAxes, ha="center", va="top", color=INK2, fontsize=8)
pct(ax)

# ---- B: GTEx tissues
ax = axs[0, 1]
g = pd.read_csv(ROOT / "results/lamp2a/drivers/gtex_tissue_B_share.tsv", sep="\t", index_col=0)
pick = ["Muscle - Skeletal", "Cells - EBV-transformed lymphocytes", "Whole Blood", "Brain - Cortex",
        "Colon - Sigmoid", "Colon - Transverse", "Small Intestine - Terminal Ileum", "Stomach",
        "Lung", "Kidney - Cortex", "Liver"]
g = g.loc[[p for p in pick if p in g.index]].sort_values("B_share")
cols = [BLUE if "Colon" in i else GREY for i in g.index]
ax.barh(range(len(g)), g.B_share, color=cols, height=0.7)
ax.set_yticks(range(len(g)), [i.replace("Cells - EBV-transformed lymphocytes", "Lymphoblastoid cells") for i in g.index], fontsize=8)
for i, v in enumerate(g.B_share):
    ax.text(v + 0.01, i, f"{v:.0%}", va="center", fontsize=7.5, color=INK2)
ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
ax.set_xlim(0, 1)
ax.set_xlabel("LAMP2B share (GTEx, median)")
ax.set_title("B  Cell types differ a lot, so cell mix matters")

# ---- C: paired organoids
ax = axs[0, 2]
o = pd.read_csv(ROOT / "results/lamp2a/organoids/organoid_lamp2_junctions.tsv", sep="\t", index_col=0, dtype={"study_acc": str})
d = o[o.study_acc == "SRP111061"].copy()
d["patient"] = d.sample_title.str.extract(r"P\s*(\d+)")[0]
d["tissue"] = np.where(d.sample_attributes.str.lower().str.contains("tumor left"), "tumour", "normal")
d["tr"] = np.where(d.sample_attributes.str.lower().str.contains("vehicle"), "vehicle", "vitamin D")
for k, (tr, off) in enumerate([("vehicle", 0), ("vitamin D", 2.2)]):
    ww = d[d.tr == tr].pivot_table(index="patient", columns="tissue", values="B_share")
    for _, r in ww.iterrows():
        ax.plot([off, off + 1], [r.normal, r.tumour], color=ORANGE if r.tumour > r.normal else BLUE, alpha=0.7, lw=1.2, marker="o", ms=3)
    ax.plot([off, off + 1], [ww.normal.median(), ww.tumour.median()], color=INK, lw=2.5)
    n_up = int((ww.tumour > ww.normal).sum())
    ax.text(off + 0.5, 0.95, f"{tr}\n{n_up}/6 up", ha="center", va="top", transform=ax.get_xaxis_transform(), fontsize=8, color=INK2)
ax.set_xticks([0, 1, 2.2, 3.2], ["Normal", "Tumour", "Normal", "Tumour"])
ax.set_xlim(-0.4, 3.6)
ax.set_ylim(0, 0.85)
ax.set_ylabel("LAMP2B share")
ax.set_title("C  Paired organoids (n=6): underpowered")
pct(ax)

# ---- D: WNT / APC in normal organoids
ax = axs[1, 0]
m = o[o.study_acc.isin(["SRP181859", "SRP181198"]) & (o.AB >= 10)].copy()
a = m.sample_attributes.str.lower()
m["wnt"] = a.str.extract(r"wnt in medium;;([^|]*)")[0]
m["apc"] = np.where(a.str.contains("mutation status;;apc"), "APC", "WT")
xs = {("WT", "no"): 0, ("WT", "low"): 1, ("WT", "high"): 2, ("APC", "no"): 3.5, ("APC", "low"): 4.5, ("APC", "high"): 5.5}
for (ap, wn), x in xs.items():
    v = m[(m.apc == ap) & (m.wnt == wn)].B_share
    if len(v):
        strip(ax, x, v, BLUE if ap == "WT" else ORANGE)
ax.set_xticks(list(xs.values()), ["no", "low", "high"] * 2)
ax.text(1, 0.86, "Wild-type", ha="center", transform=ax.get_xaxis_transform(), color=INK, fontsize=8.5, weight="bold")
ax.text(4.5, 0.86, "APC-mutant", ha="center", transform=ax.get_xaxis_transform(), color=INK, fontsize=8.5, weight="bold")
ax.set_xlabel("WNT in culture medium")
ax.set_ylabel("LAMP2B share")
ax.set_ylim(0, 0.65)
ax.set_title("D  Pure epithelium: WNT and APC loss raise LAMP2B")
ax.text(0.02, 0.97, "2 independent experiments pooled; bar = median", transform=ax.transAxes, va="top", fontsize=8, color=INK2)
pct(ax)

# ---- E: purified epithelium vs organoids
ax = axs[1, 1]
e = o[(o.study_acc == "ERP016816") & (o.AB >= 10)].copy()
e["kind"] = np.where(e.sample_attributes.str.lower().str.contains("biosource type;;organoid"), "organoid", "purified")
strip(ax, 0, e[e.kind == "purified"].B_share, AQUA)
strip(ax, 1, e[e.kind == "organoid"].B_share, GREY)
ax.set_xticks([0, 1], ["Freshly purified\nepithelium", "Organoids\n(same study)"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("LAMP2B share")
ax.set_title("E  Culture does not inflate LAMP2B")
ax.set_ylim(0, 0.72)
ax.text(0.5, 0.97, "p = 0.001; bar = median", transform=ax.transAxes, ha="center", va="top", fontsize=8, color=INK2)
pct(ax)

# ---- F: APC in TCGA tumours
ax = axs[1, 2]
s = pd.read_csv(ROOT / "results/lamp2a/apc/apc_lamp2_samples.tsv", sep="\t", index_col=0)
s = s[~s.hyper]
strip(ax, 0, s[s.APC == "APC-wt"].B_share_jx, BLUE)
strip(ax, 1, s[s.APC == "APC-truncated"].B_share_jx, ORANGE)
mods = pd.read_csv(ROOT / "results/lamp2a/apc/apc_models.tsv", sep="\t")
adj = mods[mods.model.str.startswith("MSS only")].iloc[0]
med = mods[mods.model.str.startswith("full")].iloc[0]
ax.set_xticks([0, 1], [f"APC wild-type\n(n={int((s.APC=='APC-wt').sum())})",
                       f"APC truncated\n(n={int((s.APC=='APC-truncated').sum())})"])
ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("LAMP2B share")
ax.set_title("F  TCGA MSS tumours: small APC effect")
ax.text(0.5, 0.97, f"raw: no clear difference (p = 0.37)\nafter cell-mix adjustment: +{adj.coef:.2f} log2, p = {adj.p:.3f}\n"
        f"gone once WNT-target score added (p = {med.p:.2f})", transform=ax.transAxes, ha="center", va="top", fontsize=8, color=INK2)
ax.set_ylim(0, 1.0)
pct(ax)

fig.tight_layout(h_pad=3)
fig.savefig(FIG / "lamp2_story.png", dpi=170, facecolor="white")
fig.savefig(FIG / "lamp2_story.pdf", facecolor="white")
print("saved", FIG / "lamp2_story.png")


