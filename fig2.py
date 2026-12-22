"""figDiv.py - Figure 14: divergence of 1:1 orthologues between CW (lineage B), G and DP (both lineage A),
from lineage_divergence.py (pairs_CW_DP.tsv, pairs_CW_G.tsv, pairs_G_DP.tsv)."""
import os
os.makedirs("out", exist_ok=True)
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter
from scipy import stats

plt.rcParams.update({"font.family": "Inter", "font.size": 7.5, "axes.linewidth": 0.7,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})
DARK, GREY = "#333333", "#bbbbbb"
COL = {"CW_DP": "#0072B2", "CW_G": "#009E73", "G_DP": "#D55E00"}
LAB = {"CW_DP": "CW vs DP (B vs A)", "CW_G": "CW vs G (B vs A)", "G_DP": "G vs DP (A vs A)"}
DP_CHR = [68.40, 62.94, 56.54, 53.92, 49.32, 49.16, 43.19, 41.37, 41.33, 39.25,
          36.88, 35.89, 34.73, 33.68, 33.54, 33.21, 32.70, 29.72]

D = {}
for k in COL:
    d = pd.read_csv(f"pairs_{k}.tsv", sep="\t")
    d = d[np.isfinite(d.dS)].copy()
    d["chrn"] = d.dp_locus.str.extract(r"OX2438(\d\d)")[0].astype(int) - 10
    D[k] = d
def clean(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)

fig = plt.figure(figsize=(7.2, 8.0))

# ---------- A: dS distributions ----------
ax = fig.add_axes([0.08, 0.715, 0.38, 0.24])
bins = np.arange(0, 0.41, 0.01)
for k, d in D.items():
    h, _ = np.histogram(d.dS.clip(0, 0.399), bins=bins)
    ax.step(bins[:-1], 100 * h / len(d), where="post", color=COL[k], lw=1.3,
            label=f"{LAB[k]}\n  n = {len(d):,}; median {d.dS.median():.3f}")
ax.set_ylim(0, 12.5)
ax.annotate(f"{100*((D['G_DP'].dS<0.01).mean()):.0f}% at dS < 0.01", xy=(0.006, 12.3), xytext=(0.03, 11.0), fontsize=6.2, color=COL["G_DP"], arrowprops=dict(arrowstyle="->", color=COL["G_DP"], lw=0.7))
ax.set_xlim(0, 0.4); ax.set_xlabel("dS (synonymous substitutions per site)"); ax.set_ylabel("genes (% per 0.01 bin)")
ax.legend(frameon=False, fontsize=6.3, loc="upper right", bbox_to_anchor=(1.0, 0.98), handlelength=1.4)
clean(ax)
ax.set_title("a   Synonymous divergence", loc="left", fontsize=8.5, weight="bold")

# ---------- B: by chromosome ----------
bx = fig.add_axes([0.58, 0.715, 0.39, 0.24])
for k, d in D.items():
    c = d.groupby("chrn").agg(n=("gene", "size"), dS=("dS", "median")).reset_index()
    c["Mb"] = [DP_CHR[i - 1] for i in c.chrn]
    r, p = stats.spearmanr(c.Mb, c.dS)
    bx.scatter(c.Mb, c.dS, s=6 + c.n / 40, color=COL[k], alpha=0.85, lw=0.4, ec="white", zorder=3,
               label=f"{LAB[k].split(' (')[0]}: ρ = {r:.2f} (p = {p:.0e})".replace("e-0", "e-"))
    if k == "CW_DP":
        for _, rr in c.iterrows():
            bx.text(rr.Mb + 0.6, rr.dS, f"{int(rr.chrn)}", fontsize=5.3, va="center", color="#555")
bx.set_xlabel("DP chromosome length (Mb)"); bx.set_ylabel("median dS")
bx.set_ylim(0, 0.27)
bx.legend(frameon=False, fontsize=6.2, loc="lower left", handletextpad=0.2, markerscale=0.8)
clean(bx)
bx.set_title("b   Divergence by chromosome", loc="left", fontsize=8.5, weight="bold")

# ---------- C: three-way ----------
cx = fig.add_axes([0.08, 0.42, 0.38, 0.21])
m = (D["CW_DP"][["gene", "dS"]].rename(columns={"dS": "CW_DP"})
     .merge(D["CW_G"][["gene", "dS"]].rename(columns={"dS": "CW_G"}), on="gene")
     .merge(D["G_DP"][["gene", "dS"]].rename(columns={"dS": "G_DP"}), on="gene"))
cls = [("G ≈ DP\n(dS < 0.03)", m.G_DP < 0.03), ("0.03–0.08", (m.G_DP >= 0.03) & (m.G_DP < 0.08)),
       ("G ≠ DP\n(dS ≥ 0.08)", m.G_DP >= 0.08)]
for i, (name, sel) in enumerate(cls):
    for j, k in enumerate(("CW_DP", "CW_G", "G_DP")):
        v = m.loc[sel, k].values
        b = cx.boxplot([v], positions=[i + (j - 1) * 0.26], widths=0.21, patch_artist=True, showfliers=False,
                       medianprops=dict(color="white", lw=1.2), whiskerprops=dict(color=COL[k], lw=0.8),
                       capprops=dict(color=COL[k], lw=0.8))
        b["boxes"][0].set(facecolor=COL[k], edgecolor=COL[k])
    cx.text(i, 0.335, f"n = {sel.sum():,}", ha="center", fontsize=6.3, color="#444")
cx.set_xticks(range(3)); cx.set_xticklabels([c[0] for c in cls], fontsize=6.6)
cx.set_xlim(-0.55, 2.55); cx.set_ylim(-0.01, 0.35)
cx.set_ylabel("dS"); cx.set_xlabel(f"{len(m):,} genes in all three comparisons, grouped by G–DP dS", fontsize=6.6)
from matplotlib.patches import Patch
cx.legend(handles=[Patch(color=COL[k], label=LAB[k].split(" (")[0]) for k in COL], frameon=False, fontsize=6.2,
          loc="upper left", bbox_to_anchor=(0.535, 0.645), bbox_transform=fig.transFigure)
clean(cx)
cx.set_title("c   One lineage-A pair, two kinds of locus", loc="left", fontsize=8.5, weight="bold")

# ---------- side note for C ----------
near = (D["G_DP"].dS < 0.02).mean()
fig.text(0.535, 0.575, "G vs DP is bimodal:", fontsize=7, weight="bold", va="top")
fig.text(0.535, 0.555,
         f"{100 * near:.0f}% of genes are near-identical (dS < 0.02),\n"
         f"while most others differ almost as much as\nCW does from either lineage-A genome.\n\n"
         f"Where G ≈ DP, CW is equally distant from both\n(median dS {m.loc[m.G_DP < 0.03, 'CW_DP'].median():.3f} and "
         f"{m.loc[m.G_DP < 0.03, 'CW_G'].median():.3f}).\n"
         f"Where G ≠ DP (median {m.loc[m.G_DP >= 0.08, 'G_DP'].median():.3f}), the three genomes\n"
         f"carry roughly equidistant alleles\n(CW–DP {m.loc[m.G_DP >= 0.08, 'CW_DP'].median():.3f}, "
         f"CW–G {m.loc[m.G_DP >= 0.08, 'CW_G'].median():.3f}).",
         fontsize=6.6, va="top", color="#222", linespacing=1.35)

# ---------- D: families ----------
dx = fig.add_axes([0.27, 0.125, 0.44, 0.195])
W = {k: d[(d.dS > 0.005) & np.isfinite(d.dN_dS)].copy() for k, d in D.items() if k != "CW_G"}
F = {k: w.assign(family=w.family.str.split(";")).explode("family").query("family != '-'") for k, w in W.items()}
labs = (F["CW_DP"].groupby("family").dN_dS.agg(["median", "size"]).query("size >= 3")
        .sort_values("median").index.tolist())
for k, off in (("CW_DP", 0.17), ("G_DP", -0.17)):
    bg = W[k].dN_dS; med = bg.median()
    dx.axvline(med, color=COL[k], lw=0.8, ls="--", zorder=1)
    for i, f in enumerate(labs):
        v = F[k][F[k].family == f].dN_dS.values
        if len(v) == 0: continue
        q1, q2, q3 = np.percentile(v, [25, 50, 75])
        dx.plot([q1, q3], [i + off] * 2, color=COL[k], lw=1.0, alpha=0.7, zorder=2)
        dx.scatter([q2], [i + off], s=16, color=COL[k], zorder=3, lw=0)
        pv = stats.mannwhitneyu(v, bg[~W[k].gene.isin(F[k][F[k].family == f].gene)]).pvalue if len(v) >= 3 else 1
        x = 1.03 if k == "CW_DP" else 1.32
        dx.text(x, i, f"{len(v)}" + (f", p = {pv:.2g}" if pv < 0.1 else ""), transform=dx.get_yaxis_transform(),
                fontsize=5.8, va="center", color=COL[k] if pv < 0.05 else "#666")
dx.text(1.03, len(labs) - 0.3, "CW–DP", transform=dx.get_yaxis_transform(), fontsize=6, color=COL["CW_DP"], weight="bold")
dx.text(1.32, len(labs) - 0.3, "G–DP", transform=dx.get_yaxis_transform(), fontsize=6, color=COL["G_DP"], weight="bold")
dx.set_yticks(range(len(labs))); dx.set_yticklabels(labs, fontsize=6.6)
dx.set_xscale("log"); dx.set_xlim(0.004, 1.2); dx.set_ylim(-0.6, len(labs) - 0.4)
dx.xaxis.set_major_locator(FixedLocator([0.01, 0.03, 0.1, 0.3, 1]))
dx.xaxis.set_major_formatter(FixedFormatter(["0.01", "0.03", "0.1", "0.3", "1"]))
dx.xaxis.set_minor_formatter(FixedFormatter([]))
dx.set_xlabel("dN/dS (log scale)")
clean(dx)
dx.set_title("d   Metal- and stress-gene families (dN/dS)", loc="left", fontsize=8.5, weight="bold", x=-0.37)

fig.savefig("out/Fig2.png", dpi=300); fig.savefig("out/Fig2.pdf")
print("saved")
