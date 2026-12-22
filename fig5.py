"""Fig 5: lineage differences confirmed in CW HiFi reads (values from read_check / clip_check outputs, 12 Dec 2026)."""
import os
os.makedirs("out", exist_ok=True)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow, FancyBboxPatch
plt.rcParams.update({"font.family": "Inter", "font.size": 7, "axes.linewidth": 0.7})
CW, DP, G, ACC, GREY = "#E69F00", "#0072B2", "#009E73", "#D55E00", "#999999"
fig = plt.figure(figsize=(7.2, 8.4))
def lab(x, y, L, t): fig.text(x, y, L, fontsize=10, weight="bold"); fig.text(x + 0.03, y, t, fontsize=8.5, weight="bold")
def clean(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---------- A: ATP7-B ----------
lab(0.01, 0.965, "a", "ATP7-B: two premature stops in lineage B")
ax = fig.add_axes([0.03, 0.70, 0.50, 0.24]); ax.axis("off"); ax.set_xlim(-170, 720); ax.set_ylim(-0.5, 6.4)
# protein bar on top
yb = 5.6
ax.add_patch(Rectangle((1, yb - 0.18), 701, 0.36, fc="#eeeeee", ec="#999", lw=0.5))
for a, b, n, c in ((5, 102, "TM", "#bfd7ea"), (130, 218, "A domain", "#d9ead3"), (336, 609, "P/N domains", "#fde9c9")):
    ax.add_patch(Rectangle((a, yb - 0.18), b - a, 0.36, fc=c, ec="#999", lw=0.5))
    ax.text((a + b) / 2, yb + 0.33, n, ha="center", fontsize=5.8, color="#555")
for p, m, ha in ((297, "CPC", "right"), (341, "DKTGT", "left")):
    ax.plot([p, p], [yb - 0.18, yb + 0.18], color="#555", lw=0.8); ax.text(p + (-4 if ha == "right" else 4), yb - 0.45, m, ha=ha, fontsize=5.4, color="#555", va="top")
ax.text(-10, yb, "702-aa core", ha="right", va="center", fontsize=6.2, color="#555")
ax.plot([448, 448], [yb - 0.6, 0.0], color=ACC, lw=0.6, ls=":"); ax.plot([463, 463], [yb - 0.6, 0.0], color=ACC, lw=0.6, ls=":")
ax.text(455, yb - 0.95, "448  463", ha="center", fontsize=6, color=ACC, weight="bold")
rows = [("DP (lineage A)", DP, (0, 0), "Leu, Leu"), ("G (lineage A)", G, (0, 0), "open"),
        ("CW hap1", CW, (1, 1), "TAA, TGA"), ("CW hap2 assembly", CW, (1, 0), "463 missing*")]
for i, (name, col, (s1, s2), note) in enumerate(rows):
    y = 3.8 - i * 0.95
    ax.plot([1, 702], [y, y], color=col, lw=3.0, solid_capstyle="butt", alpha=0.85)
    ax.text(-10, y, name, ha="right", va="center", fontsize=6.4, color=col if col != CW else "#b07800", weight="bold")
    for s, p in ((s1, 448), (s2, 463)):
        if s: ax.scatter([p], [y], marker="X", s=36, color=ACC, ec="white", lw=0.4, zorder=4)
    ax.text(712, y, note, va="center", fontsize=5.8, color="#444")
y = 3.8 - 4 * 0.95
ax.text(-10, y, "CW HiFi reads", ha="right", va="center", fontsize=6.4, weight="bold", color="#333")
ax.text(455, y, "26 / 26 reads carry each stop", ha="center", va="center", fontsize=6.4, color=ACC, weight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fdeee4", ec=ACC, lw=0.6))
ax.text(-160, -0.45, "* hap2 consensus error: every read carries the codon-463 stop", fontsize=5.6, color="#666", style="italic")

# ---------- B: read depth ----------
lab(0.62, 0.965, "b", "Copy number from read depth")
bx = fig.add_axes([0.72, 0.705, 0.26, 0.225])
cats = [("Haplotig pair\n(control)", [0.55, 0.62], GREY), ("CUTC ×2", [0.76, 0.86], CW), ("SERCA ×2", [0.73, 0.76], CW),
        ("Sigma GST ×4", [1.28, 0.89, 0.76, 0.66], CW)]
bx.axvspan(0.77, 1.07, color="#e8e8e8", zorder=0); bx.text(0.92, 4.38, "single-copy\ncontrols", ha="center", fontsize=5.4, color="#666", va="bottom")
bx.axvline(0.5, color="#bbb", lw=0.6, ls="--"); bx.text(0.5, 4.38, "half\ndepth", ha="center", fontsize=5.4, color="#888", va="bottom")
for i, (n, v, c) in enumerate(cats):
    yy = 3.6 - i
    bx.scatter(v, [yy] * len(v), s=22, color=c, ec="white", lw=0.4, zorder=3)
bx.text(1.28, 0.6 - 0.05, "sum 3.6", fontsize=5.6, color="#444", va="top", ha="center")
bx.set_yticks([3.6, 2.6, 1.6, 0.6]); bx.set_yticklabels([c[0] for c in cats], fontsize=6.2)
bx.set_xlim(0.3, 1.45); bx.set_ylim(0.1, 4.3)
bx.set_xlabel("read depth / genome median (26.2×)", fontsize=6.4); bx.tick_params(labelsize=6)
clean(bx)

# ---------- C: ferritin insertion ----------
lab(0.01, 0.635, "c", "A ferritin present only in lineage A")
cx = fig.add_axes([0.03, 0.43, 0.94, 0.19]); cx.axis("off"); cx.set_xlim(-12, 118); cx.set_ylim(-0.3, 3.6)
def flank(y, x0, x1, col): cx.plot([x0, x1], [y, y], color=col, lw=4, solid_capstyle="butt")
def track(y, name, col, coord, ins=True):
    cx.text(-1, y, name, ha="right", va="center", fontsize=6.6, weight="bold", color=col if col != CW else "#b07800")
    if ins:
        flank(y, 0, 30, col); flank(y, 62, 92, col)
        cx.add_patch(Rectangle((30, y - 0.16), 32, 0.32, fc="#f6f6f6", ec=col, lw=0.8))
        cx.add_patch(FancyArrow(42, y, 8, 0, width=0.18, head_width=0.32, head_length=1.6, length_includes_head=True, fc=G if col == G else DP, ec="none"))
        cx.text(46, y + 0.28, "ferritin", ha="center", fontsize=5.8, color="#333")
    else:
        flank(y, 14, 46, col); flank(y, 46, 78, col)
        cx.plot([46, 46], [y - 0.3, y + 0.3], color="#333", lw=0.6)
    cx.text(93 if ins else 79, y, coord, va="center", fontsize=5.8, color="#555")
track(3.0, "DP", DP, "chr15 14.627–14.649 Mb (21.6 kb)")
track(2.1, "G", G, "chr15 15.67 Mb; 94.8% identical to DP")
track(1.2, "CW", CW, "chr15 15.610 Mb: flanks meet, no gap", ins=False)
for (a, b) in ((30, 14), (62, 78)):
    cx.plot([a, b], [2.85, 1.38], color="#bbb", lw=0.5, ls=":")
import numpy as np
rng = np.random.default_rng(3)
for k in range(9):
    s = 46 - rng.uniform(4, 14); cx.plot([s, s + rng.uniform(12, 20)], [0.85 - k * 0.09] * 2, color="#777", lw=0.8)
cx.text(64, 0.5, "CW HiFi reads cross the junction; none carries the insertion.\n"
        "Clipped or split reads nearby align only to repeats\nin the DP flanks (68–87% identity).", fontsize=5.9, color="#333", va="center")

# ---------- D: summary ----------
lab(0.01, 0.395, "d", "Each candidate across the genomes and reads")
dx = fig.add_axes([0.01, 0.005, 0.98, 0.375]); dx.axis("off"); dx.set_xlim(0, 100); dx.set_ylim(12.6, -1.2)
COLS = [("Candidate", 1, "left"), ("DP", 29, "center"), ("G", 39.5, "center"), ("CW hap1", 50, "center"), ("CW hap2", 61, "center"),
        ("CW reads", 74, "center"), ("Class", 90, "center")]
for n, x, ha in COLS:
    dx.text(x, -0.5, n, ha=ha, fontsize=6.6, weight="bold", color={"DP": DP, "G": G}.get(n, "#b07800" if n.startswith("CW") else "#222"))
dx.plot([0, 100], [0, 0], color="#888", lw=0.6)
R = [("ATP7-B stops (codons 448, 463)", "none", "none", "both", "448 only", "26/26 each", "B"),
     ("CUTC copies", "1", "haplotigs only", "2", "2", "0.76, 0.86×", "B"),
     ("Sigma GST array copies", "1", "0", "4", "3", "sum 3.6×", "B"),
     ("SERCA copies", "1", "1", "2", "region absent", "0.73, 0.76×", "B"),
     ("PMCA chr6, stop at codon 288", "other stop", "intact", "stop", "stop", "39/39", "B"),
     ("ZIP4-like copy on chr5", "absent", "absent", "stops", "stops", "stops in all", "B"),
     ("GCLC position", "chr13", "chr13", "chr2", "–", "no misjoin", "B"),
     ("Ferritin in 21.6-kb insertion", "present", "present", "absent", "absent", "in no read", "A"),
     ("GST at DP chr5 42.99 Mb", "present", "present", "absent", "absent", "in no read", "A"),
     ("ATP7-A", "present", "present", "in gap", "present", "transcripts", "gap"),
     ("Xi-class GST g13405", "absent (gap)", "present", "present", "present", "–", "DPgap")]
CL = {"B": ("lineage B", "#fdeee4", ACC), "A": ("lineage A", "#e6f0f8", DP), "gap": ("CW assembly gap", "#f2f2f2", "#666"),
      "DPgap": ("DP assembly gap", "#f2f2f2", "#666")}
for i, r in enumerate(R):
    y = 0.85 + i
    if i % 2 == 0: dx.add_patch(Rectangle((0, y - 0.5), 100, 1.0, fc="#fafafa", ec="none", zorder=0))
    dx.text(1, y, r[0], va="center", fontsize=6.4)
    for (n, x, ha), v in zip(COLS[1:6], r[1:6]):
        dx.text(x, y, v, ha="center", va="center", fontsize=6.2, color="#333")
    t, fc, ec = CL[r[6]]
    dx.add_patch(FancyBboxPatch((83, y - 0.34), 14, 0.68, boxstyle="round,pad=0.02,rounding_size=0.3", fc=fc, ec=ec, lw=0.6))
    dx.text(90, y, t, ha="center", va="center", fontsize=6.1, color=ec, weight="bold")
dx.plot([0, 100], [11.4, 11.4], color="#888", lw=0.6)
dx.text(1, 12.0, "Read depth as a multiple of the genome median. G carries CUTC only on purged haplotigs, so its count cannot be read from the assembly.",
        fontsize=5.7, color="#666", style="italic", va="center")
fig.savefig("out/Fig5.png", dpi=300); fig.savefig("out/Fig5.pdf")
print("ok")
