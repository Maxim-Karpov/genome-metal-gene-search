"""Fig 1: sampling sites (map) and gene-family counts in CW and DP."""
import os
os.makedirs("out", exist_ok=True)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Circle
from mpl_toolkits.basemap import Basemap
plt.rcParams.update({"font.family": "Inter", "font.size": 7.5})
CWc, DPc, Gc, ACC = "#E69F00", "#0072B2", "#009E73", "#D55E00"
LAND, SEA, EDGE = "#e6e3dc", "#f3f7fa", "#9a958c"
fig = plt.figure(figsize=(7.2, 7.4))

# ---------------- A: map ----------------
SITES = [("CW", 52.3586, -3.7570, CWc, ["CW  Cwmystwyth mine", "Pb ~1,217 µg g⁻¹; lineage B"], (10, 14), "left"),
         ("DP", 51.4433, -3.2259, DPc, ["DP  Dinas Powys", "reference; lineage A"], (-10, 22), "right"),
         ("G", 51.1712, -2.8095, Gc, ["G  near Glastonbury", "unpolluted; lineage A"], (-16, -30), "right")]
def land(m, ax):
    for poly, info in zip(m.coastpolygons, m.coastpolygontypes):
        if info in (1, 3):
            ax.add_patch(Polygon(list(zip(*poly)), closed=True, fc=LAND if info == 1 else SEA, ec=EDGE, lw=0.35, zorder=1))
    ax.set_facecolor(SEA)
B = (-5.4, 50.8, -1.9, 53.0)
axI = fig.add_axes([0.005, 0.72, 0.14, 0.22])
mI = Basemap(projection="merc", llcrnrlon=-10.8, llcrnrlat=49.7, urcrnrlon=2.0, urcrnrlat=59.0, resolution="i", ax=axI)
land(mI, axI)
x0, y0 = mI(B[0], B[1]); x1, y1 = mI(B[2], B[3])
axI.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="#333", lw=0.8, zorder=3))
mI.set_axes_limits(ax=axI); axI.set_xticks([]); axI.set_yticks([])
axA = fig.add_axes([0.15, 0.56, 0.32, 0.38])
mA = Basemap(projection="merc", llcrnrlon=B[0], llcrnrlat=B[1], urcrnrlon=B[2], urcrnrlat=B[3], resolution="h", ax=axA)
land(mA, axA)
for name, lat, lon, col, lines, (dx, dy), ha in SITES:
    x, y = mA(lon, lat)
    axA.scatter(x, y, s=55, color=col, ec="white", lw=1.0, zorder=5)
    tx, ty = x + dx * 1000, y + dy * 1000
    axA.plot([x, tx], [y, ty], color="#555", lw=0.6, zorder=4)
    off = 1200 if ha == "left" else -1200
    axA.text(tx + off, ty, lines[0], ha=ha, va="bottom", fontsize=7, weight="bold", color=col, zorder=6)
    axA.text(tx + off, ty - 1200, lines[1], ha=ha, va="top", fontsize=6.3, color="#333", zorder=6)
for txt, lon, lat in (("WALES", -3.85, 52.75), ("ENGLAND", -2.35, 52.2), ("Bristol Channel", -4.3, 51.3)):
    x, y = mA(lon, lat)
    axA.text(x, y, txt, fontsize=6.5 if txt.isupper() else 6, color="#8a857c" if txt.isupper() else "#7a9ab0",
             style="normal" if txt.isupper() else "italic", ha="center", zorder=2, weight="bold" if txt.isupper() else "normal")
mA.drawmapscale(-4.75, 50.98, -4.75, 52.0, 50, barstyle="simple", units="km", fontsize=5.8, linewidth=0.6)
mA.set_axes_limits(ax=axA); axA.set_xticks([]); axA.set_yticks([])
fig.text(0.01, 0.965, "a", fontsize=10, weight="bold")
fig.text(0.04, 0.965, "Genome sampling sites", fontsize=8.5, weight="bold")

# --------- legend / design note under map ---------

from matplotlib.patches import FancyBboxPatch
axC = fig.add_axes([0.01, 0.05, 0.46, 0.45]); axC.axis("off"); axC.set_xlim(0, 10); axC.set_ylim(0, 10)
fig.text(0.01, 0.505, "c", fontsize=10, weight="bold"); fig.text(0.04, 0.505, "Testing a candidate difference", fontsize=8.5, weight="bold")
def box(x, y, w, h, txt, fc="#f2f2f2", ec="#999", bold=False, col="#222"):
    axC.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.25", fc=fc, ec=ec, lw=0.7))
    axC.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=6.4, weight="bold" if bold else "normal", color=col, linespacing=1.3)
def arr(x0, y0, x1, y1, lab=None, side="right"):
    axC.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color="#666", lw=0.8, shrinkA=0, shrinkB=0))
    if lab:
        if y0 == y1: axC.text((x0 + x1) / 2, y0 + 0.22, lab, fontsize=5.8, color="#666", ha="center", va="bottom")
        else: axC.text(x0 + 0.15, (y0 + y1) / 2, lab, fontsize=5.8, color="#666", ha="left", va="center")
L, W = 0.2, 5.0
box(L, 8.6, W, 1.1, "CW differs from DP\n(copy number, stop codon, position)", fc="#fff4dc", ec=CWc, bold=True)
box(L, 6.5, W, 1.1, "Does G match DP?")
box(L, 4.4, W, 1.1, "Is the missing gene on CW hap2\nor in CW reads?")
box(L, 2.3, W, 1.1, "Do CW reads confirm it?\n(stops, depth, spanning reads)")
box(L, 0.2, W, 1.1, "Lineage difference (Fig. 5)", fc="#fde3d3", ec=ACC, bold=True, col=ACC)
for ya, yb in ((8.6, 7.6), (6.5, 5.5), (4.4, 3.4), (2.3, 1.3)):
    arr(L + W / 2, ya, L + W / 2, yb, "yes" if ya in (6.5, 2.3) else ("no" if ya == 4.4 else None))
X2 = 6.3
box(X2, 6.5, 3.5, 1.1, "Variation within\nlineage A", fc="#e8f4ee", ec=Gc)
box(X2, 4.4, 3.5, 1.1, "Assembly gap\n(e.g. ATP7-A)")
box(X2, 2.3, 3.5, 1.1, "Assembly artefact\n(haplotig, misjoin)")
for y in (7.05, 4.95, 2.85):
    arr(L + W, y, X2, y, "no" if y != 4.95 else "yes", side="right")


# ---------------- B: counts ----------------
GROUPS = [
 ("Uptake", "#0072B2", [("ZIP (SLC39)", 20, 20, 1), ("CTR1", 3, 3, 0), ("NRAMP", 0, 0, 0)]),
 ("Efflux", "#56B4E9", [("ZnT (SLC30)", 12, 12, 0), ("ATP7 (A, B)", 2, 2, 1), ("Ferroportin", 1, 1, 0),
                        ("ABCC / MRP", 10, 10, 0), ("ABCB6 / HMT-1", 1, 1, 0)]),
 ("Storage and chelation", "#009E73", [("Metallothionein", 3, 3, 0), ("Ferritin", 11, 12, 1),
                        ("Phytochelatin synthase", 5, 5, 0), ("GCLC / GCLM / GSS", 4, 4, 1)]),
 ("Copper", "#D55E00", [("ATOX1 / CCS", 2, 2, 0), ("CUTC", 2, 1, 1), ("Laccase-like MCO", 0, 0, 0)]),
 ("Calcium", "#CC79A7", [("SERCA", 7, 6, 1), ("PMCA", 13, 13, 1), ("SPCA", 1, 1, 0)]),
 ("Phosphate", "#8C6D31", [("SLC34 / PiT / XPR1", 7, 7, 0)]),
 ("Glutathione and redox", "#E69F00", [("GST (all classes)", "~67", "~67", 1), ("GPx", 4, 4, 0), ("Cu/Zn SOD", 7, 7, 0),
                        ("MnSOD + Fe/Mn-SOD-like", 2, 2, 0), ("Catalase", 2, 2, 0), ("Peroxiredoxin", 4, 4, 0),
                        ("Thioredoxin reductase", 2, 2, 0)]),
 ("Stress", "#888888", [("HSP70", 13, 13, 0), ("HSP90", 3, 3, 0), ("α-crystallin domain", "~29", "~29", 0)]),
 ("Iron and mitochondria", "#882255", [("Mitoferrin / ABCB7 / ABCB10", 4, 4, 0), ("Frataxin / heme oxygenase", 2, 2, 0)]),
]
CONTEXT = {"NRAMP": (0, 1), "Laccase-like MCO": (0, 1)}   # leech, polychaete: 0 absent, 1 present
NOTE = {"ZIP (SLC39)": "ZIP4-like pseudogene", "ATP7 (A, B)": "ATP7-B pseudogene", "Ferritin": "lineage-A copy",
        "GCLC / GCLM / GSS": "GCLC relocated", "CUTC": "duplication", "SERCA": "second copy", "PMCA": "stop, codon 288",
        "GST (all classes)": "sigma array; A-only GSTs"}
axB = fig.add_axes([0.505, 0.03, 0.495, 0.92]); axB.axis("off")
nrows = sum(len(g[2]) + 0.55 for g in GROUPS)
axB.set_xlim(0, 10); axB.set_ylim(nrows + 2.6, -1.2)
XC, XD, XL, XP, XN = 4.15, 4.95, 5.75, 6.4, 5.75
axB.text(XC, -0.6, "CW", ha="center", weight="bold", color=CWc, fontsize=7.5)
axB.text(XD, -0.6, "DP", ha="center", weight="bold", color=DPc, fontsize=7.5)
axB.text(XL, -0.6, "Leech", ha="center", color="#555", fontsize=6.3)
axB.text(XP+0.1, -0.6, "Poly.", ha="center", color="#555", fontsize=6.3)
def val(v): return 67 if v == "~67" else 29 if v == "~29" else v
def circ(x, y, v, col):
    n = val(v)
    if n == 0:
        axB.scatter([x], [y], s=40, facecolors="none", edgecolors=col, linewidths=1.0, zorder=3); return
    d = 8 + 0.95 * n ** 0.5          # diameter in points (size grows with copies)
    axB.scatter([x], [y], s=d * d, color=col, edgecolors="white", linewidths=0.4, zorder=3)
    axB.text(x, y, str(v), ha="center", va="center", fontsize=5.6 if len(str(v)) < 3 else 5.0, color="white", weight="bold")
y = 0.0
from matplotlib.patches import Ellipse
for gname, gcol, rows in GROUPS:
    axB.text(0.15, y, gname, fontsize=6.4, color=gcol, weight="bold", va="center")
    y0 = y; y += 0.55
    for name, cw, dp, diff in rows:
        axB.text(0.35, y, name, fontsize=6.6, va="center")
        circ(XC, y, cw, CWc); circ(XD, y, dp, DPc)
        if name == "ATP7 (A, B)":   # hatch the pseudogene half
            axB.plot([XC - 0.22, XC + 0.22], [y + 0.25, y - 0.25], color=ACC, lw=1.4, zorder=4)
        if name in CONTEXT:
            for x, pres in zip((XL, XP), CONTEXT[name]):
                if pres: axB.scatter([x], [y], s=40, color="#777", zorder=3)
                else: axB.scatter([x], [y], s=40, facecolors="none", edgecolors="#777", linewidths=1.0, zorder=3)
        if diff:
            axB.scatter([6.95], [y], marker="D", s=14, color=ACC, zorder=3)
            axB.text(7.12, y, NOTE[name], fontsize=5.7, va="center", color="#444")
        y += 1
    axB.add_patch(Rectangle((0.0, y0 - 0.3), 0.08, y - y0 - 0.4, color=gcol, lw=0))
    y += 0.0
# legend
yl = nrows + 0.6
axB.scatter([0.4], [yl], s=40, color="#999"); axB.text(0.65, yl, "copies (size grows with number)", fontsize=6, va="center")
axB.scatter([4.55], [yl], s=40, facecolors="none", edgecolors="#777"); axB.text(4.8, yl, "absent", fontsize=6, va="center")
axB.plot([6.0, 6.35], [yl + 0.15, yl - 0.15], color=ACC, lw=1.4); axB.text(6.45, yl, "pseudogene", fontsize=6, va="center")
axB.scatter([0.4], [yl + 0.8], marker="D", s=14, color=ACC); axB.text(0.65, yl + 0.8, "lineage difference confirmed in CW reads (Fig. 5)", fontsize=6, va="center")
axB.text(0.25, yl + 1.6, "Leech, Poly.: leeches and polychaetes (NRAMP and MCO only)", fontsize=5.8, va="center", color="#555")
fig.text(0.53, 0.965, "b", fontsize=10, weight="bold")
fig.text(0.56, 0.965, "Gene-family counts", fontsize=8.5, weight="bold")
fig.savefig("out/Fig1.png", dpi=300); fig.savefig("out/Fig1.pdf")
print("ok")
