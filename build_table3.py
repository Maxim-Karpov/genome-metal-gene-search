#!/usr/bin/env python3
"""Supplementary Table 3: motif residues for every CW–DP–G locus (chromosome-scaffold models)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

S = os.path.join(SUPP_INPUT, "searches")
t2 = pd.read_pickle(os.path.join(BUILD, "table2.pkl"))
t2 = t2[t2["Sequence set"].isin(["Chromosome scaffolds", "Chromosomes", "Unplaced contig"])]
G3 = {"CW (lineage B)": "CW", "DP (lineage A, reference)": "DP", "G (lineage A)": "G"}

_seq = {}
def seq(folder, mid):
    if folder not in _seq:
        d, n = {}, None
        for l in open(f"{S}/{folder}/proteins.faa"):
            if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
            elif n: d[n].append(l.strip())
        _seq[folder] = {k: "".join(v).rstrip("*") for k, v in d.items()}
    return _seq[folder][mid]

# motif name -> regex; families each motif applies to (by "Subfamily or class")
MOTIFS = [
    ("Phosphorylation site DKTGT", r"D[KR]TGT", {"SERCA", "PMCA", "SPCA", "ATP7-A", "ATP7-B"}),
    ("Phosphatase motif TGES", r"TGE[SA]", {"SERCA", "PMCA", "SPCA"}),
    ("Phosphatase motif SEHP (P1B)", r"SEHP", {"ATP7-A", "ATP7-B"}),
    ("Nucleotide-binding TGDGxND", r"[TS]GD[GN].[NV]D", {"SERCA", "PMCA", "SPCA", "ATP7-A", "ATP7-B"}),
    ("PEGL(P) motif", r"PEGL[PV]", {"SERCA", "PMCA", "SPCA"}),
    ("Metal-transport CPC (TM6, P1B)", r"CPC", {"ATP7-A", "ATP7-B"}),
    ("HMA metal-binding MxCxxC", r"M.C..C", {"ATOX1", "CCS", "ATP7-A", "ATP7-B"}),
    ("C-terminal CxC (CCS domain III)", r"C.C", {"CCS"}),
    ("C-terminal HCH (CTR1)", r"HCH", {"CTR1"}),
    ("Walker A", r"G..G.GK[ST]", {"ABCC/MRP", "ABCB6/HMT-1", "ABCB6-like partial paralogue"}),
    ("ABC signature", r"[LIVMFY]SGGQ", {"ABCC/MRP", "ABCB6/HMT-1", "ABCB6-like partial paralogue"}),
    ("Walker B", r"[ILVMFA]{4}D[ED]", {"ABCC/MRP", "ABCB6/HMT-1", "ABCB6-like partial paralogue"}),
    ("SLC34 QSSST motif", r"QSSST", {"SLC34"}),
    ("PiT signature GANDVAN", r"[GS]AND[VI]AN", {"PiT (SLC20)"}),
    ("ER-retention or cytosolic C-terminus", r"(KDEL|HDEL|EEVD)$", {"HSP70", "HSP90"}),
]


def find(motif, s, last_only=False):
    hits = [(m.start() + 1, m.group(0)) for m in re.finditer(motif, s)]
    return "; ".join(f"{p}:{x}" for p, x in hits) if hits else "absent"


rows = []
for (grp, sub), d in t2.groupby(["Locus group", "Subfamily or class"], sort=False):
    if grp.startswith("–"): continue
    per = {"CW": [], "DP": [], "G": []}
    for _, r in d.iterrows():
        per[G3[r["Genome"]]].append(r)
    for name, rx, fams in MOTIFS:
        if sub not in fams: continue
        if name.startswith("C-terminal CxC") or name.startswith("Walker B"):
            pass
        vals = {}
        for g in per:
            v = []
            for r in per[g]:
                s = seq(r["Search folder"], r["Model ID"])
                hits = find(rx, s)
                if name.startswith("C-terminal CxC"):  # last CxC only
                    h = [x for x in hits.split("; ") if x != "absent"]
                    hits = h[-1] if h else "absent"
                v.append(f"{r['Chromosome'] or r['Scaffold or contig']}:{r['Start'] / 1e6:.3f} {hits}")
            vals[g] = " | ".join(v) if v else "no model"
        core = {g: re.sub(r"\S+:\d+\.\d{3} ", "", vals[g]) for g in vals}
        sets = {g: frozenset(re.sub(r"\d+:", "", x) for x in core[g].split(" | ")) for g in per if per[g]}
        same = len(set(sets.values())) == 1
        rows.append({"Locus group": grp, "Subfamily or class": sub, "Motif": name, "Pattern": rx,
                     "CW (position:residues)": vals["CW"], "DP": vals["DP"], "G": vals["G"],
                     "Same residues in all models": "yes" if same else "no"})
# reference-numbered sites (local alignment to the reference protein, BLOSUM62)
from Bio import Align
from Bio.Align import substitution_matrices
AL = Align.PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1)
AL.substitution_matrix = substitution_matrices.load("BLOSUM62")
TR = TREE_INPUT
def ref(f, name):
    out, on = [], False
    for l in open(f):
        if l.startswith(">"):
            if on: break
            on = l[1:].split()[0] == name
        elif on: out.append(l.strip())
    return "".join(out)
REFS = [  # subfamilies, site name, reference label, reference sequence, positions
    ({"PCS, canonical", "PCS, short (bacterial-like class)"}, "Catalytic triad Cys–His–Asp (Arabidopsis PCS1 C56, H162, D180)",
     "AtPCS1 Q9S7Z3", ref(f"{TR}/tree_pcs/pcs.faa", "Athal_PCS1_Q9S7Z3"), (56, 162, 180)),
    ({"ZnT"}, "Metal site A, TM2 and TM5 (E. coli YiiP/FieF D45, D49, H153, D157)",
     "FieF P69380", ref(f"{TR}/tree_znt/znt.faa", "Ecol_fieF_P69380"), (45, 49, 153, 157)),
    ({"SERCA"}, "Ca2+-binding sites I and II (SERCA1 E309, N768, E771, N796, T799, D800, E908)",
     "human SERCA1 O14983", ref(f"{TR}/tree_p2/serca.faa", "Hsap_ATP2A1_O14983"), (309, 768, 771, 796, 799, 800, 908)),
]
def sites(model, refseq, pos):
    A = AL.align(refseq, model.replace("*", "X"))[0]
    mp = {}
    for (r0, r1), (m0, m1) in zip(*A.aligned):
        for k in range(r1 - r0): mp[r0 + k + 1] = m0 + k + 1
    out = []
    for p in pos:
        q = mp.get(p)
        out.append(f"{refseq[p - 1]}{p}→{model[q - 1]}{q}" if q else f"{refseq[p - 1]}{p}→unaligned")
    return out
# ZnT: map site A through the tree's MAFFT alignment (pairwise alignment to FieF fails for divergent ZnTs)
def read_aln(f):
    d, n = {}, None
    for l in open(f):
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
ZA = read_aln(f"{TR}/tree_znt/znt.aln")
def col_of(seq_aln, p):  # alignment column of residue p (1-based)
    k = 0
    for i, ch in enumerate(seq_aln):
        if ch != "-":
            k += 1
            if k == p: return i
def res_at(seq_aln, col):
    if seq_aln[col] == "-": return None
    return seq_aln[col], len(seq_aln[:col + 1].replace("-", ""))
FCOLS = [col_of(ZA["Ecol_fieF_P69380"], p) for p in (45, 49, 153, 157)]
def znt_sites(r, model, locus_rows):
    g = {"CW (lineage B)": "CW", "DP (lineage A, reference)": "DP", "G (lineage A)": "G"}[r["Genome"]]
    tip = next((k for k in ZA if k.startswith(f"{g}_{r['Chromosome']}_{r['Start'] / 1e6:.2f}")), None)
    if tip:
        out = []
        for p, c in zip((45, 49, 153, 157), FCOLS):
            x = res_at(ZA[tip], c); fr = "DDHD"[(45, 49, 153, 157).index(p)]
            out.append(f"{fr}{p}→{x[0]}{x[1]}" if x else f"{fr}{p}→gap")
        return out
    # not in the tree (G models): transfer from the best-matching CW or DP tip of the same locus
    best = None
    for _, o in locus_rows.iterrows():
        if o["Genome"] == r["Genome"]: continue
        go = {"CW (lineage B)": "CW", "DP (lineage A, reference)": "DP"}.get(o["Genome"])
        t = next((k for k in ZA if go and k.startswith(f"{go}_{o['Chromosome']}_{o['Start'] / 1e6:.2f}")), None)
        if t: best = t; break
    if not best: return ["no tree tip"]
    tipseq = ZA[best].replace("-", "")
    A = AL.align(tipseq, model.replace("*", "X"))[0]
    mp = {}
    for (a0, a1), (m0, m1) in zip(*A.aligned):
        for k in range(a1 - a0): mp[a0 + k + 1] = m0 + k + 1
    out = []
    for p, c in zip((45, 49, 153, 157), FCOLS):
        fr = "DDHD"[(45, 49, 153, 157).index(p)]
        x = res_at(ZA[best], c)
        q = mp.get(x[1]) if x else None
        out.append(f"{fr}{p}→{model[q - 1]}{q}" if q else f"{fr}{p}→gap")
    return out

for (grp, sub), d in t2.groupby(["Locus group", "Subfamily or class"], sort=False):
    if grp.startswith("–"): continue
    for fams, name, rlab, rseq, pos in REFS:
        if sub not in fams: continue
        vals, cores = {}, {}
        for g, lab in G3.items():
            x = d[d.Genome == g]; v = []; c = []
            for _, r in x.iterrows():
                s_ = seq(r["Search folder"], r["Model ID"])
                st = znt_sites(r, s_, d) if sub == "ZnT" else sites(s_, rseq, pos)
                extra = ""
                if "PCS" in sub and "unaligned" not in st[0] + st[1]:
                    extra = f"; His–Cys spacing {int(st[1].split('→')[1][1:]) - int(st[0].split('→')[1][1:])}"
                v.append(f"{r['Chromosome'] or r['Scaffold or contig']}:{r['Start'] / 1e6:.3f} " + ", ".join(st) + extra)
                c.append(", ".join(re.sub(r"\d+", "", y.split("→")[1]) for y in st))
            vals[lab] = " | ".join(v) or "no model"; cores[lab] = frozenset(c)
        same = len({cores[k] for k in cores if cores[k]}) == 1
        rows.append({"Locus group": grp, "Subfamily or class": sub, "Motif": name,
                     "Pattern": ("FieF columns of the Fig. 4b MAFFT alignment" if sub == "ZnT" else f"aligned to {rlab}"),
                     "CW (position:residues)": vals["CW"], "DP": vals["DP"], "G": vals["G"],
                     "Same residues in all models": "yes" if same else "no"})

# metallothionein cysteine pattern
for (grp, sub), d in t2[t2["Gene family"] == "Metallothionein"].groupby(["Locus group", "Subfamily or class"], sort=False):
    vals = {}
    for g, lab in G3.items():
        x = d[d.Genome == g]
        out = []
        for _, r in x.iterrows():
            s = seq(r["Search folder"], r["Model ID"])
            out.append(f"{len(s)} aa, {s.count('C')} Cys; CC {len(re.findall('(?=CC)', s))}, CxC {len(re.findall('(?=C.C)', s))}, "
                       f"CxxC {len(re.findall('(?=C..C)', s))}; {re.sub('[^C]', '.', s)}")
        vals[lab] = " | ".join(out) or "no model"
    rows.append({"Locus group": grp, "Subfamily or class": sub, "Motif": "Cysteine pattern", "Pattern": "C",
                 "CW (position:residues)": vals["CW"], "DP": vals["DP"], "G": vals["G"],
                 "Same residues in all models": "yes" if len({v.split('; ', 1)[1] for v in vals.values() if v != 'no model'}) == 1 else "no"})
t3 = pd.DataFrame(rows)
t3.to_pickle(os.path.join(BUILD, "table3_regex.pkl"))
print(len(t3)); print(t3["Motif"].value_counts().to_string())
print(t3[t3["Same residues in all models"] == "no"][["Locus group", "Motif", "CW (position:residues)", "DP", "G"]].to_string(max_colwidth=60))
