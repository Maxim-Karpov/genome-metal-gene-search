#!/usr/bin/env python3
"""Supplementary Data: phylogeny sequences (every tip of every tree in the paper) and tree settings."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import csv, re
import pandas as pd

R = TREE_INPUT
TREES = [  # folder, prefix, figure, rooting, outgroup regex
    ("tree_nramp", "slc11_clean", "Fig. 3b", "Between eukaryotic NRAMP and bacterial MntH-type sequences", None),
    ("tree_zip", "zip", "Fig. 4a", "E. coli ZupT", r"^Ecol_zupT"),
    ("tree_znt", "znt", "Fig. 4b", "E. coli ZitB", r"^Ecol_zitB"),
    ("mt_est_tree", "mt", "Supplementary Fig. 1a", "wMT-3", r"wMT-3$|_chr5$"),
    ("tree_p2", "serca", "Supplementary Fig. 4a", "Na+/K+- and H+/K+-ATPases (ATP1A1-4, ATP4A, ATP12A)", r"^Hsap_ATP(1A|4A|12A)"),
    ("tree_pcs", "pcs", "Supplementary Fig. 6c", "Cyanobacterial PCS-like proteins (Nostoc)", r"^(Nost|Npun)_"),
    ("tree_pcs2", "pcs", "Supplementary Fig. 7", "Between canonical eukaryotic PCS and the prokaryote-type PCS-like assemblage", None),
    ("tree_hsp70", "HSP", "Supplementary Fig. 10a (HSP70)", "E. coli DnaK", r"^Ecol_dnaK"),
    ("tree_hsp90", "HSP", "Supplementary Fig. 10a (HSP90)", "E. coli HtpG", r"^Ecol_htpG"),
]
TAG = {"Hsap": "Homo sapiens", "Hsap2": "Homo sapiens", "Dmel": "Drosophila melanogaster", "Cele": "Caenorhabditis elegans",
       "Ctel": "Capitella teleta", "Ecol": "Escherichia coli", "Hrob": "Helobdella robusta", "Athal": "Arabidopsis thaliana",
       "Spom": "Schizosaccharomyces pombe", "Crei": "Chlamydomonas reinhardtii", "Ddis": "Dictyostelium discoideum",
       "Efet": "Eisenia fetida", "Nost": "Nostoc", "Npun": "Nostoc punctiforme", "Smans": "Schistosoma mansoni",
       "CW": "Lumbricus rubellus (CW, lineage B)", "DP": "Lumbricus rubellus (DP, lineage A)", "G": "Lumbricus rubellus (G, lineage A)"}


def faa(path):
    out, n = [], None
    for l in open(path):
        if l.startswith(">"): n = l[1:].split()[0]; out.append([n, 0])
        elif n: out[-1][1] += len(l.strip().replace("-", "").rstrip("*"))
    return out


def iq(path):
    t = open(path).read()
    g = lambda rx: (re.search(rx, t).group(1).strip() if re.search(rx, t) else "")
    return dict(model=g(r"Model of substitution: (.+)"), ver=g(r"IQ-TREE (?:multicore )?version (\S+)"),
                nseq=g(r"Input data: (\d+) sequences"), sites=g(r"with (\d+) amino-acid sites"),
                pis=g(r"Number of parsimony informative sites: (\d+)"))


def aln_len(path):
    s, cur = None, 0
    for l in open(path):
        if l.startswith(">"):
            if s is not None: return cur
            s = True
        else: cur += len(l.strip())
    return cur


rows, trees = [], []
for folder, pre, fig, root, og in TREES:
    d = f"{R}/{folder}"
    meta = {}
    lab = f"{d}/labels_clean.tsv" if pre == "slc11_clean" else f"{d}/labels.tsv"
    try:
        for r in csv.reader(open(lab), delimiter="\t"):
            if r and r[0] != "label": meta[r[0]] = r
    except FileNotFoundError:
        pass
    inp = f"{d}/{'tree_in' if folder == 'mt_est_tree' else pre}.faa"
    alnf = f"{d}/{'tree' if folder == 'mt_est_tree' else pre}.aln"
    trim = f"{d}/{'tree' if folder == 'mt_est_tree' else pre}.trim.aln"
    info = iq(f"{d}/{pre}.iqtree")
    mv = re.search(r"IQ-TREE version (\S+)", open(f"{d}/{pre}.log").read())
    info["ver"] = mv.group(1) if mv else ""
    seqs = faa(inp)
    trees.append({"Figure": fig, "Tree": f"{folder}/{pre}", "Sequences": len(seqs),
                  "Alignment": "MAFFT 7.525 --auto", "Alignment columns": aln_len(alnf), "Trimming": "trimAl 1.5 -automated1",
                  "Columns after trimming": aln_len(trim), "Parsimony-informative sites": info["pis"],
                  "Model (ModelFinder, BIC)": info["model"], "Support": "1,000 ultrafast bootstrap replicates (-B 1000)",
                  "Program": f"IQ-TREE {info['ver']}".strip(), "Rooting": root})
    for name, ln in seqs:
        m = meta.get(name, [])
        header = m[-1] if m else ""
        if folder == "mt_est_tree":
            if name.startswith(("CW_", "DP_")):
                sp, src, acc = TAG[name[:2]], "Genome model (this study)", name
            elif name.startswith("BAC_"):
                sp, src, acc = "Lumbricus rubellus", "BAC-derived protein (GenBank PV440809, PV440810)", name[4:]
            else:
                sp, src, acc = "Lumbricus rubellus", "EST (GenBank), paralogue as assigned", name.split("_")[0]
        elif re.match(r"^(CW|DP|G)_chr", name):
            sp = TAG[name.split("_")[0]]; src = "Genome model (this study)"
            acc = (m[6] if len(m) > 6 and m[6] not in ("", "none") else (m[1] + ":" + m[7].split()[0] if len(m) > 7 else name))
        else:
            mo = re.search(r"OS=(.+?) OX=", header)
            tag = name.split("_")[0]
            sp = mo.group(1) if mo else TAG.get(tag, "")
            if tag == "SPCA":
                sp, src, acc = TAG["CW"], "CW BRAKER protein (SPCA, positive reference)", name.split("_", 1)[1]
            elif tag == "P":  # reference-proteome PCS set: label P_<domain>_<phylum>_<genus>_<acc>
                parts = name.split("_"); acc = parts[-1]
                sp = header.split(" ", 1)[1] if " " in header else parts[-2]
                src = "UniProt (Pfam PF05023 reference proteomes, one per genus)"
            elif tag == "WGS":
                p = name.split("_"); acc = p[-1]; sp = " ".join(p[1:3]); src = "NCBI WGS contig, translated hit (Supplementary Table 3b)"
            elif tag == "MntH":
                p = name.split("_"); acc = p[-1]; sp = p[1]; src = "UniProt (bacterial MntH)"
            elif tag == "POLY":
                acc = name.split("_")[2] if name.count("_") > 2 else name; src = "UniProt (polychaete NRAMP)"
            else:
                acc = name.split("_")[-1]; src = "UniProt"
        role = "Outgroup (root)" if og and re.search(og, name) else (
            "L. rubellus" if sp.startswith("Lumbricus") else "Reference")
        rows.append({"Figure": fig, "Tree": f"{folder}/{pre}", "Tip label": name, "Species": sp, "Accession or gene ID": acc,
                     "Source": src, "Role": role, "Length (aa)": ln})
t10 = pd.DataFrame(rows)
trees = pd.DataFrame(trees)
t10.to_pickle(os.path.join(BUILD, "table10.pkl")); trees.to_pickle(os.path.join(BUILD, "table10_trees.pkl"))
print(trees.to_string())
print(t10.groupby(["Tree", "Role"]).size().unstack(fill_value=0))
print(t10[t10.Species == ""].head(20).to_string())
print(t10.sample(12, random_state=1).to_string(max_colwidth=50))
