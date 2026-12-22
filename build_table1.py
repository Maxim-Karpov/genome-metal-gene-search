#!/usr/bin/env python3
"""Supplementary Table 1: query sets and search settings, one row per query protein."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import csv, glob, re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_table2 import ann, qlabel, FAMNAME, G  # noqa (reuses the annotation tables)

T = os.path.join(SUPP_INPUT, "top")

# query file and settings of each search, from the run scripts
settings = {}
for l in open(f"{T}/run_G_families.sh"):
    m = re.match(r"\s*(?:T=\d+ )?run (\S+)_G (\S+)\s*(.*)$", l)
    if m: settings[m.group(1)] = (m.group(2), m.group(3).strip() or "script defaults")
v2 = {}
for l in open(f"{T}/run_v2_families.sh"):
    m = re.match(r'(NEAR|FAR|ABC)="([^"]+)"', l)
    if m: v2[m.group(1)] = m.group(2)
    m = re.match(r'run (\S+) (\S+) "\$(\w+)"', l)
    if m: settings[m.group(1)] = (m.group(2), v2[m.group(3)])
tand = re.search(r'OPTS="([^"]+)"', open(f"{T}/run_tandem_families.sh").read()).group(1)
settings["AOXT"] = ("AOX_proteins.faa", tand)
settings["HSPT"] = ("HSP_proteins.faa", tand)
fer = re.search(r'OPTS="([^"]+)"', open(f"{T}/run_ferritin_tandem.sh").read()).group(1)
settings["ferritinT"] = ("ferritin_queries.faa", fer)
settings["zip4L"] = ("zip4l_full.faa", "script defaults")

SELECT = {
    "mt": "L. rubellus MT sequences (UniProt, ESTs, Iso-Seq isoforms, CW gene models), including the unannotated wMT-3",
    "zip": "CW BRAKER genes with Pfam Zip (eggNOG-mapper)",
    "zip4L": "Full-length g15049 protein rebuilt from a CW Iso-Seq read, and the second CW copy from a crop Iso-Seq read",
    "znt": "CW BRAKER genes with Pfam Cation_efflux",
    "nramp": "Human NRAMP1 and DMT1 (UniProt P49279, P49281); NRAMP absent from the CW annotation",
    "nramp2": "Seven polychaete NRAMPs (UniProt members of Pfam PF01566)",
    "nramp3": "Translated Hirudo nipponia TSA sequence GKTG01066324.1 (later found to be a mammalian DMT1 contaminant)",
    "pcs": "CW BRAKER genes with Pfam Phytochelatin",
    "gsh": "CW BRAKER genes with Pfam GCS or GSH_synth_ATP",
    "gclm": "Human GCLM (UniProt P48507); GCLM absent from the CW annotation",
    "GST": "CW BRAKER genes with Pfam GST_N, GST_C or MAPEG, or eggNOG name GSTK; classes by best blastp hit to reviewed UniProt GSTs and GST-domain relatives",
    "GPX": "CW BRAKER genes with Pfam GSHPx",
    "abcc": "CW BRAKER genes with KEGG K05665, K05667, K05668, K05673 or K05032",
    "cu": "CW BRAKER genes with Pfam Ctr, HMA or CutC",
    "atp7": "Human ATP7A and ATP7B (UniProt Q04656, P35670); ATP7 absent from the CW annotation",
    "atp7B": "DP ATP7-B model from the human-query search",
    "serca": "CW BRAKER genes with KEGG K05853",
    "pmca": "CW BRAKER genes with KEGG K05850",
    "spca": "CW BRAKER genes with KEGG K01537",
    "pi": "CW BRAKER genes with KEGG K14683, K14640 or K24195",
    "ferritinT": "CW BRAKER genes with Pfam Ferritin",
    "AOXT": "CW BRAKER genes with Pfam Sod_Cu, Sod_Fe_C, Catalase, AhpC-TSA, 1-cysPrx_C or G_glu_transpept, or eggNOG names GSR, TXNRD",
    "HSPT": "CW BRAKER genes with Pfam HSP70, HSP90 or HSP20",
    "METAL2": "CW BRAKER genes named frataxin or heme oxygenase by eggNOG-mapper",
    "ABCB6": "ABCB6 open reading frame from a CW Iso-Seq transcript",
    "IRON": "Capitella teleta and Helobdella robusta ferroportins (Pfam PF06963) and an oyster multicopper-oxidase entry (A0A8W8P4G1, also carrying a SMAD domain)",
    "IRON3": "Transcript-derived query named MCO_tx; its hits are SMAD-like proteins (MH1/MH2 domains) and were excluded",
    "FPN3": "Longest ORFs of public L. rubellus ferroportin transcripts (TSA GIMB01005337, GIKI01086814, GIKI01010488)",
}


def opt(s, k):
    m = re.search(rf"--{k} (\S+)", s)
    return m.group(1) if m else ""


def source(q):
    if re.match(r"^g\d+$", q): return "CW BRAKER gene (longest isoform)"
    if q.startswith(("sp|", "tr|")) or re.match(r"^[A-Z0-9]+_[A-Z0-9]{3,5}$", q): return "UniProt"
    if q.startswith(("GIMB", "GIKI", "GKTG", "Hirudo")): return "Public transcript (NCBI TSA)"
    if "read" in q: return "Reconstructed from a CW read"
    if q.startswith("mt_model"): return "DP genome-search model"
    return "L. rubellus sequence (EST, Iso-Seq or gene model)"


def read_faa(path):
    out, name, desc = [], None, ""
    for l in open(path, errors="replace"):
        if l.startswith(">"):
            if name: out.append((name, desc, len("".join(seq))))
            p = l[1:].strip().split(None, 1); name, desc, seq = p[0], (p[1] if len(p) > 1 else ""), []
        elif name: seq.append(l.strip().rstrip("*"))
    if name: out.append((name, desc, len("".join(seq))))
    return out


MANUAL = {
    "MT_isoform1": "L. rubellus metallothionein transcript isoform 1", "MT_isoform2": "L. rubellus metallothionein transcript isoform 2",
    "g5775_CW": "CW gene model g5775 (wMT-2)", "g960_CW": "CW gene model g960 (wMT-1)",
    "Lr13H12": "L. rubellus metallothionein EST Lr13H12", "Lr6F14": "L. rubellus metallothionein EST Lr6F14",
    "wMT3": "wMT-3, unannotated in the CW BRAKER set",
    "g15049_full_from_read_552aa": "Full-length ZIP4/12-like g15049 (552 aa) from a full-length CW Iso-Seq read",
    "CWcopy2_Nterm_from_crop_read": "Second CW ZIP4/12-like copy, N-terminal part, from a crop Iso-Seq read",
    "CWcopy2_ZIPdomain_from_crop_read": "Second CW ZIP4/12-like copy, ZIP domain, from a crop Iso-Seq read",
    "ABCB6_tx": "ABCB6/HMT-1 open reading frame from a CW Iso-Seq transcript",
    "MCO_tx": "Transcript ORF named MCO_tx; SMAD-like (MH1 domain), not a multicopper oxidase",
    "mt_model_2": "DP ATP7-B model from the human-query search (OX243825.1:10,096,706-10,107,652, +)",
    "GIMB01005337_1": "L. rubellus ferroportin, TSA GIMB01005337", "GIKI01086814_1": "L. rubellus ferroportin, TSA GIKI01086814",
    "GIKI01010488_1": "L. rubellus ferroportin, TSA GIKI01010488",
    "Hirudo_nipponia_NRAMP_GKTG01066324": "Hirudo nipponia TSA GKTG01066324.1, translated; later found to be a mammalian DMT1 contaminant",
}
for l in open(f"{T}/iron_refs.faa"):
    if l.startswith(">tr|") or l.startswith(">sp|"):
        acc, mn = l[1:].split("|")[1], l[1:].split("|")[2].split()[0]
        d = re.sub(r" OS=.*", "", l.split(None, 1)[1].strip()); sp = re.search(r"OS=(.+?) OX=", l)
        MANUAL.setdefault(mn, f"{d} ({sp.group(1)}); UniProt {acc}")

rows = []
for fam in G:
    qf, s = settings[fam]
    for q, desc, ln in read_faa(f"{T}/{qf}"):
        a = qlabel(q)
        if q.startswith(("sp|", "tr|")):
            acc = q.split("|")[1]
            d = re.sub(r" OS=.*", "", desc); sp = re.search(r"OS=(.+?) OX=", desc)
            a = f"{d} ({sp.group(1)}); UniProt {acc}" if sp else d
        if q in MANUAL: a = MANUAL[q]
        if fam == "zip" and not a: a = "Pfam Zip"
        rows.append({
            "Search": fam, "Gene family": FAMNAME[fam], "Selection": SELECT[fam], "Query file": qf,
            "Query": q, "Query source": source(q), "Query annotation": a or desc, "Query length (aa)": ln,
            "tblastn e-value": opt(s, "evalue") or "10 (default)", "SEG masking": "yes" if "--seg" in s else "no",
            "Word size": opt(s, "word-size") or "2 (default)", "Merge gap (bp)": opt(s, "merge-gap") or "20000 (default)",
            "Flank (bp)": opt(s, "flank") or "10000 (default)", "Maximum intron (bp)": opt(s, "max-intron") or "20000 (default)",
            "Minimum score (% of query self-score)": opt(s, "min-percent") or "30 (default)",
        })
df = pd.DataFrame(rows)
df.to_pickle(os.path.join(BUILD, "table1.pkl"))
print(len(df), "query rows;", df["Search"].nunique(), "searches")
print(df.groupby("Search").size().to_string())
print(df[df["Query annotation"] == ""][["Search", "Query"]].to_string())
