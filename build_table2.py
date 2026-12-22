#!/usr/bin/env python3
"""Supplementary Table 2: one row per gene model in each genome, with its locus group from compare_families."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import csv, glob, json, os, re
import pandas as pd

ROOT = SUPP_INPUT
S, T, U = f"{ROOT}/searches", f"{ROOT}/top", f"{ROOT}/compare_families"
G = json.load(open(os.path.join(BUILD, "groups.json")))

# ---------------- query annotation -----------------
ann = {}  # query id -> (eggNOG name, Pfam string, description)
for f in glob.glob(f"{T}/*_genes.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r.get("PFAMs") or r["gene_id"] not in ann:
            ann[r["gene_id"]] = (r.get("Preferred_name", ""), r.get("PFAMs", ""), "")
for f in glob.glob(f"{T}/*.faa"):
    for l in open(f, errors="replace"):
        if l.startswith(">"):
            p = l[1:].strip().split(None, 1)
            qid, desc = p[0], (p[1] if len(p) > 1 else "")
            if qid not in ann:
                ann[qid] = ("", "", desc)
            elif not ann[qid][2]:
                ann[qid] = (ann[qid][0], ann[qid][1], desc)


def pf(q):
    return re.sub(r"_\d+_\d+", "", ann.get(q, ("", "", ""))[1])  # Pfam names without coordinates


def qlabel(q):
    n, p, d = ann.get(q, ("", "", ""))
    bits = []
    if n and n != "-" and not n.isdigit(): bits.append(f"eggNOG {n}")
    if p:
        doms = pf(q).split(",")
        uniq = []
        for d_ in doms:
            if d_ not in uniq: uniq.append(d_)
        bits.append("Pfam " + ", ".join(x + (f" (x{doms.count(x)})" if doms.count(x) > 1 else "") for x in uniq))
    if not bits and d:
        d = re.sub(r" OS=.*", "", d) if " OS=" in d else d
        m = re.search(r"OS=([A-Z][a-z]+ [a-z]+)", ann[q][2])
        bits.append(d + (f" ({m.group(1)})" if m else ""))
    return "; ".join(bits)


FAMNAME = {
    "mt": "Metallothionein", "zip": "ZIP (SLC39)", "zip4L": "ZIP (SLC39), full-length g15049 search",
    "znt": "ZnT (SLC30)", "nramp": "NRAMP (SLC11), human queries", "nramp2": "NRAMP (SLC11), polychaete queries",
    "nramp3": "NRAMP (SLC11), Hirudo TSA query", "pcs": "Phytochelatin synthase", "gsh": "Glutathione synthesis (GCLC, GSS)",
    "gclm": "Glutathione synthesis (GCLM)", "GST": "Glutathione transferases", "GPX": "Glutathione peroxidases",
    "abcc": "ABCC/MRP", "cu": "Copper handling (CTR1, ATOX1, CCS, CUTC)", "atp7": "ATP7, human ATP7A/B queries",
    "atp7B": "ATP7, DP ATP7-B query", "serca": "SERCA", "pmca": "PMCA", "spca": "SPCA",
    "pi": "Phosphate transporters (SLC34, PiT, XPR1)", "ferritinT": "Ferritin", "AOXT": "Antioxidant enzymes",
    "HSPT": "Stress proteins", "METAL2": "Frataxin and heme oxygenase", "ABCB6": "ABCB6/HMT-1",
    "IRON": "Ferroportin, annelid and oyster queries", "IRON3": "Multicopper oxidase search (MCO_tx query)",
    "FPN3": "Ferroportin, L. rubellus TSA queries",
}
MT_NAME = {"chr1": "wMT-1", "chr4": "wMT-2", "chr5": "wMT-3"}


def chrnum(c):
    m = re.search(r"OX2438(\d\d)", c)
    return f"chr{int(m.group(1)) - 10}" if m else ""


def subfam(fam, q, chrom_label):
    p = pf(q)
    n = ann.get(q, ("", "", ""))[0]
    if fam == "mt": return "Metallothionein " + MT_NAME.get(chrom_label, "")
    if fam in ("zip",): return "ZIP"
    if fam == "zip4L": return "ZIP4/12-like"
    if fam == "znt": return "ZnT"
    if fam.startswith("nramp"): return "NRAMP"
    if fam == "pcs": return "PCS, canonical" if q in ("g802", "g19320") else "PCS, short (bacterial-like class)"
    if fam == "gsh": return "GCLC" if "GCS" in p else ("GSS" if "GSH_synth" in p else "")
    if fam == "gclm": return "GCLM"
    if fam == "GST":
        if "MAPEG" in p: return "MAPEG"
        if "DSBA" in p: return "Kappa GST"
        if any(k in p for k in ("EF1G", "tRNA-synt", "Tom37")) or n in ("GDAP1",):
            return "GST-domain relative (not a transferase)"
        return "Cytosolic GST"
    if fam == "GPX": return "GPx"
    if fam == "abcc": return "ABCC/MRP"
    if fam in ("cu", "AOXT") and "HMA" in p and "Sod_Cu" in p: return "CCS"
    if fam == "cu":
        if "Ctr" in p: return "CTR1"
        if "CutC" in p: return "CUTC"
        if "HMA" in p: return "ATOX1"
    if fam in ("atp7", "atp7B"): return "ATP7-A" if chrom_label == "chr5" else ("ATP7-B" if chrom_label == "chr15" else "ATP7")
    if fam in ("serca", "pmca", "spca"): return fam.upper()
    if fam == "pi":
        if "Na_Pi" in p: return "SLC34"
        if "PHO4" in p: return "PiT (SLC20)"
        if "EXS" in p or "SPX" in p: return "XPR1"
    if fam == "ferritinT": return "Ferritin"
    if fam == "AOXT":
        if "Sod_Cu" in p: return "Cu/Zn SOD"
        if "Sod_Fe" in p: return "MnSOD"
        if "Catalase" in p: return "Catalase"
        if "AhpC" in p or "Prx" in p: return "Peroxiredoxin"
        if "Pyr_redox" in p: return "Thioredoxin reductase"
        if "G_glu_transpept" in p: return "Gamma-glutamyl transferase"
    if fam == "HSPT":
        if "HSP90" in p: return "HSP90"
        if "HSP70" in p: return "HSP70"
        if "HSP20" in p or "Crystallin" in p: return "Alpha-crystallin-domain protein"
    if fam == "METAL2": return "Frataxin" if "Frataxin" in p else ("Heme oxygenase" if "Heme" in p else "")
    if fam == "ABCB6": return "ABCB6/HMT-1" if q in ("ABCB6_tx", "g7650") else "ABCB6-like partial paralogue"
    if fam in ("IRON", "FPN3"): return "Ferroportin"
    if fam == "IRON3": return "SMAD (off-target hit; query MCO_tx is MH1/MH2-domain protein; excluded)"
    return ""


def load(folder):
    if not os.path.exists(f"{S}/{folder}/models.tsv"): return {}
    seqs, name = {}, None
    for l in open(f"{S}/{folder}/proteins.faa"):
        if l.startswith(">"): name = l[1:].split()[0]; seqs[name] = []
        elif name: seqs[name].append(l.strip())
    out = {}
    for r in csv.DictReader(open(f"{S}/{folder}/models.tsv"), delimiter="\t"):
        s = "".join(seqs.get(r["model_id"], [])).rstrip("*")
        r["stops"] = [i + 1 for i, c in enumerate(s) if c == "*"]
        r["len"] = len(s)
        out[r["model_id"]] = r
    return out


# contig of each placed CW/G model, from the uploaded comparison tables (run with the RagTag AGPs)
def contig_lookup(fam):
    lk = {}
    p = f"{U}/{fam}.tsv"
    if not os.path.exists(p): return lk
    for r in csv.DictReader(open(p), delimiter="\t"):
        for g in ("CW", "DP", "G"):
            for ent in r[g].split("; "):
                m = re.match(r"(chr\d+):(\d+\.\d{3}) (\d+)aa.*?\[([^\]]+)\]", ent)
                if m: lk[(g, m.group(1), m.group(2), int(m.group(3)))] = m.group(4)
    return lk


GEN_LABEL = {"CW": "CW (lineage B)", "DP": "DP (lineage A, reference)", "G": "G (lineage A)"}
ALT_LABEL = {"CW": "CW hap2", "G": "G purged haplotigs", "DP": "DP"}
rows = []
for fam, v in G.items():
    fcw, fdp, fg = v["folders"]
    fold = {"CW": fcw, "DP": fdp, "G": fg}
    models = {g: load(fold[g]) for g in fold}
    unpl = {g: load(f"{fam}_{g}_unpl") for g in fold}
    alt = {g: load(f"{fam}_{g}alt_unpl") for g in fold}
    grow = {r["group"]: r for r in v["rows"]}
    lk = contig_lookup(fam)
    # longest protein per group, for the fragment call
    gmax = {}
    def get(g, mid):
        if mid.startswith("u:"): return unpl[g][mid[2:]], f"{fam}_{g}_unpl", "Unplaced contig"
        return models[g][mid], fold[g], "Chromosome scaffolds" if g != "DP" else "Chromosomes"
    for mem in v["members"]:
        r, _, _ = get(mem["genome"], mem["model"])
        gmax[mem["group"]] = max(gmax.get(mem["group"], 0), r["len"])
    recs = []
    for mem in v["members"]:
        g = mem["genome"]
        r, folder, seqset = get(g, mem["model"])
        recs.append((mem["group"], g, r, folder, seqset, None))
    for a in v["alts"]:
        g = a["genome"]
        r = alt[g][a["model"][2:]]
        recs.append((a["group"], g, r, f"{fam}_{g}alt_unpl", ALT_LABEL[g], (a["idt"], a["cov"])))
    for g, lst in v["unassigned_alt"].items():
        for a in lst:
            r = alt[g][a[2:]]
            recs.append(("", g, r, f"{fam}_{g}alt_unpl", ALT_LABEL[g], None))
    for grp, g, r, folder, seqset, altmatch in recs:
        ch = chrnum(r["chrom"]) if seqset in ("Chromosome scaffolds", "Chromosomes") else ""
        gr = grow.get(grp, {})
        sub = subfam(fam, r["query"], ch or (chrnum(gr.get("DP", "")) if False else ch))
        if fam in ("mt", "atp7", "atp7B") and not ch and gr:  # name by the group's DP chromosome
            m = re.match(r"(chr\d+)", gr.get("DP", ""))
            if m: sub = subfam(fam, r["query"], m.group(1))
        if r["stops"]: status = "internal stop(s)"
        elif grp and r["len"] < 0.6 * gmax.get(grp, 0): status = "fragment (< 60% of longest in locus)"
        else: status = "complete ORF"
        contig = ""
        if ch:
            contig = lk.get((g, ch, f"{int(r['start']) / 1e6:.3f}", r["len"]), "")
        rows.append({
            "Search": fam,
            "Gene family": FAMNAME[fam],
            "Subfamily or class": sub,
            "Locus group": grp or "– (no matching locus)",
            "Locus class (copy number CW, DP, G)": (f"{gr['cls']} ({gr['n_CW']}, {gr['n_DP']}, {gr['n_G']})" if gr else ""),
            "Genome": GEN_LABEL[g],
            "Sequence set": seqset,
            "Search folder": folder,
            "Model ID": r["model_id"],
            "Chromosome": ch,
            "Scaffold or contig": r["chrom"],
            "Start": int(r["start"]),
            "End": int(r["end"]),
            "Strand": r["strand"],
            "Exons": int(r["n_exons"]),
            "Protein length (aa)": r["len"],
            "Best query": r["query"],
            "Query annotation": qlabel(r["query"]),
            "Identity to query (%)": float(r["pct_identity"]),
            "Similarity to query (%)": float(r["pct_similarity"]),
            "Query coverage": round(float(r["query_coverage"]), 3),
            "Internal stop codons (codon numbers)": ",".join(map(str, r["stops"])),
            "Model status": status,
            "Overlapping BRAKER or Liftoff gene": "" if r.get("braker_gene") in (None, "none") else r["braker_gene"],
            "Match to locus (other haplotype only): identity %, coverage": (f"{altmatch[0]}, {altmatch[1]}" if altmatch else ""),
            "Locus flags": gr.get("flags", ""),
            "Locus identity CW–DP (%)": gr.get("id_CW_DP", ""),
            "Locus identity CW–G (%)": gr.get("id_CW_G", ""),
            "Locus identity G–DP (%)": gr.get("id_G_DP", ""),
        })

df = pd.DataFrame(rows)
order = list(G.keys())
gorder = lambda s: int(s.split("-")[-1]) if s and s[0] != "–" else 10**6
SETRANK = {"Chromosome scaffolds": 0, "Chromosomes": 0, "Unplaced contig": 1, "CW hap2": 2, "G purged haplotigs": 2}
GRANK = {"CW (lineage B)": 0, "DP (lineage A, reference)": 1, "G (lineage A)": 2}
df["_f"] = df["Search"].map(order.index)
df["_g"] = df["Locus group"].map(gorder)
df["_s"] = df["Sequence set"].map(SETRANK)
df["_n"] = df["Genome"].map(GRANK)
df = df.sort_values(["_f", "_g", "_s", "_n", "Scaffold or contig", "Start"]).drop(columns=["_f", "_g", "_s", "_n"])
df.to_pickle(os.path.join(BUILD, "table2.pkl"))
print(len(df), "rows")
print(df.groupby(["Search", "Genome", "Sequence set"]).size().unstack(fill_value=0).to_string())
print(df["Subfamily or class"].value_counts().to_string())
print(df[df["Subfamily or class"] == ""][["Search", "Best query", "Query annotation"]].drop_duplicates())
