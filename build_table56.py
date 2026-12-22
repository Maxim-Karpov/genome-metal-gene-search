#!/usr/bin/env python3
"""Supplementary Tables 5 (transcript evidence) and 6 (NRAMP survey)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import collections, re
import pandas as pd

T = os.path.join(SUPP_INPUT, "top")
TIS = {"neph": "nephridia", "gut": "gut", "cal_g": "calciferous gland", "cal": "calciferous gland", "phar": "pharynx",
       "bod_w": "body wall", "bod": "body wall", "crop": "crop", "gizz": "gizzard", "nerve_c": "nerve cord",
       "sem_v": "seminal vesicle", "sem": "seminal vesicle", "clitel": "clitellum"}


def tissues(counter):
    return ", ".join(f"{TIS.get(k, k)} {v}" for k, v in sorted(counter.items(), key=lambda kv: -kv[1]))


# wMT-1 reads (mt1_tx.tsv: read, identity to the wMT-1 protein, translated read segment)
mt = collections.Counter(); val = collections.Counter(); mtt = collections.Counter(); ids = []
for l in open(f"{T}/mt1_tx.tsv"):
    r, idt, seq = l.rstrip("\n").split("\t")
    if float(idt) < 85: continue
    m = re.search(r"KKLC([A-Z])ADA", seq); v = re.search(r"GSKC([A-Z])CTNC", seq)
    if m: mt[m.group(1)] += 1; mtt[r.split("ccs_")[-1]] += 1; ids.append(float(idt))
    if v: val[v.group(1)] += 1
# CCS codon check
ccs = open(f"{T}/loose_ends.txt").read()
mm = re.search(r"tissues \{([^}]*)\}", ccs)
ccs_t = collections.Counter({k.strip(" '"): int(v) for k, v in (x.split(":") for x in mm.group(1).split(","))})
# ABCB6 reads
ab = collections.Counter(l.strip().split("ccs_")[-1] for l in open(f"{T}/abcb6_reads.txt") if l.strip())

rows = [
    dict(Site="wMT-1 (chr1) KKLCCADA motif, second Cys (residue 43)", Gene="wMT-1 / g960",
         **{"CW assembly": "Trp (TGG)", "DP": "Cys", "Reads covering the site": "74",
            "Alleles in reads": "Cys 74, Trp 0",
            "Read identity": "≥ 85% to the wMT-1 protein over the read (paralogue reads 60–77%)",
            "Tissues (reads)": tissues(mtt),
            "Conclusion": "CW assembly error (or a rare allele in the sequenced worm); Cys in lineage B",
            "Source": "mt1_tx.tsv"}),
    dict(Site="wMT-1 (chr1) residue 23", Gene="wMT-1 / g960",
         **{"CW assembly": "Val", "DP": "Ala", "Reads covering the site": "74", "Alleles in reads": "Val 74, Ala 0",
            "Read identity": "≥ 85% to the wMT-1 protein", "Tissues (reads)": tissues(mtt),
            "Conclusion": "Lineage difference confirmed in CW transcripts (V23A)",
            "Source": "mt1_tx.tsv"}),
    dict(Site="wMT-1 (chr1) gene structure", Gene="wMT-1 / g960",
         **{"CW assembly": "BRAKER g960: correct exons, wrong reading frame (124 aa)", "DP": "four coding exons",
            "Reads covering the site": "71 (≥ 97% identity, ≥ 80% of read aligned)",
            "Alleles in reads": "68 of 71 share one four-intron exon chain; 83-aa MT encoded",
            "Read identity": "≥ 97%", "Tissues (reads)": "not recorded",
            "Conclusion": "Model rebuilt from the Iso-Seq reads", "Source": "mt_first_exon.txt"}),
    dict(Site="CCS (g19317) first codon of the N-terminal MxCxxC motif", Gene="CCS / g19317",
         **{"CW assembly": "TTG (Leu)", "DP": "ATG (Met)", "Reads covering the site": "39 (40 aligned to the CDS)",
            "Alleles in reads": "ATG (Met) 39", "Read identity": "aligned to the CW CCS coding sequence",
            "Tissues (reads)": tissues(ccs_t), "Conclusion": "CW assembly error; Met in lineage B",
            "Source": "loose_ends.txt"}),
    dict(Site="ATP7-A (DP chr5 8.49 Mb; in a 400-kb CW hap1 assembly gap)", Gene="ATP7-A",
         **{"CW assembly": "absent from hap1 (gap); present on hap2 (705 aa, 99% identical to DP)", "DP": "intact, 705-aa core",
            "Reads covering the site": "26 CW Iso-Seq reads map to the DP gene", "Alleles in reads": "–",
            "Read identity": "median 91% to DP", "Tissues (reads)": "not recorded",
            "Conclusion": "Gene present and expressed in lineage B; absence from CW hap1 is an assembly gap",
            "Source": "Results (copper handling)"}),
    dict(Site="ATP7-B exon 8, codons 448 and 463", Gene="ATP7-B",
         **{"CW assembly": "TAA (448) and TGA (463)", "DP": "open reading frame (Leu)",
            "Reads covering the site": "Iso-Seq: no clean full-length match across the region",
            "Alleles in reads": "CW HiFi (genomic) reads: both stops in 26 of 26 reads at each codon",
            "Read identity": "–", "Tissues (reads)": "–",
            "Conclusion": "Lineage-B pseudogene; transcripts do not test the site", "Source": "Results (copper handling); Supplementary Table 4"}),
    dict(Site="GCLM (CW g19387) expression", Gene="GCLM",
         **{"CW assembly": "1 copy; not recognised by eggNOG", "DP": "1 copy", "Reads covering the site": "not recorded",
            "Alleles in reads": "–", "Read identity": "41% identity to human GCLM over 252 aa (protein)",
            "Tissues (reads)": "gut, crop, gizzard, nerve cord, seminal vesicle",
            "Conclusion": "Expressed", "Source": "Results (glutathione synthesis)"}),
    dict(Site="ABCB6/HMT-1 (g7650) expression", Gene="ABCB6/HMT-1",
         **{"CW assembly": "intact, 906–908 aa", "DP": "intact", "Reads covering the site": f"{sum(ab.values())} reads",
            "Alleles in reads": "full-length reads match human ABCB6 over residues 6–834 (52%)",
            "Read identity": "–", "Tissues (reads)": tissues(ab),
            "Conclusion": "Expressed; gene missed by the assembly searches and recovered from transcripts",
            "Source": "abcb6_reads.txt; Methods (searches for absent genes)"}),
    dict(Site="ZIP4/12-like g15049 and its second chr10 copy; CW chr5 copy g8369", Gene="ZIP4/12-like",
         **{"CW assembly": "g15049 BRAKER model 153 aa (C-terminus only); second copy missing from hap1; g8369 with stops",
            "DP": "g15049 551 aa; second copy present; no chr5 copy",
            "Reads covering the site": "one or two Iso-Seq reads per copy (3.54 million reads)",
            "Alleles in reads": "g15049 full length (552 aa) from one read; second copy in a crop read; g8369 stops in its reads",
            "Read identity": "–", "Tissues (reads)": "crop (second copy); others not recorded",
            "Conclusion": "g15049 rebuilt (552 aa); second copy present in lineage B; g8369 a CW-only pseudogene",
            "Source": "Results (ZIP)"}),
    dict(Site="HSP70 g16173 expression", Gene="HSP70 (g16173)",
         **{"CW assembly": "634-aa model, 80% identical to DP", "DP": "641-aa model",
            "Reads covering the site": "0 reads at ≥ 97% identity in any tissue",
            "Alleles in reads": "1,501 reads align at 85–92%: 687 from BiP g10233 (all ≥ 97% to it), 777 from an intron-4 repeat",
            "Read identity": "–", "Tissues (reads)": "–", "Conclusion": "Not detectably expressed",
            "Source": "Results (stress proteins)"}),
    dict(Site="Ferroportin expression", Gene="Ferroportin",
         **{"CW assembly": "1 gene on a haplotig pair, 602–605 aa", "DP": "1 gene",
            "Reads covering the site": "0 (also with the worm's own protein as query)", "Alleles in reads": "–",
            "Read identity": "–", "Tissues (reads)": "–",
            "Conclusion": "Not detected in CW Iso-Seq; expressed in other L. rubellus TSA sets (97% identity)",
            "Source": "Methods (searches for absent genes)"}),
]
t5 = pd.DataFrame(rows)
t5.to_pickle(os.path.join(BUILD, "table5.pkl"))
print(t5[["Site", "Reads covering the site", "Tissues (reads)"]].to_string(max_colwidth=70))
print("recount wMT-1:", dict(mt), dict(val), min(ids), max(ids))

# ---------------- Table 6 ----------------
A = [
    ("CW and DP assemblies (chromosome scaffolds)", "Local tblastn, mt_genome_search.py", "Human NRAMP1 and DMT1; 7 polychaete NRAMPs; translated Hirudo nipponia TSA",
     "e ≤ 1e-5; relaxed to e ≤ 1 in the first-stage search", "No hits", "–"),
    ("G assembly and unplaced contigs, CW hap2, G purged haplotigs", "As above", "As above", "As above", "No hits", "–"),
    ("CW Iso-Seq reads (3.54 million reads, ten tissues)", "DIAMOND blastx of all reads; tblastn of a read database",
     "Human and polychaete NRAMPs", "–", "No read in any tissue", "SPCA (g18382) detected in every tissue"),
    ("NCBI WGS, Clitellata (taxid 42113)", "NCBI web tblastn", "Dimorphilus gyrociliatus NRAMP (A0A7I8VM15); human DMT1; Capitella NRAMP (R7VCE5)",
     "default web settings", "19 contigs (earthworms and leeches; part B)", "Non-clitellate Annelida (taxid 6340): full-length NRAMPs"),
    ("NCBI TSA, Hirudinea", "NCBI web tblastn", "As above", "–",
     "Hirudo nipponia GKTG01066324.1 (568 aa, 91.7% identical to human DMT1: mammalian contaminant); "
     "Patagoniobdella sp. fragments GIWB01026435.1, GIWB01026436.1, GIWB01106407.1 (part D)", "–"),
    ("NCBI TSA, aquatic oligochaetes (Lumbriculidae, Naididae, Enchytraeidae)", "Downloaded TSA sets, local tblastn",
     "Human DMT1; Capitella and Dimorphilus NRAMPs", "e ≤ 1e-10", "No hit in any set (part C)", "SPCA1 found in every set but one (part C)"),
]
t6a = pd.DataFrame(A, columns=["Data searched", "Method", "Queries", "Threshold", "Result", "Positive control"])

# part B: WGS hits
import io
cc = pd.read_csv(io.StringIO(open(f"{T}/contig_check.txt").read().split("\n\n")[0]), sep="\t")
nc = open(f"{T}/nramp_checks.txt").read()
sec2 = nc.split("=== 2.")[1].split("=== 3.")[0].strip().split("\n")[1:]
h2 = [l.split("\t") for l in sec2 if l.strip()]
hd = {r[0]: r for r in h2[1:]}
rel = {}
for l in nc.split("=== 3.")[1].split("\n"):
    m = re.match(r"WGS_(\S+?)_([A-Z]{4,6}\d+\.\d+) \((\d+) aa\): (.*)", l)
    if m: rel[m.group(2)] = (m.group(3), m.group(4))
rows = []
for _, r in cc.iterrows():
    a = r.accession; h = hd.get(a, [a, "", "", "", "", "", "", ""])
    rows.append({
        "WGS contig": a, "Species": r.organism, "Group": "earthworm" if r.organism in ("Eisenia fetida", "Eudrilus eugeniae") else
        ("enchytraeid" if r.organism == "Buchholzia appendiculata" else "leech"),
        "Translated hit (aa)": int(rel[a][0]) if a in rel else "",
        "Best query": h[2], "Identity to best query (%)": h[3], "HSPs": h[4],
        "Contig length examined (bp)": int(r.window_bp), "GC (%)": int(r["GC%"]),
        "Coding fraction, ORFs ≥ 300 nt (%)": int(r["coding%(ORF>=300)"]),
        "GT–AG intron between HSPs": h[7] if len(h) > 7 else "",
        "Closest sequences in the SLC11 tree set (blastp, top 3)": rel.get(a, ("", "–"))[1],
    })
t6b = pd.DataFrame(rows)

# part C: aquatic oligochaete TSA
rows = []; sp = None; ts = None
for l in open(f"{T}/nramp_oligo_local.txt"):
    m = re.match(r"===== (.+)", l)
    if m: sp = m.group(1).strip(); continue
    if "no TSA assembly" in l: rows.append({"Species": sp, "TSA set": "none at NCBI", "NRAMP queries": "–", "SPCA1 control": "–"}); continue
    m = re.match(r"\s+-- (\S+)", l)
    if m: ts = m.group(1); rows.append({"Species": sp, "TSA set": ts, "NRAMP queries": "", "SPCA1 control": ""}); continue
    m = re.match(r"\s+(DMT1_human|NRAMP_Capitella|NRAMP_Dimorphilus)\s+(.*)", l)
    if m and rows: rows[-1]["NRAMP queries"] += ("; " if rows[-1]["NRAMP queries"] else "") + f"{m.group(1)}: {m.group(2).strip()}"
    m = re.match(r"\s+SPCA1_control\s+(.*)", l)
    if m and rows and not rows[-1]["SPCA1 control"]: rows[-1]["SPCA1 control"] = re.sub(r"\s+", " ", m.group(1).strip())
t6c = pd.DataFrame(rows)
t6c["NRAMP queries"] = t6c["NRAMP queries"].str.replace(r"(DMT1_human|NRAMP_Capitella|NRAMP_Dimorphilus): no hit \(e <= 1e-10\)(; )?", "", regex=True)
t6c.loc[t6c["NRAMP queries"] == "", "NRAMP queries"] = "no hit with any of the three queries (e ≤ 1e-10)"
t6c["SPCA1 control"] = t6c["SPCA1 control"].replace("", "–")

# part D: Patagoniobdella fragments
rows = []
for l in open(f"{T}/pata_hittable.txt"):
    if l.startswith("#") or not l.strip(): continue
    f = l.split("\t")
    rows.append({"TSA fragment": f[1], "Aligned length (aa)": int(f[3]), "Identity to query (%)": float(f[2]),
                 "e-value": f[10], "Query range (aa)": f"{f[6]}–{f[7]}"})
t6d = pd.DataFrame(rows)
best = {}
cur = None
for l in open(f"{T}/pata_check.txt"):
    m = re.match(r"== Patagoniobdella_sp\.\|(\S+)", l)
    if m: cur = m.group(1); continue
    m = re.match(r"\s+(\S+)\s+([\d.]+)%\s+(\d+) aa", l)
    if m and cur and cur not in best: best[cur] = f"{m.group(1)} {m.group(2)}% over {m.group(3)} aa"
t6d["Best match among animal NRAMPs (pata_check)"] = t6d["TSA fragment"].map(best)
for n, d in (("6a", t6a), ("6b", t6b), ("6c", t6c), ("6d", t6d)):
    d.to_pickle(os.path.join(BUILD, f"table{n}.pkl"))
print(t6b.to_string(max_colwidth=40)); print(t6c.to_string()); print(t6d.to_string())
