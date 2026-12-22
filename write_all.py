#!/usr/bin/env python3
"""Write Supplementary Data 1-4 (.xlsx) for Nature Communications."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_xlsx import book

P = BUILD + os.sep
t1 = pd.read_pickle(P + "table1.pkl")
t2 = pd.read_pickle(P + "table2.pkl")

# ---- Table 1
t1o = t1.drop(columns=["Search"]).rename(columns={"Gene family": "Search (gene family)"})
n1 = [
    "Search parameters are those of mt_genome_search.py (tblastn, hit clustering, exonerate protein2genome), taken from the "
    "run scripts run_G_families.sh, run_v2_families.sh, run_tandem_families.sh and run_ferritin_tandem.sh. The same query file "
    "and settings were used on CW, DP and G and on the unplaced contigs and other haplotypes. '(default)' marks a value not set on the command line, which takes the mt_genome_search.py default (e-value 10, word size 2, no SEG masking, merge gap 20 kb, flank 10 kb, maximum intron 20 kb, minimum score 30%; chosen for short Cys-rich proteins).",
    "Minimum score: models scoring below this percentage of the query's self-score were discarded. Merge gap: hits closer than this "
    "were joined into one locus. Flank: sequence added either side of a locus for exonerate. Maximum intron: longest intron allowed.",
    "Antioxidant-enzyme and stress-protein searches use tandem-array settings (merge gap and flank 5 kb), and ferritin the same; "
    "earlier runs with wider settings merged neighbouring tandem genes.",
    "The ATP7-B search used the DP ATP7-B model from the human-query search as its query. The IRON3 query (named MCO_tx) proved to be a "
    "SMAD-like protein; its hits are SMADs and were excluded (Methods).",
]
legend1 = ("For each gene-family search: how the query proteins were chosen, every query protein (CW BRAKER gene, L. rubellus "
           "sequence or external UniProt protein) with its annotation, and the search settings.")
p1 = book("Supplementary_Data_1.xlsx",
          [("Query sets", "Supplementary Data 1 | Query sets for the gene-family searches.", legend1, t1o, n1)])

# ---- Table 2
ann1 = dict(zip(t1.Query, t1["Query annotation"]))
t2 = t2.copy()
t2["Query annotation"] = [ann1.get(q) or a for q, a in zip(t2["Best query"], t2["Query annotation"])]
t2o = t2.drop(columns=["Search"]).rename(columns={"Gene family": "Search (gene family)"})
n2 = [
    "One row per gene model found by mt_genome_search.py in each genome: CW (lineage B, Cwmystwyth; RagTag-scaffolded hap1), "
    "DP (lineage A, reference genome) and G (lineage A, Glastonbury; RagTag-scaffolded purged primary). Sequence set: chromosome "
    "scaffolds, unplaced contigs, or the other haplotype (CW hap2; G purged haplotigs).",
    "Locus group: models of the three genomes joined by compare_families.py (reciprocal best hits ≥ 75% identity; extra copies and "
    "fragments joined to their best match at ≥ 85% identity over ≥ 50% of the shorter protein). Locus class gives the copy number in "
    "CW, DP and G (unplaced copies count only where a genome has no copy on its chromosomes). Other-haplotype models are attached to "
    "the locus they match best (≥ 90% identity, ≥ 50% coverage) and are not counted.",
    "Locus flags: fragment (a member < 60% of the longest), tandem (two copies < 200 kb apart in one genome), chrom differs, stops "
    "differ, shared stops, extra copy on an unplaced contig, and the number of copies on the other haplotype where a genome differs.",
    "Model status: internal stop(s) = premature stop codons in the model; fragment = < 60% of the longest protein in its locus; "
    "complete ORF = neither. Status describes the search model only: some stops and fragments are assembly or modelling errors, "
    "resolved in Supplementary Table 4 and the Supplementary Notes.",
    "These are raw search results. The copy numbers in Table 1 were curated from them: haplotigs, overlapping contig ends, misplaced "
    "contigs, fragments of one gene and non-family relatives (for example GST-domain proteins that are not transferases, and the SMAD "
    "hits of the IRON3 search) are counted once or removed, as described in Supplementary Notes 1–10.",
    "Coordinates are 1-based, inclusive, on the scaffold or contig named. Chromosome numbers follow the DP accessions (OX243811 = chr1 "
    "to OX243828 = chr18).",
]
legend2 = ("Per-locus results of the gene-family searches in the three genomes: position, best query, identity, coverage, internal "
           "stops, overlapping annotated gene, and the CW–DP–G locus group each model belongs to.")
p2 = book("Supplementary_Data_2.xlsx",
          [("Per-locus results", "Supplementary Data 2 | Per-locus results of the gene-family searches in CW, DP and G.", legend2, t2o, n2)])

# ---- Data 3: motifs
t3 = pd.read_pickle(P + "table3_regex.pkl")
t3 = t3.rename(columns={"Locus group": "Locus group (Supplementary Data 2)", "CW (position:residues)": "CW (lineage B)",
                        "DP": "DP (lineage A)", "G": "G (lineage A)"})
n3 = ["Each cell lists the models of one genome at the locus (chromosome:start in Mb), then the residues found. Sequence motifs were "
      "found by pattern search of the model proteins (positions are residue numbers in each model; 'absent' = pattern not found, "
      "usually a partial model or a substituted residue). Reference-numbered sites were read from a local alignment (BLOSUM62) to "
      "the reference protein (PCS: Arabidopsis PCS1, Q9S7Z3; SERCA: human SERCA1, O14983, whose numbering matches rabbit SERCA1a), or, "
      "for ZnT, from the E. coli FieF (YiiP, P69380) columns of the MAFFT alignment of Fig. 4b; G models, which are not in that tree, "
      "were mapped through the matching CW or DP tip. Residues in divergent regions of distant paralogues can be misaligned.",
      "Same residues in all models: the motif residues (positions ignored) are identical in every CW, DP and G model of the locus. "
      "Most 'no' entries are partial or split models, or known CW assembly errors (CCS Leu for Met; Supplementary Table 2). "
      "His–Cys spacing: residues between the catalytic Cys and His of PCS (107 in canonical, 118–127 in short PCS).",
      "Metallothionein: the genome-search model of wMT-1 lacks the first coding exon and carries the CW assembly Trp; the "
      "transcript-supported model is described in Supplementary Table 2 and Supplementary Fig. 6a."]
legend3 = ("Catalytic, metal-binding and family-signature residues of every gene model, compared between CW, DP and G locus by locus.")
p3 = book("Supplementary_Data_3.xlsx", [("Motifs", "Supplementary Data 3 | Motif residues by locus.", legend3, t3, n3)])

# ---- Data 4: phylogeny sequences
t10 = pd.read_pickle(P + "table10.pkl"); tt = pd.read_pickle(P + "table10_trees.pkl")
n4t = ["Pipeline: MAFFT 7.525 --auto; trimAl 1.5 -automated1; IQ-TREE 3.1.4 -m MFP (ModelFinder, BIC) -B 1000. Worm models shorter than 150 aa or "
       "with internal stops were left out of the gene-family trees (build_family_tree.py). Tree files and alignments are in the code "
       "repository (Code availability)."]
n4s = ["Role: L. rubellus = gene models from this study (CW, DP; ESTs and BAC proteins in the MT tree); Reference = other species; "
       "Outgroup (root) = sequences on which the tree is drawn rooted. Accession: UniProt accession, BRAKER gene ID, GenBank EST or "
       "WGS contig accession, or the model position where the model has no BRAKER gene.",
       "Fig. 3b, SLC11: WGS = translated hits in clitellate WGS contigs (Supplementary Table 3b); MntH = bacterial MntH; POLY = "
       "polychaete NRAMPs. Supplementary Fig. 7: one Pfam PF05023 protein per genus from UniProt reference proteomes."]
p4 = book("Supplementary_Data_4.xlsx", [
    ("Trees", "Supplementary Data 4a | Phylogenies: alignment, trimming and model settings.",
     "One row per maximum-likelihood tree shown in the paper.", tt, n4t),
    ("Sequences", "Supplementary Data 4b | Phylogeny sequences.",
     "Every sequence in every tree, with its species, accession or gene ID, source and role.", t10, n4s)])
for p in (p1, p2, p3, p4): print(p)
