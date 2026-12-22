#!/usr/bin/env python3
"""Supplementary Table 4: contig audit summary (CW scaffolds vs DP) and family genes in flagged stretches."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import re
import pandas as pd

T = os.path.join(SUPP_INPUT, "top")
c = pd.read_csv(f"{T}/cw_audit_contigs.tsv", sep="\t")
f = pd.read_csv(f"{T}/cw_audit_foreign_blocks.tsv", sep="\t")
d = pd.read_csv(f"{T}/cw_audit_duplicated.tsv", sep="\t")
s = pd.read_csv(f"{T}/cw_audit_suspect_genes.tsv", sep="\t")

mb = lambda x: round(x / 1e6, 2)
rows = [
    ("Contigs analysed (split at RagTag gaps of ≥ 100 N; ≥ 10 kb)", len(c), mb(c.length.sum()), "All CW contigs on the 18 chromosome scaffolds"),
    ("Misplaced contigs", int(c.misplaced.sum()), mb(c[c.misplaced].length.sum()),
     "Best-matching DP chromosome differs from the RagTag placement"),
    ("Contigs with solid foreign blocks", f[f.solid].contig.nunique(), mb(c[c.contig.isin(f[f.solid].contig)].length.sum()),
     "Mb = contig length. Contigs carrying ≥ 1 block of ≥ 10 kb aligned to a non-placement chromosome (≥ 60% of the block aligned)"),
    ("Solid foreign blocks", int(f.solid.sum()), mb(f[f.solid].length.sum()), "Mb = total block length"),
    ("Chimeric contigs", int(c.chimeric.sum()), mb(c[c.chimeric].length.sum()),
     "A foreign block ≥ 50 kb, or ≥ 15 kb and ≥ 25% of the contig"),
    ("Unaligned contigs", int(c.unaligned.sum()), mb(c[c.unaligned].length.sum()), "No qualifying alignment to DP"),
    ("Contigs in a doubly covered DP stretch", int(c.in_duplicated_stretch.sum()), mb(c[c.in_duplicated_stretch].length.sum()),
     "Contig contributes ≥ 10 kb to a DP stretch of ≥ 20 kb covered by two or more CW contigs"),
    ("Doubly covered DP stretches, all", len(d), mb(d.doubled_bp.sum()), "Mb = doubly covered DP sequence"),
]
cls = d.interpretation.str.replace(r" \[.*", "", regex=True)
LAB = {
    "near-identical: likely assembly duplication": "near-identical (CW–CW identity ≥ 99.5%): likely assembly duplication",
    "haplotype pair or duplication: check read depth": "CW–CW identity 90–99.5%: haplotype pair or duplication",
    "divergent (<90%): repeats or old paralogous region": "CW–CW identity < 90%: repeats or old paralogous region",
    "CW copies barely align to each other: repeats / not tested": "CW copies barely align to each other: repeats, not tested",
}
for k in LAB:
    sub = d[cls == k]
    rows.append((f"   {LAB[k]}", len(sub), mb(sub.doubled_bp.sum()), ""))
rows.append(("BRAKER genes in flagged stretches", s.gene_id.nunique(), "", "Genes on misplaced contigs, in foreign blocks or in doubly covered stretches"))
summary = pd.DataFrame(rows, columns=["Category", "Number", "Mb", "Definition"])

# family models on flagged CW sequence (position-based): every CW family model on the chromosome scaffolds
t2 = pd.read_pickle(os.path.join(BUILD, "table2.pkl"))
cw = t2[(t2["Genome"] == "CW (lineage B)") & (t2["Sequence set"] == "Chromosome scaffolds")]
d["cls"] = cls
close = d[d.cls.isin(["near-identical: likely assembly duplication", "haplotype pair or duplication: check read depth"])]
sus = s.groupby("gene_id").reason.apply(lambda x: "; ".join(dict.fromkeys(x))).to_dict()
fb = f[f.solid]
out = []
for _, r in cw.iterrows():
    sc, a, b = r["Scaffold or contig"], r["Start"], r["End"]
    ct = c[(c.scaffold == sc) & (c.start <= b) & (c.end >= a)]
    flags = []
    for _, k in ct.iterrows():
        if k.misplaced: flags.append(f"misplaced contig (best match DP {k.best_dp_chrom})")
        for _, dd in close.iterrows():
            if k.contig in dd.contigs.split(";"):
                flags.append(f"contig in a doubly covered DP stretch, {LAB[dd.cls].split(':')[0]} "
                             f"(DP {dd.dp_chrom}:{dd.dp_start:,}-{dd.dp_end:,}; CW–CW identity {dd.cw_cw_identity:.3f})")
    bl = fb[(fb.scaffold == sc) & (fb.scaf_start <= b) & (fb.scaf_end >= a)]
    for _, k in bl.iterrows():
        flags.append(f"in a foreign block ({k.length:,} bp matching DP {k.dp_chrom}:{k.dp_start:,}-{k.dp_end:,})")
    g = str(r["Overlapping BRAKER or Liftoff gene"])
    if not flags: continue
    out.append({
        "Gene family": r["Gene family"], "Subfamily or class": r["Subfamily or class"],
        "Locus group (Supplementary Table 2)": r["Locus group"],
        "Locus class (copy number CW, DP, G)": r["Locus class (copy number CW, DP, G)"],
        "CW model (search folder: model)": f'{r["Search folder"]}: {r["Model ID"]}', "Chromosome": r["Chromosome"],
        "Scaffold": sc, "Start": a, "End": b, "Overlapping BRAKER gene": g if g != "" else "–",
        "Contig(s)": "; ".join(ct.contig), "Contig flags": "; ".join(dict.fromkeys(flags)) or "–",
    })
genes = pd.DataFrame(out)
genes["_c"] = genes.Chromosome.str[3:].astype(int)
genes = genes.sort_values(["_c", "Start"]).drop(columns="_c")
summary.to_pickle(os.path.join(BUILD, "table4a.pkl"))
genes.to_pickle(os.path.join(BUILD, "table4b.pkl"))
print(summary.to_string())
print(len(genes), "family genes in flagged stretches")
print(genes[["Chromosome","Start","Subfamily or class","Locus class (copy number CW, DP, G)","Contig flags"]].to_string(max_colwidth=70))
