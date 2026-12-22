#!/usr/bin/env python3
"""
zip4_check.py - is the 153-aa ZIP g15049 (and its fragment relatives) a truncated model, and is
the CW chr5 copy (g8369) a real gene?

1. tblastn of full-length ZIP4/12-type proteins (Capitella R7UDI4, 806 aa; human ZIP4 and ZIP12,
   taken from tree_zip/zip.faa) against both genomes. For each locus window it lists every HSP in
   genome order with the QUERY range it covers. If the 153-aa model is a C-terminal piece, hits to
   the N-terminal part of the queries (positions ~1-450) appear upstream of it.
2. The CW contig that holds g8369 (chr5): its length, and where it aligns on DP chr5 and DP chr10
   (minimap2 asm20). If it matches DP chr10, chr5's copy is a misplaced or duplicated piece of chr10.

Run from gene_family_search, 'general' env:
  python3 zip4_check.py --cw $GENOMES/chromosomes/genome_softmasked.fa \
                        --dp $GENOMES/DP_chromosomes/DP_genome.fa > zip4_check.txt
Memory: one chromosome at a time (about 50-70 MB), never a whole genome.
"""
import argparse, os, re, subprocess

ap = argparse.ArgumentParser()
ap.add_argument("--cw", required=True)
ap.add_argument("--dp", required=True)
ap.add_argument("--refs", default="tree_zip/zip.faa")
ap.add_argument("--cw-db", default="zip_CW/genome_db")
ap.add_argument("--dp-db", default="zip_DP_all/genome_db")
ap.add_argument("--tmp", default="zip4_tmp")
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)

def run(cmd):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout

# ---- queries ----
WANT = ("Ctel_x_R7UDI4", "Hsap_SLC39A4_Q6P5W5", "Hsap_SLC39A12_Q504Y0")
q = os.path.join(a.tmp, "queries.faa")
keep, n = False, 0
with open(q, "w") as out:
    for l in open(a.refs):
        if l.startswith(">"):
            keep = l[1:].split()[0] in WANT; n += keep
        if keep: out.write(l)
print(f"{n} full-length queries: {', '.join(WANT)}")

# ---- 1. tblastn, per locus window ----
LOCI = {"CW": [("OX243820.1_RagTag", 36.55e6, 36.95e6, "g15049 chr10"),
               ("OX243815.1_RagTag", 45.75e6, 46.15e6, "g8369 chr5"),
               ("OX243811.1_RagTag", 67.30e6, 67.70e6, "chr1 108-aa fragment")],
        "DP": [("OX243820.1", 37.75e6, 38.20e6, "g15049 chr10 (+ 116-aa fragment)"),
               ("OX243811.1", 64.80e6, 65.20e6, "chr1 108-aa fragment")]}
for lin, db in (("CW", a.cw_db), ("DP", a.dp_db)):
    out = run(["tblastn", "-query", q, "-db", db, "-evalue", "1e-5", "-seg", "no", "-max_target_seqs", "50",
               "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"])
    hits = [l.split("\t") for l in out.splitlines()]
    print(f"\n===== {lin}: {len(hits)} HSPs in total")
    # where else do these proteins hit? (chromosome, 0.5-Mb bin) summary
    bins = {}
    for h in hits:
        k = (h[1], int(min(int(h[6]), int(h[7])) // 5e5) / 2)
        bins.setdefault(k, set()).add(h[0].split("_")[-1])
    print("hit clusters (chrom, Mb bin -> queries):")
    for (c, b), qs in sorted(bins.items()):
        print(f"   {c} {b:.1f} Mb: {', '.join(sorted(qs))}")
    for chrom, lo, hi, name in LOCI[lin]:
        print(f"\n-- {lin} {name}: {chrom}:{int(lo)}-{int(hi)}")
        sel = [h for h in hits if h[1] == chrom and lo <= min(int(h[6]), int(h[7])) <= hi]
        if not sel:
            print("   no HSP"); continue
        for h in sorted(sel, key=lambda h: (h[0], min(int(h[6]), int(h[7])))):
            s0, s1 = int(h[6]), int(h[7])
            print(f"   {h[0].split('_')[-1]:7s} query {int(h[4]):4d}-{int(h[5]):4d}  genome {min(s0, s1):>10d}-{max(s0, s1):<10d} "
                  f"{'+' if s1 > s0 else '-'}  id {float(h[2]):5.1f}%  e {h[8]}")

# ---- 2. the CW contig holding g8369 ----
def chrom_seq(fa, chrom):
    return "".join(run(["samtools", "faidx", fa, chrom]).split("\n")[1:]).upper()
cw5 = chrom_seq(a.cw, "OX243815.1_RagTag")
pos = 45957687
gaps = [(m.start(), m.end()) for m in re.finditer(r"N{100,}", cw5)]
start = max([e for s, e in gaps if e <= pos] or [0])
end = min([s for s, e in gaps if s >= pos] or [len(cw5)])
contig = cw5[start:end]
del cw5
print(f"\n===== CW contig holding g8369: OX243815.1_RagTag:{start + 1}-{end} ({(end - start) / 1e6:.2f} Mb); "
      f"g8369 sits {pos - start:,} bp from its start")
cf = os.path.join(a.tmp, "cw_contig.fa")
open(cf, "w").write(">cw_chr5_contig\n" + "\n".join(contig[i:i + 80] for i in range(0, len(contig), 80)) + "\n")
for dch in ("OX243815.1", "OX243820.1"):
    rf = os.path.join(a.tmp, f"{dch}.fa")
    if not os.path.exists(rf):
        open(rf, "w").write(run(["samtools", "faidx", a.dp, dch]))
    paf = run(["minimap2", "-x", "asm20", "-t", "4", rf, cf])
    aln = [l.split("\t") for l in paf.splitlines() if int(l.split("\t")[10]) >= 2000]
    cov = sum(int(x[3]) - int(x[2]) for x in aln)
    print(f"   vs DP {dch} ({'chr5' if dch.endswith('15.1') else 'chr10'}): {len(aln)} alignments >= 2 kb, "
          f"{cov / max(1, len(contig)):.0%} of the contig")
    for x in sorted(aln, key=lambda x: -int(x[10]))[:6]:
        print(f"      contig {int(x[2]):>9,}-{int(x[3]):<9,} -> DP {int(x[7]):>11,}-{int(x[8]):<11,} {x[4]}  "
              f"block {int(x[10]):,} bp, identity {int(x[9]) / int(x[10]):.3f}")
print("\ndone")
