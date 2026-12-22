#!/usr/bin/env python3
"""
g16173_rest.py - where do the ~780 reads that align to g16173 (85-90%) but to no other HSP70 gene land:
on g16173's exons, or in its introns (e.g. a transposon copy, whose transcripts from elsewhere in the
genome would align at ~85-90%)?

Uses iso_g16173/reads_vs_region.paf (from iso_counts.py) and hsp70_hit_reads.txt (reads that map to
the other HSP70 genes). Splits each remaining read's aligned blocks (cg:Z CIGAR) into exon and intron bp
of the CW g16173 model, and bins the alignment starts along the region.
Run from transcriptome/:
  minimap2 -c -x splice:hq -ub hsp70_regions.fa iso_g16173/core_reads.fa 2>/dev/null | cut -f1 | sort -u > hsp70_hit_reads.txt
  python3 g16173_rest.py
"""
import collections, re

CORE = (2004, 8996)                      # g16173 HSP70 part, region coordinates (region starts at 17,564,951)
EXONS = [(2004, 2759), (3288, 3437), (4568, 4803), (5225, 5379), (7972, 8451), (8872, 8996)]
hit = {l.strip() for l in open("hsp70_hit_reads.txt") if l.strip()}
reads = {}
for l in open("iso_g16173/reads_vs_region.paf"):
    f = l.rstrip("\n").split("\t")
    ts, te = int(f[7]), int(f[8])
    if min(te, CORE[1]) - max(ts, CORE[0]) < 300 or f[0] in hit:
        continue
    cg = re.search(r"cg:Z:(\S+)", l); de = re.search(r"de:f:([\d.]+)", l)
    pos, ex, intr = ts, 0, 0
    for n, op in re.findall(r"(\d+)([MIDNSH=X])", cg.group(1) if cg else ""):
        n = int(n)
        if op in "M=X":
            for a, b in EXONS:
                ex += max(0, min(pos + n, b) - max(pos, a))
            intr += n
        if op in "MDN=X":
            pos += n
    intr -= ex
    if f[0] not in reads or (ex + intr) > sum(reads[f[0]][:2]):
        reads[f[0]] = (ex, intr, ts, te, 1 - float(de.group(1)) if de else 0)
print(f"reads aligned to the g16173 HSP70 part (>= 300 bp) but not to the other HSP70 genes: {len(reads)}")
ex = sum(r[0] for r in reads.values()); intr = sum(r[1] for r in reads.values())
print(f"aligned bp on g16173 exons: {ex:,}; in introns/flanks: {intr:,} "
      f"(exons are {sum(b - a for a, b in EXONS):,} of {CORE[1] - CORE[0]:,} bp of the gene)")
mostly_ex = sum(1 for r in reads.values() if r[0] > r[1])
print(f"reads mostly on exons: {mostly_ex}; mostly intronic: {len(reads) - mostly_ex}")
print("\nalignment start/end (region coordinates, 500-bp bins): start bin -> reads")
b = collections.Counter((r[2] // 500 * 500, r[3] // 500 * 500) for r in reads.values())
for (s, e), n in b.most_common(12):
    print(f"   {s:>6}-{s + 499:<6} to {e:>6}-{e + 499:<6}: {n}")
ids = sorted(r[4] for r in reads.values())
print(f"\nidentity: median {ids[len(ids) // 2]:.3f}, 10th-90th percentile {ids[len(ids) // 10]:.3f}-{ids[9 * len(ids) // 10]:.3f}")
