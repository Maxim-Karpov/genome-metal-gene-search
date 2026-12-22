#!/usr/bin/env python3
"""
trxr_cterm.py - read the C-terminus of each thioredoxin reductase straight from a genome.

For each query protein it runs tblastn against the genome, then:
  - lists where the N-terminal part (first 120 aa) hits, to place each gene;
  - for every hit that reaches the last 30 aa of the query, prints the matched worm sequence
    and translates the next 15 nt of the genome in frame (TGA shows as U, other stops as *).

Usage: python3 trxr_cterm.py --genome DP.fa --query trxr_cw.faa
Needs tblastn and samtools. Memory use is small (one protein at a time, short regions only).
"""
import argparse, subprocess

CODE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
IDX = {b: i for i, b in enumerate("TCAG")}

def translate(nt):
    out = []
    for i in range(0, len(nt) - 2, 3):
        c = nt[i:i + 3]
        if c == "TGA":
            out.append("U")
        elif all(x in IDX for x in c):
            out.append(CODE[16 * IDX[c[0]] + 4 * IDX[c[1]] + IDX[c[2]]])
        else:
            out.append("X")
    return "".join(out)

def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))

def fetch(genome, chrom, a, b):
    out = subprocess.run(["samtools", "faidx", genome, f"{chrom}:{a}-{b}"], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=True).stdout
    return "".join(out.split("\n")[1:]).upper()

def read_fasta(path):
    seqs, n = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith(">"):
            n = l[1:].split()[0]; seqs[n] = ""
        elif n:
            seqs[n] += l
    return seqs

ap = argparse.ArgumentParser()
ap.add_argument("--genome", required=True)
ap.add_argument("--query", required=True)
ap.add_argument("--region", help="chrom:start-end to search instead of the whole genome")
ap.add_argument("--tail", type=int, default=0, help="use only the last N aa of each query")
ap.add_argument("--evalue", default="1e-5")
a = ap.parse_args()
subject, off, rchrom = a.genome, 0, None
if a.region:
    rchrom, rr = a.region.rsplit(":", 1)
    r0, r1 = (int(x.replace(",", "")) for x in rr.split("-"))
    with open("_region.fa", "w") as f:
        f.write(f">{rchrom}\n{fetch(a.genome, rchrom, r0, r1)}\n")
    subject, off = "_region.fa", r0 - 1

qs = read_fasta(a.query)
for name, seq in qs.items():
    if a.tail:
        seq = seq[-a.tail:]
    L = len(seq)
    with open("_q.faa", "w") as f:
        f.write(f">{name}\n{seq}\n")
    out = subprocess.run(["tblastn", "-query", "_q.faa", "-subject", subject, "-evalue", a.evalue, "-seg", "no",
                          "-word_size", "2" if a.tail else "3",
                          "-outfmt", "6 sseqid qstart qend sstart send pident evalue sseq"],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
    hits = [l.split("\t") for l in out.splitlines()]
    for h in hits:
        h[3], h[4] = str(int(h[3]) + off), str(int(h[4]) + off)
    print(f"\n=== {name} ({L} aa; ends ...{seq[-14:]})")
    print("  N-terminal hits (query 1-120), to place the gene:")
    for h in sorted(hits, key=lambda h: (h[0], int(h[3]))):
        if int(h[1]) <= 120 and not a.tail:
            print(f"    {h[0]}:{int(h[3]):,}-{int(h[4]):,}  q{h[1]}-{h[2]}  {float(h[5]):.0f}%  e={h[6]}")
    print("  C-terminal hits (reach the last 30 aa) and the genome just after them:")
    for h in sorted(hits, key=lambda h: (h[0], int(h[3]))):
        chrom, q1, q2, s1, s2, pid, ev, sseq = h[0], int(h[1]), int(h[2]), int(h[3]), int(h[4]), h[5], h[6], h[7]
        if q2 < L - 30 or (a.tail and q2 < L - 1):
            continue
        if s2 > s1:   # plus strand: next 15 nt after s2
            nxt = fetch(a.genome, chrom, s2 + 1, s2 + 15)
        else:         # minus strand: 15 nt before s2, reverse-complemented
            nxt = revcomp(fetch(a.genome, chrom, max(1, s2 - 15), s2 - 1))
        print(f"    {chrom}:{s1:,}-{s2:,}  q{q1}-{q2}/{L}  {float(pid):.0f}%  e={ev}")
        print(f"      worm ...{sseq[-16:]}  | next codons: {translate(nxt)}   ({nxt})")
