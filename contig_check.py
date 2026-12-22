#!/usr/bin/env python3
"""
contig_check.py - is a WGS "NRAMP" hit sitting in bacterial DNA or in animal DNA?

For each subject contig in the hit tables it downloads the hit region +-50 kb (NCBI efetch; the
download stops at the contig ends, which tells us how long the contig is around the hit) and reports:
  - GC overall and in 10-kb bins;
  - coding density: % of bases covered by open reading frames >= 300 nt (stop to stop, 6 frames).
    Bacterial DNA is ~85-90% coding, so long ORFs tile it. Animal genomic DNA (introns, intergenic)
    is mostly non-coding: ORFs >= 300 nt cover only a few % of it.
It also writes neighbours.faa: the longest other ORFs in each window (>= 600 nt, translated),
which can be pasted into NCBI web blastp for a final look at what the neighbouring genes are.

Usage (needs internet; memory-light, ~100 kb per contig):
  python3 contig_check.py --tables worm_wgs_hittable.txt worm_wgs_hittable2.txt > contig_check.txt
"""
import argparse, time, urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
STOPS = {"TAA", "TAG", "TGA"}
CODE = {}
b = "TCAG"
aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, x in enumerate(b):
    for j, y in enumerate(b):
        for k, z in enumerate(b):
            CODE[x + y + z] = aa[16 * i + 4 * j + k]

def get(url):
    for k in range(3):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read().decode()
        except Exception:
            time.sleep(2 * (k + 1))
    return ""

def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

def orfs(seq, minlen):
    """stop-to-stop ORFs >= minlen nt on both strands -> list of (start, end, strand, protein) in + coords (0-based, end excl.)"""
    L, out = len(seq), []
    for strand, s in (("+", seq), ("-", rc(seq))):
        for f in range(3):
            start = f
            for i in range(f, L - 2, 3):
                if s[i:i + 3] in STOPS:
                    if i - start >= minlen:
                        prot = "".join(CODE.get(s[j:j + 3], "X") for j in range(start, i, 3))
                        a, e = (start, i) if strand == "+" else (L - i, L - start)
                        out.append((a, e, strand, prot))
                    start = i + 3
    return out

ap = argparse.ArgumentParser()
ap.add_argument("--tables", nargs="+", required=True)
ap.add_argument("--window", type=int, default=50000)
a = ap.parse_args()

span = {}
for t in a.tables:
    for l in open(t):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        acc, s1, s2 = f[1], int(f[8]), int(f[9])
        lo, hi = min(s1, s2), max(s1, s2)
        o = span.get(acc, (lo, hi))
        span[acc] = (min(o[0], lo), max(o[1], hi))

print("accession\torganism\twindow_bp\tbp_before_hit\tbp_after_hit\tGC%\tcoding%(ORF>=300)\tGC_by_10kb\tcoding%_by_10kb")
nb = open("neighbours.faa", "w")
for acc, (lo, hi) in sorted(span.items()):
    r0 = max(1, lo - a.window)
    raw = get(f"{E}efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&seq_start={r0}&seq_stop={hi + a.window}")
    time.sleep(0.4)
    if not raw.startswith(">"):
        print(f"{acc}\t(no sequence)"); continue
    title, body = raw.split("\n", 1)
    w = title[1:].split()
    org = f"{w[1]} {w[2]}" if len(w) > 2 else "?"
    seq = body.replace("\n", "").upper()
    L = len(seq)
    h0, h1 = lo - r0, hi - r0 + 1                 # hit inside the window (0-based)
    before, after = h0, L - h1
    gc = lambda s: 100 * sum(s.count(c) for c in "GC") / max(1, len(s) - s.count("N"))
    os_ = orfs(seq, 300)
    cov = bytearray(L)
    for s0, e0, _, _ in os_:
        cov[s0:e0] = b"\x01" * (e0 - s0)
    bins = range(0, L, 10000)
    gcb = ",".join(f"{gc(seq[i:i + 10000]):.0f}" for i in bins)
    cvb = ",".join(f"{100 * sum(cov[i:i + 10000]) / max(1, len(seq[i:i + 10000])):.0f}" for i in bins)
    print(f"{acc}\t{org}\t{L}\t{before}\t{after}\t{gc(seq):.0f}\t{100 * sum(cov) / L:.0f}\t{gcb}\t{cvb}")
    # neighbours: longest ORFs >= 600 nt not overlapping the hit
    nbs = sorted((o for o in os_ if o[1] - o[0] >= 600 and (o[1] < h0 or o[0] > h1)), key=lambda o: o[0] - o[1])[:6]
    for s0, e0, st, p in sorted(nbs):
        m = p.find("M")
        p = p[m:] if 0 <= m < len(p) - 100 else p
        nb.write(f">{acc}_{r0 + s0}-{r0 + e0}{st} {org}\n{p}\n")
nb.close()
print("\nwrote neighbours.faa (longest ORFs >= 600 nt next to each hit)")
