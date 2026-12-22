#!/usr/bin/env python3
"""
assembly_stats.py - one table of assembly statistics for several assemblies (FASTA, FASTA.gz or hifiasm GFA).

For each assembly: sequences, total size, largest, N50/L50, N90, GC% (of non-N bases), N bases and gaps (runs of N),
contig-level N50 after splitting at gaps, and, when sequence names contain _RagTag (RagTag chromosome scaffolds) or
the DP accessions OX2438.., the number of chromosome-scale sequences, the size in them and the size left unplaced.

  python3 assembly_stats.py G_contigs=G.bp.p_ctg.gfa G_scaffolds=ragtag_G/ragtag.scaffold.fasta \
      CW_scaffolds=/path/CW.fa DP=/path/DP_genome.fa --out assembly_stats.tsv
Writes the table (assemblies as columns) to --out and prints it; also <out stem>.lengths.tsv (every sequence's length,
placed or not) for plots.
"""
import argparse, gzip, re, sys
import numpy as np

CHR = re.compile(r"_RagTag$|^OX2438\d\d")


def records(path):
    op = gzip.open if path.endswith(".gz") else open
    if path.endswith((".gfa", ".gfa.gz")):
        with op(path, "rt") as fh:
            for l in fh:
                if l.startswith("S\t"):
                    f = l.split("\t", 3); yield f[1], f[2]
        return
    name, buf = None, []
    with op(path, "rt") as fh:
        for l in fh:
            if l.startswith(">"):
                if name is not None: yield name, "".join(buf)
                name, buf = l[1:].split()[0], []
            else: buf.append(l.strip())
    if name is not None: yield name, "".join(buf)


def nx(lengths, x):
    s = np.sort(np.asarray(lengths, dtype=np.int64))[::-1]
    if len(s) == 0: return 0, 0
    c = np.cumsum(s); i = int(np.searchsorted(c, c[-1] * x))
    return int(s[i]), i + 1


def stats(path):
    L, ctg, names = [], [], []
    gc = acgt = nN = gaps = 0
    chr_n = chr_bp = 0
    for name, s in records(path):
        s = s.upper(); n = len(s)
        L.append(n); names.append(name)
        g = s.count("G") + s.count("C"); a = s.count("A") + s.count("T")
        gc += g; acgt += g + a
        runs = [m.span() for m in re.finditer(r"N+", s)]
        nN += sum(e - b for b, e in runs); gaps += len(runs)
        p = 0
        for b, e in runs:
            if b > p: ctg.append(b - p)
            p = e
        if n > p: ctg.append(n - p)
        if CHR.search(name): chr_n += 1; chr_bp += n
    tot = sum(L)
    n50, l50 = nx(L, 0.5); n90, l90 = nx(L, 0.9); c50, cl50 = nx(ctg, 0.5)
    row = {"sequences": len(L), "total (Mb)": tot / 1e6, "largest (Mb)": max(L) / 1e6 if L else 0,
           "N50 (Mb)": n50 / 1e6, "L50": l50, "N90 (Mb)": n90 / 1e6, "L90": l90, "GC (%)": 100 * gc / max(acgt, 1),
           "N bases (kb)": nN / 1e3, "gaps": gaps, "contigs (split at gaps)": len(ctg), "contig N50 (Mb)": c50 / 1e6,
           "contig L50": cl50}
    if chr_n:
        row.update({"chromosome scaffolds": chr_n, "in chromosomes (Mb)": chr_bp / 1e6,
                    "in chromosomes (%)": 100 * chr_bp / tot, "unplaced sequences": len(L) - chr_n,
                    "unplaced (Mb)": (tot - chr_bp) / 1e6})
    return row, list(zip(names, L))


def fmt(v):
    if isinstance(v, float): return f"{v:,.2f}"
    return f"{v:,}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("assemblies", nargs="+", help="label=path")
    ap.add_argument("--out", default="assembly_stats.tsv")
    a = ap.parse_args()
    res, keys, lens = {}, [], []
    for x in a.assemblies:
        if "=" not in x: sys.exit(f"give label=path, not {x}")
        lab, path = x.split("=", 1)
        print(f"reading {lab}: {path}", flush=True)
        res[lab], ls = stats(path)
        lens += [(lab, n, l) for n, l in ls]
        for k in res[lab]:
            if k not in keys: keys.append(k)
    labs = list(res)
    w = max(len(k) for k in keys) + 2
    print("\n" + " " * w + "".join(f"{l:>16}" for l in labs))
    for k in keys: print(f"{k:<{w}}" + "".join(f"{fmt(res[l][k]) if k in res[l] else '-':>16}" for l in labs))
    with open(a.out, "w") as fh:
        fh.write("statistic\t" + "\t".join(labs) + "\n")
        for k in keys: fh.write(k + "\t" + "\t".join(str(round(res[l][k], 4)) if k in res[l] else "" for l in labs) + "\n")
    stem = a.out[:-4] if a.out.endswith(".tsv") else a.out
    with open(stem + ".lengths.tsv", "w") as fh:
        fh.write("assembly\tsequence\tlength\n")
        for lab, n, l in lens: fh.write(f"{lab}\t{n}\t{l}\n")
    print(f"\n{a.out}; per-sequence lengths in {stem}.lengths.tsv")


if __name__ == "__main__":
    main()
