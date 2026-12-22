#!/usr/bin/env python3
"""table9_checks.py - fill the two [pending] entries of Supplementary Table 9.

Subcommands
  genes    count gene and transcript models in a Liftoff GFF3 (plain or .gz)
           python3 table9_checks.py genes G_liftoff.gff3 [--unmapped unmapped_features.txt]
  split    split an assembly into contigs at runs of >= 100 N (input for Tiara)
           python3 table9_checks.py split CW_genome.fa CW_contigs.fa
  summary  summarise Tiara classes by number and Mb, for chromosome scaffolds and unplaced sequences
           python3 table9_checks.py summary CW_contigs.fa CW_tiara.txt
"""
import sys, re, gzip, argparse, collections

def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

def read_fasta(p):
    name, seq = None, []
    with opn(p) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)

def genes(a):
    n = collections.Counter(); flags = collections.Counter()
    with opn(a.gff) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            t = c[2]
            n[t] += 1
            if t == "gene":
                for k in ("partial_mapping=True", "low_identity=True", "valid_ORFs=0"):
                    if k in c[8]:
                        flags[k] += 1
    print("feature\tcount")
    for t in ("gene", "mRNA", "transcript", "CDS", "exon"):
        if n[t]:
            print(f"{t}\t{n[t]}")
    for k, v in flags.items():
        print(f"gene with {k}\t{v}")
    if a.unmapped:
        with open(a.unmapped) as f:
            print("unmapped features\t" + str(sum(1 for l in f if l.strip())))

def split(a):
    out = open(a.out, "w"); nc = 0; bp = 0
    gap = re.compile(r"[Nn]{100,}")
    for name, s in read_fasta(a.fasta):
        start = 0; i = 0
        for m in list(gap.finditer(s)) + [None]:
            end = m.start() if m else len(s)
            piece = s[start:end]
            if piece:
                i += 1; nc += 1; bp += len(piece)
                out.write(f">{name}__c{i}\n")
                for k in range(0, len(piece), 80):
                    out.write(piece[k:k + 80] + "\n")
            if m:
                start = m.end()
    out.close()
    print(f"{nc} contigs, {bp / 1e6:.2f} Mb written to {a.out}", file=sys.stderr)

def summary(a):
    L = {n: len(s) for n, s in read_fasta(a.fasta)}
    cls = {}
    with open(a.tiara) as f:
        head = f.readline().rstrip("\n").split("\t")
        i1 = head.index("class_fst_stage"); i2 = head.index("class_snd_stage")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= i2:
                continue
            k = c[i1] if c[i2] in ("n/a", "", "NA") else f"{c[i1]}/{c[i2]}"
            cls[c[0].split()[0]] = k
    tab = collections.defaultdict(lambda: [0, 0])
    for n, l in L.items():
        where = "chromosome scaffolds" if "_RagTag" in n.split("__c")[0] else "unplaced"
        k = cls.get(n, "not classified (< 3 kb)")
        tab[(where, k)][0] += 1; tab[(where, k)][1] += l
    print("where\tclass\tcontigs\tMb")
    for (w, k), (c, b) in sorted(tab.items()):
        print(f"{w}\t{k}\t{c}\t{b / 1e6:.3f}")

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
s = p.add_subparsers(dest="cmd", required=True)
g = s.add_parser("genes"); g.add_argument("gff"); g.add_argument("--unmapped")
x = s.add_parser("split"); x.add_argument("fasta"); x.add_argument("out")
y = s.add_parser("summary"); y.add_argument("fasta"); y.add_argument("tiara")
a = p.parse_args()
{"genes": genes, "split": split, "summary": summary}[a.cmd](a)
