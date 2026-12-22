#!/usr/bin/env python3
"""
nramp_checks.py - three quick checks on the SLC11 tree inputs (no internet, light on memory).

  1. Leech TSA "NRAMP" (nramp_leech_prot.faa) vs human DMT1/NRAMP1 and Capitella: % identity.
     ~98-100% to human = human contamination of the TSA set, not a leech gene.
  2. Every WGS hit region in wgs_tmp/ (saved by fetch_wgs_hits.py): GC of the region, number of HSPs,
     the genomic gaps between query-adjacent HSPs and whether they carry GT...AG ends.
     Introns (gaps of ~40-5000 bp with GT..AG) = eukaryotic gene; one continuous ORF + high GC = bacterial.
  3. Closest relatives of each WGS protein among all sequences in the tree (blastp, top 3).

Run from ~/Projects/Genomes/gene_family_search with the 'general' env active:
  python3 nramp_checks.py > nramp_checks.txt
"""
import glob, os, subprocess, tempfile

def records(p):
    n, s = None, []
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            if n: yield n, "".join(s)
            n, s = l[1:], []
        elif l: s.append(l)
    if n: yield n, "".join(s)

def run(cmd):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout

tmp = tempfile.mkdtemp()
def fa(name, seq):
    p = os.path.join(tmp, f"{abs(hash(name))}.faa")
    open(p, "w").write(f">{name}\n{seq}\n")
    return p

tree = dict(records("tree_nramp/slc11.faa"))
def pick(prefix):
    return next((k for k in tree if k.startswith(prefix)), None)

print("=== 1. Leech TSA 'NRAMP' identity ===")
refs = [pick("Hsap_SLC11A2"), pick("Hsap_SLC11A1"), pick("POLY_tr_R7VCE5"), pick("POLY_tr_A0A7I8VM15")]
if os.path.exists("nramp_leech_prot.faa"):
    for h, s in records("nramp_leech_prot.faa"):
        q = fa(h, s.replace("-", "").replace("*", ""))
        print(f"{h.split()[0]}  ({len(s)} aa)")
        for r in refs:
            if not r: continue
            o = run(["blastp", "-query", q, "-subject", fa(r, tree[r]), "-outfmt", "6 pident length qcovs evalue", "-max_hsps", "1"])
            print(f"   vs {r:40s} " + (o.split("\n")[0].replace("\t", "  ") if o else "no hit"))
else:
    print("nramp_leech_prot.faa not found")

print("\n=== 2. WGS hit regions: GC, HSPs, introns ===")
Q = "wgs_tmp/queries.faa"
comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
print("accession\tGC%\tbest_query\tpid\tn_HSPs\tstrand\tgaps_bp(query_gap)\tGT..AG")
for rp in sorted(glob.glob("wgs_tmp/*.fa")):
    acc = os.path.basename(rp)[:-3]
    seq = "".join(l.strip() for l in open(rp) if not l.startswith(">")).upper()
    gc = 100 * sum(seq.count(c) for c in "GC") / max(1, len(seq) - seq.count("N"))
    o = run(["tblastn", "-query", Q, "-subject", rp, "-evalue", "1e-3", "-seg", "no",
             "-outfmt", "6 qseqid qstart qend sstart send bitscore pident"])
    hs = [l.split("\t") for l in o.splitlines()]
    if not hs:
        print(f"{acc}\t{gc:.0f}\t-\t-\t0"); continue
    bq = max({h[0] for h in hs}, key=lambda q: sum(float(h[5]) for h in hs if h[0] == q))
    keep = []
    for h in sorted((h for h in hs if h[0] == bq), key=lambda h: -float(h[5])):
        q0, q1, s0, s1 = map(int, h[1:5])
        if all(q1 < k[1] or q0 > k[2] for k in keep):
            keep.append((float(h[6]), q0, q1, s0, s1))
    keep.sort(key=lambda k: k[1])
    strand = "+" if keep[0][3] < keep[0][4] else "-"
    s = seq if strand == "+" else seq.translate(comp)[::-1]
    L = len(seq)
    def fw(p):  # position on the coding strand (1-based)
        return p if strand == "+" else L - p + 1
    gaps, motifs = [], []
    for a, b in zip(keep, keep[1:]):
        e = fw(a[4]); st = fw(b[3])           # end of HSP a, start of HSP b on coding strand
        g = st - e - 1
        gaps.append(f"{g}({b[1] - a[2] - 1})")
        if g >= 30:
            don = s[max(0, e - 10):e + 12]; acc_ = s[max(0, st - 13):st + 9]
            motifs.append("yes" if "GT" in don and "AG" in acc_ else "no")
    pid = sum(k[0] * (k[2] - k[1] + 1) for k in keep) / sum(k[2] - k[1] + 1 for k in keep)
    print(f"{acc}\t{gc:.0f}\t{bq.split('|')[-1][:18]}\t{pid:.0f}\t{len(keep)}\t{strand}\t{','.join(gaps) or '-'}\t{','.join(motifs) or '-'}")

print("\n=== 3. Closest relatives of each WGS protein in the tree (blastp, top 3) ===")
allp = os.path.join(tmp, "all.faa")
with open(allp, "w") as f:
    for k, v in tree.items(): f.write(f">{k}\n{v}\n")
for k, v in tree.items():
    if not k.startswith("WGS_"): continue
    o = run(["blastp", "-query", fa(k, v), "-subject", allp, "-outfmt", "6 sseqid pident length bitscore", "-max_hsps", "1"])
    hits = [l.split("\t") for l in o.splitlines() if l.split("\t")[0] != k][:3]
    print(f"{k} ({len(v)} aa): " + "; ".join(f"{h[0]} {float(h[1]):.0f}%/{h[2]}aa" for h in hits))
