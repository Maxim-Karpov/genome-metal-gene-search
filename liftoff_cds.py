#!/usr/bin/env python3
"""
liftoff_cds.py - coding sequences of the lifted gene models in one genome, as a FASTA keyed by the original BRAKER
transcript ID, for use as the query side (--cw-cds) of lineage_divergence.py (e.g. G vs DP within lineage A).

Kept: transcripts that Liftoff placed once only (no extra copies, no _N suffix) whose CDS does not overlap another
gene's lifted CDS, so that a haplotig or collapsed paralogue never stands in for the gene. --drop-partial also removes
models Liftoff flags as partial_mapping. CDS and stop_codon features are merged; the sequence is upper-cased (the
genome may be soft-masked) and reverse-complemented on the minus strand. Reading-frame checks are left to
lineage_divergence.py, which applies them to both sides and reports what it removes.
Light: reads one chromosome at a time.

  python3 liftoff_cds.py --lift braker_G_liftoff.gff3_polished --genome G_chr_softmasked.fa --out G_liftoff_cds.fa
"""
import argparse, collections, gzip, re

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--lift", required=True); ap.add_argument("--genome", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--drop-partial", action="store_true")
a = ap.parse_args()
op = lambda f: gzip.open(f, "rt") if f.endswith(".gz") else open(f)
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
attrs = lambda s: dict(kv.split("=", 1) for kv in s.strip().split(";") if "=" in kv)
flag = lambda d, k: str(d.get(k, "")).lower() == "true"
base = lambda i: re.sub(r"_\d+$", "", i)

genes, tx, cds = {}, {}, collections.defaultdict(list)
for l in op(a.lift):
    if l.startswith("#") or not l.strip(): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    at = attrs(f[8])
    if f[2] == "gene": genes[at.get("ID")] = at
    elif f[2] in ("mRNA", "transcript"): tx[at.get("ID")] = dict(at, chrom=f[0], strand=f[6])
    elif f[2] in ("CDS", "stop_codon"):
        for p in at.get("Parent", "").split(","): cds[p].append((int(f[3]), int(f[4])))

def merge(ex):
    out = []
    for s, e in sorted(ex):
        if out and s <= out[-1][1] + 1: out[-1] = (out[-1][0], max(out[-1][1], e))
        else: out.append((s, e))
    return out
cds = {k: merge(v) for k, v in cds.items() if k in tx}
copies = collections.Counter(base(t) for t in tx)

iv = collections.defaultdict(list)
for t, ex in cds.items():
    g = base(tx[t].get("Parent", t))
    for s, e in ex: iv[tx[t]["chrom"]].append((s, e, g))
overl = set()
for c, L in iv.items():
    L.sort(); end, owner = -1, None
    for s, e, g in L:
        if s <= end and g != owner: overl.add(g); overl.add(owner)
        if e > end: end, owner = e, g

why = collections.Counter(); keep = {}
for t, d in tx.items():
    gat = genes.get(d.get("Parent"), {})
    if t not in cds: r = "no CDS"
    elif t != base(t) or copies[base(t)] > 1 or float(gat.get("extra_copy_number", d.get("extra_copy_number", 0)) or 0) > 0:
        r = "more than one copy"
    elif base(d.get("Parent", t)) in overl: r = "CDS overlaps another gene"
    elif a.drop_partial and (flag(gat, "partial_mapping") or flag(d, "partial_mapping")): r = "partial mapping"
    else: r = None; keep[t] = d
    why[r or "kept"] += 1

bychrom = collections.defaultdict(list)
for t, d in keep.items(): bychrom[d["chrom"]].append(t)
n = 0
with open(a.out, "w") as fh:
    def handle(chrom, seq):
        global n
        for t in bychrom.get(chrom, []):
            s = "".join(seq[x - 1:y] for x, y in cds[t]).upper()
            if keep[t]["strand"] == "-": s = rc(s)
            fh.write(f">{t}\n{s}\n"); n += 1
    name, buf = None, []
    for l in op(a.genome):
        if l.startswith(">"):
            if name: handle(name, "".join(buf))
            name, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    if name: handle(name, "".join(buf))

print(f"{len(genes):,} genes, {len(tx):,} transcripts in {a.lift}")
for k, v in why.most_common(): print(f"   {v:7,}  {k}")
print(f"wrote {n:,} CDS to {a.out}")
