#!/usr/bin/env python3
"""
g16173_check.py - why are the CW and DP copies of the BiP-related HSP70 g16173 (chr12) only 80% identical,
when other HSP70 pairs are 93-100%?

1. DNA: the gene region +-10 kb from CW and DP, aligned with blastn. Each CW exon is projected onto DP
   through the alignment and checked against the DP exons.
     flanks and exons ~99% identical, exons not matching  -> the models differ, not the genes
     flanks ~99%, exons ~80%                              -> the gene itself is fast-evolving or decaying
     flanks do not align                                  -> the two loci are not true counterparts
2. Protein: each model searched (tblastn) against the other genome's blast database (genome_db in the
   HSP folders), loci ranked by score. If DP has a closer copy elsewhere, the chr12 pairing is wrong.
3. Optional (--braker braker.aa.gz): the BRAKER protein g16173 compared with both models.

Run from gene_family_search ('general' env; light: two 27-kb regions, blast against existing databases):
  python3 g16173_check.py --cw $GENOMES/chromosomes/genome_softmasked.fa \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa \\
      --braker $GENOMES/BRAKER_results/braker.aa.gz > g16173_check.txt
"""
import argparse, csv, gzip, os, subprocess

ap = argparse.ArgumentParser()
ap.add_argument("--cw", required=True); ap.add_argument("--dp", required=True)
ap.add_argument("--cw-dir", default="HSP_CW"); ap.add_argument("--dp-dir", default="HSP_DP")
ap.add_argument("--cw-start", type=int, default=17566954); ap.add_argument("--dp-start", type=int, default=20109692)
ap.add_argument("--chrom-cw", default="OX243822.1_RagTag"); ap.add_argument("--chrom-dp", default="OX243822.1")
ap.add_argument("--braker"); ap.add_argument("--gene", default="g16173")
ap.add_argument("--flank", type=int, default=10000); ap.add_argument("--tmp", default="g16173_tmp")
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)
T = lambda f: os.path.join(a.tmp, f)
def run(cmd): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout

def model(d, chrom, start):
    for r in csv.DictReader(open(os.path.join(d, "models.tsv")), delimiter="\t"):
        if r["chrom"] == chrom and int(r["start"]) == start:
            ex = [tuple(map(int, e.split("-"))) for e in r["exons"].split(";")]
            return r, ex
    raise SystemExit(f"no model at {chrom}:{start} in {d}/models.tsv")
rc, exc = model(a.cw_dir, a.chrom_cw, a.cw_start)
rd, exd = model(a.dp_dir, a.chrom_dp, a.dp_start)
print(f"CW model {rc['model_id']}: {a.chrom_cw}:{rc['start']}-{rc['end']} ({rc['strand']}), {rc['protein_len']} aa, {len(exc)} exons, query {rc['query']}")
print(f"DP model {rd['model_id']}: {a.chrom_dp}:{rd['start']}-{rd['end']} ({rd['strand']}), {rd['protein_len']} aa, {len(exd)} exons, query {rd['query']}")
open(T("cw_prot.faa"), "w").write(f">CW_model\n{rc['protein']}\n")
open(T("dp_prot.faa"), "w").write(f">DP_model\n{rd['protein']}\n")
pid = run(["blastp", "-query", T("cw_prot.faa"), "-subject", T("dp_prot.faa"), "-outfmt", "6 pident length qlen slen"]).split("\n")[0]
print(f"CW vs DP model protein (blastp): {pid}  (identity, aligned length, CW aa, DP aa)")

# ---- 1. DNA ----
c0, c1 = int(rc["start"]) - a.flank, int(rc["end"]) + a.flank
d0, d1 = int(rd["start"]) - a.flank, int(rd["end"]) + a.flank
open(T("cw.fa"), "w").write(run(["samtools", "faidx", a.cw, f"{a.chrom_cw}:{c0}-{c1}"]))
open(T("dp.fa"), "w").write(run(["samtools", "faidx", a.dp, f"{a.chrom_dp}:{d0}-{d1}"]))
hsps = []
for l in run(["blastn", "-query", T("cw.fa"), "-subject", T("dp.fa"), "-evalue", "1e-10", "-dust", "no",
              "-outfmt", "6 pident length qstart qend sstart send bitscore"]).splitlines():
    p, ln, qs, qe, ss, se, bs = l.split("\t")
    hsps.append((int(qs) + c0 - 1, int(qe) + c0 - 1, int(ss) + d0 - 1, int(se) + d0 - 1, float(p), int(ln)))
hsps.sort()
gs, ge = int(rc["start"]), int(rc["end"])
print(f"\n===== 1. DNA: CW {a.chrom_cw}:{c0:,}-{c1:,} vs DP {a.chrom_dp}:{d0:,}-{d1:,} (gene +-{a.flank // 1000} kb)")
print("   blastn blocks >= 100 bp, in CW order (where = CW part covered: flank / gene):")
for qs, qe, ss, se, p, ln in hsps:
    if ln < 100: continue
    where = "gene" if qe >= gs and qs <= ge else ("5' flank" if qe < gs else "3' flank")
    if where == "gene" and (qs < gs or qe > ge): where = "gene+flank"
    print(f"   CW {qs:>11,}-{qe:<11,} -> DP {min(ss, se):>11,}-{max(ss, se):<11,} {'+' if se > ss else '-'}  "
          f"{ln:6,} bp  {p:5.1f}%  {where}")
def project(x):
    """CW coordinate -> DP coordinate through the best covering block (ignores small indels)."""
    best = None
    for qs, qe, ss, se, p, ln in hsps:
        if qs <= x <= qe and (best is None or ln > best[-1]):
            off = x - qs
            best = (ss + off if se > ss else ss - off, p, ln)
    return best
print("\n   CW exons projected onto DP (does each land on a DP exon?):")
for k, (s, e) in enumerate(exc, 1):
    ps, pe = project(s), project(e)
    if not ps or not pe:
        print(f"   CW exon {k} {s:,}-{e:,} ({e - s + 1} bp): not in any aligned block"); continue
    lo, hi = sorted((ps[0], pe[0]))
    hit = [j for j, (ds, de) in enumerate(exd, 1) if de >= lo and ds <= hi]
    ov = ""
    if hit:
        ds, de = exd[hit[0] - 1]
        ov = f"DP exon {hit[0]} {ds:,}-{de:,} ({de - ds + 1} bp), ends differ by {abs(lo - ds)} / {abs(hi - de)} bp"
    print(f"   CW exon {k} {s:,}-{e:,} ({e - s + 1} bp) -> DP {lo:,}-{hi:,}, block identity {ps[1]:.1f}%: "
          + (ov or "NO DP exon here"))
print("   DP exons: " + "; ".join(f"{s:,}-{e:,}" for s, e in exd))

# ---- 2. protein vs the other genome ----
def loci(query, db, label):
    out = run(["tblastn", "-query", query, "-db", db, "-evalue", "1e-10", "-max_target_seqs", "50",
               "-num_threads", "2", "-seg", "no", "-outfmt", "6 sseqid pident length sstart send bitscore"])
    L = {}
    for l in out.splitlines():
        s, p, ln, ss, se, bs = l.split("\t")
        key = (s, int(min(int(ss), int(se)) // 100000))
        v = L.setdefault(key, [0.0, 0, 0.0, min(int(ss), int(se)), max(int(ss), int(se))])
        v[0] += float(bs); v[1] += int(ln); v[2] += float(p) * int(ln)
        v[3] = min(v[3], int(ss), int(se)); v[4] = max(v[4], int(ss), int(se))
    print(f"\n   {label}: best loci (100-kb bins), by total score")
    for (s, _), v in sorted(L.items(), key=lambda kv: -kv[1][0])[:8]:
        print(f"   {s:>20s}:{v[3]:>11,}-{v[4]:<11,} score {v[0]:7.0f}  aligned {v[1]:4d} aa  identity {v[2] / max(1, v[1]):5.1f}%")
print("\n===== 2. Each model against the other genome (tblastn)")
loci(T("cw_prot.faa"), os.path.join(a.dp_dir, "genome_db"), "CW model vs DP genome")
loci(T("dp_prot.faa"), os.path.join(a.cw_dir, "genome_db"), "DP model vs CW genome")

# ---- 3. BRAKER protein ----
if a.braker:
    op = gzip.open if a.braker.endswith(".gz") else open
    seq, keep = [], False
    with op(a.braker, "rt") as fh:
        for l in fh:
            if l.startswith(">"):
                if keep: break
                keep = l[1:].split()[0].startswith(a.gene + ".t")
                if keep: name = l[1:].split()[0]
            elif keep: seq.append(l.strip())
    if seq:
        open(T("braker.faa"), "w").write(f">{name}\n{''.join(seq)}\n")
        print(f"\n===== 3. BRAKER {name} ({len(''.join(seq))} aa) vs the two models (identity, aligned, BRAKER aa, model aa)")
        for f, lab in (("cw_prot.faa", "CW model"), ("dp_prot.faa", "DP model")):
            r = run(["blastp", "-query", T("braker.faa"), "-subject", T(f), "-outfmt", "6 pident length qlen slen"]).split("\n")[0]
            print(f"   vs {lab}: {r}")
    else:
        print(f"\n===== 3. {a.gene} not found in {a.braker}")
print("\ndone")
