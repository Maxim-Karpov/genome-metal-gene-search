#!/usr/bin/env python3
"""
iso_counts.py - Iso-Seq reads per tissue for one gene (Figure 3C: SPCA, the positive control for NRAMP).

Steps
  1. Find the gene: blastp of human SPCA1 (ATP2C1, UniProt P98194; downloaded unless --query is given)
     against the BRAKER proteins; the top 5 hits are printed and the best one is used (or --gene gNNNN).
  2. Find its span in the BRAKER GTF (streamed) and cut that region +-2 kb from the CW genome (samtools faidx).
  3. Map the Iso-Seq reads to that small region only (minimap2 -x splice:hq -uf; tiny index, low memory).
     A read counts if >= 50% of it aligns at >= 85% identity.
  4. Stream the reads once more: total reads per tissue and the tissue of each counted read
     (tissue = a tissue name found in the read header, case and spacing ignored).
Output: iso_counts.tsv (tissue, total_reads, gene_reads, gene_reads_per_100k) and the gene used.

Usage (from gene_family_search, 'general' env):
  python3 iso_counts.py \
    --reads ~/Projects/Genomes/transcriptome/GSE289972_demultiplexed_final_trimmed.fasta \
    --genome $GENOMES/chromosomes/genome_softmasked.fa \
    --gtf $GENOMES/BRAKER_results/braker.gtf \
    --proteins braker.aa
Needs blastp, samtools, minimap2; internet only for the UniProt download.
"""
import argparse, collections, glob, os, re, subprocess, sys, urllib.request

TISSUES = [("calciferous", "Calciferous gland"), ("pharynx", "Pharynx"), ("bodywall", "Body wall"),
           ("crop", "Crop"), ("gizzard", "Gizzard"), ("nervecord", "Nerve cord"),
           ("seminal", "Seminal vesicles"), ("clitellum", "Clitellum"), ("gut", "Gut")]

ap = argparse.ArgumentParser()
ap.add_argument("--reads", required=True, help="Iso-Seq reads FASTA (.fasta or .fasta.gz)")
ap.add_argument("--genome", required=True, help="CW genome FASTA (indexed by samtools faidx)")
ap.add_argument("--gtf", help="BRAKER GTF (default: first *.gtf in the BRAKER_results folder)")
ap.add_argument("--proteins", default="braker.aa", help="BRAKER protein FASTA")
ap.add_argument("--query", help="query protein FASTA (default: download human ATP2C1 P98194)")
ap.add_argument("--gene", help="use this BRAKER gene (e.g. g1234) instead of the best blastp hit")
ap.add_argument("--name", default="SPCA")
ap.add_argument("--flank", type=int, default=2000)
ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--min-cov", type=float, default=0.5)
ap.add_argument("--min-id", type=float, default=0.85)
a = ap.parse_args()
out = f"iso_{a.name.lower()}"
os.makedirs(out, exist_ok=True)

def run(cmd, **kw):
    return subprocess.run(cmd, check=True, text=True, stdout=subprocess.PIPE, **kw).stdout

# 1. the gene
q = a.query
if not q:
    q = os.path.join(out, "query.faa")
    if not os.path.exists(q):
        with urllib.request.urlopen("https://rest.uniprot.org/uniprotkb/P98194.fasta", timeout=60) as r:
            open(q, "w").write(r.read().decode())
hits = run(["blastp", "-query", q, "-subject", a.proteins, "-outfmt", "6 sseqid pident length qcovs bitscore evalue",
            "-max_hsps", "1", "-evalue", "1e-20"]).splitlines()
hits = sorted((h.split("\t") for h in hits), key=lambda h: -float(h[4]))
print(f"top BRAKER hits for {os.path.basename(q)}:")
for h in hits[:5]:
    print(f"   {h[0]:14s} {float(h[1]):5.1f}% identity over {h[2]} aa, query cover {h[3]}%, bits {h[4]}")
gene = a.gene or (hits[0][0].split(".")[0] if hits else None)
if not gene:
    sys.exit("no hit; give --gene")
print(f"using {gene}")

# 2. its span in the GTF
gtf = a.gtf or next(iter(sorted(glob.glob(os.path.join(os.environ.get("GENOMES", os.path.expanduser("~/Projects/Genomes")), "BRAKER_results/*.gtf")))), None)
if not gtf:
    sys.exit("give --gtf")
pat = re.compile(rf'(gene_id "{gene}"|transcript_id "{gene}\.)')
chrom, lo, hi = None, None, None
with open(gtf) as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if len(f) < 9: continue
        if f[8].strip() == gene or f[8].strip().startswith(gene + ".") or pat.search(f[8]):
            chrom = f[0]; s, e = int(f[3]), int(f[4])
            lo = s if lo is None else min(lo, s); hi = e if hi is None else max(hi, e)
if chrom is None:
    sys.exit(f"{gene} not found in {gtf}")
reg = f"{chrom}:{max(1, lo - a.flank)}-{hi + a.flank}"
print(f"{gene} spans {chrom}:{lo}-{hi} ({(hi - lo + 1) / 1000:.1f} kb); reference region {reg}")
ref = os.path.join(out, "region.fa")
open(ref, "w").write(run(["samtools", "faidx", a.genome, reg]))

# 3. map reads to the region only
paf = os.path.join(out, "reads_vs_region.paf")
with open(paf, "w") as fh:
    subprocess.run(["minimap2", "-x", "splice:hq", "-uf", "--secondary=no", "-t", str(a.threads), ref, a.reads],
                   stdout=fh, stderr=subprocess.DEVNULL, check=True)
keep = set()
for l in open(paf):
    f = l.split("\t")
    qlen, qs, qe, match, blen = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
    if (qe - qs) / qlen >= a.min_cov and match / blen >= a.min_id:
        keep.add(f[0])
print(f"{len(keep)} reads map to {gene}")

# 4. totals per tissue and tissue of each counted read (one streaming pass)
def tissue_of(header):
    h = re.sub(r"[^a-z]", "", header.lower())
    for key, name in TISSUES:
        if key in h: return name
    return "unassigned"
opener = (lambda p: __import__("gzip").open(p, "rt")) if a.reads.endswith(".gz") else open
total, gene_n, examples, first = collections.Counter(), collections.Counter(), [], []
with opener(a.reads) as fh:
    for l in fh:
        if l[0] != ">": continue
        t = tissue_of(l[1:])
        total[t] += 1
        if len(first) < 3: first.append(l.strip())
        if t == "unassigned" and len(examples) < 3: examples.append(l.strip())
        if l[1:].split()[0] in keep: gene_n[t] += 1
print("example headers: " + " | ".join(first))
if examples:
    print("UNASSIGNED examples (tell Claude how these are named): " + " | ".join(examples))
order = [n for _, n in sorted(TISSUES, key=lambda x: x[1])] + ["unassigned"]
with open("iso_counts.tsv", "w") as f:
    f.write(f"tissue\ttotal_reads\t{a.name}_reads\t{a.name}_per_100k\n")
    for t in order:
        if total[t] == 0: continue
        f.write(f"{t}\t{total[t]}\t{gene_n[t]}\t{100000 * gene_n[t] / total[t]:.1f}\n")
print(open("iso_counts.tsv").read())
print(f"gene used: {gene} at {chrom}:{lo}-{hi}; written iso_counts.tsv")
