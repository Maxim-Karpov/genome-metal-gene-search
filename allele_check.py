#!/usr/bin/env python3
"""
allele_check.py - do the Iso-Seq reads of a gene match the CW genome copy or the DP copy better?

Built for the HSP70-like g16173 (chr12), whose CW and DP copies are only ~80% identical: the reads that
map to its HSP70 part do so at only 86-90% identity, so they may carry a DP-like allele (two divergent
alleles present in the CW population) or yet another version.

Steps (light: reads are taken from an existing iso_counts.py PAF, references are ~30 kb):
  1. reads from <iso dir>/reads_vs_region.paf whose alignment covers >= --min-aln bp of --core
     (region coordinates of the HSP70 part) are pulled from the reads FASTA (streamed);
  2. they are mapped with minimap2 (-c -x splice:hq) separately to the CW region (<iso dir>/region.fa)
     and to the DP region (cut from the DP genome with samtools faidx);
  3. per read: identity and aligned length against CW and against DP, and which is closer.
Run from transcriptome/ ('general' env), after iso_counts.py --gene g16173 --name g16173:
  python3 allele_check.py --iso iso_g16173 --reads GSE289972_demultiplexed_final_trimmed.fasta \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa > g16173_alleles.txt
"""
import argparse, collections, os, re, subprocess

ap = argparse.ArgumentParser()
ap.add_argument("--iso", required=True, help="iso_counts.py output folder (has region.fa and reads_vs_region.paf)")
ap.add_argument("--reads", required=True)
ap.add_argument("--dp", required=True)
ap.add_argument("--dp-region", default="OX243822.1:20099692-20127262", help="DP copy +-10 kb")
ap.add_argument("--core", default="2004-8996", help="region coordinates of the gene part to test (HSP70-like part)")
ap.add_argument("--min-aln", type=int, default=300)
ap.add_argument("--threads", type=int, default=2)
a = ap.parse_args()
c0, c1 = map(int, a.core.split("-"))
T = lambda f: os.path.join(a.iso, f)

# 1. reads that cover the core
names = {}
for l in open(T("reads_vs_region.paf")):
    f = l.rstrip("\n").split("\t")
    ts, te = int(f[7]), int(f[8])
    ov = min(te, c1) - max(ts, c0)
    if ov >= a.min_aln:
        m = re.search(r"de:f:([\d.]+)", l)
        idn = 1 - float(m.group(1)) if m else 0
        if f[0] not in names or ov > names[f[0]][0]:
            names[f[0]] = (ov, idn)
print(f"reads with >= {a.min_aln} bp aligned inside region {c0}-{c1}: {len(names)}")
if not names:
    raise SystemExit("none: nothing to test")
out = open(T("core_reads.fa"), "w"); keep = False; n = 0
with open(a.reads) as fh:
    for l in fh:
        if l.startswith(">"):
            keep = l[1:].split()[0] in names; n += keep
        if keep: out.write(l)
out.close()
print(f"extracted {n} reads -> {T('core_reads.fa')}")

# 2. map to CW and DP regions
dpfa = T("dp_region.fa")
open(dpfa, "w").write(subprocess.run(["samtools", "faidx", a.dp, a.dp_region], stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, text=True).stdout)
def best(ref):
    r = subprocess.run(["minimap2", "-c", "-x", "splice:hq", "-ub", "-t", str(a.threads), ref, T("core_reads.fa")],
                       stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
    b = {}
    for l in r.splitlines():
        f = l.split("\t"); m = re.search(r"de:f:([\d.]+)", l)
        al = int(f[3]) - int(f[2]); idn = 1 - float(m.group(1)) if m else 0
        if f[0] not in b or al > b[f[0]][0]:
            b[f[0]] = (al, idn, int(f[7]), int(f[8]))
    return b
cw, dp = best(T("region.fa")), best(dpfa)

# 3. table
print("\nread                                              tissue   CW: aligned  identity |  DP: aligned  identity | closer")
tally = collections.Counter()
for r in sorted(names, key=lambda x: -names[x][0]):
    tis = r.rsplit("ccs_", 1)[-1] if "ccs_" in r else "?"
    c = cw.get(r, (0, 0, 0, 0)); d = dp.get(r, (0, 0, 0, 0))
    if c[0] == 0 and d[0] == 0: verdict = "neither"
    elif abs(c[1] - d[1]) < 0.01: verdict = "same"
    else: verdict = "CW" if c[1] > d[1] else "DP"
    tally[verdict] += 1
    print(f"{r[:48]:48s}  {tis:8s}  {c[0]:6d}  {c[1]:7.3f}  |  {d[0]:6d}  {d[1]:7.3f}  | {verdict}")
print("\nsummary: " + ", ".join(f"closer to {k}: {v}" for k, v in tally.most_common()))
print("identity >= 0.98 to one copy = that allele; ~0.85-0.92 to both = a third version")
