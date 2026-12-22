#!/usr/bin/env python3
"""
group2_extract.py - collect the real data for the group-2 figure panels in one run.

Writes everything to group2_out.txt (and prints a short progress log). Memory-safe:
genomes are only touched through samtools faidx on small regions, and the BRAKER GTF
is streamed line by line.

Sections:
  1  MT and PCS protein models (Figure 5A, 5B)
  2  coordinate tables of the family search folders (Figures 1B, 8B, 10B, 13C)
  3  BRAKER GTF lines for named genes (CUTC, TrxR, PMCA, SERCA ...)
  4  motif windows for SLC34 (QSSST) and PiT (GANDVAN)   (Figure 9B)
  5  CUTC self dot plot: blastn of the two CW copies     (Figure 7C)
  6  chr11 alpha-crystallin array: CW vs DP minimap2     (Figure 12C)
  7  g13640 identity along the gene: vs CW g13639 and DP (Figure 11B)

Usage:
  python3 group2_extract.py --cw CW.fa --dp DP.fa --gtf braker.gtf.gz
"""
import argparse, glob, gzip, os, re, shutil, subprocess, sys

ap = argparse.ArgumentParser()
ap.add_argument("--cw", required=True)
ap.add_argument("--dp", required=True)
ap.add_argument("--gtf", required=True)
ap.add_argument("--out", default="group2_out.txt")
ap.add_argument("--tmp", default="g2_tmp")
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)
OUT = open(a.out, "w")

def w(*x):
    print(*x, file=OUT)

def log(msg):
    print(msg, flush=True)

def run(cmd):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout

def faidx(fa, region, path):
    with open(path, "w") as f:
        f.write(run(["samtools", "faidx", fa, region]))
    return path

def records(p):
    n, s = None, []
    with open(p) as fh:
        for l in fh:
            if l.startswith(">"):
                if n: yield n, "".join(s)
                n, s = l[1:].strip(), []
            else:
                s.append(l.strip())
    if n: yield n, "".join(s)

for t in ("samtools", "blastn", "minimap2"):
    if not shutil.which(t):
        sys.exit(f"{t} not on PATH: activate the 'general' env")

# ---------------------------------------------------------------- 1
log("1/7 MT and PCS models")
w("#### 1. MT and PCS protein models (full headers and sequences)")
for d in ("mt_CW", "mt_DP", "pcs_CW", "pcs_DP"):
    p = os.path.join(d, "proteins.faa")
    if os.path.exists(p):
        w(f"## {p}")
        for n, s in records(p):
            w(f">{n}  len={len(s)}\n{s}")
    else:
        w(f"## {p} not found")

# ---------------------------------------------------------------- 2
log("2/7 coordinate tables in the search folders")
w("\n#### 2. Search-folder contents and coordinate tables")
dirs = ["mt_CW", "mt_DP", "pcs_CW", "pcs_DP", "FPN3_CW", "FPN3_DP", "pmca_CW", "pmca_DP",
        "serca_CW", "serca_DP", "GST_CW", "GST_DP", "zip_CW", "zip_DP_all", "znt_CW", "znt_DP",
        "AOX_CW", "AOX_DP", "HSP_CW", "HSP_DP", "IRON3_CW", "IRON3_DP", "ABCB6_CW", "ABCB6_DP"]
for d in dirs:
    if not os.path.isdir(d):
        w(f"## {d}: not found"); continue
    files = sorted(os.listdir(d))
    w(f"## {d}: " + ", ".join(f"{f} ({os.path.getsize(os.path.join(d, f)) // 1024} kB)" for f in files))
    for f in files:
        p = os.path.join(d, f)
        if f.endswith((".faa", ".fa", ".fasta")) or os.path.getsize(p) > 150_000:
            continue
        if not re.search(r"\.(tsv|txt|csv|gff3?|gtf|bed|out)$", f):
            continue
        w(f"# {p}")
        with open(p) as fh:
            for i, l in enumerate(fh):
                if i >= 150:
                    w("  ... (truncated)"); break
                w("  " + l.rstrip())

# ---------------------------------------------------------------- 3
log("3/7 BRAKER GTF lines")
want = {"g15746", "g15752", "g13639", "g13640", "g1019", "g1020", "g19266", "g19267", "g10969",
        "g16123", "g7678", "g10549", "g16830", "g2256", "g2401", "g7355", "g13120", "g4364",
        "g9241", "g21493", "g802", "g19320", "g10320", "g14001", "g14063", "g960", "g5775"}
w("\n#### 3. BRAKER GTF: gene/transcript/CDS lines for named genes")
op = gzip.open if a.gtf.endswith(".gz") else open
found = set()
with op(a.gtf, "rt") as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "transcript", "CDS"):
            continue
        m = re.search(r"(g\d+)", f[8])
        if m and m.group(1) in want:
            found.add(m.group(1))
            w("\t".join(f[:8]) + "\t" + m.group(1))
w("# not in GTF: " + ", ".join(sorted(want - found)))
gtf_rows = {}
with op(a.gtf, "rt") as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if len(f) >= 9 and f[2] in ("gene", "transcript"):
            m = re.search(r"(g\d+)", f[8])
            if m and m.group(1) in ("g15746", "g15752", "g13639", "g13640") and m.group(1) not in gtf_rows:
                gtf_rows[m.group(1)] = (f[0], int(f[3]), int(f[4]), f[6])

# ---------------------------------------------------------------- 4
log("4/7 phosphate-transporter motifs")
w("\n#### 4. Motif windows (QSSST, GANDVAN)")
for p in sorted(glob.glob("pi_CW/proteins.faa") + glob.glob("pi_DP/proteins.faa") + glob.glob("PI_proteins.faa")):
    for n, s in records(p):
        for mot in ("QSSST", "GANDVAN"):
            for m in re.finditer(mot, s):
                w(f"{p}\t{n.split()[0]}\t{mot}@{m.start() + 1}\t{s[max(0, m.start() - 8):m.end() + 8]}")

# ---------------------------------------------------------------- 5
log("5/7 CUTC dot plot")
w("\n#### 5. CUTC: blastn of the two CW copies (g15746 vs g15752, genomic +-300 bp)")
if "g15746" in gtf_rows and "g15752" in gtf_rows:
    paths = []
    for g in ("g15746", "g15752"):
        c, s, e, st = gtf_rows[g]
        w(f"# {g}: {c}:{s}-{e} ({st})")
        paths.append(faidx(a.cw, f"{c}:{max(1, s - 300)}-{e + 300}", os.path.join(a.tmp, f"{g}.fa")))
    w("qstart\tqend\tsstart\tsend\tpident\tlength")
    w(run(["blastn", "-query", paths[0], "-subject", paths[1], "-evalue", "1e-5", "-word_size", "11",
           "-outfmt", "6 qstart qend sstart send pident length"]).rstrip())
else:
    w("# g15746/g15752 not found in GTF")

# ---------------------------------------------------------------- 6
log("6/7 chr11 array (minimap2 on two ~1 Mb windows)")
w("\n#### 6. chr11 array: CW 16.9-17.8 Mb vs DP 16.8-17.8 Mb (minimap2 asm20, PAF columns 1-12)")
cwf = faidx(a.cw, "OX243821.1_RagTag:16900001-17800000", os.path.join(a.tmp, "cw11.fa"))
dpf = faidx(a.dp, "OX243821.1:16800001-17800000", os.path.join(a.tmp, "dp11.fa"))
paf = run(["minimap2", "-x", "asm20", "-c", "-N", "50", "-p", "0.1", dpf, cwf])
rows = [l.split("\t")[:12] for l in paf.splitlines()]
rows = [r for r in rows if int(r[10]) >= 500]
w("# qstart/qend are CW offsets from 16.9 Mb; tstart/tend are DP offsets from 16.8 Mb")
for r in sorted(rows, key=lambda r: int(r[2])):
    w("\t".join(r))
cwseq = run(["samtools", "faidx", a.cw, "OX243821.1_RagTag:16900001-17800000"]).split("\n", 1)[1].replace("\n", "").upper()
dpseq = run(["samtools", "faidx", a.dp, "OX243821.1:16800001-17800000"]).split("\n", 1)[1].replace("\n", "").upper()
w("# N runs (>=100) CW: " + ", ".join(f"{m.start()}-{m.end()}" for m in re.finditer(r"N{100,}", cwseq)))
w("# N runs (>=100) DP: " + ", ".join(f"{m.start()}-{m.end()}" for m in re.finditer(r"N{100,}", dpseq)))
del cwseq, dpseq

# ---------------------------------------------------------------- 7
log("7/7 g13640 identity profile")
w("\n#### 7. g13640 (CW) genomic vs CW g13639 and DP chr9 36.30-36.42 Mb (blastn HSPs)")
if "g13640" in gtf_rows and "g13639" in gtf_rows:
    c, s, e, st = gtf_rows["g13640"]
    w(f"# g13640: {c}:{s}-{e} ({st});  g13639: {gtf_rows['g13639']}")
    q = faidx(a.cw, f"{c}:{s}-{e}", os.path.join(a.tmp, "g13640.fa"))
    c2, s2, e2, st2 = gtf_rows["g13639"]
    p39 = faidx(a.cw, f"{c2}:{s2}-{e2}", os.path.join(a.tmp, "g13639.fa"))
    pdp = faidx(a.dp, "OX243819.1:36300001-36420000", os.path.join(a.tmp, "dp_trxr.fa"))
    for lab, subj in (("vs_CW_g13639", p39), ("vs_DP_region", pdp)):
        w(f"## {lab}\tqstart\tqend\tsstart\tsend\tpident\tlength")
        w(run(["blastn", "-query", q, "-subject", subj, "-evalue", "1e-10",
               "-outfmt", "6 qstart qend sstart send pident length"]).rstrip())
else:
    w("# g13639/g13640 not found in GTF")

OUT.close()
log(f"done: {a.out} ({os.path.getsize(a.out) // 1024} kB)")
