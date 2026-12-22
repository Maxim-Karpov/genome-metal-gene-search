#!/usr/bin/env python3
"""
atp7_nterm.py - do the earthworm ATP7 genes carry N-terminal heavy-metal-associated (HMA) domains, and how many?

Our ATP7 models (atp7_DP, atp7_DPself, atp7B_CW) are 702-705-aa cores starting at the first transmembrane helix.
In ATP7 pumps the HMA domains (six in human ATP7A/B; often fewer in invertebrates) sit before that, encoded by
exons upstream of the modelled ones. For each model the script takes the genome window just upstream (on the
gene's strand, default 60 kb) and looks for them three ways:
  1. tblastn of the human ATP7A and ATP7B N-terminal regions (residues 1-650) against the window;
  2. hmmsearch of the Pfam HMA profile against the window's ORF pieces (gene strand, 3 frames, >= 25 aa);
  3. the MxCxxC metal-binding motif in those ORF pieces.
Output: per model, the hits in genome order (genome position, distance upstream of the model start, frame,
identity/score), so separate HMA exons can be counted.
Run from gene_family_search ('general' env; light: three small windows, needs internet once for 2 UniProt entries):
  python3 atp7_nterm.py --cw $GENOMES/chromosomes/genome_softmasked.fa \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa > atp7_nterm.txt
"""
import argparse, csv, os, re, subprocess, urllib.request

ap = argparse.ArgumentParser()
ap.add_argument("--cw", required=True); ap.add_argument("--dp", required=True)
ap.add_argument("--window", type=int, default=60000)
ap.add_argument("--pfam", default=os.path.expanduser("~/Projects/Genomes/pfam/Pfam-A.hmm"))
ap.add_argument("--tmp", default="atp7_nterm_tmp")
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)
T = lambda f: os.path.join(a.tmp, f)
def run(cmd, **kw): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, **kw).stdout

# ---- queries: human ATP7A/ATP7B N-termini, Pfam HMA profile ----
q = T("human_nterm.faa")
if not os.path.exists(q):
    out = []
    for acc, nm in (("Q04656", "ATP7A"), ("P35670", "ATP7B")):
        txt = urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=120).read().decode()
        seq = "".join(txt.split("\n")[1:])
        out.append(f">{nm}_1-650\n{seq[:650]}\n")
    open(q, "w").write("".join(out))
if not os.path.exists(T("HMA.hmm")):
    open(T("HMA.hmm"), "w").write(run(["hmmfetch", a.pfam, "HMA"]))

CODE = {}
bases = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, x in enumerate(bases):
    for j, y in enumerate(bases):
        for k, z in enumerate(bases): CODE[x + y + z] = aas[16 * i + 4 * j + k]
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")

MODELS = [("DP ATP7-A", a.dp, "atp7_DP"), ("DP ATP7-B", a.dp, "atp7_DPself"), ("CW ATP7-B", a.cw, "atp7B_CW")]
for label, genome, folder in MODELS:
    rows = list(csv.DictReader(open(os.path.join(folder, "models.tsv")), delimiter="\t"))
    if label == "DP ATP7-B":
        rows = [r for r in rows if r["chrom"].startswith("OX243825")]       # the chr15 copy
    r = rows[0]
    chrom, s, e, strand = r["chrom"], int(r["start"]), int(r["end"]), r["strand"]
    lo, hi = (max(1, s - a.window), s - 1) if strand == "+" else (e + 1, e + a.window)
    fa = run(["samtools", "faidx", a.dp if genome == a.dp else a.cw, f"{chrom}:{lo}-{hi}"])
    dna = "".join(fa.split("\n")[1:]).upper()
    gene = dna if strand == "+" else dna.translate(RC)[::-1]           # gene orientation, 5'->3' towards the model
    def gpos(i):                                                         # index in `gene` -> genome coordinate
        return lo + i if strand == "+" else hi - i
    def upstream(i):                                                     # distance of gene-index i from the model start
        return len(gene) - i
    open(T("win.fa"), "w").write(f">win\n{gene}\n")
    print(f"\n===== {label}: model {chrom}:{s:,}-{e:,} ({strand}), {r['protein_len']} aa; "
          f"upstream window {chrom}:{lo:,}-{hi:,} ({len(gene) // 1000} kb), searched on the gene strand")
    # 1. tblastn
    hs = []
    for l in run(["tblastn", "-query", q, "-subject", T("win.fa"), "-evalue", "1e-3", "-seg", "no",
                  "-outfmt", "6 qseqid pident length qstart qend sstart send evalue bitscore"]).splitlines():
        qq, p, ln, qs, qe, ss, se, ev, bs = l.split("\t")
        if int(se) < int(ss): continue                                   # gene strand only
        hs.append((int(ss), int(se), qq, int(qs), int(qe), float(p), ev))
    print(f"  1. tblastn of human ATP7A/B 1-650 (gene strand, e <= 1e-3): {len(hs)} HSPs")
    for ss, se, qq, qs, qe, p, ev in sorted(hs):
        print(f"     {qq:12s} aa {qs:3d}-{qe:<3d} -> {gpos(ss - 1):>11,}-{gpos(se - 1):<11,} "
              f"({upstream(ss - 1) / 1000:5.1f} kb upstream)  {p:5.1f}%  e {ev}")
    # 2./3. ORF pieces, HMA profile, MxCxxC
    orfs = []
    for f in range(3):
        prot = "".join(CODE.get(gene[i:i + 3], "X") for i in range(f, len(gene) - 2, 3))
        for m in re.finditer(r"[^*]{25,}", prot):
            orfs.append((f, m.start(), m.group()))
    with open(T("orfs.faa"), "w") as fh:
        for k, (f, st, p) in enumerate(orfs): fh.write(f">o{k}\n{p}\n")
    run(["hmmsearch", "-E", "0.01", "--domE", "0.01", "--domtblout", T("hma.domtbl"), T("HMA.hmm"), T("orfs.faa")])
    dh = []
    for l in open(T("hma.domtbl")):
        if l.startswith("#"): continue
        x = l.split(); k = int(x[0][1:]); f, st, p = orfs[k]
        a0, a1 = int(x[17]), int(x[18])                                  # envelope in the ORF piece
        i0 = f + 3 * (st + a0 - 1); i1 = f + 3 * (st + a1) - 1
        mot = re.findall(r"M.C..C", p[a0 - 1:a1])
        dh.append((i0, i1, float(x[13]), x[12], mot))
    print(f"  2. Pfam HMA profile on the window's ORF pieces: {len(dh)} domain hits (i-E <= 0.01)")
    for i0, i1, sc, ev, mot in sorted(dh):
        print(f"     HMA {gpos(i0):>11,}-{gpos(i1):<11,} ({upstream(i0) / 1000:5.1f} kb upstream)  score {sc:5.1f}  "
              f"i-E {ev}  motif {', '.join(mot) or '-'}")
    mm = []
    for f, st, p in orfs:
        for m in re.finditer(r"M.C..C", p):
            mm.append((f + 3 * (st + m.start()), m.group()))
    print(f"  3. MxCxxC motifs in ORF pieces (gene strand): {len(mm)}"
          + ("".join(f"\n     {mt} at {gpos(i):,} ({upstream(i) / 1000:.1f} kb upstream)" for i, mt in sorted(mm))))
print("\nCount HMAs as separate hits a few hundred bp to a few kb apart, nearest the model = HMA closest to TM1.")
