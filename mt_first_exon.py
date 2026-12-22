#!/usr/bin/env python3
"""
mt_first_exon.py - the 5' end of the chromosome 1 metallothionein (BRAKER g960) in CW and DP.

The genome-search model of this MT (exonerate) starts at ECCGNKT...: it misses the first coding exon, which is only
~20 bp long (the chr4 paralogue g5775 starts MADAFNTQCCGNKT...). BRAKER predicts a first exon. This script checks
that exon against the Iso-Seq reads and rebuilds the full protein in CW and DP for Figure 5A.

  1. BRAKER: the g960 transcripts, their CDS exons and proteins (GTF and protein FASTA).
  2. Iso-Seq: reads mapped (minimap2 splice:hq) to small windows only: g960 +-10 kb plus the two paralogous MT loci
     (chr4 g5775, chr5 wMT3) as decoys, so reads from the paralogues are not forced onto g960. A read counts for g960
     if its primary alignment is there, >= 97% identical (NM tag) over >= 80% of the read.
     Reported: splice junctions with read counts, the 5'-most exon of each read, and whether the reads carry
     BRAKER's first CDS exon and its first intron.
  3. Transcript model: the most common junction chain among the counted reads -> mRNA; all ORFs >= 30 aa are
     listed and the MT ORF is the one containing --anchor (a peptide of the exonerate model). Compared with BRAKER.
  4. DP: each CW coding exon searched separately in the DP g960 locus +-10 kb (blastn-short for short exons), hits
     kept in gene order, DP splice sites checked; DP exons and protein.
Outputs in --out (default mt_first_exon/): g960_models.faa (CW BRAKER, CW transcript-supported, DP), summary printed.

Run from gene_family_search ('general' env; light: tiny windows, reads streamed once, a few minutes):
  python3 mt_first_exon.py --cw $GENOMES/chromosomes/genome_softmasked.fa \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa \\
      --gtf $GENOMES/BRAKER_results/braker.gtf.gz \\
      --aa $GENOMES/BRAKER_results/braker.aa.gz \\
      --reads ~/Projects/Genomes/transcriptome/GSE289972_demultiplexed_final_trimmed.fasta | tee mt_first_exon.txt
"""
import argparse, collections, gzip, itertools, os, re, subprocess, sys

H = os.path.expanduser
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--cw", required=True); ap.add_argument("--dp", required=True)
ap.add_argument("--gtf", required=True); ap.add_argument("--aa", required=True)
ap.add_argument("--reads", required=True)
ap.add_argument("--gene", default="g960")
ap.add_argument("--anchor", default="GNKTCPREGSKC", help="peptide of the expected protein (default: from the exonerate MT model)")
ap.add_argument("--dp-locus", default="OX243811.1:30871108-30873206", help="DP model of the gene (genome search)")
ap.add_argument("--decoy", action="append", default=None,
                help="paralogous loci in CW, chrom:start-end (default: chr4 g5775 and chr5 wMT3)")
ap.add_argument("--flank", type=int, default=10000)
ap.add_argument("--min-id", type=float, default=0.97); ap.add_argument("--min-cov", type=float, default=0.8)
ap.add_argument("--threads", type=int, default=2); ap.add_argument("--out", default="mt_first_exon")
a = ap.parse_args()
DECOYS = a.decoy or ["OX243814.1_RagTag:10192610-10196325", "OX243815.1_RagTag:28634630-28637196"]
os.makedirs(a.out, exist_ok=True)
O = lambda f: os.path.join(a.out, f)
say = lambda *x: print(*x, flush=True)
def run(cmd, **kw): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **kw)
op = lambda f: gzip.open(H(f), "rt") if f.endswith(".gz") else open(H(f))
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = {x + y + z: AA[i] for i, (x, y, z) in enumerate(itertools.product("TCAG", repeat=3))}
tr = lambda s: "".join(COD.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
rc = lambda s: s.translate(RC)[::-1]
def region(genome, chrom, s, e):
    r = run(["samtools", "faidx", H(genome), f"{chrom}:{s}-{e}"])
    if r.returncode or not r.stdout.strip(): return None
    return "".join(r.stdout.split("\n")[1:]).upper()
def span(t):
    c, r = t.rsplit(":", 1); s, e = r.replace(",", "").split("-"); return c, int(s), int(e)

# ================= 1. BRAKER =================
say(f"================ 1. BRAKER model of {a.gene}")
cds = collections.defaultdict(list); strand = chrom = None
pat = re.compile(rf'(transcript_id "|\t){re.escape(a.gene)}\.t\d+')
for l in op(a.gtf):
    if a.gene not in l: continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS": continue
    m = re.search(rf'transcript_id "({re.escape(a.gene)}\.t\d+)"', f[8])
    if not m: continue
    cds[m.group(1)].append((int(f[3]), int(f[4]))); strand, chrom = f[6], f[0]
if not cds: sys.exit(f"no CDS lines for {a.gene} in {a.gtf}")
prot = {}; cur = None
for l in op(a.aa):
    if l.startswith(">"):
        cur = l[1:].split()[0]; cur = cur if cur.split(".")[0] == a.gene else None
        if cur: prot[cur] = ""
    elif cur: prot[cur] += l.strip().rstrip("*")
for t in sorted(cds):
    ex = sorted(cds[t], reverse=(strand == "-"))
    say(f"   {t} {chrom} {strand}: {len(ex)} CDS exons (5'->3') "
        + ", ".join(f"{s:,}-{e:,} ({e - s + 1} bp)" for s, e in ex))
    say(f"      protein {len(prot.get(t, ''))} aa: {prot.get(t, '?')}")
T1 = sorted(cds)[0]
bex = sorted(cds[T1], reverse=(strand == "-"))
bprot = prot.get(T1, "")
first_cds = bex[0]
first_intron = (min(bex[0][1], bex[1][1]) + 1, max(bex[0][0], bex[1][0]) - 1) if len(bex) > 1 else None
gs, ge = min(s for s, _ in bex), max(e for _, e in bex)

# ================= 2. Iso-Seq reads =================
say(f"\n================ 2. Iso-Seq reads on {a.gene} (decoys: {', '.join(DECOYS)})")
wins = [("target", chrom, max(1, gs - a.flank), ge + a.flank)]
for i, d in enumerate(DECOYS):
    c, s, e = span(d); wins.append((f"decoy{i + 1}", c, max(1, s - 5000), e + 5000))
ref, offs = O("windows.fa"), {}
with open(ref, "w") as fh:
    for name, c, s, e in wins:
        sq = region(a.cw, c, s, e)
        if sq is None: say(f"   WARNING: could not read {c}:{s}-{e} from the CW genome; skipped"); continue
        fh.write(f">{name}\n{sq}\n"); offs[name] = (c, s, sq)
if "target" not in offs: sys.exit("could not read the target window")
mm = subprocess.Popen(["minimap2", "-a", "-x", "splice:hq", "-uf", "--secondary=no", "--sam-hit-only",
                       "-t", str(a.threads), ref, H(a.reads)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
reads, per_win = [], collections.Counter()
for l in mm.stdout:
    if l.startswith("@"): continue
    f = l.split("\t")
    fl = int(f[1])
    if fl & 4 or fl & 0x900: continue
    nm = re.search(r"\tNM:i:(\d+)", l)
    cig = re.findall(r"(\d+)([MIDNSHP=X])", f[5])
    cols = sum(int(n) for n, o in cig if o in "MIDX=")
    qal = sum(int(n) for n, o in cig if o in "MIX=")
    qlen = sum(int(n) for n, o in cig if o in "MISHX=")
    ident = 1 - int(nm.group(1)) / cols if nm and cols else 0
    if ident < a.min_id or qal / max(1, qlen) < a.min_cov: continue
    per_win[f[2]] += 1
    if f[2] != "target": continue
    c0, s0, _ = offs["target"]
    pos, blocks, bs = int(f[3]), [], int(f[3])
    for n, o in cig:
        n = int(n)
        if o == "N": blocks.append((bs, pos - 1)); pos += n; bs = pos
        elif o in "MDX=": pos += n
    blocks.append((bs, pos - 1))
    reads.append([(s + s0 - 1, e + s0 - 1) for s, e in blocks])      # genomic coordinates
mm.wait()
say(f"   reads passing (>= {a.min_id:.0%} identity, >= {a.min_cov:.0%} of read): "
    + ", ".join(f"{k} {v}" for k, v in sorted(per_win.items())))
if not reads: sys.exit("no reads on the target; nothing more to do")
order = (lambda ex: sorted(ex, reverse=True)) if strand == "-" else sorted
junc = collections.Counter()
for ex in reads:
    for (s1, e1), (s2, e2) in zip(sorted(ex), sorted(ex)[1:]): junc[(e1 + 1, s2 - 1)] += 1
say(f"   splice junctions (introns) with >= 2 reads, genomic {chrom}:")
for (s, e), n in sorted(junc.items(), key=lambda kv: -kv[0][0] if strand == "-" else kv[0][0]):
    if n >= 2:
        tag = " = BRAKER first intron" if first_intron == (s, e) else ""
        say(f"      {s:,}-{e:,} ({e - s + 1} bp): {n} reads{tag}")
five = collections.Counter(order(ex)[0] for ex in reads)
carry = sum(any(s <= first_cds[1] and e >= first_cds[0] for s, e in ex) for ex in reads)
fi = sum(first_intron in [(e1 + 1, s2 - 1) for (_, e1), (s2, _) in zip(sorted(ex), sorted(ex)[1:])] for ex in reads) \
    if first_intron else 0
say(f"   reads overlapping BRAKER's first CDS exon {first_cds[0]:,}-{first_cds[1]:,}: {carry} of {len(reads)}; "
    f"reads with BRAKER's first intron: {fi}")
say("   most common 5'-most exons of the reads:")
for (s, e), n in five.most_common(6): say(f"      {s:,}-{e:,} ({e - s + 1} bp): {n} reads")

# ================= 3. transcript-supported model =================
say("\n================ 3. transcript-supported protein")
chains = collections.Counter(tuple((e1 + 1, s2 - 1) for (_, e1), (s2, _) in zip(sorted(ex), sorted(ex)[1:]))
                             for ex in reads)
chain, nchain = chains.most_common(1)[0]
sup = [ex for ex in reads if tuple((e1 + 1, s2 - 1) for (_, e1), (s2, _) in zip(sorted(ex), sorted(ex)[1:])) == chain]
lo = sorted(min(s for s, _ in ex) for ex in sup)[len(sup) // 2]
hi = sorted(max(e for _, e in ex) for ex in sup)[len(sup) // 2]
bounds = [lo] + [x for s, e in chain for x in (s - 1, e + 1)] + [hi]
exons = list(zip(bounds[::2], bounds[1::2]))
c0, s0, tseq = offs["target"]
mrna = "".join(tseq[s - s0:e - s0 + 1] for s, e in exons)
if strand == "-": mrna = rc(mrna)
say(f"   most common junction chain: {len(chain)} introns, {nchain} of {len(reads)} reads; mRNA {len(mrna)} nt "
    f"(exons {', '.join(f'{s:,}-{e:,}' for s, e in order(exons))})")
open(O("transcript_mrna.fa"), "w").write(f">{a.gene}_transcript\n{mrna}\n")
orfs = []                                             # (protein, mRNA offset, frame)
for fr in range(3):
    p = tr(mrna[fr:])
    for m in re.finditer(r"[^*]+", p):
        seg, st = m.group(), m.start()
        k = seg.find("M")
        if k >= 0 and len(seg) - k >= 30: orfs.append((seg[k:], fr + 3 * (st + k), fr))
say(f"   ORFs >= 30 aa in the transcript ({len(orfs)}):")
for o, st, fr in sorted(orfs, key=lambda x: -len(x[0])):
    say(f"      frame {fr}, mRNA {st + 1}-{st + 3 * len(o) + 3}: {len(o)} aa, {o.count('C')} Cys | {o}")
hit = [x for x in orfs if a.anchor in x[0]]
if hit:
    tprot, tstart, _ = max(hit, key=lambda x: len(x[0]))
    say(f"   -> metallothionein ORF = the one containing the genome-search model peptide {a.anchor}")
else:
    tprot, tstart, _ = max(orfs, key=lambda x: x[0].count("C"))
    say(f"   -> no ORF contains {a.anchor}; taking the most Cys-rich ORF")
say(f"   transcript MT ORF {len(tprot)} aa ({tprot.count('C')} Cys): {tprot}")
say(f"   BRAKER {T1} {len(bprot)} aa ({bprot.count('C')} Cys): {bprot}")
if tprot == bprot: say("   -> identical to BRAKER")
else:
    fb = [x for x in orfs if x[0] == bprot]
    say("   -> differs from BRAKER" + (f": BRAKER's protein is another ORF of the same transcript (frame {fb[0][2]} vs "
        f"{[x for x in orfs if x[0] == tprot][0][2]}), i.e. BRAKER has the right exons but the wrong reading frame"
        if fb else ""))
# genomic CDS exons of the transcript ORF
cpos = []                                             # genomic coordinate of each mRNA base
for s, e in order(exons): cpos += list(range(e, s - 1, -1)) if strand == "-" else list(range(s, e + 1))
cs, ce = tstart, tstart + 3 * len(tprot) + 3          # include stop codon
g = cpos[cs:ce]
cexs, run_ = [], [g[0]]
for x in g[1:]:
    if abs(x - run_[-1]) == 1: run_.append(x)
    else: cexs.append((min(run_), max(run_))); run_ = [x]
cexs.append((min(run_), max(run_)))
say("   transcript CDS exons (5'->3', incl. stop): " + ", ".join(f"{s:,}-{e:,} ({e - s + 1} bp)" for s, e in cexs))
cds_nt = mrna[cs:ce]

# ================= 4. DP =================
# exon by exon: each CW coding exon is searched in the DP window (blastn-short for short exons), hits extended to the
# full exon length, kept collinear, and the DP splice sites (AG...GT) checked. Short exons are why one spliced
# alignment of the whole CDS misses the 5' end.
say("\n================ 4. DP locus (exon by exon)")
dc, ds, de = span(a.dp_locus)
d0 = max(1, ds - a.flank); dseq = region(a.dp, dc, d0, de + a.flank)
open(O("dp_win.fa"), "w").write(f">dp\n{dseq}\n")
cw_ex, k = [], 0                                       # CW coding exons as sequences (5'->3'), stop included
for s_, e_ in cexs:
    L = e_ - s_ + 1; cw_ex.append(cds_nt[k:k + L]); k += L
hits_ex = []
for i, q in enumerate(cw_ex):
    open(O("exq.fa"), "w").write(f">e{i + 1}\n{q}\n")
    out = run(["blastn", "-task", "blastn-short" if len(q) < 50 else "blastn", "-query", O("exq.fa"), "-subject",
               O("dp_win.fa"), "-evalue", "10", "-dust", "no",
               "-outfmt", "6 qstart qend sstart send pident evalue bitscore gaps"]).stdout.splitlines()
    hs = []
    for x in out:
        q1, q2, s1, s2, pi, ev, bs, gp = x.split("\t")
        q1, q2, s1, s2 = int(q1), int(q2), int(s1) + d0 - 1, int(s2) + d0 - 1       # genomic coordinates
        st = "+" if s2 > s1 else "-"
        # extend to the full exon (assumes no indel in the unaligned ends)
        lo_ = (s1 - (q1 - 1)) if st == "+" else (s2 - (len(q) - q2))
        hi_ = (s2 + (len(q) - q2)) if st == "+" else (s1 + (q1 - 1))
        hs.append(dict(st=st, lo=lo_, hi=hi_, pi=float(pi), ev=float(ev), bs=float(bs), cov=(q2 - q1 + 1) / len(q),
                       gaps=int(gp)))
    hits_ex.append(sorted(hs, key=lambda h: -h["bs"]))
# strand and order from the longest exon's best hit, then each exon's best hit on that strand in the right order
anchor_i = max(range(len(cw_ex)), key=lambda i: len(cw_ex[i]))
if not hits_ex[anchor_i]: sys.exit("the longest CW exon has no hit in the DP window")
dstr = hits_ex[anchor_i][0]["st"]
chosen = [None] * len(cw_ex); chosen[anchor_i] = hits_ex[anchor_i][0]
def ok(i, h):
    for j in range(len(cw_ex)):
        c = chosen[j]
        if c is None or j == i: continue
        before = (h["hi"] < c["lo"]) if dstr == "+" else (h["lo"] > c["hi"])
        if (j > i) != before: return False
        if abs((h["lo"] - c["hi"]) if j < i else (c["lo"] - h["hi"])) > 20000: return False
    return True
for i in sorted(range(len(cw_ex)), key=lambda i: abs(i - anchor_i)):
    if chosen[i] is None:
        chosen[i] = next((h for h in hits_ex[i] if h["st"] == dstr and ok(i, h)), None)
dnt, parts = "", []
for i, (q, h) in enumerate(zip(cw_ex, chosen)):
    if h is None:
        say(f"   exon {i + 1} ({len(q)} bp): no collinear hit in DP"); parts.append(None); continue
    ext = dseq[h["lo"] - d0 - 2:h["hi"] - d0 + 1 + 2]            # exon +-2 nt
    if dstr == "-": ext = rc(ext)
    acc, exs, don = ext[:2], ext[2:-2], ext[-2:]
    ss = []
    if i > 0: ss.append(f"acceptor {acc}{'' if acc == 'AG' else ' (non-canonical)'}")
    if i < len(cw_ex) - 1: ss.append(f"donor {don}{'' if don == 'GT' else ' (non-canonical)'}")
    say(f"   exon {i + 1} ({len(q)} bp): DP {dc}:{h['lo']:,}-{h['hi']:,} ({dstr}), {h['pi']:.1f}% identity over "
        f"{h['cov']:.0%} of the exon, {h['gaps']} gaps, e {h['ev']:.1g}; " + ", ".join(ss))
    dnt += exs
dprot = tr(dnt)
stops = [i + 1 for i, x in enumerate(dprot[:-1]) if x == "*"]
dprot = dprot[:-1] if dprot.endswith("*") else dprot
say(f"   DP protein {len(dprot)} aa ({dprot.count('C')} Cys): {dprot}")
diffs = [f"{x}{i}{y}" for i, (x, y) in enumerate(zip(tprot, dprot), 1) if x != y]
say(f"   CW vs DP: {len(diffs)} differences" + (f" ({', '.join(diffs)})" if diffs else "")
    + ("" if len(dprot) == len(tprot) else f"; lengths CW {len(tprot)}, DP {len(dprot)}"))
if stops: say(f"   NOTE: in-frame stop(s) in DP at codon(s) {stops}")
if len(dnt) % 3: say("   NOTE: DP coding length is not a multiple of 3 (indel in an exon?)")
with open(O("g960_models.faa"), "w") as fh:
    fh.write(f">CW_BRAKER_{T1}\n{bprot}\n>CW_transcript_MT_ORF\n{tprot}\n")
    if dprot: fh.write(f">DP_from_CW_transcript\n{dprot}\n")
say(f"\nwritten {O('g960_models.faa')}")
