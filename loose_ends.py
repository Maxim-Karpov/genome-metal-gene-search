#!/usr/bin/env python3
"""
loose_ends.py - two follow-ups from group1_checks.py (run that first: it leaves the CW coding sequences in group1_tmp/).

  Part 2 streams minimap2's output (only mapped reads), so memory stays low.
  1. g1539 (ZIP, chr1): where does the DP reading frame break? The CW coding sequence is aligned (blastn) to the DP
     locus; every insertion/deletion is listed with its codon, DP coordinate, whether it shifts the frame, and the
     DP sequence around it (a run of one base there suggests an assembly error rather than a real mutation).
     The DP coding sequence is then rebuilt from the alignment and translated in the CW frame to find where the
     first stop falls.
  2. CCS (g19317): the N-terminal metal motif starts with Leu in CW (LxCxxC) but Met in DP. The CW Iso-Seq reads
     are mapped (minimap2) to the CW coding sequence only (tiny index), and the codon each read carries at that
     position is counted. The DP codon is read from the DP locus for comparison.
Run from gene_family_search ('general' env; light; part 2 streams the Iso-Seq reads once, a few minutes):
  python3 loose_ends.py --dp $GENOMES/DP_chromosomes/DP_genome.fa \\
      --reads ~/Projects/Genomes/transcriptome/GSE289972_demultiplexed_final_trimmed.fasta | tee loose_ends.txt
"""
import argparse, itertools, os, re, subprocess

ap = argparse.ArgumentParser()
ap.add_argument("--dp", required=True); ap.add_argument("--reads", required=True)
ap.add_argument("--g1tmp", default="group1_tmp"); ap.add_argument("--tmp", default="loose_ends_tmp")
ap.add_argument("--g1539-dp", default="OX243811.1:48929458-48930870")
ap.add_argument("--ccs-dp", default="OX243826.1:4908837-4912899")
ap.add_argument("--threads", type=int, default=2)
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)
T = lambda f: os.path.join(a.tmp, f)
def run(cmd): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
say = lambda *x: print(*x, flush=True)
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = {x + y + z: AA[i] for i, (x, y, z) in enumerate(itertools.product("TCAG", repeat=3))}
tr = lambda s: "".join(COD.get(s[i:i + 3].upper(), "X") for i in range(0, len(s) - 2, 3))
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def readfa(f): return "".join(l.strip() for l in open(f) if not l.startswith(">"))
def region(genome, reg, pad):
    c, r = reg.split(":"); s, e = map(int, r.split("-")); s, e = max(1, s - pad), e + pad
    seq = "".join(run(["samtools", "faidx", genome, f"{c}:{s}-{e}"]).split("\n")[1:]).upper()
    return c, s, seq

# ================= 1. g1539 =================
say("================ 1. g1539: where does the DP reading frame break?")
cds = readfa(os.path.join(a.g1tmp, "g1539_cds.fa")).upper()
say(f"   CW coding sequence {len(cds)} bp ({len(cds) // 3} codons); CW protein {tr(cds)[:20]}...{tr(cds)[-12:]}")
c, s0, dp = region(a.dp, a.g1539_dp, 3000)
open(T("cw1539.fa"), "w").write(f">cw\n{cds}\n"); open(T("dp1539.fa"), "w").write(f">dp\n{dp}\n")
hs = run(["blastn", "-query", T("cw1539.fa"), "-subject", T("dp1539.fa"), "-dust", "no", "-evalue", "1e-10",
          "-outfmt", "6 pident length qstart qend sstart send bitscore qseq sseq"]).splitlines()
hs = [h.split("\t") for h in hs]
say(f"   blastn HSPs (CW CDS -> DP {c}:{s0:,}+):")
for h in hs[:5]:
    say(f"      CW {h[2]}-{h[3]} -> DP {s0 + int(h[4]) - 1:,}-{s0 + int(h[5]) - 1:,}  {h[0]}% over {h[1]} bp")
p, ln, qs, qe, ss, se, bs, qa, sa = hs[0]
qs, ss, se = int(qs), int(ss), int(se)
plus = se > ss
if not plus: say("   (DP copy on the minus strand)")
qi, si, dpcds, indels, mism = qs, ss, [], [], 0
i = 0
while i < len(qa):
    x, y = qa[i], sa[i]
    if x == "-" or y == "-":
        j = i
        while j < len(qa) and (qa[j] == "-") == (x == "-") and (qa[j] == "-" or sa[j] == "-"): j += 1
        n = j - i
        kind = "DP insertion" if x == "-" else "DP deletion"
        dpos = s0 + si - 1
        ctx_i = si - 1 if plus else si - 1
        ctx = dp[max(0, ctx_i - 12):ctx_i + 12 + (n if x == "-" else 0)]
        hom = max(len(m.group()) for m in re.finditer(r"(A+|C+|G+|T+)", dp[max(0, ctx_i - 6):ctx_i + 6 + n]))
        indels.append((qi, (qi - 1) // 3 + 1, kind, n, dpos, ctx, hom))
        if x == "-": dpcds.append(sa[i:j].replace("-", "")); si += n if plus else -n
        else: qi += n
        i = j; continue
    if x != y: mism += 1
    dpcds.append(y); qi += 1; si += 1 if plus else -1; i += 1
dpcds = "".join(dpcds)
dpcds = cds[:qs - 1] + dpcds + cds[int(qe):]        # CW sequence outside the HSP (normally none)
say(f"   aligned CW {qs}-{qe}: {mism} mismatches, {len(indels)} indels")
for q, cod, kind, n, dpos, ctx, hom in indels:
    say(f"      CW CDS {q} (codon {cod}): {kind} of {n} bp at DP {c}:{dpos:,} "
        f"{'FRAMESHIFT' if n % 3 else 'in frame'} | longest single-base run nearby {hom} | DP context {ctx}")
pp = tr(dpcds)
stop = pp.find("*")
say(f"   DP coding sequence rebuilt from the alignment: {len(dpcds)} bp; translated in the CW frame, "
    + (f"first stop at codon {stop + 1} (CW protein is {len(cds) // 3} aa)" if stop >= 0 else "no stop"))
say(f"   DP translation around the break: ...{pp[max(0, stop - 15):stop + 1] if stop >= 0 else pp[-20:]}")

# ================= 2. CCS codon in CW reads =================
say("\n================ 2. CCS (g19317): Leu or Met at the start of the N-terminal motif?")
cds2 = readfa(os.path.join(a.g1tmp, "g19317_cds.fa")).upper()
prot2 = tr(cds2)
m = re.search(r"[A-Z].C..C", prot2[:40])
if not m: raise SystemExit("motif not found in the CW CCS protein")
k = m.start()                                   # 0-based residue of the first motif position
cpos = 3 * k                                    # 0-based CDS position of its codon
say(f"   CW CCS {len(prot2)} aa; motif {m.group()} at residue {k + 1}; CW genome codon {cds2[cpos:cpos + 3]} "
    f"({COD.get(cds2[cpos:cpos + 3], '?')}); CDS context {cds2[cpos - 9:cpos]}[{cds2[cpos:cpos + 3]}]{cds2[cpos + 3:cpos + 12]}")
c2, s2, dp2 = region(a.dp, a.ccs_dp, 2000)
win = cds2[max(0, cpos - 30):cpos + 33]
open(T("ccs_win.fa"), "w").write(f">w\n{win}\n"); open(T("dp_ccs.fa"), "w").write(f">dp\n{dp2}\n")
h = run(["blastn", "-query", T("ccs_win.fa"), "-subject", T("dp_ccs.fa"), "-dust", "no", "-word_size", "7",
         "-outfmt", "6 pident length qstart qend sstart send qseq sseq"]).splitlines()
if h:
    p, ln, qs, qe, ss, se, qa, sa = h[0].split("\t")
    off = cpos - max(0, cpos - 30) + 1           # 1-based codon start in the window
    qi, cod = int(qs), ""
    for x, y in zip(qa, sa):
        if x != "-":
            if off <= qi < off + 3: cod += y
            qi += 1
    say(f"   DP codon at the same position: {cod} ({COD.get(cod.replace('-', ''), '?')}); window identity {p}% over {ln} bp")
else:
    say("   DP codon: the 63-bp window did not align to the DP locus")
open(T("ccs_cds.fa"), "w").write(f">ccs\n{cds2}\n")
say("   mapping the CW Iso-Seq reads to the CCS coding sequence (streams the reads once) ...")
# --sam-hit-only: unmapped reads (almost all 3.5 million) are not written; the output is read line by line
mm = subprocess.Popen(["minimap2", "-a", "-x", "splice:hq", "-uf", "--secondary=no", "--sam-hit-only",
                       "-t", str(a.threads), T("ccs_cds.fa"), os.path.expanduser(a.reads)],
                      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
counts, tissue, nreads = {}, {}, 0
for l in mm.stdout:
    if l.startswith("@"): continue
    f = l.split("\t")
    if int(f[1]) & 4 or f[2] == "*": continue
    nreads += 1
    rpos, seq, qp, got = int(f[3]) - 1, f[9], 0, {}
    for n, op_ in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
        n = int(n)
        if op_ in "M=X":
            for t in range(n):
                if cpos <= rpos + t < cpos + 3: got[rpos + t - cpos] = seq[qp + t]
            rpos += n; qp += n
        elif op_ in "IS": qp += n
        elif op_ in "DN":
            for t in range(n):
                if cpos <= rpos + t < cpos + 3: got[rpos + t - cpos] = "-"
            rpos += n
    if len(got) == 3:
        cod = "".join(got[t] for t in range(3)).upper()
        if int(f[1]) & 16: pass                  # SAM SEQ is already on the reference strand
        counts[cod] = counts.get(cod, 0) + 1
        tm = re.search(r"ccs_([A-Za-z]+)", f[0])
        tissue.setdefault(cod, {}).setdefault(tm.group(1) if tm else "?", 0)
        tissue[cod][tm.group(1) if tm else "?"] += 1
mm.wait()
say(f"   reads aligned to the CCS coding sequence: {nreads}; covering the codon: {sum(counts.values())}")
for cod, n in sorted(counts.items(), key=lambda kv: -kv[1]):
    say(f"      {cod} ({COD.get(cod, '?')}): {n} reads  tissues {dict(sorted(tissue[cod].items(), key=lambda kv: -kv[1]))}")
say("\ndone")
