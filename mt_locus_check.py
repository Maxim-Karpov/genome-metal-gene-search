#!/usr/bin/env python3
"""
mt_locus_check.py - is the chr1 MT wMT-1? Where is the published wMT-1 locus in CW and DP?

Background: chr4 = wMT-2 (98.7% to O76955; ABCA3 and an ORMDL-like gene next to it, as on BAC Lr6F14). chr1 is only
~74% identical to wMT-1 (O76956) and to wMT-2. Karpov et al. (2026) placed the wMT-1 locus on BAC Lr13H12, next to
mad-1, pigq and zcrb1; in CW those three genes are BRAKER g9784 (RRM + zf-CCHC), g9786 (Gpi1) and g9787 (MAD), with
no MT annotated between them. This script tests that directly.

  1. Downloads the four BACs (GenBank PV440807-PV440810) and the reference MT proteins (wMT-1 O76956, wMT-2 O76955,
     BAC proteins XQW44356.1, XQW44357.1), plus the three genomic MTs (built in).
  2. MT genes on each BAC: miniprot of all MT proteins against the BACs; best protein and identity per BAC locus.
  3. BAC vs genomes: each genome is streamed against the BACs (minimap2 -x asm20, BACs as the small index):
     which chromosome segments match each BAC, and whether the BAC's MT gene is inside an aligned block (present in
     that genome) or falls in a gap between blocks (absent, or not assembled).
  4. Iso-Seq: reads mapped (splice:hq) to the BAC MT loci and the three CW MT loci together (+-2 kb), so each read goes
     to its best locus; reads per locus at >= 97% identity over >= 80% of the read.
  5. Optional --hifi: CW HiFi reads mapped to the BACs (map-hifi, small index, streamed): depth over each BAC MT gene
     and its flanks. Flanks covered but the MT not = the CW worm lacks that MT copy. Slow (reads streamed once).
Light on memory (small indexes; genomes and reads streamed). Needs internet, miniprot, minimap2, samtools.
  python3 mt_locus_check.py --cw $GENOMES/chromosomes/genome_softmasked.fa \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa \\
      --reads ~/Projects/Genomes/transcriptome/GSE289972_demultiplexed_final_trimmed.fasta | tee mt_locus_check.txt
"""
import argparse, collections, os, re, subprocess, sys, urllib.parse, urllib.request

H = os.path.expanduser
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--cw", required=True); ap.add_argument("--dp", required=True)
ap.add_argument("--reads", help="CW Iso-Seq reads (FASTA)"); ap.add_argument("--hifi", help="CW HiFi reads (FASTA/FASTQ, optional)")
ap.add_argument("--bacs", default="PV440807,PV440808,PV440809,PV440810")
ap.add_argument("--threads", type=int, default=2); ap.add_argument("--out", default="mt_locus_check")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
O = lambda f: os.path.join(a.out, f)
say = lambda *x: print(*x, flush=True)
def run(cmd): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "mt_locus_check"}), timeout=120) as r:
        return r.read().decode()
def readfa(text):
    d, cur = {}, None
    for l in text.splitlines():
        if l.startswith(">"): cur = l[1:].strip(); d[cur] = []
        elif cur: d[cur].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
GEN = {"chr1_g960": "MADALNTQCCGNKTCPREGSKCVCTNCKCSKGECLPNCKKLCCADAEKGAQGKCGNASCKCGAACKCSAGSCASGCKKGCCAD",
       "chr4_g5775": "MADAFNTQCCGNKTCPREGSTCACSKCRCPKDDCAPNCKKLCCADAQCGNAGCSCGAACKCAAGSCASGCKKGCCGD",
       "chr5_wMT3": "MADAAVSCNKLTKCCGKASCPREGSKCVCTNCKCVKGECLPNCDKDCCGATEQCASKCGNSNCKCGADCKCTPGQCTTECAKGCCE"}
CWLOCI = {"CW_chr1_MT": "OX243811.1_RagTag:32559388-32567868", "CW_chr4_MT": "OX243814.1_RagTag:10190610-10198325",
          "CW_chr5_MT": "OX243815.1_RagTag:28632630-28639196"}
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"

# ================= 1. downloads =================
say("================ 1. downloads")
if not os.path.exists(O("bacs.fa")):
    open(O("bacs.fa"), "w").write(get(E + f"db=nuccore&id={a.bacs}&rettype=fasta&retmode=text"))
bacs = readfa(open(O("bacs.fa")).read())
bid = {k.split()[0]: k for k in bacs}
for k, v in bacs.items(): say(f"   BAC {k[:110]} ({len(v):,} bp)")
if not os.path.exists(O("ref_mt.faa")):
    fa = get(E + "db=protein&id=XQW44356.1,XQW44357.1&rettype=fasta&retmode=text")
    for acc in ("O76956", "O76955"):
        fa += get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta")
    open(O("ref_mt.faa"), "w").write(fa)
refs = readfa(open(O("ref_mt.faa")).read())
prot = {}
for k, v in refs.items():
    acc = k.split()[0].split("|")[1] if "|" in k.split()[0] else k.split()[0]
    tag = {"O76956": "wMT-1_O76956", "O76955": "wMT-2_O76955"}.get(acc, f"BAC_{acc}")
    prot[tag] = v
prot.update(GEN)
with open(O("mt_proteins.faa"), "w") as fh:
    for k, v in prot.items(): fh.write(f">{k}\n{v}\n")
with open(O("bacs_clean.fa"), "w") as fh:
    for k, v in bacs.items(): fh.write(f">{k.split()[0]}\n{v}\n")
for k, v in prot.items(): say(f"   protein {k}: {len(v)} aa")

# ================= 2. MT genes on the BACs =================
say("\n================ 2. MT genes on each BAC (miniprot)")
r = run(["miniprot", "-t", str(a.threads), "-N", "20", "--outs", "0.5", O("bacs_clean.fa"), O("mt_proteins.faa")])
loci = collections.defaultdict(list)                 # bac -> [(start, end, strand, query, identity, cov)]
for l in r.stdout.splitlines():
    f = l.split("\t")
    if len(f) < 12: continue
    q, ql, qs, qe, st, t, ts, te, nm, bl = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
    loci[t].append((ts, te, st, q, nm / max(1, bl), (qe - qs) / ql))
bacmt = {}                                           # (bac, start, end) -> best query
for t, hs in loci.items():
    hs.sort()
    groups, cur = [], []
    for h in hs:
        if cur and h[0] > max(x[1] for x in cur): groups.append(cur); cur = []
        cur.append(h)
    if cur: groups.append(cur)
    for g in groups:
        s, e = min(x[0] for x in g), max(x[1] for x in g)
        ranked = sorted(g, key=lambda x: (-x[4] * x[5]))
        bacmt[(t, s, e)] = ranked[0][3]
        say(f"   {t}:{s + 1:,}-{e:,} ({g[0][2]}): " + "; ".join(f"{x[3]} {x[4]:.0%} id, {x[5]:.0%} cov" for x in ranked[:5]))
if not bacmt: say("   no MT found on the BACs")

# ================= 3. BACs vs CW and DP =================
say("\n================ 3. BACs aligned to CW and DP (genomes streamed against the BAC index)")
for gname, gpath in (("CW", a.cw), ("DP", a.dp)):
    p = subprocess.Popen(["minimap2", "-c", "-x", "asm20", "-t", str(a.threads), "-K", "100M", O("bacs_clean.fa"), H(gpath)],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    al = collections.defaultdict(list)               # bac -> [(bs, be, chrom, cs, ce, strand, ident)]
    for l in p.stdout:
        f = l.split("\t")
        if int(f[11]) < 5 or int(f[10]) < 500: continue
        de = re.search(r"de:f:([\d.]+)", l); idn = 1 - float(de.group(1)) if de else 0
        cg = re.search(r"cg:Z:(\S+)", l)
        # split the alignment at indels >= 50 bp, so a BAC segment missing from the genome shows up as a gap
        tpos, qpos, plus = int(f[7]), (int(f[2]) if f[4] == "+" else int(f[3])), f[4] == "+"
        bs, qs0 = tpos, qpos
        for x, o in re.findall(r"(\d+)([MIDNX=])", cg.group(1) if cg else f"{int(f[8]) - int(f[7])}M"):
            x = int(x)
            if o in "ID" and x >= 50:
                if tpos > bs: al[f[5]].append((bs, tpos, f[0], min(qs0, qpos), max(qs0, qpos), f[4], idn))
                if o == "D": tpos += x
                else: qpos += x if plus else -x
                bs, qs0 = tpos, qpos; continue
            if o in "M=X": tpos += x; qpos += x if plus else -x
            elif o == "D": tpos += x
            elif o == "I": qpos += x if plus else -x
        if tpos > bs: al[f[5]].append((bs, tpos, f[0], min(qs0, qpos), max(qs0, qpos), f[4], idn))
    p.wait()
    for b in bid:
        hs = sorted(al.get(b, []))
        if not hs: say(f"   {gname} {b}: no alignment"); continue
        chroms = collections.Counter()
        for h in hs: chroms[h[2]] += h[1] - h[0]
        main = chroms.most_common(1)[0][0]
        mh = [h for h in hs if h[2] == main]
        cov = sum(h[1] - h[0] for h in mh)
        say(f"   {gname} {b}: best chromosome {main} (aligned {cov:,} of {len(bacs[bid[b]]):,} bp, "
            f"{min(h[3] for h in mh):,}-{max(h[4] for h in mh):,}); identity {sum(h[6] * (h[1] - h[0]) for h in mh) / max(1, cov):.1%}")
        for (t, s, e), q in bacmt.items():
            if t != b: continue
            inside = [h for h in mh if h[0] <= s and h[1] >= e]
            part = [h for h in mh if h[0] < e and h[1] > s]
            left = [h for h in mh if h[1] <= s]; right = [h for h in mh if h[0] >= e]
            if inside:
                h = inside[0]; pos = h[3] + (s - h[0]) if h[5] == "+" else h[4] - (s - h[0])
                say(f"      BAC MT {s + 1:,}-{e:,} ({q}): PRESENT in {gname}, {main}:~{pos:,} ({h[6]:.1%} identity block)")
            elif part:
                say(f"      BAC MT {s + 1:,}-{e:,} ({q}): partly aligned in {gname} ({len(part)} block(s) overlap it)")
            elif left and right:
                l_, r_ = max(left, key=lambda h: h[1]), min(right, key=lambda h: h[0])
                say(f"      BAC MT {s + 1:,}-{e:,} ({q}): ABSENT from {gname} - flanks align on both sides "
                    f"(BAC {l_[1]:,} | {r_[0]:,} -> {main}:{l_[4] if l_[5] == '+' else l_[3]:,} and "
                    f"{r_[3] if r_[5] == '+' else r_[4]:,}), the MT region between them does not")
            else:
                say(f"      BAC MT {s + 1:,}-{e:,} ({q}): not aligned, and flanks not aligned on both sides")

# ================= 4. Iso-Seq reads =================
if a.reads:
    say("\n================ 4. CW Iso-Seq reads: BAC MT loci vs the three CW MT loci")
    with open(O("mt_targets.fa"), "w") as fh:
        for (t, s, e), q in bacmt.items():
            sq = bacs[bid[t]][max(0, s - 2000):e + 2000]
            fh.write(f">BAC_{t}_{s + 1}_{q}\n{sq}\n")
        for k, reg in CWLOCI.items():
            c, rr = reg.split(":")
            out = "".join(run(["samtools", "faidx", H(a.cw), reg]).stdout.splitlines()[1:])
            if out: fh.write(f">{k}\n{out}\n")
            else: say(f"   WARNING: could not read {reg} from the CW genome")
    p = subprocess.Popen(["minimap2", "-a", "-x", "splice:hq", "-uf", "--secondary=no", "--sam-hit-only", "-t",
                          str(a.threads), O("mt_targets.fa"), H(a.reads)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    n, idsum = collections.Counter(), collections.defaultdict(list)
    for l in p.stdout:
        if l.startswith("@"): continue
        f = l.split("\t")
        if int(f[1]) & 0x904: continue
        cig = re.findall(r"(\d+)([MIDNSHX=])", f[5])
        cols = sum(int(x) for x, o in cig if o in "MIDX="); qal = sum(int(x) for x, o in cig if o in "MIX=")
        qlen = sum(int(x) for x, o in cig if o in "MISHX=")
        nm = re.search(r"\tNM:i:(\d+)", l)
        ident = 1 - int(nm.group(1)) / cols if nm and cols else 0
        if qal / max(1, qlen) < 0.8: continue
        n[(f[2], ident >= 0.97)] += 1; idsum[f[2]].append(ident)
    p.wait()
    for t in sorted(idsum):
        ids = sorted(idsum[t])
        say(f"   {t}: {n[(t, True)]} reads >= 97% identity, {n[(t, False)]} below; median identity {ids[len(ids) // 2]:.1%}")
    say("   (reads at < 97% on a BAC MT come from a different, related gene; >= 97% means the CW population expresses that BAC copy)")

# ================= 5. CW HiFi reads over the BAC MT genes =================
if a.hifi:
    say("\n================ 5. CW HiFi depth over the BAC MT genes and flanks (reads streamed once)")
    p = subprocess.Popen(["minimap2", "-c", "-x", "map-hifi", "--secondary=no", "-t", str(a.threads), O("bacs_clean.fa"), H(a.hifi)],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    depth = collections.defaultdict(lambda: collections.Counter())
    for l in p.stdout:
        f = l.split("\t")
        dv = re.search(r"de:f:([\d.]+)", l)
        if int(f[10]) < 2000 or (dv and float(dv.group(1)) > 0.02): continue
        for (t, s, e), q in bacmt.items():
            if f[5] != t: continue
            ts, te = int(f[7]), int(f[8])
            for name, (x0, x1) in (("left flank", (s - 5000, s - 2000)), ("MT", (s, e)), ("right flank", (e + 2000, e + 5000))):
                ov = min(te, x1) - max(ts, x0)
                if ov > 0: depth[(t, s)][name] += ov / (x1 - x0)
    p.wait()
    for (t, s, e), q in bacmt.items():
        d = depth[(t, s)]
        say(f"   {t} MT {s + 1:,}-{e:,} ({q}): mean depth left flank {d['left flank']:.1f}, MT {d['MT']:.1f}, right flank {d['right flank']:.1f}"
            "  (reads >= 98% identical)")
say("\ndone")
