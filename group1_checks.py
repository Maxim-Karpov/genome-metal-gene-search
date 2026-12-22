#!/usr/bin/env python3
"""
group1_checks.py - four sequence checks that clear [TO CONFIRM]/[TO CHECK] placeholders in the draft.

  A. Copper chaperone motifs. CTR1-family, ATOX1 and CCS genes are picked from the CW BRAKER proteome by blastp
     against human CTR1, CTR2, ATOX1 and CCS (with ATP7A, ATP7B and SOD1 as decoys, so HMA and SOD domains are
     not mistaken for them). For each, CW and DP proteins are aligned to the human protein and the residues at
     the human motif positions are read: CTR1 TM2 MxxxM, TM3 GxxxG and the C-terminal HCH; ATOX1 MxCxxC;
     CCS N-terminal MxCxxC and C-terminal CxC.
  B. SERCA2b-like tails. Human SERCA2a and SERCA2b (ATP2A2 isoforms) split at a common residue; everything after
     it in 2b is the 2b tail (an 11th transmembrane helix plus a short luminal end). For each CW SERCA, the
     residues beyond that point are taken, checked for a hydrophobic helix (Kyte-Doolittle) and aligned to the
     human 2b tail. DP orthologues of g16123 and g7678 are checked the same way.
  C. ABCB6 His/Gly tail. The CW ABCB6 (g7650, or --abcb6-faa with the transcript-rebuilt model) is compared with
     its best hit in 16 animal proteomes (UniProt, ABC_membrane proteins of 700-1100 aa), and the C-terminal
     30 residues of each are listed with their His/Gly content, to see if the tail is earthworm-specific.
  D. g1539 (ZIP, CW chr1). The DP model covered only 59% of the CW protein. The DP gene is rebuilt as for MTF-1
     and the parts of the CW coding sequence missing from DP are reported, with gaps (N) in the DP window.

DP genes are found as in mtf1_dp_check.py v2: the CW gene is rebuilt by exonerate at its BRAKER locus, its coding
sequence is searched (blastn) against HSP_DP/genome_db, and exonerate rebuilds the DP gene at the best locus.
Run from gene_family_search ('general' env; needs internet for UniProt; light, one gene at a time; ~15-30 min):
  python3 group1_checks.py --braker $GENOMES/BRAKER_results/braker.aa.gz \\
      --gtf $GENOMES/BRAKER_results/braker.gtf.gz \\
      --cw $GENOMES/chromosomes/genome_softmasked.fa \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa | tee group1_checks.txt
Options: --only A C (run some checks), --abcb6-faa FILE (rebuilt CW ABCB6 protein), --threads 2
"""
import argparse, gzip, itertools, os, re, subprocess, time, urllib.parse, urllib.request

ap = argparse.ArgumentParser()
ap.add_argument("--braker", required=True); ap.add_argument("--gtf", required=True)
ap.add_argument("--cw", required=True); ap.add_argument("--dp", required=True)
ap.add_argument("--dp-db", default="HSP_DP/genome_db"); ap.add_argument("--tmp", default="group1_tmp")
ap.add_argument("--threads", type=int, default=2); ap.add_argument("--only", nargs="*", default=["A", "B", "C", "D"])
ap.add_argument("--abcb6-faa", help="FASTA with the transcript-rebuilt CW ABCB6 protein (first record used)")
ap.add_argument("--serca", nargs="*", default=["g7678", "g7784", "g10296", "g10549", "g12838", "g16123"])
ap.add_argument("--serca-dp", nargs="*", default=["g16123", "g7678"])
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)
T = lambda f: os.path.join(a.tmp, f)
def run(cmd): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
op = lambda f: gzip.open(f, "rt") if f.endswith(".gz") else open(f)
say = lambda *x: print(*x, flush=True)
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = {x + y + z: AA[i] for i, (x, y, z) in enumerate(itertools.product("TCAG", repeat=3))}
tr = lambda s: "".join(COD.get(s[i:i + 3].upper(), "X") for i in range(0, len(s) - 2, 3))
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9,
          F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)

def fetch(url):
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=180) as r: return r.read().decode()
        except Exception as e:
            say(f"   (retry {k + 1}: {str(e)[:70]})"); time.sleep(5 * (k + 1))
    return ""
def fasta(text):
    out, n = {}, None
    for l in text.splitlines():
        if l.startswith(">"): n = l[1:].strip(); out[n] = []
        elif n: out[n].append(l.strip())
    return {k: "".join(v).rstrip("*") for k, v in out.items()}
def uniprot(acc):
    return list(fasta(fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta")).values())[0]
def write(f, recs): open(T(f), "w").write("".join(f">{k}\n{v}\n" for k, v in recs.items())); return T(f)

def blast_pair(q, s, prog="blastp"):
    """best HSP of protein q vs protein s: dict with identity, ranges, aligned strings"""
    write("bq.faa", {"q": q}); write("bs.faa", {"s": s})
    r = run([prog, "-query", T("bq.faa"), "-subject", T("bs.faa"), "-outfmt",
             "6 pident length qstart qend sstart send bitscore qseq sseq"]).splitlines()
    if not r: return None
    p, ln, qs, qe, ss, se, bs, qa, sa = r[0].split("\t")
    return dict(pid=float(p), len=int(ln), qs=int(qs), qe=int(qe), ss=int(ss), se=int(se), bits=float(bs), qa=qa, sa=sa)
def smap(h):
    """subject position -> (query residue, query position) from an HSP"""
    m, qi, si = {}, h["qs"], h["ss"]
    for x, y in zip(h["qa"], h["sa"]):
        if y != "-": m[si] = (x, qi if x != "-" else None)
        if x != "-": qi += 1
        if y != "-": si += 1
    return m

# ---- CW BRAKER: longest isoform per gene, and gene coordinates ----
say("reading the CW BRAKER proteome ...")
prot, name, seq = {}, None, []
def keep():
    if name:
        g = name.split(".")[0]; s = "".join(seq).rstrip("*")
        if len(s) > len(prot.get(g, "")): prot[g] = s
for l in op(a.braker):
    if l.startswith(">"): keep(); name, seq = l[1:].split()[0], []
    else: seq.append(l.strip())
keep()
say(f"   {len(prot)} genes")
loc = {}
for l in op(a.gtf):
    f = l.rstrip("\n").split("\t")
    if len(f) > 8 and f[2] in ("CDS", "exon", "transcript", "gene"):
        m = re.search(r"\b(g\d+)\b", f[8])
        if m:
            g = m.group(1); c, s, e, _ = loc.get(g, (f[0], 10**12, 0, f[6]))
            loc[g] = (f[0], min(s, int(f[3])), max(e, int(f[4])), f[6])

def exonerate(qprot, genome, c, lo, hi, tag):
    write(f"{tag}_q.faa", {"q": qprot})
    open(T(f"{tag}_win.fa"), "w").write(run(["samtools", "faidx", genome, f"{c}:{lo}-{hi}"]))
    out = run(["exonerate", "--model", "protein2genome", "--bestn", "1", "--verbose", "0", "--showalignment", "no",
               "--showvulgar", "no", "--maxintron", "60000", "--ryo", ">%ti %tab %tae %tS %pi %qab %qae\n%tcs\n",
               T(f"{tag}_q.faa"), T(f"{tag}_win.fa")])
    recs = [r for r in ("\n" + out).split("\n>")[1:] if r.strip()]
    if not recs: return None
    head, cds = recs[0].split("\n", 1); f = head.split()
    cds = re.sub(r"\s", "", cds.split("-- completed")[0])
    win = "".join(open(T(f"{tag}_win.fa")).read().split("\n")[1:])
    return dict(prot=tr(cds).rstrip("*"), cds=cds, start=lo + min(int(f[1]), int(f[2])),
                end=lo + max(int(f[1]), int(f[2])) - 1, strand=f[3], pid=float(f[4]),
                qab=int(f[5]), qae=int(f[6]), win_n=win.upper().count("N"), win_len=len(win), chrom=c)

def cw_and_dp(g, qprot=None):
    """rebuild gene g in CW (BRAKER locus) and in DP (via blastn of the CW CDS); prints a summary"""
    q = qprot or prot[g]
    if g not in loc: say(f"   {g}: not in the GTF"); return None, None, []
    c, s, e, _ = loc[g]
    cw = exonerate(q, a.cw, c, max(1, s - 10000), e + 10000, f"{g}_CW")
    if not cw: say(f"   {g}: exonerate gave no CW model"); return None, None, []
    write(f"{g}_cds.fa", {"cds": cw["cds"]})
    hs = []
    for l in run(["blastn", "-query", T(f"{g}_cds.fa"), "-db", a.dp_db, "-evalue", "1e-10", "-max_target_seqs", "20",
                  "-num_threads", str(a.threads), "-outfmt", "6 sseqid sstart send pident length bitscore qstart qend"]).splitlines():
        sid, ss, se, p, ln, bs, qs, qe = l.split("\t"); ss, se = int(ss), int(se)
        hs.append([sid, min(ss, se), max(ss, se), "+" if se > ss else "-", float(bs), float(p) * int(ln), int(ln),
                   [(int(qs), int(qe))]])
    loci = []
    for h in sorted(hs):
        L = loci[-1] if loci else None
        if L and L[0] == h[0] and L[3] == h[3] and h[1] - L[2] < 100000:
            L[2] = max(L[2], h[2]); L[4] += h[4]; L[5] += h[5]; L[6] += h[6]; L[7] += h[7]
        else: loci.append(h)
    loci.sort(key=lambda L: -L[4])
    if not loci:
        say(f"   {g}: CW {len(cw['prot'])} aa; no DP blastn hit"); return cw, None, []
    c2, s2, e2 = loci[0][0], loci[0][1], loci[0][2]
    dp = exonerate(q, a.dp, c2, max(1, s2 - 20000), e2 + 20000, f"{g}_DP")
    cov = set().union(*[range(x, y + 1) for x, y in loci[0][7]])
    say(f"   {g}: CW {cw['chrom']}:{cw['start']:,} {len(cw['prot'])} aa ({cw['pid']:.0f}% to BRAKER) | DP locus "
        f"{c2}:{s2:,}-{e2:,} ({loci[0][5] / loci[0][6]:.1f}% DNA id, {len(cov)}/{len(cw['cds'])} bp of CDS) -> "
        + (f"DP model {len(dp['prot'])} aa, stops {dp['prot'].count('*')}" if dp else "no DP model"))
    return cw, dp, loci

# ================= A. copper chaperone motifs =================
if "A" in a.only:
    say("\n================ A. CTR1 / ATOX1 / CCS motifs")
    REF = {"CTR1": "O15431", "CTR2": "O15432", "ATOX1": "O00244", "CCS": "O14618",
           "ATP7A": "Q04656", "ATP7B": "P35670", "SOD1": "P00441"}
    hum = {k: uniprot(v) for k, v in REF.items()}
    write("prot.faa", prot)
    if not os.path.exists(T("prot.faa.pin")):
        run(["makeblastdb", "-in", T("prot.faa"), "-dbtype", "prot"])
    write("hum_cu.faa", hum)
    best = {}
    for l in run(["blastp", "-query", T("hum_cu.faa"), "-db", T("prot.faa"), "-evalue", "1e-5", "-max_target_seqs", "50",
                  "-num_threads", str(a.threads), "-outfmt", "6 qseqid sseqid bitscore pident"]).splitlines():
        hq, g, bs, p = l.split("\t")
        if g not in best or float(bs) > best[g][1]: best[g] = (hq, float(bs), float(p))
    fam = {k: sorted([g for g, v in best.items() if v[0] in k], key=lambda g: -best[g][1])
           for k in (("CTR1", "CTR2"), ("ATOX1",), ("CCS",))}
    for k, gs in fam.items():
        say(f"   {'/'.join(k)}: {', '.join(f'{g} ({len(prot[g])} aa, {best[g][0]} {best[g][2]:.0f}%)' for g in gs) or 'none'}")
    def motif_positions(h, kind):
        """human motif residue positions (1-based), found in the human sequence itself"""
        out = []
        if kind == "CTR":
            m = re.search(r"M...M", h[135:165]); out += [("TM2 MxxxM", [135 + m.start() + 1, 135 + m.start() + 5])] if m else []
            m = re.search(r"G...G", h[155:185]); out += [("TM3 GxxxG", [155 + m.start() + 1, 155 + m.start() + 5])] if m else []
            m = re.search(r"H.H", h[-8:]); out += [("C-term HCH", [len(h) - 8 + m.start() + 1 + i for i in range(3)])] if m else []
        elif kind == "ATOX1":
            m = re.search(r"M.C..C", h[:30]); out += [("MxCxxC", [m.start() + 1 + i for i in (0, 2, 5)])] if m else []
        elif kind == "CCS":
            m = re.search(r"M.C..C", h[:60]); out += [("N-term MxCxxC", [m.start() + 1 + i for i in (0, 2, 5)])] if m else []
            m = re.search(r"C.C", h[-40:]); out += [("C-term CxC", [len(h) - 40 + m.start() + 1, len(h) - 40 + m.start() + 3])] if m else []
        return out
    for k, gs in fam.items():
        for g in gs:
            ref = best[g][0]; h = hum[ref]
            kind = "CTR" if ref in ("CTR1", "CTR2") else ref
            if ref == "CTR2": h1 = hum["CTR1"]; ref, h, kind = "CTR1", h1, "CTR"     # read motifs on CTR1 coordinates
            cw, dp, _ = cw_and_dp(g)
            seqs = [("CW", prot[g])] + ([("DP", dp["prot"])] if dp else [])
            maps = {}
            for lab, s in seqs:
                hh = blast_pair(s, h); maps[lab] = smap(hh) if hh else {}
            for mname, pos in motif_positions(h, kind):
                row = f"      {mname:14s} human {ref} " + ",".join(f"{h[p - 1]}{p}" for p in pos)
                for lab, _ in seqs:
                    row += f" | {lab} " + ",".join(f"{maps[lab].get(p, ('-', None))[0]}{maps[lab].get(p, ('-', None))[1] or ''}"
                                                   for p in pos)
                say(row)
            for lab, s in seqs:
                say(f"      {lab} regex: MxxxM {[m.start() + 1 for m in re.finditer(r'(?=M...M)', s)][:12]}  "
                    f"GxxxG {[m.start() + 1 for m in re.finditer(r'(?=G...G)', s)][:12]}  "
                    f"MxCxxC {[m.start() + 1 for m in re.finditer(r'(?=M.C..C)', s)]}  "
                    f"CxC {[m.start() + 1 for m in re.finditer(r'(?=C.C)', s)][-4:]}  last 10 aa {s[-10:]}")

# ================= B. SERCA2b-like tails =================
if "B" in a.only:
    say("\n================ B. SERCA C-terminal tails vs human SERCA2a/2b")
    iso = fasta(fetch("https://rest.uniprot.org/uniprotkb/stream?format=fasta&includeIsoform=true&query="
                      + urllib.parse.quote("accession:P16615")))
    iso = sorted(iso.values(), key=len)
    if len(iso) < 2: raise SystemExit("could not fetch the ATP2A2 isoforms")
    s2a, s2b = iso[0], iso[-1]
    d = next(i for i in range(len(s2a)) if s2a[i] != s2b[i])
    tail = s2b[d:]
    say(f"   human SERCA2a {len(s2a)} aa, SERCA2b {len(s2b)} aa; they split after residue {d}; "
        f"2a end {s2a[d:]}  2b tail ({len(tail)} aa) {tail}")
    def kdmax(s, w=19):
        return max((sum(KD.get(c, 0) for c in s[i:i + w]) / w, i + 1) for i in range(max(1, len(s) - w + 1))) if len(s) >= w else (float("nan"), 0)
    def tailinfo(lab, s):
        h = blast_pair(s, s2a)
        if not h: say(f"   {lab}: no alignment to SERCA2a"); return
        m = smap(h); qd = None
        for p in range(d, 0, -1):
            if p in m and m[p][1]: qd = m[p][1]; break
        ext = s[qd:] if qd else ""
        kd, kpos = kdmax(ext)
        hb = blast_pair(ext, tail) if len(ext) >= 10 else None
        say(f"   {lab:16s} {len(s):5d} aa; {len(ext):3d} aa beyond human residue {d} | max 19-aa hydropathy {kd:4.2f}"
            f" (at +{kpos}) | vs 2b tail: " + (f"{hb['pid']:.0f}% over {hb['len']} aa" if hb else "no alignment")
            + f"\n{'':20s}extension: {ext[:70]}{'...' if len(ext) > 70 else ''}")
    tailinfo("human SERCA2b", s2b); tailinfo("human SERCA2a", s2a)
    for g in a.serca:
        if g in prot: tailinfo(f"CW {g}", prot[g])
    for g in a.serca_dp:
        if g in prot:
            cw, dp, _ = cw_and_dp(g)
            if dp: tailinfo(f"DP {g}", dp["prot"])
    say("   (a 2b-like tail: ~40-50 extra residues with a hydrophobic stretch, hydropathy above ~1.6)")

# ================= C. ABCB6 His/Gly tail =================
if "C" in a.only:
    say("\n================ C. ABCB6 C-terminal tail across animals")
    if a.abcb6_faa:
        q = list(fasta(open(a.abcb6_faa).read()).values())[0]; qlab = f"CW ABCB6 ({a.abcb6_faa})"
    else:
        q = prot["g7650"]; qlab = "CW ABCB6 (BRAKER g7650)"
    def tailstats(s, n=30):
        t = s[-n:]
        return f"H {t.count('H'):2d} G {t.count('G'):2d} in last {n} | {t}"
    say(f"   {qlab}: {len(q)} aa | {tailstats(q)}")
    if "GHGHG" not in q and "HGHGH" not in q:
        say("   NOTE: this protein lacks the GHGHG stretch; pass the rebuilt model with --abcb6-faa")
    cw, dp, _ = cw_and_dp("g7650", q)
    if dp: say(f"   DP ABCB6 model: {len(dp['prot'])} aa | {tailstats(dp['prot'])}")
    SPP = {"Homo sapiens": 9606, "Mus musculus": 10090, "Danio rerio": 7955, "Branchiostoma floridae": 7739,
           "Strongylocentrotus purpuratus": 7668, "Saccoglossus kowalevskii": 10224, "Drosophila melanogaster": 7227,
           "Caenorhabditis elegans": 6239, "Nematostella vectensis": 45351, "Capitella teleta": 283909,
           "Helobdella robusta": 6412, "Dimorphilus gyrociliatus": 2664684, "Lottia gigantea": 225164,
           "Crassostrea gigas": 29159, "Octopus bimaculoides": 37653, "Schistosoma mansoni": 6183}
    write("abcb6_q.faa", {"q": q})
    for sp, tid in SPP.items():
        time.sleep(0.5)
        recs = fasta(fetch("https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=" + urllib.parse.quote(
            f"organism_id:{tid} AND xref:pfam-PF00664 AND length:[700 TO 1100]")))
        if not recs: say(f"   {sp:30s} no UniProt entries"); continue
        write("abcb6_s.faa", recs)
        r = run(["blastp", "-query", T("abcb6_q.faa"), "-subject", T("abcb6_s.faa"), "-evalue", "1e-20",
                 "-outfmt", "6 sseqid pident length qend send slen bitscore"]).splitlines()
        if not r: say(f"   {sp:30s} no hit"); continue
        top = {}
        for l in r:
            sid, p, ln, qe, se, sl, bs = l.split("\t")
            if sid not in top or float(bs) > top[sid][5]: top[sid] = (float(p), int(ln), int(qe), int(se), int(sl), float(bs))
        sid, (p, ln, qe, se, sl, bs) = max(top.items(), key=lambda kv: kv[1][5])
        s = next(v for k, v in recs.items() if k.split()[0] == sid)
        acc = sid.split("|")[1] if "|" in sid else sid
        say(f"   {sp:30s} {acc:12s} {sl:4d} aa {p:4.0f}% over {ln:3d} | alignment ends CW {qe}/{len(q)}, hit {se}/{sl}"
            f" | {tailstats(s)}")
    say("   (identity >= ~40% over most of the length = ABCB6/HMT-1 group; lower = another ABCB)")

# ================= D. g1539 =================
if "D" in a.only:
    say("\n================ D. g1539 (ZIP, CW chr1): why did the DP model cover only 59%?")
    cw, dp, loci = cw_and_dp("g1539")
    if cw and loci:
        L = len(cw["cds"])
        say(f"   CW CDS {L} bp ({len(cw['prot'])} aa). DP loci with blastn hits (CDS ranges covered):")
        for Lc in loci[:5]:
            rng = sorted(Lc[7]); cov = len(set().union(*[range(x, y + 1) for x, y in rng]))
            say(f"      {Lc[0]}:{Lc[1]:,}-{Lc[2]:,} ({Lc[3]}) {Lc[5] / Lc[6]:.1f}% id, {cov} bp: "
                + ", ".join(f"{x}-{y}" for x, y in rng))
        covered = set().union(*[range(x, y + 1) for x, y in loci[0][7]])
        miss, start = [], None
        for i in range(1, L + 1):
            if i not in covered and start is None: start = i
            if i in covered and start is not None: miss.append((start, i - 1)); start = None
        if start is not None: miss.append((start, L))
        say(f"   CW CDS not found at the main DP locus: {', '.join(f'{x}-{y} (aa {(x + 2) // 3}-{y // 3})' for x, y in miss) or 'none'}")
    if dp:
        h = blast_pair(prot["g1539"], dp["prot"])
        say(f"   DP model {len(dp['prot'])} aa, covers CW residues {dp['qab'] + 1}-{dp['qae']} of {len(prot['g1539'])}, "
            f"{h['pid']:.1f}% identity over {h['len']} aa, stops {dp['prot'].count('*')}; "
            f"Ns in the DP window: {dp['win_n']:,} of {dp['win_len']:,} bp")
say("\ndone")
