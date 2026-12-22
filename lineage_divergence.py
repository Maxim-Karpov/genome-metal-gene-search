#!/usr/bin/env python3
"""
lineage_divergence.py - genome-wide CW-DP divergence of 1:1 orthologous genes (dN, dS, dN/dS), with the metal-gene
families marked against that background.

Pairs: each CW BRAKER transcript (braker.codingseq) with its Liftoff copy in DP (GFF3, CDS rebuilt from the DP genome).
A pair is kept only if it is clean, so that a truncated or broken lift never counts as divergence:
  - DP model: one copy in DP (no Liftoff extra copies), not overlapping another gene's lifted CDS. Liftoff coverage and
    partial_mapping are optional filters (--min-cov, --drop-partial): they count UTRs, which align poorly at this
    divergence. Both are recorded in pairs.tsv and compared as a bias check;
  - DP CDS: ATG start, stop codon, length a multiple of 3, no internal stop;
  - CW CDS: the same checks (removes broken BRAKER models, e.g. a wrong frame);
  - protein: DP covers >= --min-pcov of the CW protein at >= --min-pid identity.
One transcript per gene (the longest CW CDS that passes). Every excluded transcript is written with its reason, so the
exclusion bias can be reported. Codons are compared directly when the two CDS have the same length, otherwise after a
protein alignment (Biopython; without it, unequal-length pairs are skipped and counted).
dN, dS: Nei-Gojobori 1986 with Jukes-Cantor correction (gapped and stop codons excluded).
Families: from the eggNOG annotation of the BRAKER proteins (Pfam / KEGG / names, as in the Methods family table),
plus the MT and MTF-1 genes by ID. Per family: median dS, dN, dN/dS vs the background, with a rank-sum test.
Light: reads one DP chromosome at a time. Run from gene_family_search ('general' env):
  python3 lineage_divergence.py --cw-cds $GENOMES/BRAKER_results/braker.codingseq.gz \\
      --lift $GENOMES/DP_chromosomes/braker_DP_liftoff.gff3_polished \\
      --dp $GENOMES/DP_chromosomes/DP_genome.fa \\
      --eggnog <BRAKER proteome>.emapper.annotations | tee lineage_divergence.txt
"""
import argparse, collections, gzip, itertools, math, os, re, statistics, sys

H = os.path.expanduser
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--cw-cds", required=True); ap.add_argument("--lift", required=True); ap.add_argument("--dp", required=True)
ap.add_argument("--eggnog", help="eggNOG-mapper annotations of the BRAKER proteins (for the family labels)")
ap.add_argument("--min-cov", type=float, default=0.0,
                help="Liftoff coverage filter (default off: it counts UTRs, which align poorly at this divergence; the CDS checks catch truncated models)")
ap.add_argument("--min-pcov", type=float, default=0.95)
ap.add_argument("--drop-partial", action="store_true", help="also exclude models Liftoff flags as partial_mapping")
ap.add_argument("--min-pid", type=float, default=0.80)
ap.add_argument("--out", default="lineage_divergence")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
O = lambda f: os.path.join(a.out, f)
say = lambda *x: print(*x, flush=True)
op = lambda f: gzip.open(H(f), "rt") if f.endswith(".gz") else open(H(f))
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = ["".join(c) for c in itertools.product("TCAG", repeat=3)]
COD = dict(zip(CODONS, AA))
tr = lambda s: "".join(COD.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
rc = lambda s: s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

# ---------- Nei-Gojobori tables ----------
SITE = {}
for c in CODONS:
    if COD[c] == "*": continue
    s = 0.0
    for p in range(3):
        for n in "TCAG":
            if n == c[p]: continue
            m = c[:p] + n + c[p + 1:]
            if COD[m] == COD[c]: s += 1 / 3
    SITE[c] = s
DIFF = {}
for c1, c2 in itertools.product(SITE, SITE):
    pos = [i for i in range(3) if c1[i] != c2[i]]
    if not pos: DIFF[(c1, c2)] = (0.0, 0.0); continue
    sd = nd = 0.0; npath = 0
    for order in itertools.permutations(pos):
        cur, s_, n_, ok = c1, 0, 0, True
        for i in order:
            nxt = cur[:i] + c2[i] + cur[i + 1:]
            if COD[nxt] == "*": ok = False; break
            if COD[nxt] == COD[cur]: s_ += 1
            else: n_ += 1
            cur = nxt
        if ok: sd += s_; nd += n_; npath += 1
    DIFF[(c1, c2)] = (sd / npath, nd / npath) if npath else (None, None)
def jc(p): return -0.75 * math.log(1 - 4 * p / 3) if p < 0.75 else float("nan")
def ng86(pairs):
    S = N = Sd = Nd = 0.0; n = 0
    for c1, c2 in pairs:
        if c1 not in SITE or c2 not in SITE: continue
        d = DIFF[(c1, c2)]
        if d[0] is None: continue
        S += (SITE[c1] + SITE[c2]) / 2; N += 3 - (SITE[c1] + SITE[c2]) / 2
        Sd += d[0]; Nd += d[1]; n += 1
    if n == 0 or S == 0 or N == 0: return None
    pS, pN = Sd / S, Nd / N
    dS, dN = jc(pS), jc(pN)
    return dict(codons=n, S=S, N=N, Sd=Sd, Nd=Nd, pS=pS, pN=pN, dS=dS, dN=dN,
                w=(dN / dS) if dS and dS > 0 and not math.isnan(dS) else float("nan"))
try:
    from Bio import Align
    from Bio.Align import substitution_matrices
    AL = Align.PairwiseAligner(); AL.substitution_matrix = substitution_matrices.load("BLOSUM62")
    AL.open_gap_score, AL.extend_gap_score, AL.mode = -10, -0.5, "global"
except Exception:
    AL = None
def codon_pairs(c1, c2, p1, p2):
    """Aligned codon pairs (gaps dropped) and protein identity/coverage of p2 over p1."""
    if len(c1) == len(c2):
        cp = [(c1[i:i + 3], c2[i:i + 3]) for i in range(0, len(c1), 3)]
        ident = sum(x == y for x, y in zip(p1, p2)) / len(p1)
        return cp, ident, 1.0
    if AL is None: return None, None, None
    aln = AL.align(p1, p2)[0]
    cp, same, cov = [], 0, 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        for k in range(e1 - s1):
            i, j = s1 + k, s2 + k
            cp.append((c1[3 * i:3 * i + 3], c2[3 * j:3 * j + 3])); cov += 1; same += p1[i] == p2[j]
    return cp, same / len(p1), cov / len(p1)

# ---------- CW CDS ----------
cw, cur = {}, None
for l in op(a.cw_cds):
    if l.startswith(">"): cur = l[1:].split()[0]; cw[cur] = []
    elif cur: cw[cur].append(l.strip().upper())
cw = {k: "".join(v) for k, v in cw.items()}
say(f"CW coding sequences: {len(cw):,} transcripts")

# ---------- Liftoff GFF3 ----------
def attrs(s): return dict(kv.split("=", 1) for kv in s.strip().split(";") if "=" in kv)
tx, genes, cds = {}, {}, collections.defaultdict(list)
for l in op(a.lift):
    if l.startswith("#") or not l.strip(): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    at = attrs(f[8])
    if f[2] == "gene": genes[at.get("ID")] = at
    elif f[2] in ("mRNA", "transcript"): tx[at.get("ID")] = dict(at, chrom=f[0], strand=f[6])
    elif f[2] in ("CDS", "stop_codon"):           # GTF-style annotations keep the stop codon apart from the CDS
        for p in at.get("Parent", "").split(","): cds[p].append((int(f[3]), int(f[4])))
def merge(ex):
    out = []
    for s, e in sorted(ex):
        if out and s <= out[-1][1] + 1: out[-1] = (out[-1][0], max(out[-1][1], e))
        else: out.append((s, e))
    return out
cds = {k: merge(v) for k, v in cds.items()}
say(f"Liftoff ({os.path.basename(a.lift)}): {len(genes):,} genes, {len(tx):,} transcripts, {len(cds):,} with CDS")
base = lambda i: re.sub(r"_\d+$", "", i)
copies = collections.Counter(base(t) for t in tx)
def flag(d, k): return str(d.get(k, "")).lower() == "true"
# CDS overlap between different genes (collapsed paralogues land on one DP locus)
iv = collections.defaultdict(list)
for t, ex in cds.items():
    if t in tx:
        g = tx[t].get("Parent", t)
        for s, e in ex: iv[tx[t]["chrom"]].append((s, e, base(g)))
overl = set()
for c, L in iv.items():
    L.sort(); end, owner = -1, None
    for s, e, g in L:
        if s <= end and g != owner: overl.add(g); overl.add(owner)
        if e > end: end, owner = e, g

# ---------- DP CDS, chromosome by chromosome ----------
bychrom = collections.defaultdict(list)
for t, d in tx.items(): bychrom[d["chrom"]].append(t)
dpseq = {}
def handle(chrom, seq):
    for t in bychrom.get(chrom, []):
        ex = sorted(cds.get(t, []))
        if not ex: continue
        s = "".join(seq[x - 1:y] for x, y in ex).upper()
        dpseq[t] = rc(s) if tx[t]["strand"] == "-" else s
name, buf = None, []
for l in op(a.dp):
    if l.startswith(">"):
        if name: handle(name, "".join(buf))
        name, buf = l[1:].split()[0], []
    else: buf.append(l.strip())
if name: handle(name, "".join(buf))
say(f"DP coding sequences rebuilt: {len(dpseq):,}")

# ---------- pairs ----------
def orf_problem(s):
    """start, frame and internal stops; a missing final stop is tolerated (it is often kept outside the CDS),
    because a DP model cut short is caught by the protein-coverage filter instead"""
    if len(s) % 3: return "length not a multiple of 3"
    p = tr(s)
    if not s.startswith("ATG"): return "no ATG start"
    if "*" in p[:-1]: return "internal stop"
    return None
nostop = collections.Counter()
def body(s, who):
    if tr(s[-3:]) == "*": return s[:-3]
    nostop[who] += 1; return s
rows, reasons = [], collections.Counter()
best = {}
for t in tx:
    bt = base(t); g = bt.split(".")[0]
    d = tx[t]; gat = genes.get(d.get("Parent"), {})
    why = None
    if bt not in cw: why = "transcript not in CW CDS file"
    elif copies[bt] > 1 or t != bt or float(gat.get("extra_copy_number", d.get("extra_copy_number", 0)) or 0) > 0:
        why = "more than one copy in DP"
    elif g in overl: why = "DP CDS overlaps another gene"
    elif a.drop_partial and (flag(gat, "partial_mapping") or flag(d, "partial_mapping")): why = "Liftoff partial mapping"
    elif float(d.get("coverage", gat.get("coverage", 1)) or 0) < a.min_cov: why = f"Liftoff coverage < {a.min_cov}"
    elif t not in dpseq: why = "no DP CDS"
    elif orf_problem(cw[bt]): why = "CW model: " + orf_problem(cw[bt])
    elif orf_problem(dpseq[t]): why = "DP model: " + orf_problem(dpseq[t])
    res = None
    if why is None:
        c1, c2 = body(cw[bt], "CW"), body(dpseq[t], "DP")
        p1, p2 = tr(c1), tr(c2)
        cp, pid, pcov = codon_pairs(c1, c2, p1, p2)
        if cp is None: why = "lengths differ (no Biopython for the alignment)"
        elif pcov < a.min_pcov: why = f"DP protein covers < {a.min_pcov:.0%} of CW"
        elif pid < a.min_pid: why = f"protein identity < {a.min_pid:.0%}"
        else:
            res = ng86(cp)
            if res is None: why = "no comparable codons"
            else:
                c3 = c1[2::3]
                res.update(pid=pid, pcov=pcov, cw_len=len(p1), dp_len=len(p2),
                           lcov=float(d.get("coverage", gat.get("coverage", "nan")) or "nan"),
                           partial=flag(gat, "partial_mapping") or flag(d, "partial_mapping"),
                           gc3=(c3.count("G") + c3.count("C")) / max(1, len(c3)))
    reasons[why or "kept"] += 1
    if why is None:
        if g not in best or res["cw_len"] > best[g][1]["cw_len"]: best[g] = (t, res, d)
    rows.append((t, g, why or "kept"))
with open(O("excluded.tsv"), "w") as fh:
    fh.write("transcript\tgene\tstatus\n")
    for t, g, w in rows: fh.write(f"{t}\t{g}\t{w}\n")
say("\nTranscripts by outcome:")
for k, v in reasons.most_common(): say(f"   {v:7,}  {k}")
say(f"genes kept (one transcript each): {len(best):,}")
if nostop: say(f"   (CDS without a final stop codon, tolerated: CW {nostop['CW']:,}, DP {nostop['DP']:,})")

# ---------- families ----------
FAM = [("ZIP", "pfam", {"Zip"}), ("ZnT", "pfam", {"Cation_efflux"}), ("Ferritin", "pfam", {"Ferritin"}),
       ("Phytochelatin synthase", "pfam", {"Phytochelatin", "Phytochelatin_C"}),
       ("Copper (CTR, CUTC)", "pfam", {"Ctr", "CutC"}), ("Copper (ATOX1, CCS, ATP7)", "name", {"ATOX1", "CCS", "ATP7A", "ATP7B"}),
       ("SERCA, PMCA, SPCA", "kegg", {"K05853", "K05850", "K01537"}),
       ("Glutathione synthesis", "pfam", {"GCS", "GCS2", "GSH_synth_ATP", "GSH_synthase"}),
       ("ABCC", "kegg", {"K05665", "K05667", "K05668", "K05673", "K05032"}),
       ("Phosphate transporters", "kegg", {"K14683", "K14640", "K24195"}),
       ("GST", "pfam", {"GST_N", "GST_N_3", "GST_C", "GST_C_3", "MAPEG"}), ("GPx", "pfam", {"GSHPx"}),
       ("Antioxidant enzymes", "pfam", {"Sod_Cu", "Sod_Fe_C", "Catalase", "AhpC-TSA", "1-cysPrx_C", "G_glu_transpept"}),
       ("Antioxidant enzymes", "name", {"GSR", "TXNRD1", "TXNRD2", "TXNRD3"}),
       ("Stress proteins", "pfam", {"HSP70", "HSP90", "HSP20"}),
       ("Iron handling", "name", {"SLC40A1", "ABCB6", "ABCB7", "ABCB10", "SLC25A37", "SLC25A28", "FXN", "HMOX1", "HMOX2"})]
EXTRA = {"g960": "Metallothionein", "g5775": "Metallothionein", "g7885": "MTF-1"}
fam = collections.defaultdict(set)
for g, f in EXTRA.items(): fam[g].add(f)
if a.eggnog:
    hdr = None
    for l in op(a.eggnog):
        if l.startswith("#query"): hdr = l[1:].rstrip("\n").split("\t"); continue
        if l.startswith("#") or not hdr: continue
        f = dict(zip(hdr, l.rstrip("\n").split("\t")))
        g = f["query"].split(".")[0]
        pf = {re.sub(r"_\d+_\d+$", "", x) for x in f.get("PFAMs", "-").split(",")}
        ko = {x.replace("ko:", "") for x in f.get("KEGG_ko", "-").split(",")}
        nm = f.get("Preferred_name", "-").upper()
        for lab, kind, keys in FAM:
            if (kind == "pfam" and pf & keys) or (kind == "kegg" and ko & keys) or (kind == "name" and nm in keys):
                fam[g].add(lab)
else:
    say("\n(no --eggnog: only the MT and MTF-1 genes are labelled)")

# ---------- output ----------
cols = ["gene", "transcript", "family", "dp_locus", "cw_aa", "dp_aa", "prot_identity", "codons", "pS", "pN", "dS", "dN", "dN_dS",
        "liftoff_cov", "liftoff_partial", "cw_gc3"]
with open(O("pairs.tsv"), "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for g, (t, r, d) in sorted(best.items(), key=lambda kv: int(re.sub(r"\D", "", kv[0]) or 0)):
        ex = sorted(cds[t])
        fh.write("\t".join(map(str, [g, t, ";".join(sorted(fam.get(g, []))) or "-", f"{d['chrom']}:{ex[0][0]}-{ex[-1][1]}",
                                    r["cw_len"], r["dp_len"], f"{r['pid']:.4f}", r["codons"], f"{r['pS']:.5f}",
                                    f"{r['pN']:.5f}", f"{r['dS']:.5f}", f"{r['dN']:.5f}", f"{r['w']:.4f}",
                                    f"{r['lcov']:.3f}", r["partial"], f"{r['gc3']:.3f}"])) + "\n")
def q(v, p): v = sorted(v); return v[min(len(v) - 1, int(p * (len(v) - 1) + 0.5))] if v else float("nan")
def ranksum(x, y):
    n1, n2 = len(x), len(y)
    if n1 < 3 or n2 < 3: return float("nan")
    allv = sorted([(v, 0) for v in x] + [(v, 1) for v in y]); ranks = {}
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1][0] == allv[i][0]: j += 1
        for k in range(i, j + 1): ranks[k] = (i + j) / 2 + 1
        i = j + 1
    r1 = sum(ranks[k] for k, (v, gi) in enumerate(allv) if gi == 0)
    u = r1 - n1 * (n1 + 1) / 2; mu = n1 * n2 / 2; sd = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    z = (u - mu) / sd
    return math.erfc(abs(z) / math.sqrt(2))
vals = {g: r for g, (t, r, d) in best.items()}
ok = lambda x: x == x and not math.isinf(x)
dS_all = [r["dS"] for r in vals.values() if ok(r["dS"])]
dN_all = [r["dN"] for r in vals.values() if ok(r["dN"])]
w_all = [r["w"] for r in vals.values() if ok(r["w"]) and r["dS"] > 0.005]
say(f"\nGenome-wide ({len(vals):,} genes): median dS {statistics.median(dS_all):.4f} (IQR {q(dS_all, .25):.4f}-{q(dS_all, .75):.4f}); "
    f"median dN {statistics.median(dN_all):.4f}; median dN/dS {statistics.median(w_all):.3f} "
    f"(IQR {q(w_all, .25):.3f}-{q(w_all, .75):.3f}; genes with dS > 0.005, n = {len(w_all):,})")
say(f"   95th percentile of dN/dS: {q(w_all, .95):.3f}; genes with dN/dS > 1: {sum(w > 1 for w in w_all):,}")
hi = [r["dS"] for r in vals.values() if ok(r["dS"]) and r["lcov"] >= 0.95 and not r["partial"]]
lo = [r["dS"] for r in vals.values() if ok(r["dS"]) and not (r["lcov"] >= 0.95 and not r["partial"])]
if hi and lo:
    say(f"   bias check - Liftoff coverage >= 0.95 and not partial: n = {len(hi):,}, median dS {statistics.median(hi):.4f}; "
        f"the rest: n = {len(lo):,}, median dS {statistics.median(lo):.4f} (rank-sum p = {ranksum(hi, lo):.3g})")
byc = collections.defaultdict(list)
for g, (t, r, d) in best.items():
    if ok(r["dS"]): byc[d["chrom"]].append((r["dS"], r["gc3"]))
say("\nPer DP chromosome: genes, median dS, median CW GC3")
for c in sorted(byc, key=lambda c: -len(byc[c])):
    v = byc[c]
    say(f"   {c:<14}{len(v):6,}{statistics.median(x for x, _ in v):9.4f}{statistics.median(y for _, y in v):8.3f}")
labs = sorted({l for s in fam.values() for l in s})
say("\nFamilies vs background (median; p = two-sided rank-sum vs all other kept genes):")
say(f"   {'family':<28}{'kept/labelled':>14}{'dS':>9}{'dN':>9}{'dN/dS':>8}{'p(dS)':>9}{'p(dN/dS)':>10}")
for lab in labs:
    gl = [g for g, s in fam.items() if lab in s]
    kept = [g for g in gl if g in vals]
    if not kept: say(f"   {lab:<28}{f'0/{len(gl)}':>14}"); continue
    fs = [vals[g]["dS"] for g in kept if ok(vals[g]["dS"])]
    fw = [vals[g]["w"] for g in kept if ok(vals[g]["w"]) and vals[g]["dS"] > 0.005]
    bs = [vals[g]["dS"] for g in vals if g not in kept and ok(vals[g]["dS"])]
    bw = [vals[g]["w"] for g in vals if g not in kept and ok(vals[g]["w"]) and vals[g]["dS"] > 0.005]
    say(f"   {lab:<28}{f'{len(kept)}/{len(gl)}':>14}{statistics.median(fs) if fs else float('nan'):9.4f}"
        f"{statistics.median([vals[g]['dN'] for g in kept]):9.4f}{statistics.median(fw) if fw else float('nan'):8.3f}"
        f"{ranksum(fs, bs):9.3g}{ranksum(fw, bw):10.3g}")
top = sorted([(vals[g]["w"], g) for g in fam if g in vals and ok(vals[g]["w"]) and vals[g]["dS"] > 0.005], reverse=True)[:15]
say("\nMetal/stress genes with the highest dN/dS:")
for w, g in top:
    r = vals[g]; say(f"   {g:<8} {';'.join(sorted(fam[g])):<30} dN/dS {w:.3f}  dN {r['dN']:.4f}  dS {r['dS']:.4f}  ({r['codons']} codons)")
miss = [g for g in fam if g not in vals]
say(f"\nlabelled genes excluded by the filters: {len(miss)} of {len(fam)} (reasons in {O('excluded.tsv')})")
say(f"written {O('pairs.tsv')}, {O('excluded.tsv')}")
