#!/usr/bin/env python3
"""read_check.py - run on the MAIN PC. Checks the sites in read_sites.tsv (made by make_read_sites.py on the laptop)
against CW HiFi reads mapped to CW hap1 (--cw) and to DP (--dp). Depth is compared with the genome-wide median,
estimated from 300 random 10 kb windows (primary alignments only, so a read split across two copies counts once;
reads with MAPQ 0 counted, because copies of an identical array share their reads).

  stop     reads covering the codon: how many read a stop and which codons they carry. ~100% stop = on both CW
           haplotypes; ~50% = one haplotype; ~0% = an assembly error
  depth    mean depth over the gene / genome median: ~1 = present on both haplotypes at this position; ~0.5 = one
           haplotype only (a haplotig, or a copy on one chromosome); copies of an identical array that the assembly
           expanded share their reads and fall to about 1/n each - read the span check of the array with them
  span     (detail column may list junction positions, which get extra checks: reads spanning, reads clipped there,
           N in the reference) every 500 bp across the window, the number of reads aligned without a break of > 500 bp from 1 kb
           before to 1 kb after the point. A real join has many; a misjoin or a collapsed/expanded repeat has ~0
  absence  depth over the DP gene and over its flanks (5-15 kb either side): gene ~0 with flanks covered = absent
           from both CW haplotypes; gene ~half the flanks = one haplotype; gene like the flanks = present

  python3 read_check.py --sites read_sites.tsv --cw CW_on_CWh1.bam --dp CW_on_DP.bam | tee read_check.txt
Needs pysam (conda install -c bioconda pysam).
"""
import argparse, csv, random, re, statistics
import pysam

COMP = str.maketrans("ACGTN", "TGCAN")


def keep(r):
    return not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_duplicate)


def keep_supp(r):  # for CW reads on DP: across lineages a read aligns in pieces, so its supplementary pieces count too
    return not (r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate)


def depth(bam, contig, s, e, supp=False, med=False):
    """mean (or median) depth over [s, e] (1-based, inclusive)"""
    cov = bam.count_coverage(contig, s - 1, e, quality_threshold=0, read_callback=keep_supp if supp else keep)
    per = [sum(x) for x in zip(*cov)]
    if not per: return 0
    return statistics.median(per) if med else sum(per) / len(per)


def baseline(bam, n=300, win=10_000, seed=1, supp=False):
    big = [(c, l) for c, l in zip(bam.references, bam.lengths) if l >= 1_000_000]
    if not big: big = [(c, l) for c, l in zip(bam.references, bam.lengths) if l > win * 2]
    w = [l for c, l in big]
    rnd = random.Random(seed)
    vals = []
    for _ in range(n):
        c, l = rnd.choices(big, weights=w)[0]
        s = rnd.randrange(1, l - win)
        vals.append(depth(bam, c, s, s + win - 1, supp))
    return statistics.median(vals)


def stop_site(bam, contig, s, e, strand):
    calls = {}
    for r in bam.fetch(contig, s - 1, e):
        if not keep(r): continue
        pairs = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=False) if rp is not None and s - 1 <= rp <= e - 1}
        if len(pairs) < 3: continue
        bases = "".join("-" if pairs[p] is None else r.query_sequence[pairs[p]] for p in range(s - 1, e))
        if strand == "-": bases = bases.translate(COMP)[::-1]
        calls[bases] = calls.get(bases, 0) + 1
    n = sum(calls.values())
    st = sum(v for k, v in calls.items() if k in ("TAA", "TAG", "TGA"))
    return n, st, calls


def span_site(bam, contig, s, e, step=500, half=1000, maxgap=500):
    reads = []
    for r in bam.fetch(contig, max(0, s - 1 - 50_000), e + 50_000):
        if not keep(r) or r.mapping_quality < 1: continue
        breaks, p = [], r.reference_start  # reference intervals deleted inside the alignment
        for op, ln in r.cigartuples:
            if op in (2, 3) and ln > maxgap: breaks.append((p, p + ln))
            if op in (0, 2, 3, 7, 8): p += ln
        reads.append((r.reference_start, r.reference_end, breaks))
    out = []
    for x in range(s, e + 1, step):
        a, b = x - half, x + half
        k = sum(1 for rs, re_, br in reads if rs <= a and re_ >= b and not any(bs < b and be > a for bs, be in br))
        out.append((x, k))
    return out


def point_check(bam, fasta, contig, x, half=1000, win=600, minclip=500):
    """at a junction x: reads spanning x-half..x+half unbroken; reads clipped >= minclip within +/-win (600 bp) of x (they carry
    sequence the reference lacks here); reads with a >= 500 bp deletion across x (the reference has sequence they lack);
    N in the reference within +/-2 kb"""
    span = sum(k for p, k in span_site(bam, contig, x, x))
    clipped = deleted = 0
    for r in bam.fetch(contig, max(0, x - win - 1), x + win):
        if r.is_unmapped or r.is_secondary: continue
        ct = r.cigartuples
        p = r.reference_start
        for op, ln in ct:
            if op in (2, 3) and ln >= 500 and p - win <= x <= p + ln + win: deleted += 1; break
            if op in (0, 2, 3, 7, 8): p += ln
        lc = ct[0][1] if ct[0][0] in (4, 5) else 0
        rc = ct[-1][1] if ct[-1][0] in (4, 5) else 0
        if (lc >= minclip and abs(r.reference_start - x) <= win) or (rc >= minclip and abs(r.reference_end - x) <= win):
            clipped += 1
    n = fasta.fetch(contig, max(0, x - 2000), x + 2000).upper().count("N") if fasta else "?"
    return span, clipped, deleted, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", nargs="+", default=["read_sites.tsv"])
    ap.add_argument("--cw", required=True, help="CW reads mapped to CW hap1 (sorted, indexed BAM)")
    ap.add_argument("--dp", required=True, help="CW reads mapped to DP (sorted, indexed BAM)")
    ap.add_argument("--cw-ref", help="the CW hap1 FASTA the reads were mapped to: checks that each stop site's codon is"
                    " there, i.e. that read_sites.tsv and the BAM use the same coordinates")
    a = ap.parse_args()
    bams = {"CW": pysam.AlignmentFile(a.cw), "DP": pysam.AlignmentFile(a.dp)}
    base = {}
    for k, b in bams.items():
        base[k] = baseline(b, supp=(k == "DP"))
        print(f"genome-wide median depth, CW reads on {k}: {base[k]:.1f}", flush=True)
    sites = [x for f in a.sites for x in csv.DictReader(open(f), delimiter="\t")]
    fasta = pysam.FastaFile(a.cw_ref) if a.cw_ref else None
    out = []
    print()
    for x in sites:
        b, ref, c, s, e = bams[x["ref"]], x["ref"], x["contig"], int(x["start"]), int(x["end"])
        if x["kind"] == "stop":
            strand, codon = x["detail"].split()
            if fasta:
                g = fasta.fetch(c, s - 1, e).upper()
                if strand == "-": g = g.translate(COMP)[::-1]
                if g != codon: print(f"WARNING {x['name']}: the reference reads {g} at {c}:{s}, not {codon} - coordinates differ")
            n, st, calls = stop_site(b, c, s, e, strand)
            frac = st / n if n else 0
            verdict = ("no reads" if n == 0 else "both haplotypes" if frac >= 0.85 else
                       "one haplotype" if frac >= 0.3 else "assembly error (reads disagree)" if frac <= 0.1 else "unclear")
            top = ", ".join(f"{k} {v}" for k, v in sorted(calls.items(), key=lambda kv: -kv[1])[:4])
            line = f"{x['name']:<40} {c}:{s} {strand} ref {codon}: {st}/{n} reads stop ({100 * frac:.0f}%) -> {verdict}  [{top}]"
        elif x["kind"] == "depth":
            d = depth(b, c, s, e); rel = d / base[ref]; dm = depth(b, c, s, e, med=True) / base[ref]
            line = (f"{x['name']:<40} {c}:{s}-{e}: depth {d:.1f} = {rel:.2f} x median (per-base median {dm:.2f})"
                    f"  (expected if real: {x['detail']})")
        elif x["kind"] == "span":
            prof = span_site(b, c, s, e)
            k = [v for _, v in prof]
            lo = min(prof, key=lambda t: t[1])
            verdict = "continuous" if lo[1] >= 3 else "BREAK in read support"
            line = (f"{x['name']:<40} {c}:{s}-{e}: spanning reads median {statistics.median(k):.0f}, minimum "
                    f"{lo[1]} at {lo[0]:,} -> {verdict}")
            lows, cur = [], None  # stretches where fewer than 3 reads span
            for p_, v in prof:
                if v < 3: cur = [p_, p_] if cur is None else [cur[0], p_]
                elif cur: lows.append(cur); cur = None
            if cur: lows.append(cur)
            if len(lows) > 1 or (lows and lows[0][0] != lows[0][1]):
                line += f"\n{'':<41}stretches with < 3 spanning reads: " + ", ".join(f"{u:,}-{v:,}" for u, v in lows)
            pts = [int(v) for v in re.findall(r"\d+", x.get("detail") or "")] + [lo[0]] + [u for u, v in lows]
            for pt in dict.fromkeys(pts):
                sp, cl, dl, n = point_check(b, fasta, c, pt)
                line += (f"\n{'':<41}at {pt:,}: {sp} reads span; {cl} clipped (>= 0.5 kb) and {dl} with a >= 500 bp "
                         f"deletion here; {n} N in the reference +/- 2 kb")
        else:  # absence / control on DP (supplementary pieces counted)
            g = depth(b, c, s, e, supp=True)
            fl = [depth(b, c, max(1, s - 15000), max(1, s - 5000), supp=True), depth(b, c, e + 5000, e + 15000, supp=True)]
            f = statistics.mean(fl); rel = g / f if f else 0
            if f < 0.3 * base[ref]: verdict = "flanks poorly covered: inconclusive"
            elif rel < 0.15: verdict = "absent from both CW haplotypes"
            elif rel < 0.7: verdict = "one CW haplotype"
            else: verdict = "present in CW"
            line = (f"{x['name']:<40} {c}:{s}-{e} [{x['kind']}]: gene {g:.1f}, flanks {fl[0]:.1f}/{fl[1]:.1f} "
                    f"(gene/flanks {rel:.2f}) -> {verdict}")
        print(line, flush=True)
        out.append(line)


if __name__ == "__main__":
    main()
