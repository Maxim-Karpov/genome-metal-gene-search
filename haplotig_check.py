#!/usr/bin/env python3
"""
haplotig_check.py - is an "extra" CW gene copy a real duplication or a haplotig?

For each pair of CW positions (the two copies), the script:
  1. finds the contig (gap to gap, runs of >= 100 N) that holds each copy;
  2. if both copies are on the same contig, says so (a haplotig needs two contigs);
  3. otherwise maps each whole contig to the matching DP chromosome, and maps the
     smaller contig to the larger one, then reports:
       - how much of each contig aligns to DP, and where (DP span);
       - how much of the smaller contig aligns to the larger contig;
       - identity (1 - divergence, from minimap2's de tag, length-weighted).

Verdicts:
  CONTIG OVERLAP   identical (>= 99.8%) sequence at the end of one contig and the start of
                   the other: the same stretch was assembled twice; count once.
  NEAR-IDENTICAL   >= 99.5% identical copies on separate contigs: likely assembly duplication.
  HAPLOTIG         the smaller contig's alignments to the larger one span >= 70% of its length
                   (>= 20% actually aligned, as divergent haplotypes align patchily), and its DP
                   core span lies inside the larger contig's DP core span.
DP "core span" ignores scattered repeat hits far from the main alignment.

Usage:
  python3 haplotig_check.py --cw CW.fa --dp DP.fa \
      --pair OX243811.1_RagTag:20794610 OX243811.1_RagTag:21213710 \
      --pair OX243819.1_RagTag:25161561 OX243819.1_RagTag:25353962

The DP chromosome is taken from the CW name with "_RagTag" removed (override with
--dp-chrom). Needs samtools and minimap2 on PATH. Temporary files go in --tmp.
"""
import argparse, os, re, subprocess, sys

def fetch(fa, region):
    out = subprocess.run(["samtools", "faidx", fa, region], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=True).stdout
    return "".join(out.split("\n")[1:]).upper()

def write_fa(path, name, seq):
    with open(path, "w") as f:
        f.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i + 80] + "\n")

def contig_bounds(seq, pos, min_gap):
    """0-based half-open contig holding 1-based position pos."""
    p = pos - 1
    gaps = [(m.start(), m.end()) for m in re.finditer(r"N{%d,}" % min_gap, seq)]
    left = max([e for s, e in gaps if e <= p], default=0)
    right = min([s for s, e in gaps if s > p], default=len(seq))
    return left, right

def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out

def paf(target, query, preset="asm20"):
    out = subprocess.run(["minimap2", "-x", preset, "-c", "--secondary=no", target, query],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
    rows = []
    for line in out.splitlines():
        f = line.split("\t")
        de = next((float(x[5:]) for x in f[12:] if x.startswith("de:f:")), None)
        rows.append(dict(qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), ts=int(f[7]), te=int(f[8]),
                         alen=int(f[10]), mapq=int(f[11]), ident=None if de is None else 1 - de))
    return rows

def summarise(rows, min_len=2000, min_mapq=20, core=True):
    keep = [r for r in rows if r["alen"] >= min_len and r["mapq"] >= min_mapq]
    if not keep:
        return None
    qlen = keep[0]["qlen"]
    if core:
        # drop scattered repeat hits: keep blocks near the length-weighted median target position
        mids = sorted(((r["ts"] + r["te"]) / 2, r["alen"]) for r in keep)
        half, acc, med = sum(a for _, a in mids) / 2, 0, mids[0][0]
        for m, a in mids:
            acc += a
            if acc >= half:
                med = m
                break
        win = max(1_000_000, 2 * qlen)
        keep = [r for r in keep if abs((r["ts"] + r["te"]) / 2 - med) <= win]
    qcov = sum(e - s for s, e in merge([(r["qs"], r["qe"]) for r in keep]))
    w = sum(r["alen"] for r in keep if r["ident"] is not None)
    ident = sum(r["ident"] * r["alen"] for r in keep if r["ident"] is not None) / w if w else float("nan")
    q_lo, q_hi = min(r["qs"] for r in keep), max(r["qe"] for r in keep)
    return dict(qlen=qlen, qcov=qcov, frac=qcov / qlen, ident=ident, q_lo=q_lo, q_hi=q_hi,
                extent=(q_hi - q_lo) / qlen, tlen=None,
                t_lo=min(r["ts"] for r in keep), t_hi=max(r["te"] for r in keep))

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cw", required=True)
    ap.add_argument("--dp", required=True)
    ap.add_argument("--pair", nargs=2, action="append", required=True, metavar=("CHROM:POS1", "CHROM:POS2"))
    ap.add_argument("--dp-chrom", help="DP chromosome (default: CW name without _RagTag)")
    ap.add_argument("--min-gap", type=int, default=100)
    ap.add_argument("--tmp", default="haplotig_check_tmp")
    a = ap.parse_args()
    os.makedirs(a.tmp, exist_ok=True)
    chrom_cache, dp_cache = {}, {}

    for n, (p1, p2) in enumerate(a.pair, 1):
        (c1, x1), (c2, x2) = [(s.rsplit(":", 1)[0], int(s.rsplit(":", 1)[1].replace(",", ""))) for s in (p1, p2)]
        print(f"\n=== pair {n}: {c1}:{x1:,}  vs  {c2}:{x2:,}")
        contigs = []
        for c, x in ((c1, x1), (c2, x2)):
            if c not in chrom_cache:
                chrom_cache[c] = fetch(a.cw, c)
            s = chrom_cache[c]
            if not s:
                sys.exit(f"could not read {c} from {a.cw}")
            lo, hi = contig_bounds(s, x, a.min_gap)
            contigs.append((c, lo, hi))
            print(f"  copy at {c}:{x:,} lies on contig {c}:{lo + 1:,}-{hi:,} ({(hi - lo) / 1e3:.0f} kb)")
        if contigs[0] == contigs[1]:
            print("  -> both copies are on the SAME contig: not a haplotig pair "
                  "(a real tandem copy, or a within-contig assembly duplication)")
            continue

        files = []
        for i, (c, lo, hi) in enumerate(contigs):
            path = os.path.join(a.tmp, f"pair{n}_contig{i + 1}.fa")
            write_fa(path, f"{c}:{lo + 1}-{hi}", chrom_cache[c][lo:hi])
            files.append(path)

        dpc = a.dp_chrom or c1.replace("_RagTag", "")
        if dpc not in dp_cache:
            path = os.path.join(a.tmp, f"dp_{dpc}.fa")
            seq = fetch(a.dp, dpc)
            if not seq:
                sys.exit(f"could not read {dpc} from {a.dp} (use --dp-chrom)")
            write_fa(path, dpc, seq)
            dp_cache[dpc] = path
        spans = []
        for i, f in enumerate(files):
            s = summarise(paf(dp_cache[dpc], f))
            if s:
                spans.append((s["t_lo"], s["t_hi"]))
                print(f"  contig {i + 1} -> DP {dpc}: {s['qcov'] / 1e3:.0f} of {s['qlen'] / 1e3:.0f} kb aligned "
                      f"({100 * s['frac']:.0f}%), identity {s['ident']:.3f}, DP core span "
                      f"{s['t_lo'] / 1e6:.2f}-{s['t_hi'] / 1e6:.2f} Mb")
            else:
                spans.append(None)
                print(f"  contig {i + 1} -> DP {dpc}: no solid alignment")

        sizes = [hi - lo for _, lo, hi in contigs]
        small, large = (0, 1) if sizes[0] <= sizes[1] else (1, 0)
        rows = paf(files[large], files[small])
        s = summarise(rows, core=False)
        if s:
            print(f"  smaller contig ({small + 1}) vs larger ({large + 1}): {s['qcov'] / 1e3:.0f} of "
                  f"{s['qlen'] / 1e3:.0f} kb aligned ({100 * s['frac']:.0f}%), alignments span "
                  f"{100 * s['extent']:.0f}% of the smaller contig, identity {s['ident']:.3f}")
        else:
            print(f"  smaller contig ({small + 1}) vs larger ({large + 1}): no solid alignment")

        inside = False
        if spans[small] and spans[large]:
            lo, hi = spans[small]
            ov = max(0, min(hi, spans[large][1]) - max(lo, spans[large][0]))
            inside = (hi - lo) > 0 and ov / (hi - lo) >= 0.5

        # overlapping contig ends: (near-)identical sequence at the end of one contig and the start of the next
        overlap = False
        if s and s["ident"] >= 0.998:
            keep = [r for r in rows if r["alen"] >= 2000 and r["mapq"] >= 20]
            tlen = sizes[large]
            for r in keep:
                q_end = r["qs"] < 2000 or r["qlen"] - r["qe"] < 2000
                t_end = r["ts"] < 2000 or tlen - r["te"] < 2000
                if q_end and t_end:
                    overlap = True
        if overlap:
            print("  -> CONTIG OVERLAP: the contig ends share identical sequence, so the same stretch "
                  "(and any gene in it) was assembled twice; count once")
        elif s and s["ident"] >= 0.995:
            print("  -> NEAR-IDENTICAL copies on separate contigs: likely an assembly duplication; count once "
                  "until reads say otherwise")
        elif s and s["extent"] >= 0.7 and s["frac"] >= 0.2 and inside:
            print("  -> HAPLOTIG PATTERN: count the copies on these two contigs once")
        elif s and s["extent"] >= 0.7 and s["frac"] >= 0.2:
            print("  -> contigs homologous end to end, but their DP spans differ: check by eye")
        else:
            print("  -> no haplotig pattern: the extra copy looks like a real (or misassembled) duplication")

if __name__ == "__main__":
    main()
