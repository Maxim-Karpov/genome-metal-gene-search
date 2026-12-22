#!/usr/bin/env python3
"""
ferritin_insertion_check.py - pin down the DP-only ferritin insertion on chr15.

Aligns a CW chr15 window to a DP chr15 window (minimap2 asm20), then lists every
stretch of the DP window that no CW sequence covers (default 10-60 kb). For each one it reports:
  - DP start-end (absolute chr15 coordinates) and length;
  - the CW position where the two flanks meet, and the CW distance between the flank ends;
  - Ns in the CW junction and in the DP stretch (a real indel has none);
  - tblastn hits of the ferritin query inside the DP stretch.

Usage:
  python3 ferritin_insertion_check.py --cw CW.fa --dp DP.fa --query ferritin_q.faa
Needs samtools, minimap2, makeblastdb, tblastn on PATH.
"""
import argparse, os, re, shutil, subprocess, sys

def run(cmd, **kw):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, **kw).stdout

def fetch(fa, region):
    """Region chrom:start-end (1-based). Uses samtools if present, otherwise reads the FASTA directly."""
    if shutil.which("samtools"):
        out = run(["samtools", "faidx", fa, region])
        return "".join(out.split("\n")[1:]).upper()
    chrom, rng = region.rsplit(":", 1)
    start, end = (int(x) for x in rng.split("-"))
    parts, on = [], False
    with open(fa) as f:
        for line in f:
            if line.startswith(">"):
                if on:
                    break
                on = line[1:].split()[0] == chrom
            elif on:
                parts.append(line.strip())
    return "".join(parts)[start - 1:end].upper()

def write_fa(path, name, seq):
    with open(path, "w") as f:
        f.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i + 80] + "\n")

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out

def nruns(seq, min_n=10):
    return [(m.start(), m.end()) for m in re.finditer(r"N{%d,}" % min_n, seq)]

def mb(s):
    return int(float(s) * 1e6)

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cw", required=True)
    ap.add_argument("--dp", required=True)
    ap.add_argument("--query", required=True, help="ferritin protein(s), FASTA")
    ap.add_argument("--dp-chrom", default="OX243825.1")
    ap.add_argument("--cw-chrom", default="OX243825.1_RagTag")
    ap.add_argument("--dp-win", default="13.0-17.0", help="Mb")
    ap.add_argument("--cw-win", default="13.5-18.0", help="Mb")
    ap.add_argument("--min-gap", type=int, default=10000)
    ap.add_argument("--max-gap", type=int, default=60000)
    ap.add_argument("--tmp", default="fer_ins_tmp")
    a = ap.parse_args()
    missing = [t for t in ("minimap2", "makeblastdb", "tblastn") if not shutil.which(t)]
    if missing:
        sys.exit("not on PATH: " + ", ".join(missing) + "\nactivate the conda env you use for minimap2/BLAST "
                 "(conda env list), or: conda install -c bioconda minimap2 blast")
    if not shutil.which("samtools"):
        print("(samtools not found: reading the FASTA files directly, which takes a minute or two)\n")
    os.makedirs(a.tmp, exist_ok=True)

    d0, d1 = map(mb, a.dp_win.split("-"))
    c0, c1 = map(mb, a.cw_win.split("-"))
    dseq = fetch(a.dp, f"{a.dp_chrom}:{d0 + 1}-{d1}")
    cseq = fetch(a.cw, f"{a.cw_chrom}:{c0 + 1}-{c1}")
    if not dseq or not cseq:
        raise SystemExit("could not read a window: check chromosome names with  grep '>' file | head")
    dfa, cfa = os.path.join(a.tmp, "dp_win.fa"), os.path.join(a.tmp, "cw_win.fa")
    write_fa(dfa, "dp", dseq); write_fa(cfa, "cw", cseq)

    rows = []
    for line in run(["minimap2", "-x", "asm20", "-c", "--secondary=no", dfa, cfa]).splitlines():
        f = line.split("\t")
        qs, qe, strand, ts, te, alen = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[10])
        if alen < 2000:
            continue
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), "")
        # split the alignment at long deletions (DP sequence with no CW counterpart inside one alignment)
        t, q = ts, (qs if strand == "+" else qe)
        bs_t, bs_q = t, q
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cg):
            n = int(n)
            if op == "D" and n >= a.min_gap:
                rows.append(dict(qs=min(bs_q, q), qe=max(bs_q, q), st=strand, ts=bs_t, te=t, alen=t - bs_t))
                t += n
                bs_t, bs_q = t, q
                continue
            if op in "M=XD":
                t += n
            if op in "M=XI":
                q += n if strand == "+" else -n
        rows.append(dict(qs=min(bs_q, q), qe=max(bs_q, q), st=strand, ts=bs_t, te=t, alen=t - bs_t))
    if not rows:
        raise SystemExit("no alignments between the windows: widen --cw-win")
    cov = merge([(r["ts"], r["te"]) for r in rows])
    print(f"DP window {a.dp_chrom}:{d0:,}-{d1:,}  vs  CW window {a.cw_chrom}:{c0:,}-{c1:,}")
    print(f"{len(rows)} alignment blocks >= 2 kb; DP covered {sum(e - s for s, e in cov) / len(dseq):.0%}\n")

    # ferritin hits in the DP window
    run(["makeblastdb", "-in", dfa, "-dbtype", "nucl", "-out", os.path.join(a.tmp, "dpdb")])
    hits = []
    for line in run(["tblastn", "-query", a.query, "-db", os.path.join(a.tmp, "dpdb"), "-evalue", "1e-5",
                     "-outfmt", "6 qseqid sstart send pident evalue bitscore", "-seg", "no"]).splitlines():
        q, ss, se, pid, ev, bs = line.split("\t")
        hits.append((min(int(ss), int(se)), max(int(ss), int(se)), q, float(pid), ev))

    found = 0
    for (s1, e1), (s2, e2) in zip(cov, cov[1:]):
        gs, ge = e1, s2
        L = ge - gs
        if not (a.min_gap <= L <= a.max_gap):
            continue
        found += 1
        left = max((r for r in rows if r["te"] <= gs + 500), key=lambda r: r["te"])
        right = min((r for r in rows if r["ts"] >= ge - 500), key=lambda r: r["ts"])
        # CW coordinates of the flank ends that face the gap
        lq = left["qe"] if left["st"] == "+" else left["qs"]
        rq = right["qs"] if right["st"] == "+" else right["qe"]
        lo, hi = sorted((lq, rq))
        cw_between = hi - lo
        ns_cw = nruns(cseq[max(0, lo - 200):hi + 200])
        ns_dp = nruns(dseq[gs:ge])
        print(f"DP-only stretch: {a.dp_chrom}:{d0 + gs + 1:,}-{d0 + ge:,}  ({L / 1e3:.1f} kb)")
        print(f"  flanks: left block ends DP {d0 + left['te']:,} -> CW {c0 + lq:,} ({left['st']}), "
              f"right block starts DP {d0 + right['ts']:,} -> CW {c0 + rq:,} ({right['st']})")
        print(f"  CW junction ~ {a.cw_chrom}:{c0 + (lo + hi) // 2:,}; CW sequence between flank ends: {cw_between:,} bp"
              f"; same strand: {left['st'] == right['st']}")
        print(f"  N runs: CW at junction {len(ns_cw)}, DP inside stretch {len(ns_dp)}"
              + ("  -> clean on both sides" if not ns_cw and not ns_dp else "  -> check: gap nearby"))
        inside = [h for h in hits if h[0] < ge and h[1] > gs]
        if inside:
            for s, e, q, pid, ev in sorted(inside):
                print(f"  ferritin hit: DP {d0 + s:,}-{d0 + e:,}  {q}  {pid:.0f}%  e={ev}")
        else:
            print("  no ferritin hit inside")
        print()
    if not found:
        print("no DP-only stretch in the size range; try a wider window or --min-gap 5000")
    print("all ferritin hits in the DP window (DP chr15 coordinates):")
    for s, e, q, pid, ev in sorted(hits):
        print(f"  {d0 + s:,}-{d0 + e:,}  {q}  {pid:.0f}%  e={ev}")

if __name__ == "__main__":
    main()
