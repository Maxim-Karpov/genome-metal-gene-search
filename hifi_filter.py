#!/usr/bin/env python3
"""
hifi_filter.py - keep HiFi-quality reads (predicted accuracy >= Q20) and drop reads that still carry a SMRTbell adapter.

Input: PacBio BAM (uses the rq tag; from base qualities if rq is missing) or FASTQ(.gz); several files are pooled
(e.g. one per SMRT cell). FASTA has no qualities, so it can only be reported on, not filtered.
Read quality = -10 log10(mean per-base error), the way PacBio defines read accuracy (not the mean of the Phred
scores, which overstates it). Reads with an exact SMRTbell adapter (either strand; the two sequences
HiFiAdapterFilt searches for) are removed unless --keep-adapters.

Prints a before/after table (reads, Gb, N50, mean/median length, quality bins, adapter reads) and writes
<out>.stats.tsv. With --report-only nothing is written except the stats (use it on the CW reads for the
paper's read table).

  python3 hifi_filter.py G_reads.bam --out G.hifi.fastq.gz --threads 16
  python3 hifi_filter.py CW_reads.fastq.gz --out CW --report-only
"""
import argparse, gzip, os, shutil, subprocess, sys
import numpy as np

ADAPTERS = [b"ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT",
            b"ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT"]
ERR = 10.0 ** (-np.arange(256) / 10.0)          # Phred -> error probability


def q_from_qual(qual_bytes):
    q = np.frombuffer(qual_bytes, dtype=np.uint8) - 33
    e = ERR[q].mean()
    return 60.0 if e <= 1e-6 else -10 * np.log10(e)


def q_from_rq(rq):
    return 60.0 if rq >= 0.999999 else -10 * np.log10(1 - rq)


def opener(path, threads):
    if path.endswith(".gz"):
        if shutil.which("pigz"):
            p = subprocess.Popen(["pigz", "-dc", "-p", str(min(threads, 4)), path], stdout=subprocess.PIPE, bufsize=1 << 20)
            return p.stdout
        return gzip.open(path, "rb")
    return open(path, "rb", buffering=1 << 20)


def read_fastq(path, threads):
    fh = opener(path, threads)
    while True:
        h = fh.readline()
        if not h: break
        s = fh.readline().rstrip(); fh.readline(); q = fh.readline().rstrip()
        yield h[1:].rstrip(), s, q, None


def read_bam(path, threads):
    import pysam
    with pysam.AlignmentFile(path, "rb", check_sq=False, threads=threads) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary: continue
            rq = r.get_tag("rq") if r.has_tag("rq") else None
            qq = r.query_qualities
            qual = (np.asarray(qq, dtype=np.uint8) + 33).tobytes() if qq is not None and len(qq) else None
            yield r.query_name.encode(), r.query_sequence.encode(), qual, rq


def n50(lengths):
    if len(lengths) == 0: return 0
    s = np.sort(lengths)[::-1]; c = np.cumsum(s)
    return int(s[np.searchsorted(c, c[-1] / 2)])


def summary(lab, L, Q, nad):
    L = np.asarray(L, dtype=np.int64); Q = np.asarray(Q, dtype=float)
    bins = [(-1e9, 0), (0, 10), (10, 15), (15, 20), (20, 30), (30, 40), (40, 1e9)]
    qb = {("rq<0 (no CCS)" if a < 0 else f"Q{a:g}-{b:g}" if b < 1e9 else f"Q>={a:g}"): int(((Q >= a) & (Q < b)).sum())
          for a, b in bins}
    return dict(set=lab, reads=len(L), Gb=round(L.sum() / 1e9, 3), N50=n50(L), mean_len=int(L.mean()) if len(L) else 0,
                median_len=int(np.median(L)) if len(L) else 0, median_Q=round(float(np.median(Q)), 1) if len(Q) else 0,
                adapter_reads=nad, **qb)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--out", required=True, help="output FASTQ.gz (or a prefix with --report-only)")
    ap.add_argument("--min-q", type=float, default=20.0)
    ap.add_argument("--min-len", type=int, default=0)
    ap.add_argument("--keep-adapters", action="store_true")
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    out = None
    if not a.report_only:
        if shutil.which("pigz"):
            zp = subprocess.Popen(["pigz", "-p", str(a.threads), "-c"], stdin=subprocess.PIPE,
                                  stdout=open(a.out, "wb"), bufsize=1 << 20)
            out = zp.stdin
        else:
            out = gzip.open(a.out, "wb", compresslevel=3)

    Lall, Qall, Lk, Qk = [], [], [], []
    nad_all = nad_kept = n_noq = 0
    for path in a.inputs:
        if path.endswith((".fa", ".fasta", ".fa.gz", ".fasta.gz")):
            sys.exit(f"{path}: FASTA has no qualities; use the BAM or FASTQ")
        reader = read_bam if path.endswith(".bam") else read_fastq
        print(f"reading {path}", flush=True)
        for i, (name, seq, qual, rq) in enumerate(reader(path, a.threads)):
            if rq is not None: q = q_from_rq(rq)
            elif qual: q = q_from_qual(qual)
            else: q = float("nan"); n_noq += 1
            ad = any(x in seq for x in ADAPTERS)
            Lall.append(len(seq)); Qall.append(q); nad_all += ad
            keep = (q >= a.min_q) and len(seq) >= a.min_len and (a.keep_adapters or not ad)
            if keep:
                Lk.append(len(seq)); Qk.append(q); nad_kept += ad
                if out is not None:
                    out.write(b"@" + name + b"\n" + seq + b"\n+\n" + (qual if qual else b"~" * len(seq)) + b"\n")
            if (i + 1) % 200000 == 0: print(f"   {i + 1:,} reads", flush=True)
    if out is not None:
        out.close()
        if shutil.which("pigz"): zp.wait()

    rows = [summary("input", Lall, Qall, nad_all)]
    if not a.report_only: rows.append(summary(f"kept (Q>={a.min_q:g}" + ("" if a.keep_adapters else ", no adapter") + ")", Lk, Qk, nad_kept))
    keys = list(rows[0])
    print()
    for k in keys: print(f"{k:<14}" + "".join(f"{str(r[k]):>28}" for r in rows))
    if n_noq: print(f"\nWARNING: {n_noq:,} reads had neither rq nor qualities (kept only if --min-q 0)")
    if not a.report_only:
        r0, r1 = rows
        print(f"\nremoved {r0['reads'] - r1['reads']:,} reads ({r0['Gb'] - r1['Gb']:.3f} Gb); output {a.out}")
    stem = a.out[:-len(".fastq.gz")] if a.out.endswith(".fastq.gz") else a.out
    with open(stem + ".stats.tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows: fh.write("\t".join(str(r[k]) for k in keys) + "\n")
    print(f"stats: {stem}.stats.tsv")


if __name__ == "__main__":
    main()
