#!/usr/bin/env python3
"""region_check.py - for genes that one genome seems to lack, look at the DNA: is the region there with the gene
missing (a real deletion, or an insertion in the other genome), is the gene sequence there after all (the protein
search missed it), or does the assembly break at the locus (no conclusion without reads)?

Each locus is a DP gene model (folder/models.tsv, picked by chromosome and start). A window of the DP genome
(gene +/- --flank bp) is aligned with minimap2 -x asm20 to the assemblies of the genome that lacks it, CW hap1 +
CW hap2 for genes missing from CW, G primary + G purged haplotigs for genes missing from G. For each assembly:
  gene      fraction of the gene interval covered by alignments, and their identity
  flanks    where the left and right flanks align (contig, position, strand, fraction covered)
  verdict   present   - >= 50% of the gene interval aligns (the gene sequence is in this assembly)
            deleted   - both flanks align colinearly on one contig, gene interval uncovered, no N gap between
                        the flank ends: the region is contiguous and the gene is not there
            gap       - flanks on one contig but an N gap lies between them
            break     - flanks on different contigs or a flank missing: the assembly breaks at the locus
Writes region_check.tsv and prints a summary. Needs minimap2 and Biopython. Run in gene_family_search:
  python3 region_check.py                       # the default loci and paths below
  python3 region_check.py --threads 6 --flank 30000
"""
import argparse, csv, os, re, subprocess, sys, tempfile
from Bio import SeqIO

P = os.environ.get("GENOMES", os.path.expanduser("~/Projects/Genomes"))
DP_GENOME = f"{P}/DP_chromosomes/DP_genome.fa"
TARGETS = {  # genome missing the gene -> assemblies to look in
    "CW": [("CW hap1", f"{P}/chromosomes/CW_ragtag.scaffold.fasta"), ("CW hap2", "unplaced_CWalt.fa")],
    "G": [("G primary", f"{P}/G_chromosomes/G_ragtag.scaffold.fasta"), ("G haplotigs", "unplaced_Galt.fa")],
}
LOCI = [  # (label, missing from, DP folder, DP chromosome, approximate start in Mb)
    ("ferritin insertion copy", "CW", "ferritinT_DP", "OX243825.1", 14.627),
    ("GST chr5 31.47 (128 aa)", "CW", "GST_DP", "OX243815.1", 31.472),
    ("GST chr5 31.48 (216 aa)", "CW", "GST_DP", "OX243815.1", 31.478),
    ("GST chr5 31.51 (pseudogene)", "CW", "GST_DP", "OX243815.1", 31.506),
    ("GST chr5 42.99", "CW", "GST_DP", "OX243815.1", 42.986),
    ("GST chr8 2.005 (pseudogene)", "CW", "GST_DP", "OX243818.1", 2.005),
    ("GST chr8 2.008", "CW", "GST_DP", "OX243818.1", 2.008),
    ("GST chr8 2.119", "CW", "GST_DP", "OX243818.1", 2.119),
    ("GST g5619 2nd copy chr4 3.544", "CW", "GST_DP", "OX243814.1", 3.544),
    ("HSP20-like chr12 2.805", "CW", "HSPv2_DP", "OX243822.1", 2.805),
    ("AOX chr17 17.861", "CW", "AOXv2_DP", "OX243827.1", 17.861),
    ("PCS g802", "G", "pcs_DP", "OX243811.1", 25.489),
    ("PMCA chr7 27.44", "G", "pmca_DP", "OX243817.1", 27.436),
    ("HSP70 g16173", "G", "HSPv2_DP", "OX243822.1", 20.110),
    ("AOX g5713", "G", "AOXv2_DP", "OX243814.1", 6.455),
    ("CUTC g15746", "G", "cu_DP", "OX243822.1", 5.278),
]


def find_model(folder, chrom, mb):
    best = None
    with open(os.path.join(folder, "models.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["chrom"] != chrom: continue
            d = abs(int(r["start"]) - mb * 1e6)
            if best is None or d < best[0]: best = (d, int(r["start"]), int(r["end"]))
    if best is None or best[0] > 5000: sys.exit(f"no model near {chrom}:{mb} Mb in {folder}/models.tsv")
    return best[1], best[2]


def blocks(qs, qe, strand, ts, cs):
    """gap-free aligned blocks of a PAF record from its cs tag: dicts qs, qe (query, forward), ts, te (target),
    match (identical bases)"""
    out, t, q = [], ts, (qs if strand == "+" else qe)
    for op, val in re.findall(r"([:*+\-~])([0-9a-z]+)", cs):
        if op == ":" or op == "*":
            n = int(val) if op == ":" else 1
            m = n if op == ":" else 0
            q0, q1 = (q, q + n) if strand == "+" else (q - n, q)
            if out and out[-1]["te"] == t and ((strand == "+" and out[-1]["qe"] == q0) or (strand == "-" and out[-1]["qs"] == q1)):
                b = out[-1]; b["te"] += n; b["match"] += m; b["alen"] += n
                if strand == "+": b["qe"] = q1
                else: b["qs"] = q0
            else: out.append(dict(qs=q0, qe=q1, ts=t, te=t + n, match=m, alen=n))
            t += n; q = q + n if strand == "+" else q - n
        elif op == "+": q = q + len(val) if strand == "+" else q - len(val)   # bases only in the query
        elif op == "-": t += len(val)                                          # bases only in the target
    return out


def tpos(b, qpos):
    """target position aligned to query position qpos inside block b"""
    return b["ts"] + (qpos - b["qs"]) if b["strand"] == "+" else b["te"] - (qpos - b["qs"])


def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return sum(e - s for s, e in out)


def overlap(s, e, a, b):
    return max(0, min(e, b) - max(s, a))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flank", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--dp", default=DP_GENOME)
    a = ap.parse_args()

    dp = SeqIO.index(a.dp, "fasta")
    loci = []
    for label, miss, folder, chrom, mb in LOCI:
        s, e = find_model(folder, chrom, mb)
        clen = len(dp[chrom].seq)
        ws, we = max(0, s - 1 - a.flank), min(clen, e + a.flank)
        loci.append(dict(label=label, miss=miss, chrom=chrom, start=s, end=e, ws=ws, we=we,
                         gs=s - 1 - ws, ge=e - ws, wlen=we - ws, seq=str(dp[chrom].seq[ws:we])))
    rows = []
    tmp = tempfile.mkdtemp(prefix="region_check_")
    for miss, targets in TARGETS.items():
        mine = [l for l in loci if l["miss"] == miss]
        if not mine: continue
        qfa = os.path.join(tmp, f"windows_{miss}.fa")
        with open(qfa, "w") as fh:
            for i, l in enumerate(mine): fh.write(f">w{i}\n{l['seq']}\n")
        for tname, tpath in targets:
            if not os.path.exists(tpath): print(f"missing {tpath}, skipped {tname}"); continue
            print(f"minimap2 {len(mine)} windows -> {tname} ({tpath})", flush=True)
            paf = subprocess.run([a.minimap2, "-x", "asm20", "-c", "--cs", "--secondary=no", "-t", str(a.threads), tpath, qfa],
                                 capture_output=True, text=True, check=True).stdout
            tidx = SeqIO.index(tpath, "fasta")
            hits = {}
            for line in paf.splitlines():
                f = line.split("\t")
                cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
                for b in blocks(int(f[2]), int(f[3]), f[4], int(f[7]), cs):
                    b.update(t=f[5], strand=f[4])
                    hits.setdefault(f[0], []).append(b)
            for i, l in enumerate(mine):
                h = hits.get(f"w{i}", [])
                regions = {"L": (0, l["gs"]), "G": (l["gs"], l["ge"]), "R": (l["ge"], l["wlen"])}
                def best_contig(reg):
                    s, e = regions[reg]
                    by = {}
                    for x in h:
                        o = overlap(x["qs"], x["qe"], s, e)
                        if o: by.setdefault((x["t"], x["strand"]), []).append(x)
                    if not by: return None
                    (t, st), xs = max(by.items(), key=lambda kv: union([(max(x["qs"], s), min(x["qe"], e)) for x in kv[1]]))
                    cov = union([(max(x["qs"], s), min(x["qe"], e)) for x in xs]) / max(1, e - s)
                    # target position of the flank end next to the gene
                    if reg == "L": x = max(xs, key=lambda x: min(x["qe"], e)); pos = tpos(x, min(x["qe"], e))
                    else: x = min(xs, key=lambda x: max(x["qs"], s)); pos = tpos(x, max(x["qs"], s))
                    return dict(t=t, strand=st, cov=cov, pos=pos)
                gs, ge = regions["G"]
                gx = [x for x in h if overlap(x["qs"], x["qe"], gs, ge)]
                gcov = union([(max(x["qs"], gs), min(x["qe"], ge)) for x in gx]) / max(1, ge - gs)
                gid = 100 * sum(x["match"] for x in gx) / max(1, sum(x["alen"] for x in gx)) if gx else 0  # gap-free blocks
                L, R = best_contig("L"), best_contig("R")
                nrun, dist = "", ""
                if gcov >= 0.5:
                    t = max(gx, key=lambda x: overlap(x["qs"], x["qe"], gs, ge))
                    verdict = f"present ({100 * gcov:.0f}% of gene, {gid:.1f}% id) at {t['t']}:{t['ts'] / 1e6:.3f}"
                elif L and R and L["t"] == R["t"] and L["strand"] == R["strand"] and L["cov"] > 0.3 and R["cov"] > 0.3:
                    lo, hi = sorted((L["pos"], R["pos"]))
                    dist = hi - lo
                    seg = str(tidx[L["t"]].seq[lo:hi]) if hi > lo else ""
                    nrun = max((len(m) for m in re.findall(r"[Nn]+", seg)), default=0)
                    if nrun >= 10: verdict = f"gap ({nrun} N between the flanks)"
                    else: verdict = f"deleted (flanks {dist:,} bp apart on {L['t']}; gene {l['end'] - l['start'] + 1:,} bp)"
                else:
                    verdict = "break (" + ("left flank unaligned" if not L else f"L {L['t']}") + ", " + \
                              ("right flank unaligned" if not R else f"R {R['t']}") + ")"
                fl = lambda F: f"{F['t']}:{F['pos'] / 1e6:.3f}{F['strand']} {100 * F['cov']:.0f}%" if F else "-"
                rows.append(dict(locus=l["label"], dp=f"{l['chrom']}:{l['start']}-{l['end']}", assembly=tname,
                                 gene_cov=f"{100 * gcov:.0f}", gene_id=f"{gid:.1f}" if gx else "", left=fl(L), right=fl(R),
                                 flank_dist=dist, max_N=nrun, verdict=verdict))
    keys = ["locus", "dp", "assembly", "gene_cov", "gene_id", "left", "right", "flank_dist", "max_N", "verdict"]
    with open("region_check.tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows: fh.write("\t".join(str(r[k]) for k in keys) + "\n")
    print()
    for r in sorted(rows, key=lambda r: [l["label"] for l in loci].index(r["locus"])):
        print(f"{r['locus']:<32} {r['assembly']:<12} {r['verdict']}\n{'':<45}left {r['left']}  right {r['right']}")


if __name__ == "__main__":
    main()
