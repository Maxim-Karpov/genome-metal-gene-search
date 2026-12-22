#!/usr/bin/env python3
"""clip_check.py - what do the reads that stop at a junction carry? Collects the soft-clipped ends (>= --minclip) of
CW reads whose alignment stops within --win bp of a position on CW hap1, and aligns them (minimap2 -x asm20) to a
region of another assembly, e.g. the DP insertion with the ferritin gene. Clipped ends that align to the insertion
show that one CW haplotype carries it; ends that align elsewhere or nowhere carry some other sequence.

  python3 clip_check.py --bam CW_on_CWh1.bam --contig OX243825.1_RagTag --pos 15609500 \
      --target DP_genome.fa --region OX243825.1:14617000-14659000 --gene 14627424-14631576
Needs pysam and minimap2.
"""
import argparse, os, subprocess, tempfile
import pysam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--pos", type=int, required=True)
    ap.add_argument("--win", type=int, default=600)
    ap.add_argument("--minclip", type=int, default=500)
    ap.add_argument("--target", required=True, help="FASTA holding the region to compare with")
    ap.add_argument("--region", required=True, help="contig:start-end in --target")
    ap.add_argument("--gene", help="start-end of a gene inside --region (same coordinates as --target)")
    ap.add_argument("--minimap2", default="minimap2")
    a = ap.parse_args()

    bam = pysam.AlignmentFile(a.bam)
    clips, n_reads = [], 0
    for r in bam.fetch(a.contig, max(0, a.pos - a.win - 1), a.pos + a.win):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_sequence is None: continue
        n_reads += 1
        ct, q = r.cigartuples, r.query_sequence
        if ct[0][0] == 4 and ct[0][1] >= a.minclip and abs(r.reference_start - a.pos) <= a.win:
            clips.append((f"{r.query_name}_left", q[:ct[0][1]]))
        if ct[-1][0] == 4 and ct[-1][1] >= a.minclip and abs(r.reference_end - a.pos) <= a.win:
            clips.append((f"{r.query_name}_right", q[len(q) - ct[-1][1]:]))
    # split reads: supplementary pieces that stop here carry the rest of the read only in the primary record, so
    # the whole read (from its primary alignment, found through the SA tag) is compared instead
    supp = {}
    for r in bam.fetch(a.contig, max(0, a.pos - a.win - 1), a.pos + a.win):
        if r.is_unmapped or r.is_secondary or not r.is_supplementary: continue
        ct = r.cigartuples
        lc = ct[0][1] if ct[0][0] in (4, 5) else 0
        rc = ct[-1][1] if ct[-1][0] in (4, 5) else 0
        if (lc >= a.minclip and abs(r.reference_start - a.pos) <= a.win) or (rc >= a.minclip and abs(r.reference_end - a.pos) <= a.win):
            supp[r.query_name] = r.get_tag("SA") if r.has_tag("SA") else ""
    for name, sa in supp.items():
        seq = None
        for entry in filter(None, sa.split(";")):
            rname, pos = entry.split(",")[:2]
            for r in bam.fetch(rname, int(pos) - 1, int(pos)):
                if r.query_name == name and not r.is_supplementary and not r.is_secondary and r.query_sequence:
                    seq = r.query_sequence; break
            if seq: break
        if seq: clips.append((f"{name}_wholeread", seq))
    print(f"{n_reads} reads overlap {a.contig}:{a.pos:,} +/- {a.win}; {len(clips) - len(supp)} clipped ends >= {a.minclip} bp "
          f"stop there; {len(supp)} split reads have a piece ending there (whole reads compared)")
    if not clips: return
    tmp = tempfile.mkdtemp(prefix="clip_check_")
    cfa, rfa = os.path.join(tmp, "clips.fa"), os.path.join(tmp, "region.fa")
    with open(cfa, "w") as fh:
        for n, s in clips: fh.write(f">{n}\n{s}\n")
    c, rng = a.region.rsplit(":", 1)
    rs, re_ = (int(x.replace(",", "")) for x in rng.split("-"))
    with open(rfa, "w") as fh: fh.write(f">region\n{pysam.FastaFile(a.target).fetch(c, rs - 1, re_)}\n")
    paf = subprocess.run([a.minimap2, "-c", "-x", "asm20", "--secondary=no", rfa, cfa],
                         capture_output=True, text=True, check=True).stdout
    best = {}
    for l in paf.splitlines():
        f = l.split("\t")
        q, qlen, qs, qe, ts, te, match, alen = f[0], int(f[1]), int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[9]), int(f[10])
        if q not in best or alen > best[q][-1]: best[q] = (qlen, qe - qs, rs + ts, rs + te - 1, 100 * match / alen, alen)
    gs, ge = (int(x.replace(",", "")) for x in a.gene.split("-")) if a.gene else (None, None)
    hit_gene = 0
    for n, s in clips:
        if n in best:
            qlen, cov, ts, te, idt, _ = best[n]
            g = gs is not None and ts <= ge and te >= gs
            hit_gene += g
            print(f"  {n:<45} {qlen:>6} bp clip: {cov:>6} bp align to {c}:{ts:,}-{te:,} at {idt:.1f}%"
                  + ("  [covers the gene]" if g else ""))
        else:
            print(f"  {n:<45} {len(s):>6} bp clip: no alignment to the region")
    print(f"{len(best)} of {len(clips)} clipped ends align to {a.region}" + (f"; {hit_gene} reach the gene" if a.gene else ""))


if __name__ == "__main__":
    main()
