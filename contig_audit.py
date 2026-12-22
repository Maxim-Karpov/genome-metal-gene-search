#!/usr/bin/env python3
"""Find misplaced, chimeric and duplicated contigs in a RagTag-scaffolded assembly (CW) by
comparing it with a reference assembly (DP).

RagTag joins contigs with runs of N. This script splits the CW chromosomes back into those
contigs, maps every contig to the DP genome, and reports:

  misplaced       most of the contig aligns to a DP chromosome other than the one RagTag chose
  foreign blocks  stretches of a contig (>= --min-foreign, merged within 20 kb) that align to another
                  DP chromosome. A contig is called chimeric if it has a foreign block >= --chimeric-bp,
                  or a smaller one (>= 15 kb) making up >= 25% of the contig. A foreign block is either an
                  assembly misjoin, a real rearrangement between the lineages, or a shared repeat /
                  segmental duplication - reads decide.
  duplicated      DP stretches covered by two or more CW contigs, each contributing >= --min-part bp.
                  The CW parts are aligned to each other: ~100% identity suggests the assembler doubled
                  a region; a few % divergence fits the two haplotypes of one region (or an old
                  duplication); read depth decides.

Genes (BRAKER) in flagged stretches are listed, and --explain shows, for given genes, what the
sequence around each gene aligns to in DP.

Usage
  python contig_audit.py --cw genome_softmasked.fa --dp DP_genome.fa --gff braker.gff3.gz --out cw_audit
  python contig_audit.py ... --out cw_audit --explain g3651,g16830      (reuses the alignment)

Memory: minimap2 indexes the whole DP genome (several GB): on a 12 GB machine use --threads 2.
With the same --out, the contigs and the alignment are reused (delete <out>.paf to redo).

Outputs
  <out>_contigs.tsv          every contig: placement, best DP chromosome, flags, genes
  <out>_foreign_blocks.tsv   every foreign block with scaffold and DP coordinates and the genes in it
  <out>_duplicated.tsv       DP stretches covered by >1 CW contig, with CW-vs-CW identity
  <out>_suspect_genes.tsv    genes on misplaced contigs, foreign blocks or extra copies
"""
import argparse
import gzip
import os
import re
import subprocess
import tempfile
from collections import defaultdict

import numpy as np
import pandas as pd


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_fasta(path):
    name, chunks = None, []
    with opener(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name:
        yield name, "".join(chunks)


def placed_chrom(scaffold):
    return re.sub(r"_RagTag$", "", scaffold)


# ---------------------------------------------------------------- 1. contigs
def split_contigs(cw, out_fa, min_gap, min_len):
    rows = []
    gap = re.compile(r"[Nn]{%d,}" % min_gap)
    write = not (os.path.exists(out_fa) and os.path.getsize(out_fa) > 0)
    fo = open(out_fa, "w") if write else None
    for scaf, seq in read_fasta(cw):
        starts, ends, pos = [], [], 0
        for m in gap.finditer(seq):
            starts.append(pos); ends.append(m.start()); pos = m.end()
        starts.append(pos); ends.append(len(seq))
        for s, e in zip(starts, ends):
            if e - s < min_len:
                continue
            cid = f"{scaf}:{s + 1}-{e}"
            if write:
                fo.write(f">{cid}\n")
                sub = seq[s:e]
                for i in range(0, len(sub), 80):
                    fo.write(sub[i:i + 80] + "\n")
            rows.append(dict(contig=cid, scaffold=scaf, start=s + 1, end=e, length=e - s,
                             placed_on=placed_chrom(scaf)))
    if write:
        fo.close()
    df = pd.DataFrame(rows)
    df["order"] = np.arange(len(df))
    return df


# ---------------------------------------------------------------- 2. alignment
def run_minimap2(target, query, paf, threads, preset, extra):
    cmd = ["minimap2", "-x", preset, "-t", str(threads), "--secondary=no"] + extra.split() + [target, query]
    print("  $ " + " ".join(cmd) + f" > {paf}")
    with open(paf, "w") as fo:
        subprocess.run(cmd, stdout=fo, stderr=subprocess.DEVNULL, check=True)


def read_paf(paf, min_mapq=0, min_block=0):
    rows = []
    for line in open(paf):
        p = line.rstrip("\n").split("\t")
        if len(p) < 12:
            continue
        mapq, block = int(p[11]), int(p[10])
        if mapq < min_mapq or block < min_block:
            continue
        tags = dict(t.split(":", 2)[::2] for t in p[12:])
        idy = 1 - float(tags["de"]) if "de" in tags else 1 - float(tags["dv"]) if "dv" in tags \
            else int(p[9]) / max(block, 1)
        rows.append(dict(contig=p[0], qs=int(p[2]), qe=int(p[3]), strand=p[4], dp_chrom=p[5],
                         ts=int(p[7]), te=int(p[8]), aligned=int(p[3]) - int(p[2]), identity=idy, mapq=mapq))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 3. placement and foreign blocks
def merge_intervals(iv, gap):
    out = []
    for s, e, ts, te in sorted(iv):
        if out and s - out[-1][1] <= gap:
            ps, pe, pts, pte, al = out[-1]
            out[-1] = (ps, max(pe, e), min(pts, ts), max(pte, te), al + (e - s))
        else:
            out.append((s, e, ts, te, e - s))
    return out


def contig_summary(contigs, aln, a):
    c = contigs.set_index("contig").copy()
    by = aln.groupby(["contig", "dp_chrom"]).aligned.sum().reset_index()
    tot = by.groupby("contig").aligned.sum()
    best = by.sort_values("aligned", ascending=False).drop_duplicates("contig").set_index("contig")
    c["aligned_bp"] = tot.reindex(c.index).fillna(0).astype(int)
    denom = c.aligned_bp.replace(0, np.nan)
    c["best_dp_chrom"] = best.dp_chrom.reindex(c.index)
    c["best_frac"] = (best.aligned.reindex(c.index).astype(float) / denom).round(3)
    placed = by.contig.map(c.placed_on)
    c["placed_frac"] = (by[by.dp_chrom == placed].groupby("contig").aligned.sum()
                        .reindex(c.index).fillna(0).astype(float) / denom).round(3)
    idy = aln.assign(w=aln.aligned * aln.identity).groupby("contig")
    c["identity_to_dp"] = (idy.w.sum() / idy.aligned.sum()).reindex(c.index).round(4)
    c["misplaced"] = (c.best_dp_chrom.notna() & (c.best_dp_chrom != c.placed_on)
                      & (c.best_frac >= a.misplaced_frac))

    # foreign blocks
    oth = aln[aln.dp_chrom != aln.contig.map(c.placed_on)]
    fb = []
    for (cid, chrom), d in oth.groupby(["contig", "dp_chrom"]):
        for s, e, ts, te, al in merge_intervals(list(zip(d.qs, d.qe, d.ts, d.te)), 20_000):
            if e - s >= a.min_foreign:
                r = c.loc[cid]
                dens = min(1.0, al / (e - s))
                fb.append(dict(contig=cid, scaffold=r.scaffold, scaf_start=r.start + s, scaf_end=r.start + e - 1,
                               q_start=s + 1, q_end=e, length=e - s, aligned_frac=round(dens, 3),
                               solid=dens >= a.min_block_density, dp_chrom=chrom, dp_start=ts + 1, dp_end=te,
                               contig_placed_on=r.placed_on, contig_misplaced=bool(r.misplaced)))
    fb = pd.DataFrame(fb)
    solid = fb[fb.solid] if len(fb) else fb
    if len(solid):
        big = solid.sort_values("length", ascending=False).drop_duplicates("contig").set_index("contig")
        c["largest_foreign_block"] = big.length.reindex(c.index).fillna(0).astype(int)
        c["foreign_block"] = (big.dp_chrom + " q" + big.q_start.astype(str) + "-" + big.q_end.astype(str)).reindex(c.index).fillna("")
        c["foreign_bp"] = solid.groupby("contig").length.sum().reindex(c.index).fillna(0).astype(int)
    else:
        c["largest_foreign_block"] = 0; c["foreign_block"] = ""; c["foreign_bp"] = 0
    lf = c.largest_foreign_block
    c["chimeric"] = ~c.misplaced & ((lf >= a.chimeric_bp) | ((lf >= 15_000) & (lf >= 0.25 * c.length)))
    c["unaligned"] = c.aligned_bp < 0.1 * c.length
    return c.reset_index(), fb


# ---------------------------------------------------------------- 4. DP stretches covered twice
def duplicated_stretches(aln, contigs, a):
    out = []
    for chrom, d in aln.groupby("dp_chrom"):
        ev = []
        for r in d.itertuples():
            ev.append((r.ts, 1, r.contig)); ev.append((r.te, -1, r.contig))
        ev.sort(key=lambda x: (x[0], -x[1]))
        active, segs, last = defaultdict(int), [], None
        for pos, delta, cid in ev:
            live = frozenset(k for k, v in active.items() if v > 0)
            if last is not None and pos > last and len(live) >= 2:
                segs.append((last, pos, live))
            active[cid] += delta
            last = pos
        merged = []                    # (start, end, {contig: doubly-covered bp}, dup_bp)
        for s, e, ids in segs:
            if merged and s - merged[-1][1] <= a.merge_gap and len(ids & set(merged[-1][2])) >= 2:
                ps, pe, contrib, dbp = merged[-1]
                for x in ids:
                    contrib[x] = contrib.get(x, 0) + (e - s)
                merged[-1] = (ps, max(pe, e), contrib, dbp + (e - s))
            else:
                merged.append((s, e, {x: e - s for x in ids}, e - s))
        for s, e, contrib, dbp in merged:
            keep = {k: v for k, v in contrib.items() if v >= a.min_part}
            if len(keep) >= 2 and dbp >= a.min_dup:
                out.append(dict(dp_chrom=chrom, dp_start=s + 1, dp_end=e, span=e - s, doubled_bp=dbp,
                                contigs=";".join(sorted(keep)), n_contigs=len(keep)))
    dup = pd.DataFrame(out)
    if dup.empty:
        return dup
    cinfo = contigs.set_index("contig")

    def parts(r):
        res = {}
        for x in r.contigs.split(";"):
            q = aln[(aln.contig == x) & (aln.dp_chrom == r.dp_chrom) & (aln.te >= r.dp_start) & (aln.ts <= r.dp_end)]
            res[x] = (int(q.qs.min()) + 1, int(q.qe.max()))
        return res
    dup["parts"] = dup.apply(parts, axis=1)

    def extra(r):
        ids = r.contigs.split(";")
        foreign = [x for x in ids if cinfo.at[x, "placed_on"] != r.dp_chrom]
        if foreign:
            return foreign
        ids.sort(key=lambda x: r.parts[x][1] - r.parts[x][0])           # smallest part = the extra copy
        return ids[:1]
    dup["extra"] = dup.apply(extra, axis=1)

    def neighbours(r):
        ids = r.contigs.split(";")
        if len(ids) != 2:
            return False
        x, y = cinfo.loc[ids[0]], cinfo.loc[ids[1]]
        return bool(x.scaffold == y.scaffold and abs(x.order - y.order) == 1)
    dup["adjacent_contigs"] = dup.apply(neighbours, axis=1)
    dup["extra_part"] = dup.apply(lambda r: ";".join(f"{x}|{r.parts[x][0]}-{r.parts[x][1]}" for x in r.extra), axis=1)
    return dup


def part_identity(fa, a_name, a_rng, b_name, b_rng, tmp, threads):
    pa, pb = os.path.join(tmp, "a.fa"), os.path.join(tmp, "b.fa")
    for name, (s, e), path in ((a_name, a_rng, pa), (b_name, b_rng, pb)):
        with open(path, "w") as f:
            subprocess.run(["samtools", "faidx", fa, f"{{{name}}}:{s}-{e}"], stdout=f, stderr=subprocess.DEVNULL, check=True)
    r = subprocess.run(["minimap2", "-c", "-x", "asm20", "-t", str(threads), pa, pb], capture_output=True, text=True)
    m = n = cov = 0
    for line in r.stdout.splitlines():
        p = line.split("\t")
        m += int(p[9]); n += int(p[10]); cov += int(p[3]) - int(p[2])
    shorter = min(a_rng[1] - a_rng[0], b_rng[1] - b_rng[0]) + 1
    return (round(m / n, 4) if n else np.nan), round(min(1.0, cov / shorter), 3)


# ---------------------------------------------------------------- 5. genes
def read_genes(gff):
    rows = []
    with opener(gff) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > 8 and p[2] == "gene":
                m = re.search(r"(?:gene_id|ID)=([^;]+)", p[8])
                rows.append((p[0], int(p[3]), int(p[4]), m.group(1) if m else "?"))
    return pd.DataFrame(rows, columns=["scaffold", "start", "end", "gene_id"])


def genes_in(genes, scaf, lo, hi):
    return genes[(genes.scaffold == scaf) & (genes.end >= lo) & (genes.start <= hi)]


def explain(gene_ids, genes, contigs, paf, flank):
    allaln = read_paf(paf)
    for gid in gene_ids:
        g = genes[genes.gene_id == gid]
        if g.empty:
            print(f"\n{gid}: not in the GFF"); continue
        g = g.iloc[0]
        cc = contigs[(contigs.scaffold == g.scaffold) & (contigs.start <= g.end) & (contigs.end >= g.start)]
        print(f"\n{gid}  {g.scaffold}:{g.start:,}-{g.end:,}")
        if cc.empty:
            print("   not on a contig >= --min-contig (or in a gap)"); continue
        r = cc.iloc[0]
        lo, hi = g.start - r.start - flank, g.end - r.start + flank
        print(f"   contig {r.contig} ({r.length:,} bp); gene at q{g.start - r.start + 1:,}-{g.end - r.start + 1:,}")
        d = allaln[(allaln.contig == r.contig) & (allaln.qe >= lo) & (allaln.qs <= hi)].sort_values("qs")
        if d.empty:
            print("   no alignment to DP within the window"); continue
        for x in d.itertuples():
            tag = "  <- gene" if x.qs <= g.end - r.start and x.qe >= g.start - r.start else ""
            print(f"   scaffold {r.start + x.qs:>11,}-{r.start + x.qe - 1:<11,} -> DP {x.dp_chrom}:{x.ts + 1:,}-{x.te:,} "
                  f"({x.strand}) mapq {x.mapq:>2} approx id {x.identity:.3f}{tag}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cw", required=True, help="RagTag-scaffolded assembly (names ending _RagTag)")
    ap.add_argument("--dp", required=True, help="reference assembly the scaffolds were built against")
    ap.add_argument("--gff", help="BRAKER GFF3 for the CW assembly (.gz ok)")
    ap.add_argument("--out", default="cw_audit")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--preset", default="asm20")
    ap.add_argument("--mm2-extra", default="", help="extra minimap2 options, quoted (e.g. \"-I 2G\")")
    ap.add_argument("--min-gap", type=int, default=100, help="N-run length that marks a RagTag join")
    ap.add_argument("--min-contig", type=int, default=10_000)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--min-block", type=int, default=2_000)
    ap.add_argument("--misplaced-frac", type=float, default=0.5)
    ap.add_argument("--min-foreign", type=int, default=10_000, help="smallest foreign block reported")
    ap.add_argument("--chimeric-bp", type=int, default=50_000)
    ap.add_argument("--min-block-density", type=float, default=0.6,
                    help="a foreign block counts (chimeric, suspect genes) only if this fraction of it is aligned; "
                         "sparser blocks are scattered repeat hits")
    ap.add_argument("--min-dup", type=int, default=20_000, help="DP bp covered twice for a duplicated stretch")
    ap.add_argument("--min-part", type=int, default=10_000, help="bp each contig must contribute to a duplicated stretch")
    ap.add_argument("--merge-gap", type=int, default=10_000)
    ap.add_argument("--max-pairs", type=int, default=1000)
    ap.add_argument("--explain", help="comma-separated gene IDs: show what the sequence around each aligns to in DP")
    ap.add_argument("--flank", type=int, default=50_000, help="window either side of a gene for --explain")
    a = ap.parse_args()

    fa, paf = f"{a.out}_contigs.fa", f"{a.out}.paf"
    contigs = split_contigs(a.cw, fa, a.min_gap, a.min_contig)
    if not os.path.exists(fa + ".fai"):
        subprocess.run(["samtools", "faidx", fa], check=True, stderr=subprocess.DEVNULL)
    if not (os.path.exists(paf) and os.path.getsize(paf) > 0):
        print("mapping contigs to DP")
        run_minimap2(a.dp, fa, paf, a.threads, a.preset, a.mm2_extra)
    genes = read_genes(a.gff) if a.gff else None
    if a.explain:
        if genes is None:
            raise SystemExit("--explain needs --gff")
        explain([x.strip() for x in a.explain.split(",") if x.strip()], genes, contigs, paf, a.flank)
        return

    print(f"1. {len(contigs):,} contigs >= {a.min_contig:,} bp, {contigs.length.sum() / 1e6:,.1f} Mb")
    in_paf = {l.split("\t", 1)[0] for l in open(paf)}
    print(f"2. {len(in_paf):,} of {len(contigs):,} contigs appear in {paf}")
    if len(in_paf) < 0.8 * len(contigs) or not contigs.contig.iloc[-20:].isin(in_paf).any():
        print(f"   WARNING: {paf} may be incomplete (earlier run stopped?). Delete it and rerun.")
    aln = read_paf(paf, a.min_mapq, a.min_block)
    print(f"   {len(aln):,} alignment blocks (mapq >= {a.min_mapq}, >= {a.min_block:,} bp)")

    print("3. placement and foreign blocks")
    c, fb = contig_summary(contigs, aln, a)

    print("4. DP stretches covered by more than one CW contig")
    dup = duplicated_stretches(aln, contigs, a)
    if len(dup):
        cinfo = contigs.set_index("contig")
        todo = dup.sort_values("doubled_bp", ascending=False).index[:a.max_pairs]
        print(f"   {len(dup)} stretches; aligning the CW parts of {len(todo)} of them to each other")
        ids, covs = {}, {}
        with tempfile.TemporaryDirectory() as tmp:
            for i in todo:
                r = dup.loc[i]
                x = r.extra[0]
                others = [y for y in r.contigs.split(";") if y != x]
                y = max(others, key=lambda k: r.parts[k][1] - r.parts[k][0])
                ids[i], covs[i] = part_identity(fa, x, r.parts[x], y, r.parts[y], tmp, a.threads)
        dup["cw_cw_identity"] = pd.Series(ids)
        dup["part_aligned"] = pd.Series(covs)

        def classify(r):
            nb = " [neighbouring contigs]" if r.adjacent_contigs else ""
            if pd.isna(r.cw_cw_identity) or r.part_aligned < 0.3:
                return "CW copies barely align to each other: repeats / not tested" + nb
            if r.cw_cw_identity >= 0.995:
                return "near-identical: likely assembly duplication" + nb
            if r.cw_cw_identity >= 0.90:
                return "haplotype pair or duplication: check read depth" + nb
            return "divergent (<90%): repeats or old paralogous region" + nb
        dup["interpretation"] = dup.apply(classify, axis=1)
    c["in_duplicated_stretch"] = c.contig.isin({x for l in dup.extra for x in l}) if len(dup) else False

    sus = pd.DataFrame()
    if genes is not None:
        gl = [genes_in(genes, r.scaffold, r.start, r.end).gene_id.tolist() for r in c.itertuples()]
        c["n_genes"] = [len(x) for x in gl]
        c["genes"] = [",".join(x[:30]) + (",..." if len(x) > 30 else "") for x in gl]
        if len(fb):
            fb["genes"] = [",".join(genes_in(genes, r.scaffold, r.scaf_start, r.scaf_end).gene_id)
                           for r in fb.itertuples()]
        rows = []

        def add(scaf, lo, hi, cid, reason):
            for g in genes_in(genes, scaf, lo, hi).itertuples():
                rows.append(dict(gene_id=g.gene_id, scaffold=g.scaffold, start=g.start, end=g.end,
                                 contig=cid, reason=reason))
        for r in c[c.misplaced].itertuples():
            add(r.scaffold, r.start, r.end, r.contig, f"misplaced contig (best match DP {r.best_dp_chrom})")
        for r in (fb[~fb.contig_misplaced & fb.solid].itertuples() if len(fb) else []):
            add(r.scaffold, r.scaf_start, r.scaf_end, r.contig,
                f"foreign block ({r.length:,} bp matching DP {r.dp_chrom}:{r.dp_start:,}-{r.dp_end:,})")
        cinfo = c.set_index("contig")
        for d in (dup.itertuples() if len(dup) else []):
            for x in d.extra:
                s, e = d.parts[x]
                r = cinfo.loc[x]
                add(r.scaffold, r.start + s - 1, r.start + e - 1, x,
                    f"extra copy of DP {d.dp_chrom}:{d.dp_start:,}-{d.dp_end:,} ({d.interpretation}; "
                    f"CW-CW identity {d.cw_cw_identity if hasattr(d, 'cw_cw_identity') else 'nan'})")
        sus = pd.DataFrame(rows).drop_duplicates(["gene_id", "reason"]) if rows else pd.DataFrame()

    # ---- write
    cols = [x for x in ["contig", "scaffold", "start", "end", "length", "placed_on", "best_dp_chrom", "best_frac",
                        "placed_frac", "identity_to_dp", "largest_foreign_block", "foreign_block", "foreign_bp",
                        "misplaced", "chimeric", "unaligned", "in_duplicated_stretch", "n_genes", "genes"] if x in c]
    c[cols].to_csv(f"{a.out}_contigs.tsv", sep="\t", index=False)
    if len(fb):
        fb.sort_values(["scaffold", "scaf_start"]).to_csv(f"{a.out}_foreign_blocks.tsv", sep="\t", index=False)
    if len(dup):
        dup.drop(columns=["parts", "extra"]).sort_values("doubled_bp", ascending=False).to_csv(
            f"{a.out}_duplicated.tsv", sep="\t", index=False)
    if len(sus):
        sus.to_csv(f"{a.out}_suspect_genes.tsv", sep="\t", index=False)

    mp, ch = c[c.misplaced], c[c.chimeric]
    print(f"\n{len(c):,} contigs ({c.length.sum() / 1e6:,.1f} Mb); {int(c.unaligned.sum())} barely align to DP")
    print(f"misplaced: {len(mp)} contigs, {mp.length.sum() / 1e6:.2f} Mb")
    print(f"foreign blocks >= {a.min_foreign / 1e3:.0f} kb: {len(fb)} ({fb.length.sum() / 1e6 if len(fb) else 0:.2f} Mb); "
          f"solid (>= {a.min_block_density:.0%} aligned): {int(fb.solid.sum()) if len(fb) else 0} "
          f"({fb[fb.solid].length.sum() / 1e6 if len(fb) else 0:.2f} Mb) on {fb[fb.solid].contig.nunique() if len(fb) else 0} contigs; "
          f"chimeric contigs: {len(ch)}")
    if len(ch):
        print(ch.sort_values("largest_foreign_block", ascending=False)[
            ["contig", "length", "largest_foreign_block", "foreign_block"]].head(15).to_string(index=False))
    if len(dup):
        print(f"\nDP stretches covered by >1 CW contig: {len(dup)}, {dup.doubled_bp.sum() / 1e6:.2f} Mb doubly covered")
        print(dup.interpretation.value_counts().to_string())
        print(dup.sort_values("doubled_bp", ascending=False)[["dp_chrom", "dp_start", "dp_end", "doubled_bp",
              "cw_cw_identity", "interpretation"]].head(15).to_string(index=False))
    if len(sus):
        print(f"\n{sus.gene_id.nunique():,} BRAKER genes in flagged stretches -> {a.out}_suspect_genes.tsv")
    print(f"\nwrote {a.out}_contigs.tsv" + (f", {a.out}_foreign_blocks.tsv" if len(fb) else "")
          + (f", {a.out}_duplicated.tsv" if len(dup) else "") + (f", {a.out}_suspect_genes.tsv" if len(sus) else ""))


if __name__ == "__main__":
    main()
