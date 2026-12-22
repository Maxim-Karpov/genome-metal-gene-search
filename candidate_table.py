#!/usr/bin/env python3
"""Candidate gene table for every CW chromosome, from a CW-vs-DP alignment.

The same table the dot-plot notebook's candidate cell makes, but stand-alone and for as many
chromosomes as the alignment covers. For each CW (query) gene it finds the places in DP (ref)
where its CODING sequence aligns, and reports:

  ref_copies          copies on the matching DP chromosome (>= --min-cover of the CDS aligned)
  syntenic_copies     of those, copies on the syntenic diagonal of the dot plot
  query_copies        1 + other CW genes on the same chromosome whose CDS hits the same DP copy
  copy_difference     |ref_copies - query_copies| (only for genes found in both)
  syntenic_identity   alignment identity at the syntenic copy
  other_chrom_copies  copies on OTHER DP chromosomes (only if the alignment includes them)
  protein features    length, Cys/His fraction, MT-like, soft-masked share of the CDS (needs --genome)
  categories          not_found_in_ref, no_syntenic_copy, cnv, multi_copy, divergent, mt_like,
                      tandem_family, te_like
  score / rank        weighted percentile ranks of the signals above (within each chromosome)

Input alignments: minimap2 PAF (with or without -c) or nucmer show-coords files; one file for the
whole genome, or one per chromosome pair - give as many as you like. Each CW chromosome is paired
with the DP chromosome it aligns to most.

Usage
  python candidate_table.py --aln chr*.paf --gff braker.gff3.gz --genome genome_softmasked.fa --out cand/
  python candidate_table.py --aln CW_vs_DP.paf --gff braker.gff3.gz --genome genome_softmasked.fa \\
      --chroms OX243812.1_RagTag OX243816.1_RagTag --out cand/

Writes per chromosome: <chrom>_candidates.csv, <chrom>_candidates.bed (genes on CW),
<chrom>_candidates_copies_on_ref.bed (copies on DP); and all_candidates.csv (all chromosomes).
"""
import argparse
import gzip
import itertools
import os
import re

import numpy as np
import pandas as pd

# ---- settings (same defaults as the notebook cell) -------------------------------------
DIAG_BIN = 500_000                 # bp: bin size used to trace the syntenic diagonal
SYNTENY_TOL = 250_000              # bp on the ref axis: copies this close to the diagonal are "syntenic"
LOCUS_GAP = 50_000                 # bp: a gene's hits closer than this on the ref are one copy
MT_MAX_LEN, MT_MIN_CYS = 150, 0.15 # "MT-like": protein <= 150 aa with >= 15% cysteine
TE_MASKED = 0.5                    # "TE-like": >= 50% of the CDS soft-masked (lowercase) in the genome
TE_PENALTY = 0.5                   # TE-like genes have their score multiplied by this
WEIGHTS = {"cnv": 1.0, "copies": 1.0, "divergence": 1.0, "not_found": 0.5, "cys_rich": 1.0}

_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODONS = {x + y + z: _AMINO[i] for i, (x, y, z) in enumerate(itertools.product("TCAG", repeat=3))}
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ---- loading ----------------------------------------------------------------------------
def load_paf(path):
    cols = ["chrom_query", "qlen", "qstart", "qend", "strand",
            "chrom_ref", "rlen", "rstart", "rend", "matches", "block_len", "mapq"]
    rows, ident = [], []
    with opener(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                continue
            rows.append(parts[:12])
            tags = dict(t.split(":", 2)[::2] for t in parts[12:])
            if "de" in tags:        # -c run: gap-compressed per-base divergence
                ident.append(100 * (1 - float(tags["de"])))
            elif "dv" in tags:      # no -c: divergence estimated from the minimizer chain
                ident.append(100 * (1 - float(tags["dv"])))
            else:
                ident.append(100 * int(parts[9]) / max(int(parts[10]), 1))
    p = pd.DataFrame(rows, columns=cols)
    num = ["qlen", "qstart", "qend", "rlen", "rstart", "rend", "matches", "block_len", "mapq"]
    p[num] = p[num].apply(pd.to_numeric)
    fwd = (p["strand"] == "+").to_numpy()
    return pd.DataFrame({
        "x0": p.rstart + 1, "x1": p.rend,
        "y0": np.where(fwd, p.qstart + 1, p.qend), "y1": np.where(fwd, p.qend, p.qstart + 1),
        "len_ref": p.rend - p.rstart, "len_query": p.qend - p.qstart,
        "pct_idy": ident, "chrom_ref": p.chrom_ref, "chrom_query": p.chrom_query})


def load_coords(path):
    with opener(path) as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if l.strip() and set(l.strip()) == {"="}) + 1
    rows = [l.replace("|", " ").split() for l in lines[start:] if l.strip()]
    cols = ["x0", "x1", "y0", "y1", "len_ref", "len_query", "pct_idy", "cov_ref", "cov_query",
            "chrom_ref", "chrom_query"]
    df = pd.DataFrame([r[:11] for r in rows], columns=cols)
    num = cols[:9]
    df[num] = df[num].apply(pd.to_numeric)
    return df[["x0", "x1", "y0", "y1", "len_ref", "len_query", "pct_idy", "chrom_ref", "chrom_query"]]


def load_alignments(paths, min_len):
    parts = []
    for p in paths:
        with opener(p) as f:
            first = f.readline()
        df = load_paf(p) if first.count("\t") >= 11 else load_coords(p)
        print(f"  {p}: {len(df):,} alignments")
        parts.append(df)
    a = pd.concat(parts, ignore_index=True).drop_duplicates()
    if min_len:
        a = a[a[["len_ref", "len_query"]].max(axis=1) >= min_len]
    return a.reset_index(drop=True)


def load_gff(path):
    gff = pd.read_csv(path, sep="\t", comment="#", header=None, compression="infer",
                      names=["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"],
                      dtype={"seqid": str, "type": str},
                      usecols=["seqid", "type", "start", "end", "strand", "attributes"])
    gff = gff[gff.type.isin(["gene", "CDS"])].copy()
    gff["gene_id"] = gff.attributes.str.extract(r"gene_id=([^;]+)")[0]
    miss = gff.gene_id.isna() & (gff.type == "gene")
    gff.loc[miss, "gene_id"] = gff.loc[miss, "attributes"].str.extract(r"ID=([^;]+)")[0]
    gff["transcript_id"] = gff.attributes.str.extract(r"transcript_id=([^;]+)")[0]
    return gff.drop(columns="attributes")


def read_chroms(path, names):
    seqs, cur = {}, None
    with opener(path) as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                cur = cur if cur in names else None
                if cur:
                    seqs[cur] = []
            elif cur:
                seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


# ---- helpers ----------------------------------------------------------------------------
def union_bp(starts, ends):
    if len(starts) == 0:
        return 0.0
    order = np.argsort(starts)
    s, e = np.asarray(starts)[order], np.asarray(ends)[order]
    total, cs, ce = 0.0, s[0], e[0]
    for a, b in zip(s[1:], e[1:]):
        if a > ce:
            total += ce - cs
            cs, ce = a, b
        else:
            ce = max(ce, b)
    return total + (ce - cs)


def map_genes(genes, align, chunk=20_000):
    """Project each gene (query coordinates) onto every alignment it overlaps -> ref coordinates."""
    fmin, fmax = genes.start.to_numpy(), genes.end.to_numpy()
    ids = genes.gene_id.to_numpy()
    out = []
    for c0 in range(0, len(align), chunk):
        ch = align.iloc[c0:c0 + chunk]
        a0, a1, b0, b1 = (ch[c].to_numpy() for c in ("y0", "y1", "x0", "x1"))
        amin, amax = np.minimum(a0, a1), np.maximum(a0, a1)
        os_ = np.maximum(fmin[:, None], amin[None, :])
        oe = np.minimum(fmax[:, None], amax[None, :])
        fi, si = np.where(oe - os_ > 0)
        if len(fi) == 0:
            continue
        s, e = os_[fi, si], oe[fi, si]
        with np.errstate(divide="ignore", invalid="ignore"):
            ts = np.where(a1[si] != a0[si], (s - a0[si]) / (a1[si] - a0[si]), 0.0)
            te = np.where(a1[si] != a0[si], (e - a0[si]) / (a1[si] - a0[si]), 0.0)
        out.append(pd.DataFrame({"x0": b0[si] + ts * (b1[si] - b0[si]), "x1": b0[si] + te * (b1[si] - b0[si]),
                                 "y0": s, "y1": e, "gene_id": ids[fi], "align_idx": ch.index.to_numpy()[si]}))
    if not out:
        return pd.DataFrame(columns=["x0", "x1", "y0", "y1", "gene_id", "align_idx"])
    return pd.concat(out, ignore_index=True)


def translate(dna):
    out = []
    for i in range(0, len(dna) - len(dna) % 3, 3):
        aa = _CODONS.get(dna[i:i + 3].upper(), "X")
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def trace_diagonal(a):
    a = a.assign(x_mid=(a.x0 + a.x1) / 2, y_mid=(a.y0 + a.y1) / 2, w=a[["len_ref", "len_query"]].max(axis=1))
    a["yb"], a["xb"] = (a.y_mid // DIAG_BIN).astype(int), (a.x_mid // DIAG_BIN).astype(int)
    dens = a.groupby(["yb", "xb"]).w.sum().reset_index()
    win = a.merge(dens.loc[dens.groupby("yb").w.idxmax(), ["yb", "xb"]], on=["yb", "xb"])
    rows = [(g.y_mid.mean(), np.average(g.x_mid, weights=g.w)) for _, g in win.groupby("yb")]
    diag = pd.DataFrame(rows, columns=["y", "x"]).sort_values("y").reset_index(drop=True)
    x_med = diag.x.rolling(9, center=True, min_periods=1).median()
    diag = diag[(diag.x - x_med).abs() <= 2 * DIAG_BIN].copy()        # drop bins won by a repeat cluster
    diag["x"] = diag.x.rolling(5, center=True, min_periods=1).median()
    near = (a.x_mid - np.interp(a.y_mid, diag.y, diag.x)).abs() <= SYNTENY_TOL
    return diag, a.w[near].sum() / max(a.w.sum(), 1)


# ---- one chromosome ---------------------------------------------------------------------
def candidates_for(q_chrom, r_chrom, align_all, gff, chrom_seq, min_cover):
    a_pair = align_all[(align_all.chrom_query == q_chrom) & (align_all.chrom_ref == r_chrom)]
    a_q = align_all[align_all.chrom_query == q_chrom]                       # incl. other DP chromosomes
    genes = gff[(gff.type == "gene") & (gff.seqid == q_chrom)][["gene_id", "start", "end", "strand"]]
    genes = genes.drop_duplicates("gene_id").reset_index(drop=True)
    cds = gff[(gff.type == "CDS") & (gff.seqid == q_chrom)].copy()
    first_tx = cds.groupby("gene_id").transcript_id.min()
    cds = cds[cds.transcript_id == cds.gene_id.map(first_tx)]
    cds = cds.sort_values(["gene_id", "start"])[["gene_id", "start", "end", "strand"]]
    cds_bp = (cds.end - cds.start + 1).groupby(cds.gene_id).sum()

    diag, on_diag = trace_diagonal(a_pair)
    print(f"  {q_chrom} -> {r_chrom}: {len(genes):,} genes, {len(a_pair):,} alignments "
          f"(+{len(a_q) - len(a_pair):,} to other DP chromosomes); diagonal through {len(diag)} bins, "
          f"{on_diag:.0%} of aligned bp on it")

    hits = map_genes(genes, a_q)
    hits = hits.join(a_q[["pct_idy", "chrom_ref"]], on="align_idx").reset_index(drop=True)
    hits["lo"], hits["hi"] = np.minimum(hits.y0, hits.y1), np.maximum(hits.y0, hits.y1)
    hits["x_mid"] = (hits.x0 + hits.x1) / 2
    paired = (hits.chrom_ref == r_chrom).to_numpy()
    hits["syntenic"] = paired & ((hits.x_mid - np.interp((hits.lo + hits.hi) / 2, diag.y, diag.x)).abs()
                                 <= SYNTENY_TOL).to_numpy() if len(diag) else False
    hits = hits.sort_values(["gene_id", "chrom_ref", "x_mid"]).reset_index(drop=True)
    new_locus = ((hits.gene_id != hits.gene_id.shift()) | (hits.chrom_ref != hits.chrom_ref.shift())
                 | (hits.x_mid.diff() > LOCUS_GAP))
    hits["locus"] = new_locus.cumsum()
    hits["hit_id"] = np.arange(len(hits))

    # coding part of each hit, and where it lands on the ref
    cov = hits[["hit_id", "gene_id", "locus", "lo", "hi", "pct_idy"]].merge(cds[["gene_id", "start", "end"]], on="gene_id")
    cov["c_lo"], cov["c_hi"] = np.maximum(cov.lo, cov.start - 1), np.minimum(cov.hi, cov.end)
    cov = cov[cov.c_hi > cov.c_lo].copy()
    cov["c_bp"] = cov.c_hi - cov.c_lo
    h = hits.set_index("hit_id").loc[cov.hit_id]
    dy = (h.y1 - h.y0).to_numpy()
    slope = np.where(dy != 0, (h.x1 - h.x0).to_numpy() / np.where(dy != 0, dy, 1), 0.0)
    xa = h.x0.to_numpy() + (cov.c_lo.to_numpy() - h.y0.to_numpy()) * slope
    xb = h.x0.to_numpy() + (cov.c_hi.to_numpy() - h.y0.to_numpy()) * slope
    cov["cx_lo"], cov["cx_hi"] = np.minimum(xa, xb), np.maximum(xa, xb)

    loci = hits.groupby("locus").agg(gene_id=("gene_id", "first"), chrom_ref=("chrom_ref", "first"),
                                     syntenic=("syntenic", "any"))
    g = cov.groupby("locus")
    loci["ref_lo"], loci["ref_hi"] = g.cx_lo.min(), g.cx_hi.max()
    loci["coding_cover"] = pd.Series({k: union_bp(d.c_lo.to_numpy(), d.c_hi.to_numpy()) for k, d in g})
    loci["coding_cover"] = (loci.coding_cover.fillna(0) / loci.gene_id.map(cds_bp)).clip(upper=1)
    loci["identity"] = pd.Series({k: np.average(d.pct_idy, weights=d.c_bp) for k, d in g})
    all_copies = loci[loci.coding_cover >= min_cover]
    copies = all_copies[all_copies.chrom_ref == r_chrom].copy()
    other = all_copies[all_copies.chrom_ref != r_chrom]

    # other CW genes on this chromosome that align to the same DP copy
    gpos = genes.set_index("gene_id")[["start", "end"]]
    c = copies.reset_index().sort_values("ref_lo").reset_index(drop=True)
    shares = {gg: set() for gg in c.gene_id}
    lo_a, hi_a, gid = c.ref_lo.to_numpy(), c.ref_hi.to_numpy(), c.gene_id.to_numpy()
    for i in range(len(c)):
        j = i + 1
        while j < len(c) and lo_a[j] < hi_a[i]:
            g1, g2 = gid[i], gid[j]
            shared = min(hi_a[i], hi_a[j]) - lo_a[j]
            shorter = min(hi_a[i] - lo_a[i], hi_a[j] - lo_a[j])
            nested = gpos.at[g1, "start"] <= gpos.at[g2, "end"] and gpos.at[g2, "start"] <= gpos.at[g1, "end"]
            if g1 != g2 and shorter > 0 and shared >= 0.5 * shorter and not nested:
                shares[g1].add(g2); shares[g2].add(g1)
            j += 1

    cand = genes.copy()
    cand.insert(1, "chrom", q_chrom)
    cand["ref_chrom"] = r_chrom
    cand["gene_len"] = cand.end - cand.start + 1
    cand["cds_bp"] = cand.gene_id.map(cds_bp)
    cand["ref_copies"] = cand.gene_id.map(copies.groupby("gene_id").size()).fillna(0).astype(int)
    cand["syntenic_copies"] = cand.gene_id.map(copies[copies.syntenic].groupby("gene_id").size()).fillna(0).astype(int)
    cand["query_copies"] = 1 + cand.gene_id.map(lambda x: len(shares.get(x, ())))
    cand["copy_difference"] = np.where(cand.ref_copies > 0, (cand.ref_copies - cand.query_copies).abs(), 0)
    best_syn = copies[copies.syntenic].sort_values("coding_cover").groupby("gene_id").last()
    cand["syntenic_identity"] = cand.gene_id.map(best_syn.identity)
    cand["syntenic_coding_cover"] = cand.gene_id.map(best_syn.coding_cover)
    cand["best_other_copy_identity"] = cand.gene_id.map(copies[~copies.syntenic].groupby("gene_id").identity.max())
    cand["coding_aligned_anywhere"] = cand.gene_id.map(loci.groupby("gene_id").coding_cover.max()).fillna(0)
    cand["other_chrom_copies"] = cand.gene_id.map(other.groupby("gene_id").size()).fillna(0).astype(int)
    cand["other_chrom_positions"] = cand.gene_id.map(
        other.assign(p=other.chrom_ref + ":" + ((other.ref_lo + other.ref_hi) / 2).round(-3).map("{:,.0f}".format))
             .groupby("gene_id").p.agg(lambda s: ";".join(s[:10]))).fillna("")
    cand["same_ref_copy_as"] = cand.gene_id.map(lambda x: ";".join(sorted(shares.get(x, ()))[:10]))
    cand["ref_copy_positions"] = cand.gene_id.map(
        copies.assign(p=((copies.ref_lo + copies.ref_hi) / 2).round(-3).map("{:,.0f}".format))
              .groupby("gene_id").p.agg(";".join))

    if chrom_seq is not None:
        proteins, masked = {}, {}
        for gg, b in cds.groupby("gene_id", sort=False):
            dna = "".join(chrom_seq[int(s) - 1:int(e)] for s, e in zip(b.start, b.end))
            masked[gg] = sum(ch.islower() for ch in dna) / max(len(dna), 1)
            proteins[gg] = translate(dna.translate(_COMP)[::-1] if b.strand.iloc[0] == "-" else dna)
        cand["cds_masked_fraction"] = cand.gene_id.map(masked)
        cand["protein"] = cand.gene_id.map(proteins)
        cand["protein_len"] = cand.protein.str.len()
        cand["cys_fraction"] = cand.protein.str.count("C") / cand.protein_len
        cand["his_fraction"] = cand.protein.str.count("H") / cand.protein_len
        cand["mt_like"] = (cand.protein_len <= MT_MAX_LEN) & (cand.cys_fraction >= MT_MIN_CYS)
    else:
        for col in ["protein", "protein_len", "cys_fraction", "his_fraction", "cds_masked_fraction"]:
            cand[col] = np.nan
        cand["mt_like"] = False
    cand["n_exons"] = cand.gene_id.map(cds.groupby("gene_id").size())

    family_of, n = {}, 0
    for gg in shares:
        if gg in family_of or not shares[gg]:
            continue
        n += 1
        stack, comp = [gg], set()
        while stack:
            x = stack.pop()
            if x not in comp:
                comp.add(x)
                stack.extend(shares[x] - comp)
        for x in comp:
            family_of[x] = n
    cand["family_id"] = cand.gene_id.map(family_of)
    fam_size = cand.groupby("family_id").gene_id.transform("size")
    fam_span = cand.groupby("family_id").end.transform("max") - cand.groupby("family_id").start.transform("min")
    cand["family_size"] = fam_size.where(cand.family_id.notna(), 1).astype(int)
    cand["family_span_kb"] = (fam_span / 1e3).round(1)
    tandem = cand.family_span_kb < 500

    flags = pd.DataFrame({
        "not_found_in_ref": cand.ref_copies == 0,
        "no_syntenic_copy": (cand.ref_copies > 0) & (cand.syntenic_copies == 0),
        "cnv": cand.copy_difference > 0,
        "multi_copy": cand[["ref_copies", "query_copies"]].max(axis=1) >= 2,
        "divergent": cand.syntenic_identity < cand.syntenic_identity.quantile(0.05),
        "mt_like": cand.mt_like.fillna(False).astype(bool),
        "tandem_family": tandem.fillna(False).astype(bool),
        "te_like": cand.cds_masked_fraction.fillna(0) >= TE_MASKED,
    })
    cand["categories"] = flags.apply(lambda r: ";".join(flags.columns[r.to_numpy()]), axis=1)
    divergence = 100 - cand.syntenic_identity
    signals = pd.DataFrame({
        "cnv": cand.copy_difference,
        "copies": cand[["ref_copies", "query_copies"]].max(axis=1),
        "divergence": divergence.fillna(divergence.max()),
        "not_found": (cand.ref_copies == 0).astype(int),
        "cys_rich": cand.cys_fraction.fillna(0),
    }).rank(pct=True)
    cand["score"] = sum(signals[k] * w for k, w in WEIGHTS.items()) / sum(WEIGHTS.values())
    cand.loc[flags.te_like.to_numpy(), "score"] *= TE_PENALTY
    cand = cand.sort_values("score", ascending=False).reset_index(drop=True)
    cand.insert(0, "rank", np.arange(1, len(cand) + 1))
    return cand, copies, flags.sum()


COLS = ["rank", "gene_id", "chrom", "score", "categories", "start", "end", "strand", "gene_len", "cds_bp",
        "ref_chrom", "ref_copies", "syntenic_copies", "query_copies", "copy_difference",
        "syntenic_identity", "syntenic_coding_cover", "best_other_copy_identity", "coding_aligned_anywhere",
        "other_chrom_copies", "n_exons", "protein_len", "cys_fraction", "his_fraction", "mt_like",
        "cds_masked_fraction", "family_id", "family_size", "family_span_kb",
        "same_ref_copy_as", "ref_copy_positions", "other_chrom_positions", "protein"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aln", nargs="+", required=True, help="PAF and/or nucmer show-coords file(s), CW = query")
    ap.add_argument("--gff", required=True, help="CW BRAKER GFF3 (.gz ok)")
    ap.add_argument("--genome", help="CW genome FASTA (soft-masked) for protein and TE features; optional")
    ap.add_argument("--chroms", nargs="*", help="only these CW chromosomes (default: all in the alignment)")
    ap.add_argument("--min-cover", type=float, default=0.3,
                    help="a copy must align over at least this fraction of the gene's CDS (default 0.3)")
    ap.add_argument("--min-aln-len", type=int, default=0,
                    help="drop alignments shorter than this (bp); 0 keeps all, as the notebook cell did")
    ap.add_argument("--out", default="candidates", help="output folder")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    print("loading alignments")
    align = load_alignments(a.aln, a.min_aln_len)
    gff = load_gff(a.gff)
    bp = (align.assign(w=align[["len_ref", "len_query"]].max(axis=1))
               .groupby(["chrom_query", "chrom_ref"]).w.sum().reset_index())
    pairs = bp.loc[bp.groupby("chrom_query").w.idxmax()].set_index("chrom_query").chrom_ref
    pairs = pairs[pairs.index.isin(gff.seqid.unique())]
    if a.chroms:
        missing = set(a.chroms) - set(pairs.index)
        if missing:
            print(f"  not in the alignment (or no genes): {', '.join(sorted(missing))}")
        pairs = pairs[pairs.index.isin(a.chroms)]
    if pairs.empty:
        raise SystemExit("no CW chromosome in the alignment matches a chromosome name in the GFF")

    seqs = read_chroms(a.genome, set(pairs.index)) if a.genome else {}
    if a.genome and not seqs:
        print(f"  warning: none of the chromosomes were found in {a.genome}; protein features skipped")

    tables = []
    for q, r in pairs.sort_index().items():
        cand, copies, flag_counts = candidates_for(q, r, align, gff, seqs.get(q), a.min_cover)
        stem = os.path.join(a.out, re.sub(r"[^\w.-]", "_", q) + "_candidates")
        cand[COLS].to_csv(stem + ".csv", index=False)
        pd.DataFrame({"chrom": q, "start": cand.start - 1, "end": cand.end,
                      "name": cand.gene_id + "|" + cand.categories.replace("", "none"),
                      "score": (cand.score * 1000).round().astype(int), "strand": cand.strand}
                     ).sort_values("start").to_csv(stem + ".bed", sep="\t", header=False, index=False)
        pd.DataFrame({"chrom": r, "start": copies.ref_lo.round().astype(int) - 1,
                      "end": copies.ref_hi.round().astype(int),
                      "name": copies.gene_id + np.where(copies.syntenic, "|syntenic", "|elsewhere"),
                      "score": (copies.identity * 10).round().astype(int), "strand": "."}
                     ).sort_values("start").to_csv(stem + "_copies_on_ref.bed", sep="\t", header=False, index=False)
        print("     " + ", ".join(f"{k} {v}" for k, v in flag_counts.items()))
        tables.append(cand)

    allc = pd.concat(tables, ignore_index=True)
    allc[COLS].to_csv(os.path.join(a.out, "all_candidates.csv"), index=False)
    print(f"\n{len(allc):,} genes on {len(tables)} chromosome(s); wrote per-chromosome tables and "
          f"{os.path.join(a.out, 'all_candidates.csv')}")


if __name__ == "__main__":
    main()
