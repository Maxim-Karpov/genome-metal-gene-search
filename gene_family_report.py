#!/usr/bin/env python3
"""Report one gene family across the CW annotation and the DP genome.

Pick the family by its eggNOG annotation (e.g. all genes whose preferred name starts with
SLC39A), then, for every CW gene in it, collect:

  - where it is in CW (BRAKER), and whether it sits in a tandem cluster with other members
  - its protein sequence (from a BRAKER protein FASTA, or translated from the CW genome)
  - where Liftoff placed it in DP, with coverage, identity and intact reading frames,
    plus any EXTRA copies Liftoff found in DP; or that Liftoff could not place it at all
  - the dot-plot candidate-table columns (DP copies hit by its coding sequence, syntenic
    copy, copy difference, categories) for chromosomes where that table was made

It also writes the proteins as a FASTA, ready to use as queries for mt_genome_search.py or
miniprot on both genomes (the annotation-independent copy count).

Usage
  python gene_family_report.py --eggnog all_query.emapper.annotations --match "^SLC39A" \\
      --braker-gff braker.gff3.gz --genome genome_softmasked.fa \\
      --liftoff braker_DP_liftoff.gff3_polished --unmapped unmapped_genes.txt \\
      --candidates OX243814_candidates.csv chr1_candidates.csv --out ZIP

  --field chooses the eggNOG column to match (Preferred_name by default; PFAMs, KEGG_ko, GOs or
  "any" for all columns). --match is a regular expression, case-insensitive, e.g. "^SLC39A1$",
  "^Zip$" (Pfam domain, with --field PFAMs; each comma-separated entry is tested on its own), "K14707" (KEGG), "^MT" ...
"""
import argparse
import gzip
import itertools
import os
import re
from collections import defaultdict

import pandas as pd

_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AMINO[i] for i, (a, b, c) in enumerate(itertools.product("TCAG", repeat=3))}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def base_gene(x):
    return re.sub(r"\.t\d+$", "", x)


def attrs(field):
    return dict(kv.split("=", 1) for kv in field.strip().split(";") if "=" in kv)


# ---------------------------------------------------------------- inputs
def read_eggnog(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("##")]
    df = pd.DataFrame(rows[1:], columns=[c.lstrip("#") for c in rows[0]])
    df["gene_id"] = df["query"].map(base_gene)
    return df


def read_braker(path):
    genes, cds = {}, defaultdict(list)
    with opener(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            a = attrs(p[8])
            if p[2] == "gene":
                gid = a.get("gene_id") or a.get("ID")
                genes[gid] = (p[0], int(p[3]), int(p[4]), p[6])
            elif p[2] == "CDS":
                tid = a.get("transcript_id") or a.get("Parent")
                gid = a.get("gene_id") or base_gene(tid)
                cds[(gid, tid)].append((p[0], int(p[3]), int(p[4]), p[6]))
    return genes, cds


def proteins_from_fasta(path):
    seqs, name = {}, None
    with opener(path) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line.strip())
    best = {}
    for n, s in seqs.items():
        s = "".join(s).rstrip("*")
        g = base_gene(n)
        if g not in best or len(s) > len(best[g]):
            best[g] = s
    return best


def read_chroms(path, names):
    """Load only the chromosomes in `names` (no index or extra packages needed)."""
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
    return {k: "".join(v).upper() for k, v in seqs.items()}


def proteins_from_genome(genome_path, cds, wanted):
    segs_by = {k: v for k, v in cds.items() if k[0] in wanted}
    genome = read_chroms(genome_path, {v[0][0] for v in segs_by.values()})
    out, missing = {}, set()
    for (gid, tid), segs in segs_by.items():
        chrom, strand = segs[0][0], segs[0][3]
        if chrom not in genome:
            missing.add(chrom)
            continue
        dna = "".join(genome[chrom][s - 1:e] for _, s, e, _ in sorted(segs, key=lambda x: x[1]))
        if strand == "-":
            dna = dna.translate(COMP)[::-1]
        prot = "".join(CODON.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3)).rstrip("*")
        if gid not in out or len(prot) > len(out[gid]):      # longest transcript represents the gene
            out[gid] = prot
    if missing:
        print(f"  warning: {len(missing)} chromosome(s) named in the GFF are not in {genome_path} "
              f"(e.g. {sorted(missing)[0]}); proteins for genes there were not made")
    internal = [g for g, p in out.items() if "*" in p]
    if internal:
        print(f"  warning: internal stop codons in {', '.join(internal)}: check genome/GFF match")
    return out


def read_liftoff(path):
    rows = []
    with opener(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            a = attrs(p[8])
            cid = a.get("copy_num_ID", a.get("ID", ""))
            rows.append(dict(gene_id=re.sub(r"_\d+$", "", cid), dp_copy=cid,
                             extra_copy=int(a.get("extra_copy_number", "0")),
                             dp_chrom=p[0], dp_start=int(p[3]), dp_end=int(p[4]), dp_strand=p[6],
                             coverage=float(a["coverage"]) if "coverage" in a else None,
                             identity=float(a["sequence_ID"]) if "sequence_ID" in a else None,
                             valid_ORFs=a.get("valid_ORFs", a.get("valid_ORF", ""))))
    return pd.DataFrame(rows)


def clusters(df, chrom, start, end, gap):
    """Label genes on the same chromosome within `gap` bp of each other as one cluster."""
    if df.empty:
        return pd.Series(dtype=object)
    d = df.sort_values([chrom, start])
    label, out, prev_chrom, prev_end, n = None, {}, None, None, 0
    for idx, r in d.iterrows():
        if r[chrom] != prev_chrom or r[start] - prev_end > gap:
            n += 1
            label = f"cluster{n}"
            prev_end = r[end]
        prev_chrom, prev_end = r[chrom], max(prev_end, r[end])
        out[idx] = label
    s = pd.Series(out)
    sizes = s.value_counts()
    return s.map(lambda c: f"{c} ({sizes[c]} genes)" if sizes[c] > 1 else "single")


CAND_COLS = ["categories", "ref_copies", "syntenic_copies", "query_copies", "copy_difference",
             "syntenic_identity", "syntenic_coding_cover", "same_ref_copy_as", "ref_copy_positions"]


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eggnog", required=True, help="eggNOG-mapper .annotations for the CW proteins")
    ap.add_argument("--match", required=True, help="regular expression (case-insensitive)")
    ap.add_argument("--field", default="Preferred_name",
                    help="eggNOG column to search: Preferred_name (default), PFAMs, KEGG_ko, GOs, ... or 'any'")
    ap.add_argument("--braker-gff", required=True, help="CW BRAKER GFF3 (.gz ok)")
    ap.add_argument("--proteins", help="CW protein FASTA (e.g. braker.aa); otherwise --genome is used")
    ap.add_argument("--genome", help="CW genome FASTA, to translate proteins when --proteins is not given")
    ap.add_argument("--liftoff", help="DP Liftoff GFF3 (braker_DP_liftoff.gff3_polished)")
    ap.add_argument("--unmapped", help="Liftoff unmapped_genes.txt")
    ap.add_argument("--candidates", nargs="*", default=[], help="dot-plot candidate-table CSV(s)")
    ap.add_argument("--cluster-gap", type=int, default=100_000,
                    help="genes closer than this (bp) are reported as one tandem cluster")
    ap.add_argument("--out", default="family")
    a = ap.parse_args()

    egg = read_eggnog(a.eggnog)
    cols = [c for c in egg.columns if c not in ("query", "gene_id")] if a.field == "any" else [a.field]
    missing = [c for c in cols if c not in egg.columns]
    if missing:
        raise SystemExit(f"no column {missing} in the eggNOG file; available: {', '.join(egg.columns)}")
    rx = re.compile(a.match, re.I)
    def matches(v):          # whole field, or any one comma-separated entry (so "^Zip$" finds the Pfam "Zip")
        v = str(v)
        toks = v.split(",")
        toks += [re.sub(r"_\d+_\d+$", "", t) for t in toks]   # Pfam entries carry coordinates: Zip_6_300
        return bool(rx.search(v)) or any(rx.search(t) for t in toks)
    hit = egg[egg[cols].apply(lambda r: any(matches(v) for v in r), axis=1)]
    hit = hit.drop_duplicates("gene_id")
    if hit.empty:
        raise SystemExit("no genes match; try a looser --match or another --field")
    fam = hit[["gene_id", "Preferred_name", "PFAMs", "KEGG_ko"]].copy()

    genes, cds = read_braker(a.braker_gff)
    fam["cw_chrom"] = fam.gene_id.map(lambda g: genes.get(g, (None,) * 4)[0])
    fam["cw_start"] = fam.gene_id.map(lambda g: genes.get(g, (None,) * 4)[1])
    fam["cw_end"] = fam.gene_id.map(lambda g: genes.get(g, (None,) * 4)[2])
    fam["cw_strand"] = fam.gene_id.map(lambda g: genes.get(g, (None,) * 4)[3])
    placed = fam.dropna(subset=["cw_chrom"])
    fam["cw_cluster"] = clusters(placed, "cw_chrom", "cw_start", "cw_end", a.cluster_gap)

    prots = {}
    if a.proteins:
        prots = proteins_from_fasta(a.proteins)
    elif a.genome:
        prots = proteins_from_genome(a.genome, cds, set(fam.gene_id))
    fam["protein_len"] = fam.gene_id.map(lambda g: len(prots[g]) if g in prots else None).astype("Int64")

    # ---- DP (Liftoff) ----
    dp = pd.DataFrame()
    if a.liftoff:
        lo = read_liftoff(a.liftoff)
        dp = lo[lo.gene_id.isin(fam.gene_id)].copy()
        orig = dp[dp.extra_copy == 0].set_index("gene_id")
        for c in ["dp_chrom", "dp_start", "dp_end", "dp_strand", "coverage", "identity", "valid_ORFs"]:
            fam["dp_" + c if not c.startswith("dp_") else c] = fam.gene_id.map(orig[c]) if len(orig) else None
        for c in ["dp_start", "dp_end"]:
            fam[c] = fam[c].astype("Int64")
        extras = dp[dp.extra_copy > 0].groupby("gene_id").dp_copy.apply(lambda s: ",".join(sorted(s)))
        fam["dp_extra_copies"] = fam.gene_id.map(extras).astype(object).fillna("")
        dp["dp_cluster"] = clusters(dp, "dp_chrom", "dp_start", "dp_end", a.cluster_gap)
    unmapped = set()
    if a.unmapped and os.path.exists(a.unmapped):
        unmapped = {base_gene(l.split()[0]) for l in open(a.unmapped) if l.strip()}
    if a.liftoff or unmapped:
        fam["dp_status"] = [
            "unmapped" if g in unmapped else
            ("placed" if a.liftoff and pd.notna(fam.loc[i, "dp_chrom"]) else "not in Liftoff output")
            for i, g in fam.gene_id.items()]

    # ---- dot-plot candidate tables ----
    cand_rows = []
    for path in a.candidates:
        c = pd.read_csv(path)
        if "gene_id" not in c.columns:
            print(f"  skipped {path}: no gene_id column")
            continue
        c = c[[x for x in ["gene_id"] + CAND_COLS if x in c.columns]].copy()
        c["candidate_table"] = os.path.basename(path)
        cand_rows.append(c)
    if cand_rows:
        cand = pd.concat(cand_rows).drop_duplicates("gene_id")
        fam = fam.merge(cand, on="gene_id", how="left")

    # ---- write ----
    fam = fam.sort_values(["cw_chrom", "cw_start"], na_position="last")
    for c in ["cw_start", "cw_end", "ref_copies", "syntenic_copies", "query_copies", "copy_difference"]:
        if c in fam:
            fam[c] = fam[c].astype("Int64")
    fam.to_csv(f"{a.out}_genes.tsv", sep="\t", index=False)
    if not dp.empty:
        dp.sort_values(["dp_chrom", "dp_start"]).to_csv(f"{a.out}_dp_placements.tsv", sep="\t", index=False)
    if prots:
        with open(f"{a.out}_proteins.faa", "w") as f:
            for g in fam.gene_id:
                if g in prots:
                    f.write(f">{g} {fam.loc[fam.gene_id == g, 'Preferred_name'].iloc[0]}\n{prots[g]}\n")

    # ---- summary ----
    n = len(fam)
    print(f"\n{n} CW gene(s) match '{a.match}' in {', '.join(cols) if a.field != 'any' else 'any column'}")
    print(fam.Preferred_name.value_counts().to_string())
    cl = fam.cw_cluster.dropna()
    multi = cl[cl != "single"].value_counts()
    print(f"\nCW tandem clusters (genes within {a.cluster_gap:,} bp): "
          + (", ".join(f"{k}" for k in multi.index) if len(multi) else "none"))
    if "dp_status" in fam:
        st = fam.dp_status.value_counts()
        n_extra = int((dp.extra_copy > 0).sum()) if not dp.empty else 0
        print(f"\nDP (Liftoff): {st.get('placed', 0)} placed, {st.get('unmapped', 0)} unmapped, "
              f"{st.get('not in Liftoff output', 0)} absent from the output; {n_extra} extra DP copies")
        if not dp.empty:
            dcl = dp.dp_cluster[dp.dp_cluster != "single"].value_counts()
            print("DP tandem clusters: " + (", ".join(dcl.index) if len(dcl) else "none"))
        print(f"  -> CW {n} genes vs DP {st.get('placed', 0) + n_extra} placements "
              "(Liftoff cannot see DP-only genes: confirm with mt_genome_search.py or miniprot on both genomes)")
    if cand_rows and "ref_copies" in fam:
        sub = fam.dropna(subset=["ref_copies"])
        print(f"\nDot-plot candidate table covers {len(sub)} of these genes "
              f"(tables: {', '.join(os.path.basename(p) for p in a.candidates)})")
        if len(sub):
            print(sub[["gene_id", "cw_chrom", "ref_copies", "syntenic_copies", "query_copies",
                       "copy_difference", "categories"]].to_string(index=False))
    show = ["gene_id", "Preferred_name", "cw_chrom", "cw_start", "cw_strand", "protein_len", "cw_cluster"]
    show += [c for c in ["dp_status", "dp_chrom", "dp_start", "dp_identity", "dp_valid_ORFs", "dp_extra_copies"]
             if c in fam]
    print("\n" + fam[show].to_string(index=False))
    print(f"\nwrote {a.out}_genes.tsv" + (f", {a.out}_dp_placements.tsv" if not dp.empty else "")
          + (f", {a.out}_proteins.faa" if prots else ""))


if __name__ == "__main__":
    main()
