#!/usr/bin/env python3
"""Find small, short-exon genes (e.g. metallothioneins) directly in a genome.

1. tblastn the query proteins against the genome, with settings that suit short,
   Cys-rich proteins (no SEG masking, no composition-based statistics, word size 2).
2. Merge hits into candidate loci.
3. Rebuild a full gene model at each locus with exonerate protein2genome, which
   models introns and splice sites and so recovers exons too short for BLAST.
4. Report models (TSV, GFF3, proteins) and whether BRAKER already annotated them.

Needs BLAST+ (makeblastdb, tblastn) and exonerate on PATH, plus pyfaidx and pandas.
    conda install -c bioconda blast exonerate pyfaidx

Example:
    python mt_genome_search.py --genome genome_softmasked.fa --proteins mt_queries.faa \
        --gff braker.gff3.gz --out mt_search --threads 8
"""
import argparse
import gzip
import itertools
import os
import re
import subprocess

import pandas as pd
from pyfaidx import Fasta

_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODONS = {a + b + c: _AMINO[i] for i, (a, b, c) in enumerate(itertools.product("TCAG", repeat=3))}


def translate(dna):
    dna = dna.upper()
    return "".join(_CODONS.get(dna[i:i + 3], "X") for i in range(0, len(dna) - len(dna) % 3, 3))


def run(cmd, **kw):
    print("  $", " ".join(cmd))
    return subprocess.run(cmd, check=True, text=True, **kw)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", required=True, help="genome FASTA (uncompressed)")
    ap.add_argument("--proteins", required=True, help="query protein FASTA (known MTs etc.)")
    ap.add_argument("--gff", help="BRAKER GFF3 (optional, .gz ok) to flag models it already contains")
    ap.add_argument("--out", default="mt_search")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--evalue", type=float, default=10, help="tblastn E-value cut-off (kept loose; exonerate filters)")
    ap.add_argument("--merge-gap", type=int, default=20_000, help="hits closer than this (bp) form one locus")
    ap.add_argument("--flank", type=int, default=10_000, help="bp added either side of a locus for exonerate")
    ap.add_argument("--min-percent", type=float, default=30, help="exonerate --percent: model score as %% of the maximum")
    ap.add_argument("--max-intron", type=int, default=20_000)
    ap.add_argument("--seg", action="store_true",
                    help="mask low-complexity stretches of the queries (tblastn -seg yes) and use composition-based "
                         "statistics. Off by default because MTs ARE low-complexity; turn it on for larger proteins "
                         "with His-rich or repetitive loops (e.g. ZIP transporters), which otherwise hit the genome "
                         "millions of times")
    ap.add_argument("--word-size", type=int, default=2,
                    help="tblastn word size: 2 suits tiny Cys-rich proteins (MTs) but is slow and memory-hungry "
                         "on a whole genome; use 3 (tblastn default) or more for proteins over ~150 aa")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    # ---- 1. tblastn --------------------------------------------------------------
    db = os.path.join(args.out, "genome_db")
    if not os.path.exists(db + ".nsq") and not os.path.exists(db + ".00.nsq"):
        run(["makeblastdb", "-in", args.genome, "-dbtype", "nucl", "-out", db], stdout=subprocess.DEVNULL)
    hits_tsv = os.path.join(args.out, "tblastn_hits.tsv")
    run(["tblastn", "-query", args.proteins, "-db", db, "-outfmt",
         "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
         "-seg", "yes" if args.seg else "no", "-comp_based_stats", "2" if args.seg else "0",
         "-word_size", str(args.word_size),
         "-evalue", str(args.evalue), "-max_target_seqs", "5000", "-num_threads", str(args.threads),
         "-out", hits_tsv])
    hits = pd.read_csv(hits_tsv, sep="\t", header=None,
                       names=["query", "chrom", "pident", "length", "qs", "qe", "ss", "se", "evalue", "bits"])
    print(f"{len(hits):,} tblastn HSPs")
    if hits.empty:
        return

    # ---- 2. loci (any query; merged per chromosome) --------------------------------
    hits["lo"], hits["hi"] = hits[["ss", "se"]].min(axis=1), hits[["ss", "se"]].max(axis=1)
    hits = hits.sort_values(["chrom", "lo"])
    prev_hi = hits.groupby("chrom").hi.cummax().groupby(hits.chrom).shift()
    hits["locus"] = ((hits.chrom != hits.chrom.shift()) | (hits.lo > prev_hi + args.merge_gap)).cumsum()
    loci = hits.groupby("locus").agg(chrom=("chrom", "first"), lo=("lo", "min"), hi=("hi", "max"),
                                     best_bits=("bits", "max"))
    print(f"{len(loci):,} candidate loci")

    # ---- 3. exonerate at each locus with every query ----------------------------------
    genome = Fasta(args.genome)
    ryo = "RESULT\t%qi\t%ti\t%tab\t%tae\t%tS\t%s\t%pi\t%ps\t%qab\t%qae\t%ql\n"
    models = []
    win_fa, lens = os.path.join(args.out, "window.fa"), {}
    import time
    t0 = time.time()
    for n_done, (locus, r) in enumerate(loci.iterrows()):
        if n_done and n_done % 10 == 0:
            per = (time.time() - t0) / n_done
            print(f"  exonerate: {n_done}/{len(loci)} loci, ~{per * (len(loci) - n_done) / 60:.0f} min left", flush=True)
        a = max(0, int(r.lo) - args.flank)
        b = min(len(genome[r.chrom]), int(r.hi) + args.flank)
        with open(win_fa, "w") as f:
            f.write(f">{r.chrom}:{a}\n{genome[r.chrom][a:b].seq}\n")
        out = subprocess.run(["exonerate", "--model", "protein2genome", "--percent", str(args.min_percent),
                              "--bestn", "5", "--maxintron", str(args.max_intron),
                              "--showalignment", "no", "--showvulgar", "no", "--showtargetgff", "yes",
                              "--ryo", ryo, args.proteins, win_fa],
                             capture_output=True, text=True).stdout
        exons = []
        for line in out.splitlines():
            parts = line.split("\t")
            if len(parts) > 8 and parts[2] == "exon":
                exons.append((a + int(parts[3]), a + int(parts[4])))
            elif line.startswith("RESULT"):
                _, q, t, tab, tae, strand, score, pid, psim, qab, qae, ql = parts[:12]
                exons.sort()
                cds = "".join(genome[r.chrom][s - 1:e].seq for s, e in exons)
                if strand == "-":
                    cds = cds.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
                start, end = sorted((int(tab), int(tae)))
                models.append({"chrom": r.chrom, "start": a + start + 1, "end": a + end, "strand": strand,
                               "query": q, "score": int(score), "pct_identity": float(pid),
                               "pct_similarity": float(psim),
                               "query_coverage": (int(qae) - int(qab)) / int(ql),
                               "n_exons": len(exons), "exons": ";".join(f"{s}-{e}" for s, e in exons),
                               "protein": translate(cds).rstrip("*")})
                exons = []
    os.remove(win_fa)
    if not models:
        print("no gene models passed exonerate")
        return

    # keep the best-scoring model at each place (several queries can model the same gene)
    m = pd.DataFrame(models).sort_values("score", ascending=False)
    m.drop(columns=["protein"]).to_csv(os.path.join(args.out, "all_models_before_merging.tsv"), sep="\t", index=False)
    kept = []
    for _, row in m.iterrows():
        if not any(k["chrom"] == row.chrom and k["start"] <= row.end and row.start <= k["end"] for k in kept):
            kept.append(row)
    m = pd.DataFrame(kept).sort_values(["chrom", "start"]).reset_index(drop=True)
    m["protein_len"] = m.protein.str.len()
    m["cys_fraction"] = (m.protein.str.count("C") / m.protein_len).round(3)
    m["internal_stop"] = m.protein.str.contains(r"\*")

    # ---- 4. compare with BRAKER ----------------------------------------------------
    if args.gff:
        opener = gzip.open if args.gff.endswith(".gz") else open
        genes = []
        with opener(args.gff, "rt") as f:
            for line in f:
                p = line.split("\t")
                if len(p) > 8 and p[2] == "gene":
                    gid = re.search(r"gene_id=([^;\n]+)", p[8]) or re.search(r"ID=([^;\n]+)", p[8])
                    genes.append((p[0], int(p[3]), int(p[4]), gid.group(1)))
        g = pd.DataFrame(genes, columns=["chrom", "start", "end", "gene_id"])
        m["braker_gene"] = [
            ";".join(g[(g.chrom == r.chrom) & (g.start <= r.end) & (r.start <= g.end)].gene_id) or "none"
            for r in m.itertuples()]

    m.insert(0, "model_id", [f"mt_model_{i + 1}" for i in range(len(m))])
    m.to_csv(os.path.join(args.out, "models.tsv"), sep="\t", index=False)
    with open(os.path.join(args.out, "models.gff3"), "w") as f:
        f.write("##gff-version 3\n")
        for r in m.itertuples():
            f.write(f"{r.chrom}\texonerate\tgene\t{r.start}\t{r.end}\t{r.score}\t{r.strand}\t.\t"
                    f"ID={r.model_id};query={r.query};identity={r.pct_identity}\n")
            for s, e in (x.split("-") for x in r.exons.split(";") if x):
                f.write(f"{r.chrom}\texonerate\tCDS\t{s}\t{e}\t.\t{r.strand}\t.\tParent={r.model_id}\n")
    with open(os.path.join(args.out, "proteins.faa"), "w") as f:
        for r in m.itertuples():
            f.write(f">{r.model_id} {r.chrom}:{r.start}-{r.end}({r.strand}) query={r.query}\n{r.protein}\n")
    print(f"\n{len(m)} gene model(s) -> {args.out}/models.tsv, models.gff3, proteins.faa")
    print(m.drop(columns=["exons", "protein"]).to_string(index=False))


if __name__ == "__main__":
    main()
