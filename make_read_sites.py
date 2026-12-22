#!/usr/bin/env python3
"""make_read_sites.py - run on the LAPTOP in gene_family_search. Collects the exact coordinates of every site to be
checked with CW HiFi reads (read_check.py, on the main PC) and writes them to read_sites.tsv:

  stop     every internal stop codon of a CW hap1 model (codon number, genomic position, strand, reference codon),
           found by translating the model's CDS from the genome; reads then show whether both haplotypes carry it
  depth    CW hap1 gene copies whose copy number is in question (CUTC, the sigma triple, the ZIP g8369 copy) and
           controls whose answer is known (the SERCA and ferroportin haplotigs: about half depth expected)
  span     CW hap1 windows that must be continuous in the genome: GCLC on chr2, the sigma array, and the places where
           CW joins the flanks of genes present in DP and G
  absence  DP genes that neither CW haplotype carries (CW reads mapped to DP: no coverage over the gene with covered
           flanks = absent from both CW haplotypes), with present neighbours as controls

  python3 make_read_sites.py            # writes read_sites.tsv; copy it to the main PC
Needs Biopython; reads the search folders, models.gff3 and the CW chromosome FASTA.
"""
import csv, os, re, sys
from Bio import SeqIO
from Bio.Seq import Seq

P = os.environ.get("GENOMES", os.path.expanduser("~/Projects/Genomes"))
CW_GENOME = f"{P}/chromosomes/genome_softmasked.fa"
CW, DP = "CW", "DP"
chrC = lambda n: f"OX2438{n + 10}.1_RagTag"   # CW chromosome n
chrD = lambda n: f"OX2438{n + 10}.1"          # DP chromosome n

STOPS = [  # (name, folder, chromosome, approximate start in Mb) - CW hap1 models whose internal stops are checked
    ("ATP7-B", "atp7B_CW", chrC(15), 11.267),
    ("PMCA chr6 30.0", "pmca_CW", chrC(6), 29.955),
    ("PMCA chr10 28.9", "pmca_CW", chrC(10), 28.858),
    ("PMCA chr6 19.8", "pmca_CW", chrC(6), 19.789),
    ("ZIP4-like g8369 copy", "zip4L_CW", chrC(5), 45.958),
]
DEPTH = [  # (name, folder, chromosome, Mb, what is expected if real)
    ("CUTC g15746", "cu_CW", chrC(12), 3.467, "duplicate: full depth"),
    ("CUTC g15752", "cu_CW", chrC(12), 3.568, "duplicate: full depth"),
    ("sigma g11477 (control)", "GST_CW", chrC(8), 1.920, "single copy: full depth"),
    ("sigma g11478", "GST_CW", chrC(8), 1.933, "array copy"),
    ("sigma g11479", "GST_CW", chrC(8), 1.953, "array copy"),
    ("sigma g11480", "GST_CW", chrC(8), 1.958, "array copy"),
    ("sigma g11481", "GST_CW", chrC(8), 1.963, "array copy"),
    ("sigma g11482 (control)", "GST_CW", chrC(8), 1.969, "single copy: full depth"),
    ("ZIP g8369 (chr5 copy)", "zip_CW", chrC(5), 45.958, "duplicate: full depth"),
    ("ZIP g15049 (control)", "zip_CW", chrC(10), 36.736, "single copy: full depth"),
    ("SERCA g10549 (control)", "serca_CW", chrC(7), 18.346, "haplotig pair: half depth"),
    ("SERCA g16830 (control)", "serca_CW", chrC(13), 14.225, "haplotig pair: half depth"),
    ("ferroportin copy 1 (control)", "FPN3v2_CW", chrC(12), 22.637, "haplotig pair: half depth"),
    ("ferroportin copy 2 (control)", "FPN3v2_CW", chrC(12), 23.361, "haplotig pair: half depth"),
    ("ATP7-B (control)", "atp7B_CW", chrC(15), 11.267, "single copy: full depth"),
]
SPAN = [  # (name, chromosome, start, end) on CW hap1; GCLC is centred on its model below
    ("sigma array chr8", chrC(8), 1_915_000, 1_985_000),
    ("CW junction: GST DP chr5 31.47-31.51", chrC(5), 30_880_000, 30_930_000),
    ("CW junction: GST DP chr5 42.99", chrC(5), 42_395_000, 42_440_000),
    ("CW junction: g5619 copy DP chr4 3.54", chrC(4), 3_345_000, 3_390_000),
    ("CW junction: GST DP chr8 2.005", chrC(8), 1_890_000, 1_930_000),
    ("CW junction: ferritin insertion DP chr15 14.63", chrC(15), 15_590_000, 15_630_000),
]
GCLC = ("GCLC g3651 on chr2 (+/- 40 kb)", "gsh_CW", chrC(2), 49.377, 40_000)
ABSENCE = [  # (name, folder, DP chromosome, Mb, kind)
    ("ferritin insertion copy", "ferritinT_DP", chrD(15), 14.627, "absence"),
    ("ferritin g18826 (control)", "ferritinT_DP", chrD(15), 20.149, "control"),
    ("GST chr5 31.47", "GST_DP", chrD(5), 31.472, "absence"),
    ("GST chr5 31.48", "GST_DP", chrD(5), 31.478, "absence"),
    ("GST chr5 31.51 pseudogene", "GST_DP", chrD(5), 31.506, "absence"),
    ("GST g7950 chr5 31.45 (control)", "GST_DP", chrD(5), 31.454, "control"),
    ("GST chr5 42.99", "GST_DP", chrD(5), 42.986, "absence"),
    ("GST g8274 chr5 42.98 (control)", "GST_DP", chrD(5), 42.977, "control"),
    ("GST chr8 2.005 pseudogene", "GST_DP", chrD(8), 2.005, "absence"),
    ("GST chr8 2.008", "GST_DP", chrD(8), 2.008, "absence"),
    ("GST chr8 2.119", "GST_DP", chrD(8), 2.119, "absence"),
    ("GST g11476 chr8 2.001 (control)", "GST_DP", chrD(8), 2.001, "control"),
    ("GST g5619 2nd copy chr4 3.544", "GST_DP", chrD(4), 3.544, "absence"),
    ("GST g5619 chr4 3.535 (control)", "GST_DP", chrD(4), 3.535, "control"),
    ("GGT 528-aa copy chr17 17.846", "AOXT_DP", chrD(17), 17.846, "absence"),
    ("GGT g20486 chr17 17.830 (control)", "AOXT_DP", chrD(17), 17.830, "control"),
]


def model(folder, chrom, mb):
    best = None
    with open(os.path.join(folder, "models.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["chrom"] == chrom:
                d = abs(int(r["start"]) - mb * 1e6)
                if best is None or d < best[0]: best = (d, r)
    if best is None or best[0] > 5000: sys.exit(f"no model near {chrom}:{mb} Mb in {folder}/models.tsv")
    return best[1]


def cds(folder, mid):
    """CDS segments (start, end, strand, phase) of model mid from models.gff3, in transcript order"""
    pat = re.compile(rf"\b{re.escape(mid)}\b")
    seg = {"CDS": [], "exon": []}
    for l in open(os.path.join(folder, "models.gff3")):
        f = l.rstrip("\n").split("\t")
        if len(f) == 9 and f[2] in seg and pat.search(f[8]):
            seg[f[2]].append((int(f[3]), int(f[4]), f[6], 0 if f[7] in (".", "") else int(f[7])))
    s = seg["CDS"] or seg["exon"]
    if not s: sys.exit(f"no CDS or exon lines for {mid} in {folder}/models.gff3")
    return sorted(s, reverse=(s[0][2] == "-"))


def main():
    rows = []
    genome = SeqIO.index(CW_GENOME, "fasta")
    for name, folder, chrom, mb in STOPS:
        r = model(folder, chrom, mb)
        segs = cds(folder, r["model_id"])
        strand = segs[0][2]
        seq, pos = "", []  # CDS bases and their genomic positions, in transcript order
        for s, e, st, ph in segs:
            part = str(genome[chrom].seq[s - 1:e])
            p = list(range(s, e + 1))
            if st == "-": part, p = str(Seq(part).reverse_complement()), p[::-1]
            seq += part; pos += p
        off = segs[0][3]
        found = 0
        for i in range(off, len(seq) - 5, 3):  # internal codons only (the last codon is the terminator)
            c = seq[i:i + 3].upper()
            if c in ("TAA", "TAG", "TGA"):
                g = sorted(pos[i:i + 3])
                rows.append((f"{name} codon {(i - off) // 3 + 1}", "stop", CW, chrom, g[0], g[2], f"{strand} {c}"))
                found += 1
        print(f"{name}: {r['model_id']} {chrom}:{r['start']}-{r['end']} {strand}, {found} internal stop codon(s) in the CDS")
    for name, folder, chrom, mb, exp in DEPTH:
        r = model(folder, chrom, mb)
        rows.append((name, "depth", CW, chrom, int(r["start"]), int(r["end"]), exp))
    for name, chrom, s, e in SPAN:
        rows.append((name, "span", CW, chrom, s, e, ""))
    r = model(GCLC[1], GCLC[2], GCLC[3])
    rows.append((GCLC[0], "span", CW, GCLC[2], max(1, int(r["start"]) - GCLC[4]), int(r["end"]) + GCLC[4], ""))
    for name, folder, chrom, mb, kind in ABSENCE:
        r = model(folder, chrom, mb)
        rows.append((name, kind, DP, chrom, int(r["start"]), int(r["end"]), ""))
    with open("read_sites.tsv", "w") as fh:
        fh.write("name\tkind\tref\tcontig\tstart\tend\tdetail\n")
        for x in rows: fh.write("\t".join(map(str, x)) + "\n")
    print(f"{len(rows)} sites -> read_sites.tsv")


if __name__ == "__main__":
    main()
