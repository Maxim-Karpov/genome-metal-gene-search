#!/usr/bin/env python3
"""
fetch_wgs_hits.py - turn NCBI web-BLAST hit tables (tblastn vs WGS) into protein sequences for the tree.

For every subject contig in the hit tables it:
  1. looks up the organism (NCBI esummary);
  2. downloads the hit region +-1 kb (NCBI efetch);
  3. runs tblastn of the query proteins against that region and joins the HSPs of the best query,
     in query order, into one protein;
  4. writes worm_wgs_hits.faa (>Genus_species|accession) and worm_wgs_hits.tsv (summary table).

Usage:
  python3 fetch_wgs_hits.py --tables worm_wgs_hittable.txt worm_wgs_hittable2.txt --queries dmt1.faa nramp_annelid.faa
Needs internet (NCBI), tblastn. Polite to NCBI: one request at a time, 0.4 s apart.
"""
import argparse, json, os, subprocess, time, urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url):
    for k in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode()
        except Exception:
            time.sleep(2 * (k + 1))
    print(f"  (NCBI request failed: {url[:110]})")
    return ""

ap = argparse.ArgumentParser()
ap.add_argument("--tables", nargs="+", required=True)
ap.add_argument("--queries", nargs="+", required=True)
ap.add_argument("--flank", type=int, default=1000)
ap.add_argument("--tmp", default="wgs_tmp")
a = ap.parse_args()
os.makedirs(a.tmp, exist_ok=True)

span = {}
for t in a.tables:
    for l in open(t):
        if l.startswith("#") or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        acc, s1, s2 = f[1], int(f[8]), int(f[9])
        lo, hi = min(s1, s2), max(s1, s2)
        o = span.get(acc, (lo, hi))
        span[acc] = (min(o[0], lo), max(o[1], hi))
print(f"{len(span)} subject contigs")

with open(os.path.join(a.tmp, "queries.faa"), "w") as out:
    for q in a.queries:
        out.write(open(q).read().rstrip() + "\n")

rows, fasta = [], []
for acc, (lo, hi) in sorted(span.items()):
    # region first (efetch clamps seq_stop at the contig end); organism from the FASTA title or the WGS master record
    r0, r1 = max(1, lo - a.flank), hi + a.flank
    reg = get(f"{E}efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&seq_start={r0}&seq_stop={r1}")
    time.sleep(0.4)
    if not reg.startswith(">"):
        rows.append((acc, "?", 0, "-", "-", "efetch returned no sequence")); continue
    title = reg.split("\n", 1)[0]
    org = "unknown"
    words = title[1:].split()
    if len(words) >= 3 and words[1][:1].isupper() and words[2][:1].islower():
        org = f"{words[1]} {words[2]}"
    if org == "unknown":
        prefix = "".join(c for c in acc if c.isalpha())
        master = f"{prefix}{'0' * (len(acc.split('.')[0]) - len(prefix))}"
        try:
            summ = json.loads(get(f"{E}esummary.fcgi?db=nuccore&id={master}&retmode=json"))
            uids = summ.get("result", {}).get("uids", [])
            if uids:
                org = summ["result"][uids[0]].get("organism", "unknown")
        except Exception:
            pass
        time.sleep(0.4)
    rp = os.path.join(a.tmp, f"{acc}.fa")
    open(rp, "w").write(reg)
    out = subprocess.run(["tblastn", "-query", os.path.join(a.tmp, "queries.faa"), "-subject", rp, "-evalue", "1e-3",
                          "-seg", "no", "-outfmt", "6 qseqid qstart qend sstart send bitscore pident sseq"],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
    hs = [l.split("\t") for l in out.splitlines()]
    if not hs:
        rows.append((acc, org, 0, "-", "-", "no local hit")); continue
    best_q = max({h[0] for h in hs}, key=lambda q: sum(float(h[5]) for h in hs if h[0] == q))
    keep = []
    for h in sorted((h for h in hs if h[0] == best_q), key=lambda h: -float(h[5])):
        q0, q1 = int(h[1]), int(h[2])
        if all(q1 < k[0] or q0 > k[1] for k in keep):
            keep.append((q0, q1, h[7].replace("-", ""), float(h[6])))
    keep.sort()
    prot = "".join(k[2] for k in keep)
    qcov = sum(k[1] - k[0] + 1 for k in keep)
    pid = sum(k[3] * (k[1] - k[0] + 1) for k in keep) / qcov
    name = "_".join(org.split()[:2])
    fasta.append(f">{name}|{acc}\n{prot.replace('*', 'X')}\n")
    rows.append((acc, org, len(prot), best_q.split("|")[-1][:20], f"{pid:.0f}", f"{len(keep)} HSPs, query {keep[0][0]}-{keep[-1][1]}"))

open("worm_wgs_hits.faa", "w").write("".join(fasta))
with open("worm_wgs_hits.tsv", "w") as f:
    f.write("accession\torganism\tprotein_aa\tbest_query\tpct_id\tnote\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
print(open("worm_wgs_hits.tsv").read())
print(f"wrote worm_wgs_hits.faa ({len(fasta)} proteins)")
