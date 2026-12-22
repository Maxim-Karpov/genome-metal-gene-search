#!/usr/bin/env python3
"""
mt_isoform_check.py - which published L. rubellus metallothionein (wMT-1, wMT-2, wMT-3) is each genomic MT?

Downloads every L. rubellus metallothionein protein in NCBI Protein (E-utilities) and UniProt, then aligns the three
genomic MTs (chr1 g960 full-length model, chr4 g5775, chr5) to each reference with blastp and prints identity and
coverage. The reference names (definition lines) say which isoform each one is.
Light; needs internet and blastp ('general' env). Run anywhere:
  python3 mt_isoform_check.py | tee mt_isoform_check.txt
"""
import json, os, subprocess, sys, urllib.parse, urllib.request

MT = {"chr1_g960": "MADALNTQCCGNKTCPREGSKCVCTNCKCSKGECLPNCKKLCCADAEKGAQGKCGNASCKCGAACKCSAGSCASGCKKGCCAD",
      "chr4_g5775": "MADAFNTQCCGNKTCPREGSTCACSKCRCPKDDCAPNCKKLCCADAQCGNAGCSCGAACKCAAGSCASGCKKGCCGD",
      "chr5": "MADAAVSCNKLTKCCGKASCPREGSKCVCTNCKCVKGECLPNCDKDCCGATEQCASKCGNSNCKCGADCKCTPGQCTTECAKGCCE"}
os.makedirs("mt_isoform_check", exist_ok=True)
O = lambda f: os.path.join("mt_isoform_check", f)
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "mt_isoform_check"}), timeout=60) as r:
        return r.read().decode()
refs = []
# NCBI Protein
try:
    E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    q = urllib.parse.quote('"Lumbricus rubellus"[Organism] AND metallothionein')
    ids = json.loads(get(f"{E}esearch.fcgi?db=protein&term={q}&retmax=200&retmode=json"))["esearchresult"]["idlist"]
    if ids:
        fa = get(f"{E}efetch.fcgi?db=protein&id={','.join(ids)}&rettype=fasta&retmode=text")
        refs.append(("NCBI", fa))
    print(f"NCBI Protein: {len(ids)} records")
except Exception as e:
    print("NCBI download failed:", e)
# UniProt
try:
    q = urllib.parse.quote("(organism_id:35632) AND (metallothionein)")
    fa = get(f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=fasta&size=500")
    refs.append(("UniProt", fa)); print(f"UniProt: {fa.count('>')} records")
except Exception as e:
    print("UniProt download failed:", e)
if not refs: sys.exit("no references downloaded")
seqs, cur = {}, None
for src, fa in refs:
    for l in fa.splitlines():
        if l.startswith(">"): cur = f"{src}|{l[1:].strip()}"; seqs[cur] = ""
        elif cur: seqs[cur] += l.strip()
seqs = {k: v for k, v in seqs.items() if 30 <= len(v) <= 300}        # drop fragments and odd records
with open(O("refs.faa"), "w") as fh:
    for i, (k, v) in enumerate(seqs.items()): fh.write(f">r{i}\n{v}\n")
names = {f"r{i}": k for i, k in enumerate(seqs)}
with open(O("genomic.faa"), "w") as fh:
    for k, v in MT.items(): fh.write(f">{k}\n{v}\n")
print(f"{len(seqs)} reference proteins kept (30-300 aa); written {O('refs.faa')}\n")
out = subprocess.run(["blastp", "-query", O("genomic.faa"), "-subject", O("refs.faa"), "-seg", "no", "-evalue", "1e-5",
                      "-outfmt", "6 qseqid sseqid pident length qlen slen mismatch gaps evalue bitscore"],
                     stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout.splitlines()
hits = {}
for l in out:
    q, s, pid, ln, ql, sl, mm, gp, ev, bs = l.split("\t")
    hits.setdefault(q, {}).setdefault(s, (float(bs), float(pid), int(ln), int(ql), int(sl)))
for q in MT:
    print(f"== {q} ({len(MT[q])} aa)")
    for s, (bs, pid, ln, ql, sl) in sorted(hits.get(q, {}).items(), key=lambda kv: -kv[1][0])[:8]:
        print(f"   {pid:5.1f}% over {ln} aa (genomic {ql} aa, ref {sl} aa)  {names[s][:110]}")
