#!/usr/bin/env python3
"""
nramp_oligo_local.py - NRAMP in aquatic oligochaetes, searched locally (faster than remote BLAST).

For each taxon: find its transcriptome shotgun assemblies (TSA) at NCBI (E-utilities), download each assembly's
contigs once (wgs_aux FASTA, usually 10-150 MB gzipped), build a nucleotide BLAST database and run tblastn with
  NRAMP queries  human DMT1 (P49281), Capitella NRAMP (R7VCE5), Dimorphilus NRAMP (A0A7I8VM15)
  control        human SPCA1 (ATP2C1, P98194)  - if this is missing too, the transcriptome is too thin to judge.
A real NRAMP matches the polychaete queries at ~50-65% over most of their length; bacterial MntH at ~30%.
Downloads go to oligo_tsa/ (re-used on a second run). Light: one assembly at a time, tblastn with 2 threads.
Run from gene_family_search ('general' env; needs internet):
  python3 nramp_oligo_local.py | tee nramp_oligo_local.txt
Options: --taxa "Lumbriculus variegatus" "Tubifex tubifex" ...   --max-sets 3 (assemblies per taxon)
"""
import argparse, gzip, json, os, shutil, subprocess, time, urllib.parse, urllib.request

ap = argparse.ArgumentParser()
ap.add_argument("--taxa", nargs="*", default=["Lumbriculus variegatus", "Tubifex tubifex", "Limnodrilus hoffmeisteri",
                                               "Pristina leidyi", "Enchytraeus albidus", "Enchytraeus crypticus"])
ap.add_argument("--max-sets", type=int, default=3)
ap.add_argument("--max-mb", type=int, default=600, help="skip assemblies larger than this (gzipped MB)")
a = ap.parse_args()
D = "oligo_tsa"; os.makedirs(D, exist_ok=True)
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r: return r.read()
        except Exception as e:
            print(f"   (retry {k + 1}: {str(e)[:80]})", flush=True); time.sleep(5 * (k + 1))
    return None

Q = {"DMT1_human": "P49281", "NRAMP_Capitella": "R7VCE5", "NRAMP_Dimorphilus": "A0A7I8VM15", "SPCA1_control": "P98194"}
qf = os.path.join(D, "queries.faa")
if not os.path.exists(qf):
    with open(qf, "w") as fh:
        for n, acc in Q.items():
            t = get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta").decode()
            fh.write(f">{n}\n" + "".join(t.split("\n")[1:]) + "\n")

def tsa_sets(taxon):
    """accession prefixes (e.g. GHXY01) of TSA master records for the taxon"""
    term = urllib.parse.quote(f'"{taxon}"[Organism] AND tsa-master[prop]')
    time.sleep(0.5)
    r = json.loads(get(f"{E}esearch.fcgi?db=nuccore&retmode=json&retmax=50&term={term}"))
    time.sleep(0.5)
    ids = r["esearchresult"]["idlist"]
    if not ids: return []
    s = json.loads(get(f"{E}esummary.fcgi?db=nuccore&retmode=json&id={','.join(ids)}"))
    out = []
    for i in ids:
        av = s["result"][i].get("accessionversion", "")          # e.g. GIWA00000000.1 -> contigs in GIWA01
        if len(av) >= 6 and "." in av:
            out.append(f"{av[:4]}{int(av.rsplit('.', 1)[1]):02d}")
    return sorted(set(out))

def download(prefix):
    fa = os.path.join(D, f"{prefix}.fa")
    if os.path.exists(fa): return fa
    p = prefix
    bases = ["https://sra-download.ncbi.nlm.nih.gov/traces/wgs0%d/wgs_aux" % k for k in (3, 1, 2, 4, 5)]
    bases.append("https://ftp.ncbi.nlm.nih.gov/sra/wgs_aux")
    for base in bases:
        url = f"{base}/{p[:2]}/{p[2:4]}/{p}/{p}.1.fsa_nt.gz"
        try:
            req = urllib.request.Request(url, method="HEAD")
            with urllib.request.urlopen(req, timeout=60) as r:
                mb = int(r.headers.get("Content-Length", 0)) / 1e6
            if mb > a.max_mb:
                print(f"   {prefix}: {mb:.0f} MB, larger than --max-mb, skipped", flush=True); return None
            print(f"   downloading {prefix} ({mb:.0f} MB) ...", flush=True)
            with urllib.request.urlopen(url, timeout=600) as r, gzip.GzipFile(fileobj=r) as gz, open(fa + ".part", "wb") as out:
                shutil.copyfileobj(gz, out, length=1 << 20)
            os.rename(fa + ".part", fa); return fa
        except Exception as e:
            print(f"   ({url.split('/')[2]}: {str(e)[:70]})", flush=True)
    return None

for taxon in a.taxa:
    print(f"\n===== {taxon}", flush=True)
    sets = tsa_sets(taxon)
    if not sets:
        print("   no TSA assembly at NCBI", flush=True); continue
    print(f"   TSA assemblies: {', '.join(sets)}" + (f" (searching the first {a.max_sets})" if len(sets) > a.max_sets else ""), flush=True)
    for prefix in sets[:a.max_sets]:
        fa = download(prefix)
        if not fa: continue
        db = os.path.join(D, prefix)
        if not os.path.exists(db + ".nsq") and not os.path.exists(db + ".00.nsq"):
            subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], stdout=subprocess.DEVNULL, check=True)
        out = subprocess.run(["tblastn", "-query", qf, "-db", db, "-evalue", "1e-10", "-max_target_seqs", "5",
                              "-num_threads", "2", "-outfmt", "6 qseqid sseqid pident length qstart qend qlen bitscore"],
                             stdout=subprocess.PIPE, text=True).stdout
        best = {}
        for l in out.splitlines():
            q, s, p, ln, qs, qe, ql, bs = l.split("\t")
            v = best.setdefault((q, s), [0.0, 0.0, set(), int(ql)])
            v[0] = max(v[0], float(p)); v[1] = max(v[1], float(bs)); v[2].update(range(int(qs), int(qe) + 1))
        print(f"   -- {prefix}", flush=True)
        for q in Q:
            hits = sorted(((s, v) for (qq, s), v in best.items() if qq == q), key=lambda x: -x[1][1])[:2]
            if not hits:
                print(f"      {q:18s} no hit (e <= 1e-10)", flush=True)
            for s, (p, bs, cov, ql) in hits:
                print(f"      {q:18s} {s:22s} best HSP {p:5.1f}%  query covered {len(cov) / ql:4.0%}  bits {bs:5.0f}", flush=True)
print("\ndone")
