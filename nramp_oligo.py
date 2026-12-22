#!/usr/bin/env python3
"""
nramp_oligo.py - is NRAMP present in aquatic oligochaetes? This tests where NRAMP was lost (Figures 3A, 13A).

Leeches and earthworms both lack NRAMP, which we read as one loss on the clitellate stem. Lumbriculus
(Lumbriculidae) is the closest relative of leeches, and Tubifex, Limnodrilus, Pristina (Naididae) and
Enchytraeus (Enchytraeidae) are other clitellates. If any of them has NRAMP, the loss happened more than once.

For each taxon the public transcriptome shotgun assemblies (NCBI tsa_nt) are searched remotely with tblastn:
  NRAMP queries  human DMT1 (P49281), Capitella NRAMP (R7VCE5), Dimorphilus NRAMP (A0A7I8VM15)
  control        human SPCA1 (ATP2C1, P98194), a transporter of similar size and expression
                 (if the control is missing too, that taxon's transcriptomes are too thin to say anything)
Hits are listed with identity and query coverage. A real NRAMP matches the polychaete queries at ~50-65%
over most of their length; bacterial MntH contaminants match at ~30%.
Run from gene_family_search ('general' env; needs internet; remote BLAST, a few minutes per taxon):
  python3 nramp_oligo.py > nramp_oligo.txt
"""
import subprocess, urllib.request, os, time

TAXA = ["Lumbriculus variegatus", "Tubifex tubifex", "Limnodrilus hoffmeisteri", "Pristina leidyi",
        "Enchytraeus albidus", "Enchytraeus crypticus"]
Q = {"DMT1_human": "P49281", "NRAMP_Capitella": "R7VCE5", "NRAMP_Dimorphilus": "A0A7I8VM15", "SPCA1_human_control": "P98194"}
os.makedirs("nramp_oligo_tmp", exist_ok=True)
for name, acc in Q.items():
    f = f"nramp_oligo_tmp/{name}.faa"
    if not os.path.exists(f):
        txt = urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=120).read().decode()
        open(f, "w").write(f">{name}\n" + "".join(txt.split("\n")[1:]) + "\n")
for taxon in TAXA:
    print(f"\n===== {taxon} (tsa_nt)", flush=True)
    for name in Q:
        for attempt in range(3):
            r = subprocess.run(["tblastn", "-remote", "-db", "tsa_nt", "-query", f"nramp_oligo_tmp/{name}.faa",
                                "-entrez_query", f"{taxon}[Organism]", "-evalue", "1e-10", "-max_target_seqs", "5",
                                "-outfmt", "6 sseqid pident length qstart qend qlen evalue bitscore stitle"],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if r.returncode == 0: break
            print(f"   retry {name}: {r.stderr.strip()[:120]}", flush=True); time.sleep(20)
        best = {}
        for l in r.stdout.splitlines():
            s, p, ln, qs, qe, ql, ev, bs, title = l.split("\t")
            v = best.setdefault(s, [0, 0, 0.0, int(ql), title, set()])
            v[0] += int(ln); v[2] = max(v[2], float(bs)); v[5].update(range(int(qs), int(qe) + 1))
            v[1] = max(v[1], float(p))
        if not best:
            print(f"   {name:22s} no hit (e <= 1e-10)", flush=True); continue
        for s, (ln, p, bs, ql, title, cov) in sorted(best.items(), key=lambda kv: -kv[1][2])[:3]:
            print(f"   {name:22s} {s:28s} best HSP {p:5.1f}%  query covered {len(cov) / ql:4.0%}  "
                  f"bits {bs:6.0f}  {title[:60]}", flush=True)
print("\ndone")
