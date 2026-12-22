#!/usr/bin/env python3
"""
mt_est_tree.py - name the genomic MTs by the original earthworm MT ESTs (wMT-1/2/3 labels from Karpov et al. 2026).

  1. Downloads the L. rubellus EST records that carry the original wMT labels (CF accessions, NCBI nuccore) and
     translates each: the stop-free stretch with the most Cys (from the first Met when there is one), since some
     ESTs are partial.
  2. Identity of the six genomic MT proteins (CW and DP; chr1, chr4, chr5) to every EST protein (blastp), summarised
     per wMT label: best and median identity.
  3. Tree: MAFFT, trimAl, IQ-TREE (ModelFinder, 1,000 ultrafast bootstraps) of the EST proteins + genomic MTs
     (+ the BAC MT proteins if mt_locus_check/ is present), for a supplementary figure.
  4. BAC check (if mt_locus_check/bacs_clean.fa exists): nucleotide identity between the four BACs (blastn), to see
     whether the L. rubellus BACs Lr13H12 and Lr6F14 look like L. rubellus or like the E. fetida BACs.
Light; needs internet, blastp/blastn, mafft, trimal, iqtree. Run from gene_family_search (after mt_locus_check.py):
  python3 mt_est_tree.py | tee mt_est_tree.txt
"""
import collections, itertools, os, re, shutil, subprocess, sys, urllib.request

LAB = {"wMT-1": "CF610460 CF611029 CF611322 CF611601 CF610588 CF611214",
       "wMT-2": "CF610394 CF611058 CF611076 CF611123 CF611386 CF610723 CF610322 CF610159 CF611413 CF798856 CF611525",
       "wMT-3": "CF809935 CF426698 CF416608 CF611165 CF839216"}
ACC = {a: k for k, v in LAB.items() for a in v.split()}
GEN = {"CW_chr1": "MADALNTQCCGNKTCPREGSKCVCTNCKCSKGECLPNCKKLCCADAEKGAQGKCGNASCKCGAACKCSAGSCASGCKKGCCAD",
       "DP_chr1": "MADALNTQCCGNKTCPREGSKCACTNCKCSKGECLPNCKKLCCADAEKGAQGKCGNAGCKCGAACKCSAGSCASGCKKGCCAD",
       "CW_chr4": "MADAFNTQCCGNKTCPREGSTCACSKCRCPKDDCAPNCKKLCCADAQCGNAGCSCGAACKCAAGSCASGCKKGCCGD",
       "DP_chr4": "MADAFNTQCCGNKTCPREGSACACSKCRCLKDDCAPNCKKLCCADAQCGNAGCSCGAACKCAAGSCASGCKKGCCGD",
       "CW_chr5": "MADAAVSCNKLTKCCGKASCPREGSKCVCTNCKCVKGECLPNCDKDCCGATEQCASKCGNSNCKCGADCKCTPGQCTTECAKGCCE",
       "DP_chr5": "MADAAVPCNKLTKCCGKTSCPREGSKCVCTNCKCVKGECLPNCDKDCCGATEQCASKCGNANCKCGADCKCAAGQCTTECAKGCCE"}
# CW chr1 position 43 is the CW assembly Trp; Cys in all CW transcripts, so Cys is used here
OUT = "mt_est_tree"; os.makedirs(OUT, exist_ok=True)
O = lambda f: os.path.join(OUT, f)
say = lambda *x: print(*x, flush=True)
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = {x + y + z: AA[i] for i, (x, y, z) in enumerate(itertools.product("TCAG", repeat=3))}
tr = lambda s: "".join(COD.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "mt_est_tree"}), timeout=120) as r:
        return r.read().decode()

# ================= 1. ESTs =================
say("================ 1. EST records and their MT ORFs")
if not os.path.exists(O("ests.fna")):
    open(O("ests.fna"), "w").write(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id="
                                       + ",".join(ACC) + "&rettype=fasta&retmode=text"))
ests, cur = {}, None
for l in open(O("ests.fna")):
    if l.startswith(">"): cur = l[1:].strip(); ests[cur] = ""
    elif cur: ests[cur] += l.strip().upper()
prots = {}
for h, s in ests.items():
    acc = h.split()[0].split(".")[0]
    best = ""
    for seq in (s, rc(s)):
        for fr in range(3):
            for m in re.finditer(r"[^*]+", tr(seq[fr:])):
                seg = m.group(); k = seg.find("M"); seg = seg[k:] if k >= 0 and len(seg) - k >= 40 else seg
                if (seg.count("C"), len(seg)) > (best.count("C"), len(best)): best = seg
    lab = ACC.get(acc, "?")
    prots[f"{acc}_{lab}"] = best
    say(f"   {acc} ({lab}): {len(s)} nt -> {len(best)} aa, {best.count('C')} Cys | {h[:70]}")
with open(O("est_proteins.faa"), "w") as fh:
    for k, v in prots.items(): fh.write(f">{k}\n{v}\n")
with open(O("genomic.faa"), "w") as fh:
    for k, v in GEN.items(): fh.write(f">{k}\n{v}\n")

# ================= 2. identity per label =================
say("\n================ 2. genomic MTs vs EST proteins (blastp identity)")
r = subprocess.run(["blastp", "-query", O("genomic.faa"), "-subject", O("est_proteins.faa"), "-seg", "no", "-evalue", "1e-3",
                    "-outfmt", "6 qseqid sseqid pident length qlen slen bitscore"], stdout=subprocess.PIPE, text=True).stdout
tab = collections.defaultdict(lambda: collections.defaultdict(list))
seen = set()
for l in r.splitlines():
    q, s, pid, ln, ql, sl, bs = l.split("\t")
    if (q, s) in seen: continue
    seen.add((q, s))
    tab[q][s.rsplit("_", 1)[1]].append((float(pid), int(ln), s))
say(f"   {'genomic':<9}" + "".join(f"{lab:>34}" for lab in LAB))
for q in GEN:
    cells = []
    for lab in LAB:
        v = sorted(tab[q][lab], reverse=True)
        cells.append(f"best {v[0][0]:5.1f}% med {v[len(v) // 2][0]:5.1f}% (n={len(v)})" if v else "-")
    say(f"   {q:<9}" + "".join(f"{c:>34}" for c in cells))
say("   (best = highest identity to any EST with that label; med = median over that label's ESTs)")

# ================= 3. tree =================
IQ = shutil.which("iqtree2") or shutil.which("iqtree3") or shutil.which("iqtree")
if IQ and shutil.which("mafft") and shutil.which("trimal"):
    say("\n================ 3. tree (MAFFT, trimAl, IQ-TREE)")
    seqs = dict(prots); seqs.update(GEN)
    bacp = os.path.join("mt_locus_check", "ref_mt.faa")
    if os.path.exists(bacp):
        cur = None
        for l in open(bacp):
            if l.startswith(">"):
                acc = l[1:].split()[0]; cur = f"BAC_{acc}" if acc.startswith("XQW") else None
                if cur: seqs[cur] = ""
            elif cur: seqs[cur] += l.strip()
    with open(O("tree_in.faa"), "w") as fh:
        for k, v in seqs.items():
            if len(v) >= 40: fh.write(f">{k}\n{v}\n")
    with open(O("tree.aln"), "w") as fh:
        subprocess.run(["mafft", "--auto", "--quiet", O("tree_in.faa")], stdout=fh, check=True)
    subprocess.run(["trimal", "-in", O("tree.aln"), "-out", O("tree.trim.aln"), "-automated1"], check=True)
    subprocess.run([IQ, "-s", O("tree.trim.aln"), "-m", "MFP", "-B", "1000", "-T", "2", "--prefix", O("mt"), "-redo", "--quiet"],
                   check=True)
    say(f"   tree: {O('mt.treefile')}")
else:
    say("\n(tree skipped: mafft, trimal or iqtree not found)")

# ================= 4. BAC nucleotide identity =================
bf = os.path.join("mt_locus_check", "bacs_clean.fa")
if os.path.exists(bf):
    say("\n================ 4. BAC vs BAC (blastn): aligned length and identity")
    names = [l[1:].split()[0] for l in open(bf) if l.startswith(">")]
    seqs, cur = {}, None
    for l in open(bf):
        if l.startswith(">"): cur = l[1:].split()[0]; seqs[cur] = ""
        else: seqs[cur] += l.strip()
    for x, y in itertools.combinations(names, 2):
        open(O("x.fa"), "w").write(f">x\n{seqs[x]}\n"); open(O("y.fa"), "w").write(f">y\n{seqs[y]}\n")
        out = subprocess.run(["blastn", "-query", O("x.fa"), "-subject", O("y.fa"), "-evalue", "1e-20",
                              "-outfmt", "6 pident length"], stdout=subprocess.PIPE, text=True).stdout.splitlines()
        hs = [(float(a), int(b)) for a, b in (l.split("\t") for l in out)]
        tot = sum(b for _, b in hs)
        say(f"   {x} vs {y}: {tot:,} bp aligned in HSPs (e < 1e-20), identity {sum(a * b for a, b in hs) / max(1, tot):.1f}%")
    say("   (same species: long stretches at >= 95%; L. rubellus vs E. fetida: short, gene-only HSPs at much lower identity)")
say("\ndone")
