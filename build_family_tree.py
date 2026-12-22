#!/usr/bin/env python3
"""
build_family_tree.py - one ML tree for a gene family: worm models from every genome + UniProt references.

Worm proteins: every folder named <family>_<genome>[_suffix] in the working directory
(e.g. zip_CW, zip_DP_all, zip_G), file proteins.faa + models.tsv from mt_genome_search.py.
The genome is the part after the family name (CW, DP, G; "_all" etc. is ignored), so a new
genome needs no change here: make zip_G/ with mt_genome_search.py and re-run the same command.

Tip labels:  <genome>_chr<N>_<Mb>_<BRAKER gene or model id>   e.g. CW_chr1_50.21_g1539
References:  --ref TAG="<UniProt query>"  (repeatable), e.g.
             --ref Hsap="xref:pfam-PF02535 AND organism_id:9606 AND reviewed:true"
             labels become TAG_<gene name>_<accession>.
Filters:     proteins shorter than --min-len (default 150 aa) or with internal stops are dropped
             and listed, so fragments do not destabilise the tree.
Pipeline:    MAFFT --auto -> trimAl -automated1 -> IQ-TREE -m MFP -B 1000 -T <threads>
Outputs in tree_<family>/ :
  <family>.faa, labels.tsv (label, source, lineage, chrom, start, length, braker gene, header),
  <family>.aln, <family>.trim.aln, <family>.treefile, <family>.iqtree, refs_raw.faa

Example (Figure 4A, ZIP):
  python3 build_family_tree.py --family zip \
    --ref Hsap="xref:pfam-PF02535 AND organism_id:9606 AND reviewed:true" \
    --ref Dmel="xref:pfam-PF02535 AND organism_id:7227 AND reviewed:true" \
    --ref Cele="xref:pfam-PF02535 AND organism_id:6239 AND reviewed:true" \
    --ref Ctel="xref:pfam-PF02535 AND organism_id:283909"
Memory-light: only protein files are read. Needs mafft, trimal, iqtree2/iqtree3/iqtree, internet for UniProt.
"""
import argparse, csv, glob, os, re, shutil, subprocess, sys, time, urllib.parse, urllib.request

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--family", required=True, help="folder prefix, e.g. zip -> zip_CW, zip_DP_all, zip_G")
ap.add_argument("--ref", action="append", default=[], help='TAG="UniProt query" (repeatable)')
ap.add_argument("--extra", action="append", default=[], help="TAG=file.faa extra local proteins (repeatable)")
ap.add_argument("--add-folders", nargs="*", default=[], help="extra mt_genome_search folders to include as worm "
                "proteins, e.g. zip4L_CW zip4L_DP (genome = the part after the last underscore)")
ap.add_argument("--exclude", help="regular expression: drop worm tips whose label matches (e.g. superseded fragments)")
ap.add_argument("--keep", help="file of worm tip labels (one per line): only these worm models go in the tree "
                "(e.g. hsp70_keep.txt from hsp_split.py); references are not affected")
ap.add_argument("--min-len", type=int, default=150)
ap.add_argument("--threads", type=int, default=2)
ap.add_argument("--out", help="output folder (default tree_<family>)")
ap.add_argument("--no-tree", action="store_true", help="stop after writing the FASTA (to inspect it first)")
a = ap.parse_args()
out = a.out or f"tree_{a.family}"
os.makedirs(out, exist_ok=True)

def records(path):
    n, s = None, []
    with open(path) as fh:
        for l in fh:
            l = l.rstrip()
            if l.startswith(">"):
                if n is not None: yield n, "".join(s)
                n, s = l[1:], []
            elif l: s.append(l)
    if n is not None: yield n, "".join(s)

def chrom_name(c):
    m = re.match(r"OX2438(\d\d)", c)
    return f"chr{int(m.group(1)) - 10}" if m else re.sub(r"[^A-Za-z0-9]", "", c)[:12]

seen, rows, labels, dropped = set(), [], [], []
keep = {l.strip() for l in open(a.keep) if l.strip()} if a.keep else None
def add(label, seq, meta):
    seq = seq.replace("-", "")
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)[:48]
    if "*" in seq.rstrip("*") or len(seq.rstrip("*")) < a.min_len:
        dropped.append(f"{label} ({len(seq)} aa{', internal stop' if '*' in seq.rstrip('*') else ''})"); return
    seq = seq.rstrip("*").replace("U", "C")
    base, k = label, 2
    while label in seen:
        label = f"{base}_{k}"; k += 1
    seen.add(label); rows.append((label, seq)); labels.append([label] + meta)

# ---- worm models from every <family>_<genome> folder ----
folders = sorted(d for d in glob.glob(f"{a.family}_*") if os.path.isdir(d) and os.path.exists(os.path.join(d, "proteins.faa")))
folders += [d for d in a.add_folders if os.path.exists(os.path.join(d, "proteins.faa"))]
if not folders:
    sys.exit(f"no {a.family}_*/proteins.faa folders found in {os.getcwd()}")
for d in folders:
    genome = d[len(a.family) + 1:].split("_")[0] if d.startswith(a.family + "_") else d.rstrip("/").split("_")[-1]
    meta = {}
    tsv = os.path.join(d, "models.tsv")
    if os.path.exists(tsv):
        with open(tsv) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                meta[r["model_id"]] = r
    n0 = len(rows)
    for h, s in records(os.path.join(d, "proteins.faa")):
        mid = h.split()[0]
        r = meta.get(mid, {})
        m = re.search(r"(\S+):(\d+)-(\d+)", h)
        chrom = r.get("chrom") or (m.group(1) if m else "?")
        start = int(r.get("start") or (m.group(2) if m else 0))
        bg = (r.get("braker_gene") or "none").split(";")[0]
        tag = bg if bg not in ("none", "") else mid.replace("mt_model_", "m")
        lab = f"{genome}_{chrom_name(chrom)}_{start / 1e6:.2f}_{tag}"
        if keep is not None and lab not in keep:
            continue
        if a.exclude and re.search(a.exclude, lab):
            dropped.append(f"{lab} (excluded)"); continue
        add(f"{genome}_{chrom_name(chrom)}_{start / 1e6:.2f}_{tag}", s,
            [d, genome, chrom, str(start), str(len(s)), r.get("braker_gene", ""), h])
    print(f"  {d}: {len(rows) - n0} proteins kept (genome {genome})")

# ---- UniProt references ----
U = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query="
raw = []
for spec in a.ref:
    tag, q = spec.split("=", 1)
    url = U + urllib.parse.quote(q.strip().strip('"'))
    txt = ""
    for k in range(3):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                txt = r.read().decode(); break
        except Exception as e:
            time.sleep(3 * (k + 1)); err = e
    if not txt:
        print(f"  WARNING: UniProt query failed for {tag}: {q}"); continue
    raw.append(txt)
    tmp = os.path.join(out, f"_ref_{tag}.faa"); open(tmp, "w").write(txt)
    n0 = len(rows)
    for h, s in records(tmp):
        acc = h.split("|")[1] if "|" in h else h.split()[0]
        gn = re.search(r"GN=(\S+)", h)
        add(f"{tag}_{gn.group(1) if gn else 'x'}_{acc}", s, [f"UniProt:{tag}", tag, "", "", str(len(s)), "", h])
    os.remove(tmp)
    print(f"  {tag}: {len(rows) - n0} reference proteins")
open(os.path.join(out, "refs_raw.faa"), "w").write("".join(raw))

# ---- extra local files ----
for spec in a.extra:
    tag, path = spec.split("=", 1)
    n0 = len(rows)
    for h, s in records(path):
        add(f"{tag}_{h.split()[0]}", s, [path, tag, "", "", str(len(s)), "", h])
    print(f"  {path}: {len(rows) - n0} proteins")

fa = os.path.join(out, f"{a.family}.faa")
with open(fa, "w") as f:
    for lab, s in rows: f.write(f">{lab}\n{s}\n")
with open(os.path.join(out, "labels.tsv"), "w") as f:
    f.write("label\tsource\tlineage\tchrom\tstart\tlength\tbraker_gene\theader\n")
    for r in labels: f.write("\t".join(r) + "\n")
print(f"{len(rows)} sequences -> {fa}")
print(f"dropped (< {a.min_len} aa or internal stop): " + ("; ".join(dropped) or "none"))
if a.no_tree:
    sys.exit(0)

# ---- align, trim, tree ----
iq = shutil.which("iqtree2") or shutil.which("iqtree3") or shutil.which("iqtree")
for tool in ("mafft", "trimal"):
    if not shutil.which(tool): sys.exit(f"missing {tool}: conda install -c bioconda mafft trimal iqtree")
if not iq: sys.exit("missing iqtree: conda install -c bioconda iqtree")
p = os.path.join(out, a.family)
print("aligning (MAFFT) ...")
with open(p + ".aln", "w") as fh:
    subprocess.run(["mafft", "--auto", "--quiet", "--thread", str(a.threads), fa], stdout=fh, check=True)
subprocess.run(["trimal", "-in", p + ".aln", "-out", p + ".trim.aln", "-automated1"], check=True)
print("tree (IQ-TREE, ModelFinder + 1000 ultrafast bootstraps) ...")
subprocess.run([iq, "-s", p + ".trim.aln", "-m", "MFP", "-B", "1000", "-T", str(a.threads),
                "--prefix", p, "-redo", "--quiet"], check=True)
for l in open(p + ".iqtree"):
    if l.startswith("Best-fit model"):
        print(l.strip()); break
print(f"done: {p}.treefile  and  {out}/labels.tsv")
