#!/usr/bin/env bash
# tree_nramp.sh - SLC11 tree for Figure 3B: eukaryotic NRAMPs vs bacterial MntH, plus the earthworm WGS "hits".
#
# Inputs (all optional except the downloads; files that are missing are skipped):
#   nramp_annelid.faa        polychaete NRAMPs (UniProt)
#   nramp_leech_prot.faa     leech NRAMPs (translated TSA)
#   worm_wgs_hits.faa        earthworm WGS hit regions, translated (Eisenia, Eudrilus ...)
#   G_proteins.faa           later: Glastonbury proteins, if any
# Output folder: tree_nramp/  (refs, alignment, trimmed alignment, IQ-TREE files, label map)
#
# Needs: curl, mafft, iqtree2 (or iqtree), optional trimal. Light: ~60 proteins, a few minutes.
set -euo pipefail
OUT=tree_nramp
mkdir -p $OUT
for t in curl mafft; do command -v $t >/dev/null || { echo "missing $t: conda install -c bioconda mafft iqtree trimal"; exit 1; }; done
IQ=$(command -v iqtree2 || command -v iqtree || true)
[ -n "$IQ" ] || { echo "missing iqtree2: conda install -c bioconda iqtree"; exit 1; }

U="https://rest.uniprot.org/uniprotkb/stream?format=fasta&query="
fetch () { curl -s "${U}$1" ; }
echo "downloading references from UniProt ..."
{
  fetch "(gene_exact:SLC11A1+OR+gene_exact:SLC11A2)+AND+organism_id:9606+AND+reviewed:true"
  fetch "(gene_exact:Mvl)+AND+organism_id:7227"                                   # fly Malvolio
  fetch "(gene_exact:SMF1+OR+gene_exact:SMF2)+AND+organism_id:559292+AND+reviewed:true"   # yeast
  fetch "(gene_exact:nramp-1+OR+gene_exact:smf-1+OR+gene_exact:smf-3)+AND+organism_id:6239"   # C. elegans
  fetch "gene_exact:mntH+AND+reviewed:true"                                       # bacterial MntH
} > $OUT/refs_raw.faa
echo "  $(grep -c '>' $OUT/refs_raw.faa) reference sequences"

python3 - "$OUT" <<'EOF'
import os, re, sys
out = sys.argv[1]
def records(p):
    n, s = None, []
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            if n: yield n, "".join(s)
            n, s = l[1:], []
        elif l: s.append(l)
    if n: yield n, "".join(s)
seen, rows, labels = set(), [], []
def add(label, header, seq):
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)[:48]
    base, k = label, 2
    while label in seen:
        label = f"{base}_{k}"; k += 1
    seen.add(label); rows.append((label, seq.replace("*", "").replace("U", "C"))); labels.append((label, header))
# UniProt references: Org_ENTRY_ACC, MntH capped at 25 (one per genus) to keep the tree readable
mnth_genera = set()
for h, s in records(f"{out}/refs_raw.faa"):
    m = re.match(r"(?:sp|tr)\|(\w+)\|(\w+)", h)
    os_ = re.search(r"OS=(\S+)\s+(\S+)", h)
    gen, sp = (os_.group(1), os_.group(2)) if os_ else ("x", "x")
    gn = re.search(r"GN=(\S+)", h)
    if gn and gn.group(1).lower() == "mnth":
        if gen in mnth_genera or len(mnth_genera) >= 25: continue
        mnth_genera.add(gen)
        add(f"MntH_{gen}_{m.group(1)}", h, s)
    else:
        add(f"{gen[0]}{sp[:3]}_{(gn.group(1) if gn else m.group(2))}_{m.group(1)}", h, s)
# local files
for path, tag in (("nramp_annelid.faa", "POLY"), ("nramp_leech_prot.faa", "LEECH"),
                  ("worm_wgs_hits.faa", "WGS"), ("G_proteins.faa", "G")):
    if not os.path.exists(path):
        print(f"  (skipping {path}: not found)"); continue
    for h, s in records(path):
        if len(s.replace("-", "")) < 60: continue
        add(f"{tag}_{h.split()[0]}", h, s.replace("-", ""))
    print(f"  added {path}")
with open(f"{out}/slc11.faa", "w") as f:
    for lab, s in rows: f.write(f">{lab}\n{s}\n")
with open(f"{out}/labels.tsv", "w") as f:
    for lab, h in labels: f.write(f"{lab}\t{h}\n")
print(f"  {len(rows)} sequences in {out}/slc11.faa (label map: {out}/labels.tsv)")
EOF

echo "aligning ..."
mafft --auto --quiet $OUT/slc11.faa > $OUT/slc11.aln
if command -v trimal >/dev/null; then
  trimal -in $OUT/slc11.aln -out $OUT/slc11.trim.aln -automated1
else
  echo "  (trimal not found: using the untrimmed alignment)"; cp $OUT/slc11.aln $OUT/slc11.trim.aln
fi
echo "building the tree (IQ-TREE, model finder + 1000 ultrafast bootstraps) ..."
$IQ -s $OUT/slc11.trim.aln -m MFP -B 1000 -T 2 --prefix $OUT/slc11 -redo --quiet
echo "done: $OUT/slc11.treefile  (log: $OUT/slc11.iqtree)"
grep -m1 "Best-fit model" $OUT/slc11.iqtree || true
