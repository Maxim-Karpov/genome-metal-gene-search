#!/usr/bin/env bash
# tree_nramp_clean.sh - tidied SLC11 tree for Figure 3B.
# Changes from tree_nramp.sh:
#   - sequences shorter than 150 aa are dropped (short WGS fragments destabilised the first tree);
#   - the Hirudo nipponia TSA sequence (nramp_leech_prot.faa, a mammalian DMT1 contaminant) is left out;
#   - extra eukaryotic references from pata/ref/ (longest NRAMP of each): Lottia, oyster, Daphnia, zebrafish.
# Reuses tree_nramp/refs_raw.faa (no new download). Output: tree_nramp/slc11_clean.* (first tree is kept).
# Run from gene_family_search with the 'general' env active.
set -euo pipefail
OUT=tree_nramp
MINLEN=150
[ -s $OUT/refs_raw.faa ] || { echo "run tree_nramp.sh first (needs $OUT/refs_raw.faa)"; exit 1; }
IQ=$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)

python3 - "$OUT" "$MINLEN" <<'EOF'
import os, re, sys
out, minlen = sys.argv[1], int(sys.argv[2])
def records(p):
    n, s = None, []
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            if n: yield n, "".join(s)
            n, s = l[1:], []
        elif l: s.append(l)
    if n: yield n, "".join(s)
seen, rows, labels, dropped = set(), [], [], []
def add(label, header, seq):
    seq = seq.replace("*", "").replace("U", "C").replace("-", "")
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)[:48]
    if len(seq) < minlen:
        dropped.append(f"{label} ({len(seq)} aa)"); return
    base, k = label, 2
    while label in seen:
        label = f"{base}_{k}"; k += 1
    seen.add(label); rows.append((label, seq)); labels.append((label, header))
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
for path, tag in (("nramp_annelid.faa", "POLY"), ("worm_wgs_hits.faa", "WGS"), ("G_proteins.faa", "G")):
    if not os.path.exists(path):
        print(f"  (skipping {path}: not found)"); continue
    for h, s in records(path):
        add(f"{tag}_{h.split()[0]}", h, s)
# extra eukaryotes: longest NRAMP-domain protein per organism
for f, tag in (("limpet_Lottia", "Lgig"), ("oyster", "Cgig"), ("waterflea_Daphnia", "Dpul"), ("zebrafish", "Drer")):
    p = f"pata/ref/{f}.faa"
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        print(f"  (skipping {p})"); continue
    h, s = max(records(p), key=lambda r: len(r[1]))
    acc = h.split("|")[1] if "|" in h else h.split()[0]
    add(f"{tag}_NRAMP_{acc}", h, s)
with open(f"{out}/slc11_clean.faa", "w") as f:
    for lab, s in rows: f.write(f">{lab}\n{s}\n")
with open(f"{out}/labels_clean.tsv", "w") as f:
    for lab, h in labels: f.write(f"{lab}\t{h}\n")
print(f"  {len(rows)} sequences kept; dropped (< {minlen} aa): " + (", ".join(dropped) or "none"))
EOF

echo "aligning ..."
mafft --auto --quiet $OUT/slc11_clean.faa > $OUT/slc11_clean.aln
trimal -in $OUT/slc11_clean.aln -out $OUT/slc11_clean.trim.aln -automated1
echo "building the tree (IQ-TREE, model finder + 1000 ultrafast bootstraps) ..."
$IQ -s $OUT/slc11_clean.trim.aln -m MFP -B 1000 -T 2 --prefix $OUT/slc11_clean -redo --quiet
echo "done: $OUT/slc11_clean.treefile"
grep -m1 "Best-fit model" $OUT/slc11_clean.iqtree || true
