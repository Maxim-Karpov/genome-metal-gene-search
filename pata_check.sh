#!/usr/bin/env bash
# pata_check.sh - are the Patagoniobdella TSA NRAMP fragments leech genes or blood-meal (vertebrate) contamination?
# Compares each fragment with NRAMP/DMT1 (Pfam PF01566) from vertebrates, molluscs, polychaetes and the leech
# Helobdella robusta (full genome in UniProt). A leech gene should sit closest to the invertebrates;
# a blood-meal transcript sits closest to one vertebrate (fish, frog, bird or mammal) at 85-95%.
# Run from gene_family_search (needs internet for UniProt, then blastp). Output: pata_check.txt
set -euo pipefail
mkdir -p pata/ref
U="https://rest.uniprot.org/uniprotkb/stream?format=fasta&query="
declare -A ORG=( [human]=9606 [mouse]=10090 [cow]=9913 [chicken]=9031 [frog_Xtrop]=8364 [zebrafish]=7955
                 [turtle_Chrysemys]=8479 [oyster]=29159 [limpet_Lottia]=225164 [leech_Helobdella]=6412
                 [snail_Biomphalaria]=6526 [snail_Pomacea]=400727 [snail_Aplysia]=6500 [snail_Lymnaea]=6523
                 [fly_Drosophila]=7227 [mosquito_Aedes]=7159 [midge_Polypedilum]=319348 [midge_Chironomus]=315576
                 [waterflea_Daphnia]=6669 [amphipod_Hyalella]=294128 [mayfly_Cloeon]=197152 )
for n in "${!ORG[@]}"; do
  curl -s "${U}xref:pfam-PF01566+AND+organism_id:${ORG[$n]}" > pata/ref/$n.faa
  echo "$n: $(grep -c '>' pata/ref/$n.faa || true) NRAMP-domain proteins"
done
# polychaetes from the tree set
python3 - <<'EOF'
out = open("pata/ref/polychaetes.faa", "w"); keep = False
for l in open("tree_nramp/slc11.faa"):
    if l.startswith(">"): keep = l.startswith(">POLY_")
    if keep: out.write(l)
EOF
echo "polychaetes: $(grep -c '>' pata/ref/polychaetes.faa)"
{
echo "best identity of each Patagoniobdella fragment to each group (pident / aligned aa / bitscore)"
for q in $(grep '>' pata/worm_wgs_hits.faa | cut -c2-); do
  echo "== $q"
  python3 - "$q" > pata/q.faa <<'EOF'
import sys
q = sys.argv[1]; on = False
for l in open("pata/worm_wgs_hits.faa"):
    if l.startswith(">"): on = l[1:].strip() == q
    if on: print(l.rstrip())
EOF
  for f in pata/ref/*.faa; do
    [ -s "$f" ] || { echo "   $(basename $f .faa): none in UniProt"; continue; }
    blastp -query pata/q.faa -subject "$f" -outfmt "6 sseqid pident length bitscore" -max_hsps 1 2>/dev/null \
      | sort -t$'\t' -k4,4gr | head -1 | awk -v g="$(basename $f .faa)" -F'\t' '{printf "   %-18s %5.1f%%  %4s aa  %6s  %s\n", g, $2, $3, $4, $1}'
  done | sort -k2,2gr
done
} | tee pata_check.txt
