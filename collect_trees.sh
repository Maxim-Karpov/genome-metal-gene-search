#!/bin/bash
# collect_trees.sh - the tree inputs and search-script defaults needed for Supplementary Tables 1, 3 and 10.
# Run on the LAPTOP from the gene-family search folder:
#   cd ~/Projects/Genomes/gene_family_search
#   bash collect_trees.sh
# Makes tree_inputs.tar.gz (a few MB): for every tree folder, the unaligned FASTA, the untrimmed and trimmed
# alignments, the IQ-TREE log and report; the tree-building scripts; and the help text of mt_genome_search.py.
set -u
OUT=tree_inputs
rm -rf "$OUT" "$OUT.tar.gz"; mkdir -p "$OUT"
for d in tree_* mt_est_tree plac8 ../MTF/Phylogenetics; do
  [ -d "$d" ] && [ "$d" != "$OUT" ] || continue
  dest="$OUT/$(echo "$d" | sed 's|^\.\./||; s|/|__|g')"; mkdir -p "$dest"
  find "$d" -maxdepth 1 -type f -size -5M \( -name '*.faa' -o -name '*.fa' -o -name '*.fasta' -o -name '*.aln' \
      -o -name '*.log' -o -name '*.iqtree' -o -name '*.tsv' -o -name '*.txt' \) -exec cp {} "$dest/" \;
done
for f in tree*.sh *tree*.py ../MTF/Phylogenetics/*.sh; do [ -f "$f" ] && cp "$f" "$OUT/"; done
python3 mt_genome_search.py --help > "$OUT/mt_genome_search_help.txt" 2>&1
tar czf "$OUT.tar.gz" "$OUT"
du -sh "$OUT"/* | sort -h | tail -20
echo "== done: $OUT.tar.gz ($(du -h "$OUT.tar.gz" | cut -f1)). Upload this file."
