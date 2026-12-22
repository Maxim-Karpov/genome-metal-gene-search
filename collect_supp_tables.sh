#!/bin/bash
# collect_supp_tables.sh (v2, slim) - bundle the files needed to build Supplementary Tables 1-6 and 10 of the
# metal-gene paper into supp_tables_input.tar.gz, to upload to Claude.
#
# Run on the LAPTOP, from the gene-family search folder:
#   cd ~/Projects/Genomes/gene_family_search
#   bash collect_supp_tables.sh
# Optional arguments: [search folder, default .] [where to look for trees and NRAMP survey files, default ~/Projects]
#
# v2 keeps only named result files (v1 copied whole folders and came to 141 MB):
#   searches/<folder>/   models.tsv, all_models_before_merging.tsv, proteins.faa, models.gff3
#   top/                 query protein files (*.faa), run scripts (*.sh), small tables and check outputs (*.tsv, *.txt)
#   compare_families/    the CW/DP/G comparison tables (*.tsv)
#   trees/<folder>/      .iqtree reports, .treefile/.contree trees, and the alignment each run used
#   survey/              NRAMP survey hit tables
#   manifest_*.tsv       lists of everything there (names and sizes only), so missing pieces can be located
# Any single file over 5 MB is skipped and listed in skipped.tsv instead.
set -u
SRC=${1:-.}
LOOK=${2:-$HOME/Projects}
OUT=supp_tables_input
MAXB=5000000

rm -rf "$OUT" "$OUT.tar.gz"
mkdir -p "$OUT/searches" "$OUT/top" "$OUT/trees" "$OUT/survey"
: > "$OUT/skipped.tsv"

take () {  # take <file> <destination folder>: copy if under 5 MB, otherwise note it
  local s
  s=$(stat -c %s "$1")
  if [ "$s" -le $MAXB ]; then cp "$1" "$2/"; else printf '%s\t%s\n' "$s" "$1" >> "$OUT/skipped.tsv"; fi
}

echo "== manifests"
find "$SRC" -maxdepth 3 -type f -not -path "*/$OUT/*" -printf '%s\t%p\n' 2>/dev/null | sort -k2 > "$OUT/manifest_search_folder.tsv"
find "$LOOK" -maxdepth 6 -type f \( -name '*.iqtree' -o -name '*.treefile' \) -printf '%s\t%p\n' 2>/dev/null \
    | sort -k2 > "$OUT/manifest_trees.tsv"

echo "== search folders"
n=0
for d in "$SRC"/*/; do
  [ -f "$d/models.tsv" ] || continue
  name=$(basename "$d")
  mkdir -p "$OUT/searches/$name"
  for f in models.tsv all_models_before_merging.tsv proteins.faa models.gff3; do
    [ -f "$d/$f" ] && take "$d/$f" "$OUT/searches/$name"
  done
  n=$((n + 1))
done
echo "   $n search folders"

echo "== top-level query files, scripts and check outputs"
for f in "$SRC"/*.faa "$SRC"/*.sh "$SRC"/*.tsv "$SRC"/*.txt; do
  [ -f "$f" ] && take "$f" "$OUT/top"
done
echo "   $(ls "$OUT/top" | wc -l) files"

if [ -d "$SRC/compare_families" ]; then
  mkdir -p "$OUT/compare_families"
  for f in "$SRC"/compare_families/*.tsv; do [ -f "$f" ] && take "$f" "$OUT/compare_families"; done
  echo "== compare_families: $(ls "$OUT/compare_families" | wc -l) tables"
else
  echo "== compare_families folder not found"
fi

echo "== trees (looking under $LOOK)"
find "$LOOK" -maxdepth 6 -type f -name '*.iqtree' 2>/dev/null | sort | while read -r iq; do
  td=$(dirname "$iq")
  dest="$OUT/trees/$(echo "$td" | sed "s|^$LOOK/||; s|/|__|g")"
  mkdir -p "$dest"
  take "$iq" "$dest"
  stem=${iq%.iqtree}
  for ext in treefile contree; do [ -f "$stem.$ext" ] && take "$stem.$ext" "$dest"; done
  aln=$(grep -m1 '^Input file name:' "$iq" | sed 's/^Input file name: *//')
  if [ -n "$aln" ]; then
    case "$aln" in /*) ;; *) aln="$td/$aln" ;; esac
    [ -f "$aln" ] && take "$aln" "$dest"
  fi
done
echo "   $(find "$OUT/trees" -name '*.iqtree' | wc -l) IQ-TREE runs"

echo "== NRAMP survey files"
find "$LOOK" -maxdepth 6 -type f \( -iname '*wgs_hit*' -o -iname '*hittable*' -o -iname '*pata_check*' \) 2>/dev/null \
  | while read -r f; do take "$f" "$OUT/survey"; done
echo "   $(ls "$OUT/survey" | wc -l) files"

tar czf "$OUT.tar.gz" "$OUT"
echo "== sizes by part:"
du -sh "$OUT"/*/ | sort -h
echo "== skipped (over 5 MB): $(wc -l < "$OUT/skipped.tsv") files, listed in $OUT/skipped.tsv"
echo "== done: $OUT.tar.gz ($(du -h "$OUT.tar.gz" | cut -f1)). Upload this file."
