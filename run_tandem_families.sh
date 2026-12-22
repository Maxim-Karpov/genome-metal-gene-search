#!/bin/bash
# run_tandem_families.sh - AOX and HSP reruns with tandem-array settings (merge gap and flank 5 kb, as for
# ferritin), on CW, DP and G chromosomes, their unplaced contigs and the other haplotypes, into <fam>T_<genome>,
# <fam>T_<genome>_unpl and <fam>T_<genome>alt_unpl. With the 20 kb merge gap of run_v2_families.sh, neighbouring
# genes in the chr17 AOX cluster, the g13639/g13640 pair and the g620/g627 HSP pair were merged into one model in
# some genomes. Run from ~/Projects/Genomes/gene_family_search after run_unplaced_families.sh (reuses unplaced_*.fa):
#   bash run_tandem_families.sh 2>&1 | tee run_tandem_families.log
#   python3 compare_families.py AOXT HSPT | tee compare_tandem.txt
P=${GENOMES:-$HOME/Projects/Genomes}
OPTS="--word-size 3 --seg --evalue 1e-5 --min-percent 35 --merge-gap 5000 --flank 5000 --max-intron 30000"
run () {  # run <out> <queries> <genome> [gff]
  out=$1; q=$2; gen=$3; gff=$4
  if [ -s "$out/models.tsv" ] || [ -s "$out/tblastn_hits.tsv" ]; then echo "== $out: done already, skipped"; return; fi
  echo "== $out started $(date +%H:%M)"
  python3 mt_genome_search.py --genome "$gen" ${gff:+--gff "$gff"} --proteins "$q" --out "$out" --threads 4 $OPTS
  echo "== $out finished $(date +%H:%M): $( [ -s $out/models.tsv ] && echo $(($(wc -l < $out/models.tsv) - 1)) || echo 0 ) models"
}
for f in AOX:AOX_proteins.faa HSP:HSP_proteins.faa; do
  fam=${f%%:*}; q=${f#*:}
  run ${fam}T_CW $q $P/chromosomes/genome_softmasked.fa $P/BRAKER_results/braker.gff3.gz
  run ${fam}T_DP $q $P/DP_chromosomes/DP_genome.fa $P/DP_chromosomes/braker_DP_liftoff.gff3_polished
  run ${fam}T_G  $q $P/G_chromosomes/G_chr_softmasked.fa $P/G_chromosomes/braker_G_liftoff.gff3_polished
  run ${fam}T_CW_unpl $q unplaced_CW.fa
  run ${fam}T_G_unpl $q unplaced_G.fa
  run ${fam}T_CWalt_unpl $q unplaced_CWalt.fa
  run ${fam}T_Galt_unpl $q unplaced_Galt.fa
done
echo "== all done $(date +%H:%M)"
