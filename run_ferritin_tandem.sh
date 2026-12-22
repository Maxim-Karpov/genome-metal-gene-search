#!/bin/bash
# run_ferritin_tandem.sh - ferritin rerun with the tandem-array settings the paper's ferritin counts came from
# (--merge-gap 5000 --flank 5000 --max-intron 15000), on CW, DP and G chromosomes, their unplaced contigs and the
# other haplotypes, into ferritinT_<genome>, ferritinT_<genome>_unpl and ferritinT_<genome>alt_unpl. The earlier
# ferritin folders used --merge-gap 50000, which merged the DP g18829-g18832 copies into one model.
# Run from ~/Projects/Genomes/gene_family_search after run_unplaced_families.sh (it reuses unplaced_*.fa):
#   bash run_ferritin_tandem.sh 2>&1 | tee run_ferritin_tandem.log
#   python3 compare_families.py ferritinT
P=${GENOMES:-$HOME/Projects/Genomes}
OPTS="--word-size 3 --seg --evalue 1e-3 --merge-gap 5000 --flank 5000 --max-intron 15000"
run () {  # run <out> <genome> [gff]
  out=$1; gen=$2; gff=$3
  if [ -s "$out/models.tsv" ] || [ -s "$out/tblastn_hits.tsv" ]; then echo "== $out: done already, skipped"; return; fi
  echo "== $out started $(date +%H:%M)"
  python3 mt_genome_search.py --genome "$gen" ${gff:+--gff "$gff"} --proteins ferritin_queries.faa --out "$out" --threads 4 $OPTS
  echo "== $out finished $(date +%H:%M): $( [ -s $out/models.tsv ] && echo $(($(wc -l < $out/models.tsv) - 1)) || echo 0 ) models"
}
run ferritinT_CW $P/chromosomes/genome_softmasked.fa $P/BRAKER_results/braker.gff3.gz
run ferritinT_DP $P/DP_chromosomes/DP_genome.fa $P/DP_chromosomes/braker_DP_liftoff.gff3_polished
run ferritinT_G  $P/G_chromosomes/G_chr_softmasked.fa $P/G_chromosomes/braker_G_liftoff.gff3_polished
run ferritinT_CW_unpl unplaced_CW.fa
run ferritinT_G_unpl unplaced_G.fa
run ferritinT_CWalt_unpl unplaced_CWalt.fa
run ferritinT_Galt_unpl unplaced_Galt.fa
echo "== all done $(date +%H:%M)"
