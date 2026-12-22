#!/bin/bash
# run_v2_families.sh - the seven families whose DP search settings were lost, rerun on CW, DP and G with one set of
# settings per family, into <family>v2_<genome>. Compare the v2 CW and DP model counts with the old <family>_CW/_DP
# folders to confirm the paper's numbers. Run from ~/Projects/Genomes/gene_family_search in the general env:
#   bash run_v2_families.sh 2>&1 | tee run_v2_families.log
# Folders with models.tsv already present are skipped, so it can be stopped and restarted.
P=${GENOMES:-$HOME/Projects/Genomes}
declare -A GEN=( [CW]=$P/chromosomes/genome_softmasked.fa [DP]=$P/DP_chromosomes/DP_genome.fa
                 [G]=$P/G_chromosomes/G_chr_softmasked.fa )
declare -A GFF=( [CW]=$P/BRAKER_results/braker.gff3.gz [DP]=$P/DP_chromosomes/braker_DP_liftoff.gff3_polished
                 [G]=$P/G_chromosomes/braker_G_liftoff.gff3_polished )
NEAR="--word-size 3 --seg --evalue 1e-5 --min-percent 35 --merge-gap 20000 --flank 20000 --max-intron 30000"   # L. rubellus / close queries
FAR="--word-size 3 --seg --evalue 1e-5 --min-percent 20 --merge-gap 50000 --flank 20000 --max-intron 50000"    # distant or partial queries
ABC="--word-size 3 --seg --evalue 1e-10 --min-percent 40 --merge-gap 20000 --flank 30000 --max-intron 30000"   # as abcc

run () {  # run <family> <query file> <settings>
  fam=$1; prot=$2; opts=$3
  for g in CW DP G; do
    out=${fam}v2_$g
    if [ -s "$out/models.tsv" ]; then echo "== $out: done already, skipped"; continue; fi
    echo "== $out ($prot) started $(date +%H:%M)"
    python3 mt_genome_search.py --genome ${GEN[$g]} --gff ${GFF[$g]} --proteins "$prot" --out "$out" --threads 4 $opts
    echo "== $out finished $(date +%H:%M): $(($(wc -l < $out/models.tsv) - 1)) models"
  done
}

run AOX AOX_proteins.faa "$NEAR"
run HSP HSP_proteins.faa "$NEAR"
run METAL2 METAL2_proteins.faa "$NEAR"
run ABCB6 abcb6_tx.faa "$ABC"
run IRON iron_q.faa "$FAR"
run IRON3 mco_tx.faa "$FAR"
run FPN3 fpn_tsa.faa "$FAR"

echo; echo "== model counts: old folder vs v2"
for fam in AOX HSP METAL2 ABCB6 IRON IRON3 FPN3; do
  for g in CW DP; do
    o=$( [ -s ${fam}_$g/models.tsv ] && echo $(($(wc -l < ${fam}_$g/models.tsv) - 1)) || echo "-" )
    n=$(($(wc -l < ${fam}v2_$g/models.tsv) - 1))
    echo "   $fam $g: old $o, v2 $n"
  done
  echo "   $fam G: v2 $(($(wc -l < ${fam}v2_G/models.tsv) - 1))"
done
echo "== all done $(date +%H:%M)"
