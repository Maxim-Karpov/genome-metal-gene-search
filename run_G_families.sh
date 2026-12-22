#!/bin/bash
# run_G_families.sh - the gene-family searches on G, with the same query file and settings as the final DP run of
# each family (from ~/.bash_history). Run from ~/Projects/Genomes/gene_family_search in the general env:
#   bash run_G_families.sh 2>&1 | tee run_G_families.log
# ZIP: all_ZIP_proteins.faa was later overwritten with the ferritin queries, so ZIP uses zip_queries.faa (the CW ZIP
# genes rebuilt from BRAKER; make it first) and is also rerun on DP (zipcheck_DP) to confirm it reproduces zip_DP_all.
# Ferritin uses ferritin_queries.faa (= the current all_ZIP_proteins.faa) with the ferritin_DP settings from history.
# AOX, HSP, IRON, IRON3, FPN3, ABCB6 and METAL2 (DP settings lost) are in run_v2_families.sh.
# A family whose <family>_G/models.tsv already exists is skipped, so the script can be rerun.
G=${GENOMES:-$HOME/Projects/Genomes}/G_chromosomes/G_chr_softmasked.fa
F=${GENOMES:-$HOME/Projects/Genomes}/G_chromosomes/braker_G_liftoff.gff3_polished
T=4

run () {  # run <out> <proteins> <other arguments...>
  out=$1; prot=$2; shift 2
  if [ -s "$out/models.tsv" ]; then echo "== $out: done already, skipped"; return; fi
  echo "== $out ($prot) started $(date +%H:%M)"
  python3 mt_genome_search.py --genome $G --gff $F --proteins "$prot" --out "$out" --threads $T "$@"
  echo "== $out finished $(date +%H:%M): $(($(wc -l < $out/models.tsv) - 1)) models"
}

# metallothioneins: word size 2, no SEG (MTs are low-complexity)
T=2 run mt_G mt_queries.faa --word-size 2 --evalue 10 --merge-gap 5000 --flank 3000 --max-intron 5000
T=4
# uptake and efflux
run zip_G zip_queries.faa --word-size 3 --seg --evalue 1e-3 --max-intron 50000 --merge-gap 50000 --flank 20000
run zip4L_G zip4l_full.faa
run znt_G ZNT_proteins.faa --word-size 3 --seg --evalue 1e-3 --merge-gap 20000 --flank 10000 --max-intron 20000
run nramp_G nramp.faa --word-size 3 --seg --evalue 1e-5 --min-percent 20 --merge-gap 50000 --flank 20000 --max-intron 50000
run nramp2_G nramp_annelid.faa --word-size 3 --seg --evalue 1e-5 --min-percent 20 --merge-gap 50000 --flank 20000 --max-intron 50000
T=2 run nramp3_G nramp_leech_prot.faa --word-size 3 --seg --evalue 1e-5 --min-percent 20 --merge-gap 50000 --flank 20000 --max-intron 50000
T=4
# sequestration and glutathione
run pcs_G PCS_proteins.faa --word-size 3 --seg --evalue 1e-3 --merge-gap 20000 --flank 10000 --max-intron 20000
run gsh_G GSH_proteins.faa --word-size 3 --seg --evalue 1e-10 --min-percent 30 --merge-gap 20000 --flank 20000 --max-intron 30000
T=2 run gclm_G gclm.faa --word-size 3 --seg --evalue 1e-5 --min-percent 20 --merge-gap 50000 --flank 20000 --max-intron 50000
T=4
run GST_G GST_queries.faa --seg --word-size 3 --evalue 1e-5 --merge-gap 5000 --flank 5000 --max-intron 15000 --min-percent 35
run GPX_G GPX_proteins.faa --seg --word-size 3 --evalue 1e-5 --merge-gap 5000 --flank 5000 --max-intron 15000 --min-percent 35
run abcc_G ABCC_proteins.faa --word-size 3 --seg --evalue 1e-10 --min-percent 40 --merge-gap 20000 --flank 30000 --max-intron 30000
# copper
run cu_G CU_proteins.faa --word-size 3 --seg --evalue 1e-3 --merge-gap 20000 --flank 10000 --max-intron 20000
run atp7_G atp7.faa --word-size 3 --seg --evalue 1e-5 --min-percent 20 --merge-gap 50000 --flank 20000 --max-intron 50000
run atp7B_G atp7B_DP.faa --word-size 3 --seg --evalue 1e-5 --merge-gap 50000 --flank 20000 --max-intron 50000
# calcium and phosphate
run serca_G SERCA_proteins.faa --word-size 3 --seg --evalue 1e-10 --min-percent 40 --merge-gap 50000 --flank 30000 --max-intron 50000
run ferritin_G ferritin_queries.faa --word-size 3 --seg --evalue 1e-3 --max-intron 50000 --merge-gap 50000 --flank 20000
run pmca_G PMCA_proteins.faa --word-size 3 --seg --evalue 1e-10 --min-percent 40 --merge-gap 10000 --flank 30000 --max-intron 30000
run spca_G SPCA_proteins.faa --word-size 3 --seg --evalue 1e-10 --min-percent 40 --merge-gap 20000 --flank 20000 --max-intron 30000
run pi_G PI_proteins.faa --word-size 3 --seg --evalue 1e-10 --min-percent 30 --merge-gap 20000 --flank 20000 --max-intron 30000
# check that the rebuilt ZIP queries reproduce the original DP search (20 models in zip_DP_all)
G=${GENOMES:-$HOME/Projects/Genomes}/DP_chromosomes/DP_genome.fa
F=${GENOMES:-$HOME/Projects/Genomes}/DP_chromosomes/braker_DP_liftoff.gff3_polished
run zipcheck_DP zip_queries.faa --word-size 3 --seg --evalue 1e-3 --max-intron 50000 --merge-gap 50000 --flank 20000
echo "== all done $(date +%H:%M)"
