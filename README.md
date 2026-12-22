# Metal-handling gene families in *Lumbricus rubellus* lineages

Scripts for the paper **"Conserved metal handling genes in mine site and reference lineages of the earthworm *Lumbricus rubellus*"**
(Karpov et al., submitted to *Nature Communications*).

The analysis compares 32 metal-, redox-, stress- and phosphate-handling gene families between three genomes:
CW (lineage B, Cwmystwyth mine), DP (lineage A, reference genome wcLumRube1.1, GCA_945859605.1) and G (lineage A, Glastonbury).

## Folders and run order

| Step | Folder | Scripts | What they do |
|---|---|---|---|
| 1 | `assembly/` | `hifi_filter.py` | Filter the G CCS reads to HiFi (Q ≥ 20, no residual adapters) |
| | | `assembly_stats.py` | Assembly statistics for CW, G and DP (Supplementary Table 6) |
| | | `contamination_liftoff_checks.py` | Liftoff gene counts (`genes`), contig splitting (`split`) and the Tiara contamination summary (`summary`) |
| 2 | `search/` | `mt_genome_search.py` | Protein-to-genome search: tblastn → clustering of hits into loci → exonerate protein2genome |
| | | `run_G_families.sh`, `run_v2_families.sh`, `run_tandem_families.sh`, `run_ferritin_tandem.sh` | Exact commands and settings of every family search; the query FASTA files (`*.faa`) are in the same folder |
| 3 | `compare/` | `compare_families.py` | Groups models across CW, DP and G into loci (reciprocal best hits) and flags differences |
| | | `region_check.py` | Tests whether the flanks of a missing gene meet without it |
| | | `contig_audit.py` | Flags misplaced and chimeric CW contigs and doubly covered stretches (Supplementary Table 1) |
| | | `haplotig_check.py` | Tests extra copies on separate contigs for haplotig status |
| | | `ferritin_insertion_check.py` | Characterises the lineage-A ferritin insertion |
| 4 | `read_checks/` | `make_read_sites.py` → `read_check.py` | Read-level checks at each candidate site: codons, depth, continuity |
| | | `clip_check.py` | Clipped and split reads at the ferritin-insertion junction |
| | | `group1_checks.py`, `group2_extract.py`, `allele_check.py` | Further candidate checks (Supplementary Table 4) |
| 5 | `transcript_checks/` | `mt_first_exon.py`, `mt_isoform_check.py`, `mt_locus_check.py`, `atp7_nterm.py`, `zip4_check.py`, `g16173_check.py`, `g16173_rest.py`, `loose_ends.py`, `iso_counts.py` | Iso-Seq evidence at the checked sites (Supplementary Table 2; Fig. 3c) |
| 6 | `nramp_survey/` | `nramp_checks.py`, `fetch_wgs_hits.py`, `contig_check.py`, `nramp_oligo.py`, `nramp_oligo_local.py`, `pata_check.sh` | NRAMP survey of public genomes and transcriptomes (Supplementary Table 3) |
| 7 | `trees/` | `build_family_tree.py`, `tree_nramp.sh`, `tree_nramp_clean.sh`, `mt_est_tree.py`, `pcs_refs.py` | Phylogenies (MAFFT → trimAl → IQ-TREE; Supplementary Data 4) |
| 8 | `divergence/` | `lineage_divergence.py`, `liftoff_cds.py` | dN and dS of single-copy orthologues between CW, DP and G (Fig. 2) |
| 9 | `figures/` | `fig1.py`, `fig2.py`, `fig5.py` | Figs 1, 2 and 5. The data plotted in every figure are in the Source Data file and Supplementary Data 1–4 |
| 10 | `supplementary_data/` | `collect_supp_tables.sh`, `collect_trees.sh`, then `run_groups.py` → `build_table2.py` → `build_table1.py` → `build_table4.py` → `build_table56.py` → `build_table3.py` → `build_table10.py` → `write_all.py` | Builds Supplementary Data 1–4 (.xlsx) from the search folders and tree inputs |

## Paths

Scripts that read the genomes take their locations from command-line arguments. Where a default is needed, it is
`$GENOMES` (default `~/Projects/Genomes`), with the layout `chromosomes/` (CW), `DP_chromosomes/`, `G_chromosomes/`
and `BRAKER_results/`. Set it with `export GENOMES=/path/to/genomes`. The Supplementary Data builders read
`SUPP_INPUT`, `TREE_INPUT` and write to `BUILD` (see `supplementary_data/paths.py`).

## Software

| Tool | Version |
|---|---|
| Python | 3.10 or later, with Biopython, pandas, numpy, scipy, matplotlib, pysam, openpyxl |
| BLAST+ (tblastn) | 2.16.0 |
| exonerate | 2.4.0 |
| minimap2, samtools | as in Methods |
| MAFFT | 7.525 |
| trimAl | 1.5 |
| IQ-TREE | 3.1.4 |
| Liftoff | 1.6.3 |
| Tiara | 1.0.3 |

## Data

CW Iso-Seq reads: GEO GSE289972. DP reference genome: GCA_945859605.1. CW and G reads and assemblies: BioProject [to be added].

## Licence

MIT (see `LICENSE`).
