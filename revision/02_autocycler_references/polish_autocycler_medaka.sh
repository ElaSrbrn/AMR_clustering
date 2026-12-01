#!/bin/bash
#SBATCH -p cpu_p
#SBATCH -q cpu_normal
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 04:00:00
# Usage: sbatch --array=1-$(wc -l < isolate_dirs.txt)%20 polish_autocycler_medaka.sh
DIR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" isolate_dirs.txt)
READS=[path to the 60x read file of this isolate]   # same file as given to autocycler_fast.sh
MODEL=r1041_e82_400bps_bacterial_methylation        # as in 05_polishing.sh

eval "$(micromamba shell hook --shell=bash)"; micromamba activate assembly
DRAFT=$DIR/autocycler_out/consensus_assembly.fasta
OUT=$DIR/autocycler_out/medaka
medaka_consensus -i "$READS" -d "$DRAFT" -o "$OUT" -t 16 -m "$MODEL" > "$DIR/medaka.log" 2>&1

# Medaka drops the header description; restore it so that circular=true is kept
awk 'NR==FNR{if(/^>/){split(substr($0,2),a," ");h[a[1]]=$0}next} /^>/{split(substr($0,2),a," ");print h[a[1]];next}1' \
    "$DRAFT" "$OUT/consensus.fasta" > "$DIR/autocycler_out/consensus_assembly_medaka.fasta"
