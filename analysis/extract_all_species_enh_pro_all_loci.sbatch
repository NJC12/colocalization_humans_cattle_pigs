#!/bin/bash
#SBATCH --job-name=all-enh-pro-phylop
#SBATCH --partition=short
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --array=1-22%4
#SBATCH --output=/n/scratch/users/n/njc12/all_species_enh_pro_all_loci_20261008/logs/%A_%a.out
#SBATCH --error=/n/scratch/users/n/njc12/all_species_enh_pro_all_loci_20261008/logs/%A_%a.err
set -euo pipefail
task_root=/n/scratch/users/n/njc12/all_species_enh_pro_all_loci_20261008
source_root=/n/data2/hms/dbmi/sunyaev/lab/emkoch/raKLette/data/phylogenetic_constraint/zoonomia_phylop_mammals
image=/n/app/containers/shared/RC/rhel9_o2_2025.sif
singularity exec --cleanenv --containall \
    --bind "$task_root:$task_root:rw" --bind "$source_root:$source_root:ro" \
    "$image" python "$task_root/extract_all_species_enh_pro_all_loci.py" \
    --chromosome "$SLURM_ARRAY_TASK_ID" --targets "$task_root/targets_hg38.bed" \
    --source "$source_root" --output "$task_root/parts"
