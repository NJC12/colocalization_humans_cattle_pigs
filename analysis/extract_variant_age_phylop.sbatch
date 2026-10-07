#!/bin/bash
#SBATCH --job-name=variant-age-phylop
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --array=1-22%4
#SBATCH --output=/n/scratch/users/n/njc12/variant_age_plots_20261007/logs/%A_%a.out
#SBATCH --error=/n/scratch/users/n/njc12/variant_age_plots_20261007/logs/%A_%a.err
set -euo pipefail
# O2 provides singularity on compute nodes directly; there is no module to load.
task_root=/n/scratch/users/n/njc12/variant_age_plots_20261007
source_root=/n/data2/hms/dbmi/sunyaev/lab/emkoch/raKLette/data/phylogenetic_constraint/zoonomia_phylop_mammals
image=/n/app/containers/shared/RC/rhel9_o2_2025.sif
singularity exec --cleanenv --containall \
    --bind "$task_root:$task_root:rw" --bind "$source_root:$source_root:ro" \
    "$image" python "$task_root/prepare_variant_age_phylop.py" extract \
    --chromosome "$SLURM_ARRAY_TASK_ID" --targets "$task_root/targets_hg38.bed" \
    --source "$source_root" --output "$task_root/parts"
