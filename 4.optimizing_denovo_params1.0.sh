#!/bin/bash
#SBATCH --partition=storfer
#SBATCH --nodes=1
#SBATCH --cpus-per-task=12
#SBATCH --mem-per-cpu=30G
#SBATCH --job-name=clone_filter_array
#SBATCH --time=8-06:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=kinkade.mcmurray@wsu.edu
#SBATCH --output=/data/lab/storfer/contemp_dcopei/logs/optimizing_denovo_params1.0/optimizing_denovo_params_%A_%a.out
#SBATCH --error=/data/lab/storfer/contemp_dcopei/logs/optimizing_denovo_params1.0/optimizing_denovo_params_%A_%a.err
#SBATCH --array=1-23

module load intel/20.0
module load stacks/2.59

cd /data/lab/storfer/contemp_dcopei/data/full_rad_data || exit 1

CONFIG=/data/lab/storfer/contemp_dcopei/helper_files/stacks_param_combos1.0.txt
POPMAP=/data/lab/storfer/contemp_dcopei/helper_files/reduced_popmap.txt      # adjust to wherever you saved it
SAMPLES=/data/lab/storfer/contemp_dcopei/data/full_rad_data/3.clone_filter_merged

ROW=$((SLURM_ARRAY_TASK_ID + 1))            # skip header
read m M n < <(awk -v r=$ROW 'NR==r {print $1, $2, $3}' $CONFIG)
echo "Task $SLURM_ARRAY_TASK_ID: m=$m M=$M n=$n"

OUTDIR=4.denovo_optim1.0/denovo_m${m}_M${M}_n${n}
rm -rf "$OUTDIR"
mkdir -p "$OUTDIR"

denovo_map.pl -T 12 \
  --samples $SAMPLES \
  --popmap $POPMAP \
  -o $OUTDIR \
  -m $m -M $M -n $n \
  -X "populations:-R 0.8" \
  --paired



