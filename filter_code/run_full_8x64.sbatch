#!/bin/bash
#SBATCH --job-name=cp_pdb_scan
#SBATCH --partition=cpu
#SBATCH --qos=normal
#SBATCH --time=7-00:00:00
#SBATCH --array=0-7
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=248G
#SBATCH --output=/public/home/wudizhou/cp_miner_vilya_20261205/logs/scan_%A_%a.out
#SBATCH --error=/public/home/wudizhou/cp_miner_vilya_20261205/logs/scan_%A_%a.err

set -euo pipefail
PY=/public/home/wudizhou/install/anaconda3/envs/openfold3/bin/python
BASE=/public/home/wudizhou/cp_miner_vilya_20261205

$PY -B $BASE/src/run_shard.py \
  --file-list $BASE/all_pdb_files.txt \
  --ccd-index $BASE/ccd/ccd_index.pkl \
  --out-dir $BASE/out/full_scan \
  --shard-id ${SLURM_ARRAY_TASK_ID} \
  --num-shards 8 \
  --workers 64 \
  --chunksize 32
