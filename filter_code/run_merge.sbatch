#!/bin/bash
#SBATCH --job-name=cp_merge
#SBATCH --partition=cpu
#SBATCH --qos=normal
#SBATCH --time=7-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=248G
#SBATCH --output=/public/home/wudizhou/cp_miner_vilya_20261205/logs/merge_%j.out
#SBATCH --error=/public/home/wudizhou/cp_miner_vilya_20261205/logs/merge_%j.err

set -euo pipefail
PY=/public/home/wudizhou/install/anaconda3/envs/openfold3/bin/python
BASE=/public/home/wudizhou/cp_miner_vilya_20261205

$PY -B $BASE/src/merge_and_group.py \
  --shards-dir $BASE/out/full_scan \
  --out-dir $BASE/out/web_data \
  --workers 64 \
  --svg-chunk-size 100 \
  --detail-chunk-size 50 \
  --max-3d-per-group 40
