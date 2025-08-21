#!/usr/bin/env bash
set -euo pipefail

BASE=/root/autodl-tmp/dgm_drug
REC="$BASE/data/protein/target.pdbqt"
LIG_DIR="$BASE/runs/R0_dock"
OUT_DIR="$BASE/runs/R0_dock"
CSV="$BASE/runs/R0_dock/scores.csv"

# Config (can override via env)
SCORING=${SCORING:-vinardo}   # vina | vinardo | ad4
CPU=${CPU:-$(nproc)}
CX=${CX:-0}; CY=${CY:-0}; CZ=${CZ:-0}
SX=${SX:-22}; SY=${SY:-22}; SZ=${SZ:-22}
EXH=${EXH:-8}

# Sanity checks
[[ -s "$REC" ]] || { echo "Receptor not found: $REC"; exit 1; }
ls "$LIG_DIR"/*.pdbqt >/dev/null 2>&1 || { echo "No ligands in $LIG_DIR"; exit 1; }

echo "ligand,score_kcal,pose" > "$CSV"
for lig in "$LIG_DIR"/*.pdbqt; do
  base=$(basename "$lig" .pdbqt)
  out="$OUT_DIR/${base}_out.pdbqt"

  # Vina 1.2.3 prints the pose table to stdout
  vina_output=$(vina --receptor "$REC" --ligand "$lig" \
       --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
       --size_x "$SX" --size_y "$SY" --size_z "$SZ" \
       --scoring "$SCORING" --exhaustiveness "$EXH" --num_modes 9 --cpu "$CPU" \
       --out "$out")

  # best mode (first row in table)
  score=$(echo "$vina_output" | grep -m1 -E "^[[:space:]]*1[[:space:]]" | awk '{print $2}')
  [[ -z "${score:-}" ]] && score="NA"
  echo "${base},${score},${out}" >> "$CSV"
done

echo "R0 docking complete -> $CSV"