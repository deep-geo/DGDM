#!/usr/bin/env bash
set -euo pipefail
BASE=${BASE:-$(cd "$(dirname "$0")/.."; pwd)}
LIG_PDBQT=${1:-"$BASE/runs/R1_dock/ASPIRIN_mut2_out.pdbqt"}  # or pass another file

mkdir -p "$BASE/results"

# 1) Split multi-model PDBQT to single poses (idempotent)
vina_split --input "$LIG_PDBQT"

# 2) Convert first pose to PDB (PyMOL-safe)
obabel -ipdbqt "${LIG_PDBQT%.*}_ligand_1.pdbqt" \
       -opdb   -O "$BASE/runs/R1_dock/ASPIRIN_mut2_out_1.pdb" -d

# 3) Run PyMOL with an explicit log
pymol -cq "$BASE/scripts/render_pose.pml" \
      -l "$BASE/results/pymol_render.log"

# 4) Prove it worked
echo "PNG:    $(ls -lh "$BASE/results/figure_pose_r1.png" | awk '{print $9, $5}')"
echo "LOG TAIL:"
tail -n 20 "$BASE/results/pymol_render.log" || true