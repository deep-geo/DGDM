#!/usr/bin/env bash
set -euo pipefail
BASE=${BASE:-$(cd "$(dirname "$0")/.."; pwd)}
export CX=${CX:-21.48} CY=${CY:-31.26} CZ=${CZ:-14.67}
export SX=${SX:-22}    SY=${SY:-22}    SZ=${SZ:-22}
export EXH=${EXH:-12}  SCORING=${SCORING:-vinardo} CPU=${CPU:-$(nproc)}

echo "[1/5] Generate single-conformer SDFs"
python "$BASE/scripts/02_generate_conformers.py"

echo "[2/5] Dock R0"
bash "$BASE/scripts/03_dock_batch.sh"

echo "[3/5] Mutate + constraints + R1 docking"
python "$BASE/scripts/04_mutate_and_constraints.py"

echo "[4/5] Pose PNG"
bash "$BASE/scripts/make_pose_png.sh" "$BASE/runs/R1_dock/ASPIRIN_mut2_out.pdbqt"

echo "[5/5] Composite figure"
python "$BASE/scripts/make_composite.py"

echo "Done. See $BASE/results/"
ls -lh "$BASE/results"