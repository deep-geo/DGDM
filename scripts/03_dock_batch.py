#03_dock_batch
set -euo pipefail

BASE=/root/autodl-tmp/dgm_drug
REC=$BASE/data/protein/target.pdbqt
LIG_DIR=$BASE/runs/R0_dock
OUT_DIR=$BASE/runs/R0_dock
CSV=$BASE/runs/R0_dock/scores.csv

# >>> SET YOUR DOCKING BOX CENTER AND SIZE <<<
CX=0.00; CY=0.00; CZ=0.00
SX=22; SY=22; SZ=22
EXH=8

echo "ligand,score_kcal,pose" > "$CSV"
for lig in "$LIG_DIR"/*.pdbqt; do
  base=$(basename "$lig" .pdbqt)
  vina --receptor "$REC" --ligand "$lig" \
       --center_x $CX --center_y $CY --center_z $CZ \
       --size_x $SX --size_y $SY --size_z $SZ \
       --exhaustiveness $EXH --num_modes 9 \
       --out "$OUT_DIR/${base}_out.pdbqt" \
       --log "$OUT_DIR/${base}.log"
  score=$(grep -m1 "^   1 " "$OUT_DIR/${base}.log" | awk '{print $2}')
  echo "${base},${score},${OUT_DIR}/${base}_out.pdbqt" >> "$CSV"
done
echo "R0 docking complete. Scores at $CSV"