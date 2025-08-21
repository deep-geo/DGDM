# DGM-Drug

DGM-Drug is a proof-of-concept pipeline for AI-aided small-molecule optimization using docking, mutation, and scoring refinement.
It produces reproducible docking results and publication-ready 2D/3D ligand–protein figures.

## Features
	•	Multi-round docking (R0 → R1) with scoring metrics
	•	Ligand mutation and constraint-based filtering
	•	Headless PyMOL rendering for 3D pose visualization
	•	Composite figure generation combining 3D poses and 2D ligand depictions
	•	Fully reproducible conda environment (environment.yml)


## Quickstart
```bash
# 0) Create and activate environment
conda env create -f environment.yml
conda activate dgm

# 1) Sanity check for dependencies
obabel -V
vina --version
pymol -cq -d 'print("PYMOL_OK")'

# 2) Run the full pipeline
bash scripts/quickstart.sh

# 3) Outputs in results/:
# - figure_pose_r1.png       (3D pose)
# - figure_ligand2d_r1.png   (2D ligand depiction)
# - figure_composite_r1.png  (composite figure with summary)
# - table_main.csv
# - all_rounds.csv
# - summary.txt


## Headless PyMOL Troubleshooting
If PyMOL fails to render figures in a headless environment:

```bash
source /root/miniconda/etc/profile.d/conda.sh
conda activate dgm
pymol -cq -d 'print("PYMOL_OK")'