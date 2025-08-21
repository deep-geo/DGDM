# 02_generate_conformers.py
import os
from rdkit import Chem
from rdkit.Chem import AllChem

BASE = "/root/autodl-tmp/dgm_drug"
SMI = os.path.join(BASE, "data/ligands_r0/seeds.smi")
SDF_DIR = os.path.join(BASE, "runs/R0_dock/sdf")

os.makedirs(SDF_DIR, exist_ok=True)

def make_3d(smiles, name):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return False
    m = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    if AllChem.EmbedMolecule(m, ps) != 0:
        return False
    AllChem.UFFOptimizeMolecule(m, maxIters=200)
    out = os.path.join(SDF_DIR, f"{name}.sdf")
    w = Chem.SDWriter(out)
    w.write(m)
    w.close()
    return True

n_ok = 0
with open(SMI) as f:
    for line in f:
        if not line.strip():
            continue
        parts = line.strip().split()
        smiles = parts[0]
        name = parts[1] if len(parts) > 1 else f"lig{n_ok}"
        if make_3d(smiles, name):
            n_ok += 1

print(f"Conformers written to {SDF_DIR}")