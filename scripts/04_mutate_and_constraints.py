# 04_mutate_and_constraints.py (Vina 1.2.3 compatible: no --log flag)
import os, csv, subprocess, sys
from rdkit import Chem
from rdkit.Chem import AllChem, rdChemReactions
from rdkit.Chem.Scaffolds import MurckoScaffold
import pandas as pd

BASE = "/root/autodl-tmp/dgm_drug"
R0CSV = os.path.join(BASE, "runs/R0_dock/scores.csv")
R1DIR = os.path.join(BASE, "runs/R1_mutate")
R1SDF = os.path.join(R1DIR, "sdf")
R1CSV = os.path.join(BASE, "runs/R1_dock/scores.csv")
REC = os.path.join(BASE, "data/protein/target.pdbqt")
R1PDBQT_DIR = os.path.join(BASE, "runs/R1_dock")
os.makedirs(R1DIR, exist_ok=True)
os.makedirs(R1SDF, exist_ok=True)
os.makedirs(R1PDBQT_DIR, exist_ok=True)

# --- config ---
TOPK = 4
MUTS_PER_PARENT = 3
CX = float(os.environ.get("CX", "0"))
CY = float(os.environ.get("CY", "0"))
CZ = float(os.environ.get("CZ", "0"))
SX = int(os.environ.get("SX", "22"))
SY = int(os.environ.get("SY", "22"))
SZ = int(os.environ.get("SZ", "22"))
EXH = int(os.environ.get("EXH", "8"))
CPU = int(os.environ.get("CPU", "0"))  # 0 lets vina decide; set >0 to force

# constraints
sys.path.insert(0, os.path.join(BASE, "scripts"))
from constraints import check_all

# simple reaction templates for mutations
RXNSMARTS = [
    "[cH:1]>>[c:1]C",                 # add methyl to aromatic C-H
    "[C:1][Cl,Br,I:2]>>[C:1]F",       # halogen -> F
    "[C:1](=O)[O:2]>>[C:1](=O)N"      # acid -> amide (may fire rarely)
]
RXNS = [rdChemReactions.ReactionFromSmarts(s) for s in RXNSMARTS]

def read_r0_topk(csv_path, k):
    rows = []
    with open(csv_path) as f:
        r = csv.DictReader(f)
        for row in r:
            try:
                score = float(row["score_kcal"])
                rows.append((score, row["ligand"]))
            except:
                continue
    rows.sort()  # more negative is better; first is best
    sdf_dir = os.path.join(BASE, "runs/R0_dock/sdf")
    out = []
    for s, name in rows[:k]:
        sdf = os.path.join(sdf_dir, f"{name}.sdf")
        if os.path.exists(sdf):
            out.append((name, sdf))
    return out

def gen_mutants(parent_sdf, count):
    suppl = Chem.SDMolSupplier(parent_sdf, removeHs=False)
    mol = next((m for m in suppl if m is not None), None)
    if mol is None: return []
    res = []
    for rxn in RXNS:
        ps = rxn.RunReactants((Chem.RemoveHs(mol),))
        for prods in ps:
            p = prods[0]
            try:
                Chem.SanitizeMol(p, catchErrors=True)
                p = Chem.AddHs(p)
                AllChem.EmbedMolecule(p, AllChem.ETKDGv3())
                AllChem.UFFOptimizeMolecule(p, maxIters=200)
                smi = Chem.MolToSmiles(Chem.RemoveHs(p))
                res.append((smi, p))
            except:
                continue
            if len(res) >= count: break
        if len(res) >= count: break
    # dedup
    seen=set(); uniq=[]
    for smi,p in res:
        if smi not in seen:
            seen.add(smi); uniq.append((smi,p))
    return uniq

def write_sdf(mol, path):
    w = Chem.SDWriter(path); w.write(mol); w.close()

def dock_pdbqt(pdbqt_lig, out_base):
    out_pose = out_base + "_out.pdbqt"
    cmd = [
        "vina", "--receptor", REC, "--ligand", pdbqt_lig,
        "--center_x", str(CX), "--center_y", str(CY), "--center_z", str(CZ),
        "--size_x", str(SX), "--size_y", str(SY), "--size_z", str(SZ),
        "--exhaustiveness", str(EXH), "--num_modes", "9",
        "--out", out_pose
    ]
    if CPU > 0:
        cmd += ["--cpu", str(CPU)]
    # capture stdout (vina 1.2.3 prints pose table there)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Vina failed: {proc.stderr or proc.stdout}")
    score = None
    for line in proc.stdout.splitlines():
        line = line.strip()
        if line.startswith("1 " ) or line.startswith("1\t") or line.startswith("1"):
            parts = line.split()
            if len(parts) >= 2:
                try:
                    score = float(parts[1])
                except:
                    pass
            break
    return score, out_pose

# 1) pick top-K parents
parents = read_r0_topk(R0CSV, TOPK)
if not parents:
    raise SystemExit("No parents found in R0; check CSV/header.")

# 2) mutate & write SDF
mut_list=[]
for name, sdf in parents:
    muts = gen_mutants(sdf, MUTS_PER_PARENT)
    for idx, (smi, mol) in enumerate(muts):
        out_sdf = os.path.join(R1SDF, f"{name}_mut{idx}.sdf")
        write_sdf(mol, out_sdf)
        mut_list.append((f"{name}_mut{idx}", smi, out_sdf))

# 3) SDF -> PDBQT
for _,_,sdf in mut_list:
    base = os.path.splitext(os.path.basename(sdf))[0]
    pdbqt = os.path.join(R1PDBQT_DIR, f"{base}.pdbqt")
    subprocess.run(["obabel","-isdf",sdf,"-opdbqt","-O",pdbqt,"--gen3d"], check=True)

# 4) dock R1
with open(R1CSV,"w",newline="") as f:
    w = csv.writer(f); w.writerow(["ligand","smiles","score_kcal","pose"])
    for name,smi,_ in mut_list:
        pdbqt = os.path.join(R1PDBQT_DIR, f"{name}.pdbqt")
        score, pose = dock_pdbqt(pdbqt, os.path.join(R1PDBQT_DIR, name))
        w.writerow([name, smi, score, pose])

# 5) constraints
r0 = pd.read_csv(R0CSV)
r1 = pd.read_csv(R1CSV)
rows=[]
for _,row in r1.iterrows():
    d = check_all(row["smiles"])
    rows.append({"ligand":row["ligand"], **d, "score_kcal":row["score_kcal"]})
cons = pd.DataFrame(rows)

# metrics & acceptance
r0_med = float(pd.to_numeric(r0["score_kcal"], errors="coerce").median())
r1_med = float(pd.to_numeric(r1["score_kcal"], errors="coerce").median())
improve = r1_med - r0_med               # negative is better
pass_rate = float(cons["passes_constraints"].astype(bool).mean()*100)
# diversity via Murcko scaffolds
def scaffold(smi):
    m=Chem.MolFromSmiles(smi); 
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)) if m else None
cons["scaffold"] = cons["smiles"].apply(scaffold)
diversity = int(cons["scaffold"].nunique())

ACC_IMPROVE = -0.5
ACC_PASSRATE = 60.0
accepted = (improve <= ACC_IMPROVE) and (pass_rate >= ACC_PASSRATE)

summary = {
    "r0_median": r0_med, "r1_median": r1_med, "median_delta": improve,
    "pass_rate_pct": pass_rate, "unique_scaffolds": diversity, "accepted": accepted
}
print("SUMMARY:", summary)

out_csv = os.path.join(BASE, "results", "table_main.csv")
cons.to_csv(out_csv, index=False)
with open(os.path.join(BASE,"results","summary.txt"),"w") as f:
    f.write(str(summary)+"\n")
print("Saved:", out_csv)
