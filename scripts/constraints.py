from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, FilterCatalog

try:
    import sys
    sys.path.insert(0, "/root/autodl-tmp/dgm_drug/scripts/SA_Score")
    import sascorer
    _HAS_SA = hasattr(sascorer, "calculateScore")
except Exception:
    _HAS_SA = False

def lipinski_pass(mol):
    return (Descriptors.MolWt(mol) < 500
            and Crippen.MolLogP(mol) < 5
            and Lipinski.NumHDonors(mol) <= 5
            and Lipinski.NumHAcceptors(mol) <= 10)

def veber_pass(mol):
    return (rdMolDescriptors.CalcTPSA(mol) <= 140
            and Lipinski.NumRotatableBonds(mol) <= 10)

def pains_alerts(mol):
    """Return a list of PAINS alert names/descriptions for mol (empty = no PAINS)."""
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog = FilterCatalog.FilterCatalog(params)
    alerts = []
    try:
        # RDKit >= 2022: GetMatches returns match objects
        for m in catalog.GetMatches(mol):
            # Different RDKit versions expose description via different attributes
            if hasattr(m, "GetDescription"):
                alerts.append(m.GetDescription())
            elif hasattr(m, "GetEntry"):
                entry = m.GetEntry()
                if hasattr(entry, "GetDescription"):
                    alerts.append(entry.GetDescription())
                elif hasattr(entry, "GetName"):
                    alerts.append(entry.GetName())
                else:
                    alerts.append("PAINS")
            else:
                alerts.append("PAINS")
    except Exception:
        # Ultra‑fallback: boolean check only
        if catalog.HasMatch(mol):
            alerts.append("PAINS")
    return alerts

def qed_proxy(mol):
    try:
        from rdkit.Chem import QED
        return float(QED.qed(mol))
    except Exception:
        return None

def sa_score(mol):
    if _HAS_SA:
        try:
            return float(sascorer.calculateScore(mol))
        except Exception:
            return None
    return None

def check_all(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"smiles": smiles, "valid": False}
    lp = lipinski_pass(mol)
    vb = veber_pass(mol)
    pains = pains_alerts(mol)
    qed = qed_proxy(mol)
    sa  = sa_score(mol)
    return {
        "smiles": smiles, "valid": True,
        "lipinski": lp, "veber": vb,
        "pains_count": len(pains), "pains_names": pains[:3],
        "qed": qed, "sa": sa,
        "passes_constraints": lp and vb and len(pains) == 0
    }
