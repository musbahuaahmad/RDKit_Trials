from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Draw
import pandas as pd

precursors = {
    "Citric Acid": "OC(=O)CC(O)(CC(=O)O)C(=O)O",
    "Urea": "NC(N)=O",
    "Ethylenediamine": "NCCN",
    "Glucose": "OC1C(O)C(O)C(OC1O)CO"
}

data = []
for name, smiles in precursors.items():
    mol = Chem.MolFromSmiles(smiles)
    img = Draw.MolToImage(mol, size=(300, 300))
    img.save(f"{name.replace(' ','_')}.png")
    if mol:
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        h_donors = Descriptors.NumHDonors(mol)
        data.append([name, smiles, mw, logp, h_donors])

df = pd.DataFrame(data, columns=["Name", "SMILES", "MW", "LogP", "H-Donors"])
df.to_csv("precursor_inventory.csv", index=False)
print("Inventory Created successfully!")
print(f"Generated image for {name}")
