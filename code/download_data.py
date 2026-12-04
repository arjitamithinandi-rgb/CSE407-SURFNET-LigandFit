
import os
import sys
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import surfnet_lib as sl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")


def main():
    cases = pd.read_csv(os.path.join(DATA, "reproduction_cases.csv"))
    for pdb_id in cases["PDB_ID"].unique():
        path = sl.fetch_pdb(pdb_id, os.path.join(DATA, "pdb"))
        print(f"  receptor {pdb_id}: {path}")
    for _, r in cases.iterrows():
        dest = os.path.join(DATA, "ligands", f"{r.PDB_ID}_{r.Ligand}.pdb")
        sl.fetch_ligand(r.Ligand, dest, source_pdb=r.PDB_ID)
        print(f"  ligand   {r.PDB_ID}:{r.Ligand}: {dest}")
    print("All input structures are in data/pdb and data/ligands.")


if __name__ == "__main__":
    main()
