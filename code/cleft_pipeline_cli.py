"""
cleft_pipeline_cli.py -- the interactive "class demo" version of the pipeline
(the command-line equivalent of cleft_pipeline.ipynb).

It takes the three inputs of the project:
    1. receptor : a PDB code (e.g. 1MBN) OR a gene symbol (e.g. HBA1)
    2. organism : species used only when a gene symbol is given (default "Homo sapiens",
                  or "None" for any species)
    3. ligand   : a 3-letter PDB ligand code (e.g. HEM, BTN, SO4)
and prints the ranked clefts of the protein plus the ligand-fit verdict for
Cleft 1.  An interactive 3D page is written to outputs/demo/ if py3Dmol is installed.

Examples (from the repo root):
    python code/cleft_pipeline_cli.py --receptor 1MBN --organism None --ligand HEM
    python code/cleft_pipeline_cli.py --receptor HBA1 --organism "Homo sapiens" --ligand HEM
    python code/cleft_pipeline_cli.py            # no arguments: asks the three questions

Downloads (needs internet) are cached in data/pdb and data/ligands.
"""
import argparse
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import surfnet_lib as sl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "outputs", "demo")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", help="PDB code or gene symbol")
    ap.add_argument("--organism", help="species for gene-symbol lookup; 'None' = any (default Homo sapiens)")
    ap.add_argument("--ligand", help="3-letter ligand code")
    args = ap.parse_args()

    rec = args.receptor or input("Enter Gene symbol or PDB ID: ").strip() or "1MBN"
    org = args.organism if args.organism is not None else input(
        "Enter organism (press Enter for 'Homo sapiens', or 'None' for all): ").strip()
    org_val = None if org.lower() == "none" else (org if org else "Homo sapiens")
    lig = args.ligand or input("Enter Ligand PDB code: ").strip() or "HEM"
    lig = lig.upper()

    pdb_file, pdb_id = sl.resolve_receptor(rec, organism=org_val, dest_dir=os.path.join(DATA, "pdb"))
    rc, rr, clean_pdb, chain = sl.load_apo_receptor(pdb_file, chain_id="A")
    clefts = sl.detect_surfnet_clefts(rc, rr)

    print(f"\nRanked clefts for {pdb_id} (chain {chain}, waters & ligands stripped):")
    for c in clefts[:5]:
        print(f"  Rank {c['rank']}: Volume = {c['volume_A3']} A^3 | Centroid = {np.round(c['centroid'], 1)}")

    lig_file = sl.fetch_ligand(lig, os.path.join(DATA, "ligands", f"{pdb_id}_{lig}.pdb"), source_pdb=pdb_id)
    lc, lr, lrec = sl.load_ligand(lig_file)
    fit = sl.evaluate_rank1_fit(clefts[0], lc, lr, rc, rr)
    print(f"\nResult ({pdb_id} vs {lig}): {fit['score']}% -- {fit['verdict']}")
    print(f"  Occupancy = {fit['occ_pct']}% | Containment = {fit['contain_pct']}% | Clashes = {fit['clashes']}")

    try:
        os.makedirs(OUT, exist_ok=True)
        out_html = os.path.join(OUT, f"webgl_{pdb_id}_{lig}.html")
        sl.render_3d_scene(pdb_id, lig, clean_pdb, rc, clefts, fit, lrec, out_html)
        print(f"3D view written to {out_html}")
    except ImportError:
        print("(py3Dmol not installed -> no 3D view written)")


if __name__ == "__main__":
    main()
