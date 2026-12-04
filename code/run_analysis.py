"""
run_analysis.py  main computation i hope .

For every protein / ligand pair in data/reproduction_cases.csv it
  (1) runs the SURFNET cleft detection on the protein (chain A, waters and
      ligands stripped) and ranks the clefts by volume       [paper replication]
  (2) docks the ligand into the rank-1 cleft and scores the fit   [extension]

Usage (from the repo root):
    python code/run_analysis.py              # all 16 cases, writes CSVs (+ 3D html if py3Dmol is installed)
    python code/run_analysis.py --no-html    # skip the 3D html files


"""
import argparse
import os
import sys
import time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import surfnet_lib as sl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "outputs")

HTML_CASES = {("1MBN", "HEM"), ("1STP", "BTN"), ("2CUT", "HEM")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-html", action="store_true", help="do not write the 3D .html views")
    args = ap.parse_args()

    os.makedirs(OUT, exist_ok=True)
    cases = pd.read_csv(os.path.join(DATA, "reproduction_cases.csv"))

    # ---- step 1: SURFNET on each unique protein ----------------------------
    receptors, summary_rows, top5_rows = {}, [], []
    for pdb_id in cases["PDB_ID"].unique():
        t0 = time.time()
        pdb_file = sl.fetch_pdb(pdb_id, os.path.join(DATA, "pdb"))   # no download if cached
        rc, rr, clean_pdb, chain = sl.load_apo_receptor(pdb_file, chain_id="A")
        clefts = sl.detect_surfnet_clefts(rc, rr)
        receptors[pdb_id] = (rc, rr, clean_pdb, chain, clefts)

        v1 = clefts[0]["volume_A3"] if len(clefts) > 0 else float("nan")
        v2 = clefts[1]["volume_A3"] if len(clefts) > 1 else float("nan")
        summary_rows.append({
            "PDB_ID": pdb_id, "Chain": chain, "Total_Clefts": len(clefts),
            "Cleft1_Vol_A3": v1, "Cleft2_Vol_A3": v2,
            "Cleft1_to_Cleft2_Ratio": round(v1 / v2, 2) if v2 and v2 == v2 else float("nan"),
        })
        for c in clefts[:5]:
            top5_rows.append({"PDB_ID": pdb_id, "Rank": c["rank"], "Volume_A3": c["volume_A3"],
                              "Centroid_X": round(float(c["centroid"][0]), 1),
                              "Centroid_Y": round(float(c["centroid"][1]), 1),
                              "Centroid_Z": round(float(c["centroid"][2]), 1)})
        print(f"[SURFNET] {pdb_id}: {len(clefts)} clefts, Cleft1={v1} A^3, Cleft2={v2} A^3 "
              f"({time.time() - t0:.0f}s)")

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(os.path.join(OUT, "surfnet_cleft_summary.csv"), index=False)
    pd.DataFrame(top5_rows).to_csv(os.path.join(OUT, "cleft_top5_details.csv"), index=False)

    # ---- step 2: ligand fit into the rank-1 cleft --------------------------
    fit_rows, val_rows = [], []
    for _, r in cases.iterrows():
        rc, rr, clean_pdb, chain, clefts = receptors[r.PDB_ID]
        lig_file = sl.fetch_ligand(r.Ligand, os.path.join(DATA, "ligands", f"{r.PDB_ID}_{r.Ligand}.pdb"),
                                   source_pdb=r.PDB_ID)
        lc, lr, lrec = sl.load_ligand(lig_file)
        fit = sl.evaluate_rank1_fit(clefts[0], lc, lr, rc, rr)
        print(f"[FIT] case {r.Case}: {r.PDB_ID}:{r.Ligand} -> {fit['score']}% {fit['verdict']}")

        fit_rows.append({
            "Case": r.Case, "Role": r.Role, "PDB_ID": r.PDB_ID, "Ligand": r.Ligand,
            "Specificity_Score_Pct": fit["score"], "Classification": fit["verdict"],
            "Occupancy_Pct": fit["occ_pct"], "Containment_Pct": fit["contain_pct"],
            "Clashes": fit["clashes"]})
        s = summary[summary.PDB_ID == r.PDB_ID].iloc[0]
        val_rows.append({
            "Case": r.Case, "Role": r.Role, "PDB_ID": r.PDB_ID, "Ligand": r.Ligand,
            "Target_Protein": r.Target_Protein,
            "Cleft1_Vol_A3": s.Cleft1_Vol_A3, "Cleft2_Vol_A3": s.Cleft2_Vol_A3,
            "Cleft1_to_Cleft2_Ratio": s.Cleft1_to_Cleft2_Ratio,
            "Ligand_Vol_A3": fit["v_lig"], "Occupancy_Pct": fit["occ_pct"],
            "Containment_Pct": fit["contain_pct"], "Clashing_Atoms": fit["clashes"],
            "Specificity_Score_Pct": fit["score"], "Classification": fit["verdict"]})

        if not args.no_html and (r.PDB_ID, r.Ligand) in HTML_CASES:
            try:
                sl.render_3d_scene(r.PDB_ID, r.Ligand, clean_pdb, rc, clefts, fit, lrec,
                                   os.path.join(OUT, f"webgl_{r.PDB_ID}_{r.Ligand}.html"))
                if (r.PDB_ID, r.Ligand) == ("1MBN", "HEM"):
                    sl.render_cleft_ranking(clean_pdb, clefts,
                                            os.path.join(OUT, "webgl_1MBN_cleft_ranking.html"))
            except ImportError:
                print("  (py3Dmol not installed -> skipping 3D html views)")
                args.no_html = True

    pd.DataFrame(fit_rows).to_csv(os.path.join(OUT, "ligand_fit_results.csv"), index=False)
    pd.DataFrame(val_rows).to_csv(os.path.join(OUT, "validation_results.csv"), index=False)
    print("Wrote CSV results to outputs/")


if __name__ == "__main__":
    main()
