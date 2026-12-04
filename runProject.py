"""
runProject.py -- reproduces the SURFNET replication + ligand-fit extension.

HOW TO RUN (no arguments; run it from the folder that contains code/ and data/):

    python runProject.py

WHAT IT DOES, IN ORDER
  1. code/download_data.py
        Reads data/reproduction_cases.csv (the 16 protein:ligand cases of the project; they
        come from the class dataset data/Data_set_for_class.xlsx).  Makes sure every PDB file
        is in data/pdb/ and every ligand file is in data/ligands/.  Files already there are
        reused, so no internet is needed when the repo is run with data/pdb and
        data/ligands filled.
  2. code/run_analysis.py
        For each protein: SURFNET sphere-filling cleft detection and ranking by volume.
        For each protein:ligand pair: docks the ligand into the rank-1 cleft and computes the
        specificity score.  Writes outputs/surfnet_cleft_summary.csv, cleft_top5_details.csv,
        ligand_fit_results.csv, validation_results.csv (and 3D .html views if py3Dmol exists).
  3. code/make_figures.py
        Reads outputs/validation_results.csv and draws outputs/paper_reproduction_chart.png,
        the figure that demonstrates the reproduction (Panel A: cleft-volume dominance,
        Panel B: ligand-fit specificity).
  4. code/compare_to_reference.py
        Compares the regenerated CSVs with the results shown in the presentation
        (data/reference_results/) and writes outputs/reproduction_check.txt.



Not run here: code/cleft_pipeline_cli.py (interactive single-case demo) and the two original
Jupyter notebooks in code/; see readme.txt.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
os.chdir(ROOT)
os.makedirs("outputs", exist_ok=True)

STEPS = [
    "code/download_data.py",
    "code/run_analysis.py",
    "code/make_figures.py",
    "code/compare_to_reference.py",
]

for i, script in enumerate(STEPS, start=1):
    print(f"\n Step {i}/{len(STEPS)}: {script} ", flush=True)
    result = subprocess.run([sys.executable, script])
    if result.returncode != 0:
        sys.exit(f"Step failed: {script} (exit code {result.returncode})")

print("\nDone. All results are in the outputs/ folder (start with outputs/paper_reproduction_chart.png).")
