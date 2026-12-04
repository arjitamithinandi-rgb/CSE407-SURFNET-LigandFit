
CSE 407 Structural Bioinformatics -- Final Project
Arjita Nandi
SURFNET cleft ranking (paper replication) + ligand-fit specificity (extension)



1. WHAT THIS PROJECT IS
Original paper (OriginalPaper.pdf): SURFNET, a program that finds the surface clefts
(pockets) of a protein by filling the empty space between atoms with spheres, grouping
the spheres into clefts, and ranking the clefts by volume.  The paper's hypothesis is
that an enzyme's active site lies in its largest / deepest cleft (Cleft 1).

Part 1 -- REPLICATION.  The SURFNET algorithm re-implemented in Python (numpy / scipy):
  * place a sphere between every pair of nearby protein atoms (radius 1.4 - 3.5 A),
    shrink it if another atom intrudes, keep it only if it is buried (>= 4 receptor atoms
    within 6.5 A),
  * paint the spheres on a 1.0 A grid, join 6-connected voxels into clefts,
  * rank the clefts by volume (rank 1 = largest).

Part 2 -- EXTENSION.  Given a protein and a candidate ligand/drug, the program docks the
ligand (rigid body, 300 rotations x 2 anchor points) into the rank-1 cleft and computes
a 0-100 % "specificity score" from three measurements: volume occupancy (ligand volume /
cleft volume), containment (fraction of ligand atoms inside the cleft) and steric clashes.
Verdicts:  SPECIFIC FIT (score >= 80 % and clash fraction <= 12 %),
           NON-SPECIFIC / PARTIAL FIT (45 - 80 %),
           INCOMPATIBLE / STERIC REJECT (< 45 %).

The pipeline's three inputs are:  (1) the PDB code of the protein (or a gene symbol),
(2) the species (only used for gene-symbol lookup), (3) the ligand / drug 3-letter code.


2. FOLDER CONTENTS
------------------
  CSE407-Nandi-finalPresentation.pdf   final presentation slides
  OriginalPaper.pdf                    the SURFNET paper that is being reproduced
  readme.txt                           this file
  runProject.py                        runs the whole reproduction (see section 4)
  environment.yml / requirements.txt   Python environment (see section 3)
  code/                                all code (section 5)
  data/                                all data (section 6)
  outputs/                             everything runProject.py generates (starts empty; section 7)


3. SETUP
--------
Python 3.10 or newer is required.  Either

    conda env create -f environment.yml
    conda activate surfnet_project

or

    pip install -r requirements.txt

Packages: numpy, scipy, pandas, matplotlib, openpyxl, requests, biopython (needed);
py3Dmol (optional - only for the interactive 3D .html views; everything else works without it).

Internet is only needed if a PDB / ligand file is missing from data/pdb or data/ligands
(they are included in this repository, so normally no internet is needed).


4. HOW TO RUN THE WHOLE PROJECT

From the folder that contains code/ and data/:

    python runProject.py

No arguments.  It runs the four scripts below in order and stops with an error message if
one fails.  Expected console output: one "[SURFNET]" line per protein (number of clefts and
the volumes of Cleft 1 and Cleft 2), one "[FIT]" line per protein:ligand case (score and
verdict), then "Wrote /.../outputs/paper_reproduction_chart.png", then the comparison with the
presented results, ending with "OVERALL: regenerated results reproduce the presented results."
It may take several minutes (sorry). 

5. THE SCRIPTS IN code/

code/surfnet_lib.py   (library, not run directly)
    All functions: PDB / ligand download (fetch_pdb, fetch_ligand, resolve_receptor), loading
    (load_apo_receptor strips waters and hetero atoms and keeps chain A heavy atoms; load_ligand),
    SURFNET cleft detection (detect_surfnet_clefts), ligand volume (voxel_volume), ligand
    docking and scoring (evaluate_rank1_fit), and 3D rendering (render_3d_scene,
    render_cleft_ranking).  This is the code of the two notebooks, unchanged algorithmically.
    The docking uses a fixed random seed (42), so results are repeatable.

code/download_data.py
    Makes sure all input files listed in data/reproduction_cases.csv exist in data/pdb
    (receptors) and data/ligands (ligands); only downloads what is missing.
    Command:   python code/download_data.py
    Output:    lines such as "receptor 1MBN: .../data/pdb/1MBN.pdb"; no files in outputs/.

code/run_analysis.py   (the main computation)
    For every protein in data/reproduction_cases.csv runs SURFNET and ranks the clefts; for
    every protein:ligand pair docks the ligand into Cleft 1 and scores it.
    Command:   python code/run_analysis.py            (add --no-html to skip 3D views)
    Outputs (all in outputs/):
      surfnet_cleft_summary.csv  one row per protein (15 rows): chain, Total_Clefts,
                                 Cleft1_Vol_A3, Cleft2_Vol_A3, Cleft1_to_Cleft2_Ratio.
                                 Replication result: how much bigger Cleft 1 is than Cleft 2.
      cleft_top5_details.csv     rank, volume and centroid (x,y,z) of the 5 largest clefts of
                                 each protein.
      ligand_fit_results.csv     one row per case (16 rows): Specificity_Score_Pct,
                                 Classification, Occupancy_Pct, Containment_Pct, Clashes.
      validation_results.csv     the two tables above merged, plus target protein name and
                                 ligand volume; this is what make_figures.py plots.
      webgl_1MBN_cleft_ranking.html, webgl_1MBN_HEM.html, webgl_1STP_BTN.html,
      webgl_2CUT_HEM.html        interactive 3D views (open in a browser; drag to rotate):
                                 gray cartoon + surface = protein, coloured dots = the 5 largest
                                 clefts (1 red, 2 blue, 3 green, 4 orange, 5 purple), green
                                 sticks = docked ligand, banner = score / verdict.  Only written
                                 when py3Dmol is installed.

code/make_figures.py
    Draws the figure that shows the reproduction.
    Command:   python code/make_figures.py        (needs outputs/validation_results.csv)
    Output:    outputs/paper_reproduction_chart.png

code/compare_to_reference.py
    Compares the regenerated CSVs with data/reference_results/ (the results shown in the
    presentation).
    Command:   python code/compare_to_reference.py
    Output:    outputs/reproduction_check.txt (also printed): MATCH / DIFFERENCES per file.

code/cleft_pipeline_cli.py   (interactive demo, not part of runProject.py)
    The class-demo tool for ONE protein and ONE ligand, with the three project inputs.
    Commands:  python code/cleft_pipeline_cli.py --receptor 1MBN --organism None --ligand HEM
               python code/cleft_pipeline_cli.py --receptor HBA1 --organism "Homo sapiens" --ligand HEM
               python code/cleft_pipeline_cli.py        (asks the three questions)
    Expected output: the top 5 ranked clefts, e.g.
               "Rank 1: Volume = 1235.0 A^3 | Centroid = [x y z]", then
               "Result (1MBN vs HEM): 100.0% -- SPECIFIC FIT" and the occupancy / containment /
               clash numbers; plus outputs/demo/webgl_<PDB>_<LIG>.html if py3Dmol is installed.
               Needs internet for proteins / ligands that are not already in data/.

code/SURFNET_REP.ipynb   original Jupyter notebook of Part 1 (asks for a PDB ID / gene symbol
                         and organism, prints the ranked clefts, shows them in 3D).
code/cleft_pipeline.ipynb   original Jupyter notebook of Part 1 + Part 2 (asks for the PDB
                         ID / gene symbol, organism and ligand).  Both need internet.
                         Run with:  jupyter notebook   and then "Run all".


6. DATA

  data/Data_set_for_class.xlsx   the class dataset: the list of candidate proteins / ligands
                                 (case, role, PDB ID or gene symbol, organism, ligand code,
                                 target protein) that classmates could pick from in the demo.
  data/reproduction_cases.csv    the 16 protein:ligand cases that were actually scored and
                                 presented (Case, Role, PDB_ID, Ligand, Target_Protein).  Where the
                                 xlsx lists a gene symbol (HBA1, CA2, FKBP1A) this file holds the
                                 PDB entry it resolved to (1HHO, 1CA2, 1FKF).  This file drives
                                 runProject.py.
  data/pdb/                      protein structures from the RCSB Protein Data Bank (<ID>.pdb).
  data/ligands/                  ligand coordinates, named <PDB>_<LIG>.pdb.
  data/reference_results/        the results shown in the presentation (CSV tables, chart and
                                 the four 3D .html views); used only for comparison.


7. OUTPUTS AND HOW THEY REPRODUCE THE PAPER

outputs/ starts empty and is filled by runProject.py (section 5 lists every file).

Main figure: outputs/paper_reproduction_chart.png

  Panel A  "Cleft 1 / Cleft 2 Volume Dominance (SURFNET Fig. 5)"   [replication of the paper]
     One bar per protein: volume of the largest cleft divided by the volume of the second
     largest.  The dashed red line is the 2.6x threshold labelled "SURFNET Class 1 Threshold".
     Bars are blue when the ratio is >= 2.0 and orange below.  A tall bar means one cleft clearly
     dominates the surface, so the largest cleft is an unambiguous place for the active site.
     Reading from surfnet_cleft_summary.csv: 6 of the 15 proteins are above the 2.6x line
     (1SDH 7.03, 1SNC 5.18, 1ROB 4.00, 1MBN 3.78, 1STP 3.17, 1A6M 2.69); several are close to 1
     (1ELA 1.19, 1CA2 1.20, 1HHO 1.23, 1IPD 1.10, 2DHC 1.06), i.e. no single dominant cleft.

  Panel B  "Calibrated Ligand-Fit Specificity Benchmark"   [the extension]
     One bar per protein:ligand case; score 0-100 %.  Green >= 80 % (specific), orange 45-80 %
     (non-specific / partial), red < 45 % (incompatible).  The 1MBN:HEM calibration case scores
     100 %.  Interpretation of the 16 cases:
       - Positive control 1STP:BTN (streptavidin + biotin): 100 %, SPECIFIC FIT.
       - Negative control 2CUT:HEM (cutinase + heme): 22.9 %, INCOMPATIBLE - the 43-atom heme
         ring (occupancy 72.7 %, only 51.2 % contained) does not fit the small cleft.
       - Surprise case 1FKF:FK5 (FKBP12 + tacrolimus): 38.2 %, INCOMPATIBLE - the large drug
         (occupancy 137 % of the cleft) does not fit entirely inside the rigid Cleft 1.
       - Loose ions 1MBN:SO4, 1IPD:SO4, 2DHC:DCE: 58.4 / 63.3 / 70.8 %, NON-SPECIFIC - tiny
         ligands (occupancy 4-9 %) that sit inside but fill little of the cleft.
       - 1A6M:HEM scores 85.3 % (green bar) but is classified NON-SPECIFIC / PARTIAL because
         6 clashing atoms exceed the 12 % clash-fraction limit; the bar colour uses the score only.
       - The remaining cases (1SDH, 1HHO, 1ROB, 1SNC, 3CLA, 1HYT, 1CA2, 1ELA) are SPECIFIC FIT.
     Together the panels show that the volume ranking puts the ligand in the dominant cleft
     (Panel A) and that the volume / containment / clash score separates specific binders,
     non-specific ions and sterically incompatible ligands (Panel B).

outputs/reproduction_check.txt   confirms that the regenerated numbers equal the ones in the
                                 presentation (data/reference_results/).

Limitations (also stated in the presentation): the score is purely geometric (rigid ligand, no
chemistry), and only chain A of each structure is used.
