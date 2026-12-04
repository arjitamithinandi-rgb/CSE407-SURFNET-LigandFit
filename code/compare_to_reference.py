"""
compare_to_reference.py -- checks the freshly regenerated outputs/ against the
results that were obtained and presented in the final presentation
(data/reference_results/).

Usage (from the repo root, after run_analysis.py):
    python code/compare_to_reference.py

Writes outputs/reproduction_check.txt and prints the same text.  A mismatch does
not stop the program; it is reported so that you can see exactly which numbers
differ (for example if RCSB later revised a structure file).
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")
REF = os.path.join(ROOT, "data", "reference_results")

FILES = {
    "validation_results.csv": ["Case", "PDB_ID", "Ligand"],
    "ligand_fit_results.csv": ["Case", "PDB_ID", "Ligand"],
    "surfnet_cleft_summary.csv": ["PDB_ID"],
}


def main():
    lines = ["Comparison of regenerated outputs/ with data/reference_results/", ""]
    all_ok = True
    for fname, key in FILES.items():
        new = pd.read_csv(os.path.join(OUT, fname))
        ref = pd.read_csv(os.path.join(REF, fname))
        m = ref.merge(new, on=key, suffixes=("_ref", "_new"), how="outer", indicator=True)
        missing = int((m["_merge"] != "both").sum())
        n_bad, worst = 0, 0.0
        for col in [c for c in ref.columns if c not in key]:
            a, b = m[col + "_ref"], m[col + "_new"]
            if pd.api.types.is_numeric_dtype(a):
                diff = (a - b).abs()
                worst = max(worst, float(diff.max()))
                n_bad += int((diff > 0.15).sum())     # 0.1 rounding step + float slack
            else:
                n_bad += int((a != b).sum())
        ok = (missing == 0 and n_bad == 0)
        all_ok &= ok
        lines.append(f"{fname}: {'MATCH' if ok else 'DIFFERENCES'}  "
                     f"(rows={len(ref)}, unmatched rows={missing}, differing values={n_bad}, "
                     f"largest numeric difference={worst:.3f})")
    lines.append("")
    lines.append("OVERALL: regenerated results reproduce the presented results."
                 if all_ok else
                 "OVERALL: some values differ from the presented results (see above).")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(OUT, "reproduction_check.txt"), "w") as f:
        f.write(text + "\n")


if __name__ == "__main__":
    main()
