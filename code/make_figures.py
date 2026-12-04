
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")


def main():
    df = pd.read_csv(os.path.join(OUT, "validation_results.csv"))
    labels = [f"{p}:{l}" for p, l in zip(df.PDB_ID, df.Ligand)]
    x = range(len(df))

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14, 5.5), dpi=140)

    # ---- Panel A ----
    ratio = df.Cleft1_to_Cleft2_Ratio
    colA = ["#1f77b4" if v >= 2.0 else "#ff7f0e" for v in ratio]
    axA.bar(x, ratio, color=colA, edgecolor="black", linewidth=0.8)
    axA.axhline(2.6, color="red", linestyle="--", linewidth=1.5, label="SURFNET Class 1 Threshold (2.6x)")
    axA.set_title("A. Cleft 1 / Cleft 2 Volume Dominance (SURFNET Fig. 5)", fontweight="bold")
    axA.set_ylabel("Volume Ratio (Cleft 1 / Cleft 2)")
    axA.set_xticks(list(x))
    axA.set_xticklabels(labels, rotation=45, ha="right")
    axA.grid(axis="y", linestyle=":", alpha=0.6)
    axA.set_axisbelow(True)
    axA.legend(loc="upper right", fontsize=8)

    # ---- Panel B ----
    score = df.Specificity_Score_Pct
    colB = ["#1E8E3E" if s >= 80 else ("#E37400" if s >= 45 else "#D93025") for s in score]
    axB.bar(x, score, color=colB, edgecolor="black", linewidth=0.8)
    axB.axhline(80, color="#1E8E3E", linestyle="--", linewidth=1.3, label="Specific Fit (>= 80%)")
    axB.axhline(45, color="#D93025", linestyle="--", linewidth=1.3, label="Incompatible (< 45%)")
    axB.set_ylim(0, 112)
    axB.set_title("B. Calibrated Ligand-Fit Specificity Benchmark", fontweight="bold")
    axB.set_ylabel("Specificity Score (%) [1MBN:HEM = 100%]")
    axB.set_xticks(list(x))
    axB.set_xticklabels(labels, rotation=45, ha="right")
    axB.grid(axis="y", linestyle=":", alpha=0.6)
    axB.set_axisbelow(True)
    axB.legend(loc="upper right", fontsize=8)

    fig.tight_layout()
    path = os.path.join(OUT, "paper_reproduction_chart.png")
    fig.savefig(path)
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
