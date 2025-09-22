import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

def plot_rt_bar(
    csv_path: str | Path,
    out_png: str | Path | None = None,
    sort_by: str = "mean_ps",     # e.g., "mean_ps" or "resindex"
    ascending: bool = False,      # False = biggest mean on left
    top: int | None = None,       # e.g., 30 to show top 30
    min_N: int | None = None,     # e.g., 10 to require at least 10 samples
    label_col: str = "label"      # fallback to resindex if missing
):
    csv_path = Path(csv_path)
    df = pd.read_csv(csv_path)

    # Fallback label if not present
    if label_col not in df.columns or df[label_col].isna().all():
        df["label"] = df["resindex"].astype(str).radd("rid")
        label_col = "label"

    # Optional filters
    if min_N is not None:
        df = df[df["N"] >= int(min_N)].copy()

    # Sort and take top-K if requested
    if sort_by not in df.columns:
        raise ValueError(f"sort_by='{sort_by}' not in {list(df.columns)}")
    df = df.sort_values(sort_by, ascending=ascending)
    if top is not None:
        df = df.head(int(top)).copy()

    # Asymmetric error bars from 95% CI
    lo = (df["mean_ps"] - df["mean_95lo_ps"]).to_numpy()
    hi = (df["mean_95hi_ps"] - df["mean_ps"]).to_numpy()
    yerr = np.vstack([lo, hi])

    # X ticks and figure size that scales with number of residues
    x = np.arange(len(df))
    fig = plt.figure(figsize=(max(8, 0.35 * len(df)), 6))
    plt.bar(x, df["mean_ps"].to_numpy(), yerr=yerr, capsize=3)
    plt.xticks(x, df[label_col].astype(str).to_numpy(), rotation=90)
    plt.ylabel("First-passage RT (ps)")
    plt.xlabel("Residue")
    plt.title("Per-residue First-Passage Residence Time (molecule mode)\n95% CI shown; N on bars")

    # Annotate bar tops with N
    for xi, y, n in zip(x, df["mean_ps"].to_numpy(), df["N"].to_numpy()):
        plt.text(xi, y, str(int(n)), ha="center", va="bottom", fontsize=8)

    plt.tight_layout()
    if out_png is not None:
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.show()
    return df

# Example call:
#plot_rt_bar("results_angles_per_res/last_10ns/3kbar200ns_ang_120_140/perres_firstpass_molecule_perres.csv",
#            out_png="results_angles_per_res/last_10ns/3kbar200ns_ang_120_140/rt_firstpass_molecule_perres_bar.png", sort_by="resindex", ascending=True, top=None, min_N=5)
#plot_rt_bar("results_angles_per_res/last_10ns/3kbar200ns_ang_150_170/perres_firstpass_molecule_perres.csv",
#            out_png="results_angles_per_res/last_10ns/3kbar200ns_ang_150_170/rt_firstpass_molecule_perres_bar.png", sort_by="resindex", ascending=True, top=None, min_N=5)
#plot_rt_bar("results_angles_per_res/last_10ns/3kbar200ns_icosa_50_70/perres_firstpass_molecule_perres.csv",
#           out_png="results_angles_per_res/last_10ns/3kbar200ns_icosa_50_70/rt_firstpass_molecule_perres_bar.png", sort_by="resindex", ascending=True, top=None, min_N=5)
plot_rt_bar("results_angles_per_res/last_10ns/3kbar200ns_tetra_100_120/perres_firstpass_molecule_perres.csv",
            out_png="results_angles_per_res/last_10ns/3kbar200ns_tetra_100_120/rt_firstpass_molecule_perres_bar.png", sort_by="resindex", ascending=True, top=None, min_N=5)
