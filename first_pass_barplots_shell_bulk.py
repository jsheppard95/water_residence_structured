import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import re

ANGLE_ORDER = ["150-170", "50-70", "120-140", "100-120"]  # your hypothesized order
ANGLE_LABELS = {
    "50-70": "Icosa (50–70°)",
    "100-120": "Tetra (100–120°)",
    "120-140": "120–140°",
    "150-170": "150–170°",
}

# Hypothesized system order; we will keep only those present
SYSTEM_ORDER_HYP = [
    "3 kbar", "3 kbar200ns", "3 kbar142.750ns", "3 kbar106.170ns",
    "3 kbar55.740ns", "3 kbar24.320ns", "3 kbar10ns", "3 kbar5ns",
    "3 kbar0.030ns", "1 bar"
]


def load_firstpass(base: Path, mode_filter=None, eps_filter=None, region_filter=None) -> pd.DataFrame:
    import pandas as pd
    import numpy as np
    import re

    def normalize_angle_key(s: str) -> str:
        nums = re.findall(r'\d{2,3}', str(s))
        return f"{int(nums[0])}-{int(nums[1])}" if len(nums) >= 2 else str(s).strip()

    def prettify_system_from_filename(fname: str) -> str:
        s = str(fname)
        # strip extension
        s = re.sub(r'\.csv$', '', s, flags=re.IGNORECASE)

        # remove region tokens
        s = re.sub(r'_(bulk|shell)', '', s, flags=re.IGNORECASE)

        # remove firstpass tokens (e.g., _firstpass_episode)
        s = re.sub(r'_firstpass(?:_[a-z]+)?', '', s, flags=re.IGNORECASE)

        # remove geometry tokens anywhere
        s = re.sub(r'_(ang|tetra|icosa)', '', s, flags=re.IGNORECASE)

        # remove angle windows anywhere (e.g., _100_120 or _150-170)
        s = re.sub(r'[_-]\d{2,3}[_-]\d{2,3}', '', s)

        # normalize pressure notation
        s = s.replace("1bar", "1 bar").replace("3kbar", "3 kbar")

        # collapse underscores/dashes/spaces
        s = re.sub(r'[_\-]+', ' ', s).strip()
        s = re.sub(r'\s+', ' ', s).strip()
        return s


    rows = []
    patterns = ["*_firstpass_*.csv", "*_bulk_*.csv", "*_shell_*.csv", "*.csv"]
    seen = set()

    matched = []  # debug: list matched files and inferred region

    for pat in patterns:
        for csv_path in base.glob(pat):
            if csv_path in seen:
                continue
            seen.add(csv_path)

            # infer region strictly from filename
            name = csv_path.name.lower()
            if "_bulk_" in name:
                region = "bulk"
            elif "_shell_" in name:
                region = "shell"
            else:
                # if neither token present, skip (or set 'unknown' if you prefer)
                region = "unknown"

            # optional: skip unknowns
            if region_filter in ("bulk", "shell") and region == "unknown":
                continue

            try:
                df = pd.read_csv(csv_path)
            except Exception:
                continue
            if df.empty:
                continue

            # derive system from filename only (not from df['file'] to avoid 'shell' leakage)
            sysname = prettify_system_from_filename(csv_path.name)

            df["system"] = sysname
            df["region"] = region
            df["file_path"] = str(csv_path)

            # filters
            if mode_filter is not None and "mode" in df.columns:
                df = df[df["mode"] == mode_filter]
            if eps_filter is not None and "epsilon_ps" in df.columns:
                df = df[np.isclose(df["epsilon_ps"], eps_filter)]
            if region_filter is not None:
                df = df[df["region"] == region_filter]
            if df.empty:
                continue

            # normalize angle keys/labels
            df["angle"] = df["angle"].astype(str)
            df["angle_norm"] = df["angle"].map(normalize_angle_key)

            rows.append(df)
            matched.append((csv_path.name, region))

    # Debug: what did we actually read?
    print("Matched files & inferred region:")
    for n, r in matched:
        print(f"  {n}  ->  {r}")

    if not rows:
        return pd.DataFrame(columns=[
            "system","region","angle_norm","mode","epsilon_ps","N",
            "mean_ps","mean_95lo_ps","mean_95hi_ps","file_path"
        ])

    out = pd.concat(rows, ignore_index=True)

    # Dedupe: include region so bulk and shell aren’t merged away
    keys = ["system","region","angle_norm"]
    if "mode" in out.columns:        keys.append("mode")
    if "epsilon_ps" in out.columns:  keys.append("epsilon_ps")

    out = (out
           .sort_values(keys + ["file_path"])
           .drop_duplicates(subset=keys, keep="last"))

    return out




def plot_by_system_shell_bulk(df: pd.DataFrame, systems_order, mode: str, outdir: Path, dpi=200):
    systems = [s for s in systems_order if s in df["system"].unique()]
    if not systems:
        systems = sorted(df["system"].unique())

    angles = [a for a in ANGLE_ORDER if a in df["angle_norm"].unique()]
    if not angles:
        angles = sorted(df["angle_norm"].unique())

    regions = ["shell", "bulk"]
    x = np.arange(len(systems))
    # total width per angle group; split by region
    #width = min(0.18, 0.7 / max(1, len(angles)))
    width = 0.1

    fig, ax = plt.subplots(figsize=(max(10, 1.2*len(systems)), 6))

    for i, ang in enumerate(angles):
        for j, region in enumerate(regions):
            sub = df[(df["angle_norm"] == ang) & (df["region"] == region)]
            means, err_lo, err_hi = [], [], []
            for s in systems:
                row = sub[sub["system"] == s]
                if row.empty:
                    means.append(np.nan); err_lo.append(0); err_hi.append(0)
                else:
                    m  = float(row["mean_ps"].values[0])
                    lo = float(row["mean_95lo_ps"].values[0])
                    hi = float(row["mean_95hi_ps"].values[0])
                    means.append(m); err_lo.append(m - lo); err_hi.append(hi - m)
            err = np.vstack([err_lo, err_hi])
            # Center groups by angle, offset region within angle
            offset = (i - (len(angles)-1)/2)* (2*width) + (j-0.5)*width
            ax.bar(x + offset, means, width=width,
                   label=f"{ANGLE_LABELS.get(ang, ang)} ({region})",
                   yerr=err, capsize=3)

    ax.set_xticks(x)
    ax.set_xticklabels(systems, rotation=45, ha="right")
    ax.set_ylabel("First-passage RT (ps)")
    ax.set_title(f"First-passage vs System (mode={mode})")
    ax.grid(True, axis="y", alpha=0.3)
    # Dedup legend
    handles, labels = ax.get_legend_handles_labels()
    uniq = dict(zip(labels, handles))
    ax.legend(uniq.values(), uniq.keys(), title="Geometry / Region", bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    out = outdir / f"firstpass_shell_bulk_by_system_mode-{mode}.png"
    fig.savefig(out, dpi=dpi); plt.close(fig)
    print(f"Wrote {out}")


def plot_by_geometry_shell_bulk(df: pd.DataFrame, systems_order, mode: str, outdir: Path, dpi=200):
    # Get angle order
    angles = [a for a in ANGLE_ORDER if a in df["angle_norm"].unique()]
    if not angles:
        angles = sorted(df["angle_norm"].unique())

    systems = [s for s in systems_order if s in df["system"].unique()]
    if not systems:
        systems = sorted(df["system"].unique())

    regions = ["shell", "bulk"]
    x = np.arange(len(angles))
    #width = min(0.22, 0.8 / max(1, len(systems)))  # width per system
    width = 0.04

    fig, ax = plt.subplots(figsize=(max(8, 1.0 * len(angles)), 6))
    #fig, ax = plt.subplots(figsize=(14, 6))

    for i, sys in enumerate(systems):
        for j, region in enumerate(regions):
            sub = df[(df["system"] == sys) & (df["region"] == region)]
            means, err_lo, err_hi = [], [], []
            for ang in angles:
                row = sub[sub["angle_norm"] == ang]
                if row.empty:
                    means.append(np.nan); err_lo.append(0); err_hi.append(0)
                else:
                    m  = float(row["mean_ps"].values[0])
                    lo = float(row["mean_95lo_ps"].values[0])
                    hi = float(row["mean_95hi_ps"].values[0])
                    means.append(m); err_lo.append(m - lo); err_hi.append(hi - m)
            err = np.vstack([err_lo, err_hi])
            # offset by system and region within each angle group
            offset = (i - (len(systems)-1)/2) * (2*width) + (j-0.5) * width
            ax.bar(x + offset, means, width=width,
                   label=f"{sys} ({region})",
                   yerr=err, capsize=3)

    ax.set_xticks(x)
    ax.set_xticklabels([ANGLE_LABELS.get(a, a) for a in angles], rotation=0, ha="center")
    ax.set_ylabel("First-passage RT (ps)")
    ax.set_title(f"First-passage vs Geometry (mode={mode})")
    ax.grid(True, axis="y", alpha=0.3)

    # Deduplicate legend entries
    handles, labels = ax.get_legend_handles_labels()
    uniq = dict(zip(labels, handles))
    ax.legend(uniq.values(), uniq.keys(), title="System / Region", bbox_to_anchor=(1.02, 1), loc="upper left")

    fig.tight_layout()
    out = outdir / f"firstpass_shell_bulk_by_geometry_mode-{mode}.png"
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    print(f"Wrote {out}")


def main():
    ap = argparse.ArgumentParser(description="Grouped bar charts for first-passage RTs")
    ap.add_argument("--base", default="results_angles", help="Folder with *_firstpass_*.csv")
    ap.add_argument("--mode", choices=["episode","molecule","both"], default="episode", help="Which mode to plot")
    ap.add_argument("--epsilon-ps", type=float, default=None, help="Filter to a specific epsilon_ps (ps)")
    ap.add_argument("--dpi", type=int, default=200, help="Figure DPI (default 200)")
    args = ap.parse_args()

    base = Path(args.base)
    outdir = base
    modes = ["episode","molecule"] if args.mode == "both" else [args.mode]

    for mode in modes:
        df = load_firstpass(base, mode_filter=mode, eps_filter=args.epsilon_ps, region_filter=None)  # <-- use base
        if df.empty:
            print(f"[WARN] No first-passage CSVs found for mode={mode} in {base}")
            continue

        # sanity
        tmp = (df[["file_path","system","region","angle","angle_norm"]]
            .drop_duplicates()
            .sort_values(["system","region","angle_norm"]))
        print(tmp.to_string(index=False))
        print("Systems parsed:", sorted(df["system"].unique()))
        print("Counts by region:\n", df["region"].value_counts())


        plot_by_system_shell_bulk(df, SYSTEM_ORDER_HYP, mode, outdir, dpi=args.dpi)
        plot_by_geometry_shell_bulk(df, SYSTEM_ORDER_HYP, mode, outdir, dpi=args.dpi)


if __name__ == "__main__":
    main()