"""
distance_stats.py

Reads distance files for desired pairs and plots them in a grid,
annotating each series with its mean (μ) and RMSD (σ = std about the mean).

ADDED:
- Enumerate all tetrahedra (4-residue sets) from residues found in `pair_files`.
- Compute Cayley–Menger volume per frame for each tetrahedron (from 6 edges).
- Plot volume-versus-time for each tetrahedron (3x5 grid for 15 tets).
- Save CSV summary of mean/std volumes (per pressure).
- Generate a ChimeraX script that highlights the top-K tetrahedra by volume RMSD.

Assumptions:
- Distances are in nm (consistent across files).
- Time is in ps; we plot in ns.
- Pair time series per pressure are either time-aligned or can be linearly interpolated.
"""
from __future__ import annotations
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from itertools import combinations
import re
import csv

# ----------------------- CONFIG -----------------------
base_dir_1bar = Path("/home/jsheppard/research/aslov2/1bar_dist_out")
base_dir_3kbar = Path("/home/jsheppard/research/aslov2/3kbar_dist_out")  # optional overlay if files exist
OUT_DIR = Path("/home/jsheppard/research/aslov2/distance_analysis")
OUT_SUMMARY_CSV = f"{OUT_DIR}/distance_stats_summary.csv"
TOP_K_TETS = 2  # top tetrahedra by volume RMSD to highlight in ChimeraX
MODEL_1BAR = "#1"
MODEL_3KBAR = "#2"
OUT_CXC_1BAR = Path("/home/jsheppard/research/aslov2/distance_analysis/highlight_topK_1bar.cxc")
OUT_CXC_3KBAR = Path("/home/jsheppard/research/aslov2/distance_analysis/highlight_topK_3kbar.cxc")


# All pair files present for *at least* 1 bar (3 kbar optional)
pair_files = [
    "res406_res413_dist.xvg",
    "res406_res476_dist.xvg",
    "res406_res514_dist.xvg",
    "res406_res527_dist.xvg",
    "res406_res537_dist.xvg",
    "res413_res476_dist.xvg",
    "res413_res514_dist.xvg",
    "res413_res527_dist.xvg",
    "res413_res537_dist.xvg",
    "res476_res514_dist.xvg",
    "res476_res527_dist.xvg",
    "res476_res537_dist.xvg",
    "res514_res527_dist.xvg",
    "res514_res537_dist.xvg",
    "res527_res537_dist.xvg",
]
# ------------------------------------------------------

def tetra_volume(d12, d13, d14, d23, d24, d34):
    """
    Compute tetrahedron volume from six edge lengths using Cayley–Menger determinant.
    Distances should be floats (nm or Å). Returns volume in the same unit^3.
    """
    d12, d13, d14, d23, d24, d34 = map(float, (d12, d13, d14, d23, d24, d34))
    M = np.array([
        [0,     1,       1,       1,       1],
        [1,     0, d12**2, d13**2, d14**2],
        [1, d12**2,     0, d23**2, d24**2],
        [1, d13**2, d23**2,     0, d34**2],
        [1, d14**2, d24**2, d34**2,     0]
    ], dtype=float)
    det = np.linalg.det(M)
    if det <= 0:
        return 0.0  # degenerate or invalid
    return np.sqrt(det / 288.0)

def load_xvg(path: Path):
    return np.loadtxt(path, comments=('#', '@'), unpack=True)

def stats_str(y):
    mu  = np.nanmean(y)
    sig = np.nanstd(y, ddof=1)
    return mu, sig, f"μ={mu:.2f}, σ={sig:.2f}"

_pair_re = re.compile(r"res(\d+)_res(\d+)_dist\.xvg$")
def parse_pair_fname(fname: str) -> tuple[int,int]:
    m = _pair_re.match(Path(fname).name)
    if not m:
        raise ValueError(f"Unrecognized pair filename: {fname}")
    a, b = map(int, m.groups())
    return (a, b) if a < b else (b, a)

def edge_name(a: int, b: int) -> str:
    if a > b: a, b = b, a
    return f"res{a}_res{b}_dist.xvg"

def load_edge_series(base_dir: Path, a: int, b: int):
    """Return (t_ps, d_nm) if file exists, else None."""
    f = base_dir / edge_name(a, b)
    if f.exists():
        t, d = load_xvg(f)
        return t, d
    return None

def align_series_to_ref(ref_t_ps: np.ndarray, series: list[tuple[np.ndarray, np.ndarray]]):
    """
    Given ref time (ps) and a list of (t_ps, y) series, interpolate each onto ref_t_ps.
    Returns stacked array shape (n_series, n_time).
    """
    out = []
    for t, y in series:
        if t.shape == ref_t_ps.shape and np.allclose(t, ref_t_ps):
            out.append(y)
        else:
            # linear interp; extrapolate NaN if outside range
            y_interp = np.interp(ref_t_ps, t, y, left=np.nan, right=np.nan)
            out.append(y_interp)
    return np.vstack(out)

def compute_tetra_volume_timeseries(base_dir: Path, tet: tuple[int,int,int,int]):
    """
    For base_dir, compute time (ps) and volume (unit^3) per frame for tetrahedron 'tet'.
    Returns (t_ps, vol), or (None, None) if any edge is missing.
    """
    a, b, c, d = tet
    edges = list(combinations(tet, 2))  # 6 edges
    # Load all six edge series
    loaded = []
    for (i, j) in edges:
        res = load_edge_series(base_dir, i, j)
        if res is None:
            return None, None
        loaded.append(res)

    # Choose first edge's time as reference
    ref_t_ps = loaded[0][0]
    # Align all 6 edges to ref time
    six_dists = align_series_to_ref(ref_t_ps, loaded)  # shape (6, T)

    # Compute volume at each frame
    vol = np.empty(ref_t_ps.size, dtype=float)
    # Edge order in 'edges' and in six_dists rows must match positions for Cayley-Menger:
    # We need mapping to (12,13,14,23,24,34). Let's index edges accordingly.
    # Build a dict for quick lookup
    edge_idx = {tuple(sorted(e)): k for k, e in enumerate(edges)}
    # Helper to fetch the right row:
    def E(i, j):  # returns row index for edge (i,j)
        return edge_idx[tuple(sorted((i, j)))]
    # Indices for distances
    i12 = E(a, b); i13 = E(a, c); i14 = E(a, d)
    i23 = E(b, c); i24 = E(b, d); i34 = E(c, d)

    for t_idx in range(ref_t_ps.size):
        d12 = six_dists[i12, t_idx]
        d13 = six_dists[i13, t_idx]
        d14 = six_dists[i14, t_idx]
        d23 = six_dists[i23, t_idx]
        d24 = six_dists[i24, t_idx]
        d34 = six_dists[i34, t_idx]
        if np.any(np.isnan([d12, d13, d14, d23, d24, d34])):
            vol[t_idx] = np.nan
        else:
            vol[t_idx] = tetra_volume(d12, d13, d14, d23, d24, d34)
    return ref_t_ps, vol

# ----------------------- PRELOAD DATA & GLOBAL RANGES -----------------------
pairs_data = []  # list of dicts: {"fname":..., "t1":..., "d1":..., "t3":..., "d3":...}
global_dmin, global_dmax = float("inf"), float("-inf")

for fname in pair_files:
    entry = {"fname": fname, "t1": None, "d1": None, "t3": None, "d3": None}

    # 1 bar
    t1, d1 = load_xvg(base_dir_1bar / fname)
    entry["t1"], entry["d1"] = t1, d1
    global_dmin = min(global_dmin, float(np.min(d1)))
    global_dmax = max(global_dmax, float(np.max(d1)))

    # 3 kbar (optional)
    p3 = base_dir_3kbar / fname
    if p3.exists():
        try:
            t3, d3 = load_xvg(p3)
            entry["t3"], entry["d3"] = t3, d3
            global_dmin = min(global_dmin, float(np.min(d3)))
            global_dmax = max(global_dmax, float(np.max(d3)))
        except Exception:
            pass

    pairs_data.append(entry)

# Nice padding on histogram x-range
pad = 0.02 * (global_dmax - global_dmin) if np.isfinite(global_dmin) and np.isfinite(global_dmax) else 0.0
hist_xmin = max(0.0, global_dmin - pad)
hist_xmax = global_dmax + pad
bins = np.linspace(hist_xmin, hist_xmax, 40)

# ----------------------- FIGURE A: DISTANCE vs TIME -----------------------
nrows, ncols = 3, 5
fig_ts, axes_ts = plt.subplots(nrows, ncols, figsize=(16, 10), sharex=True, sharey=True)
axes_ts = axes_ts.ravel()

for ax, entry in zip(axes_ts, pairs_data):
    fname, t1, d1, t3, d3 = entry["fname"], entry["t1"], entry["d1"], entry["t3"], entry["d3"]

    # 1 bar
    line1, = ax.plot(t1 / 1000.0, d1, lw=1.2)
    mu1, sd1, s1 = stats_str(d1)
    ax.axhline(mu1, ls='--', lw=0.9, alpha=0.7, color=line1.get_color(), label="_nolegend_")
    handles = [line1]
    labels  = [f"1 bar ({s1} nm)"]

    # 3 kbar
    if d3 is not None:
        line3, = ax.plot(t3 / 1000.0, d3, lw=1.0, alpha=0.95)
        mu3, sd3, s3 = stats_str(d3)
        ax.axhline(mu3, ls='--', lw=0.9, alpha=0.7, color=line3.get_color(), label="_nolegend_")
        handles.append(line3)
        labels.append(f"3 kbar ({s3} nm)")

    ax.legend(handles, labels, loc="upper right", fontsize=8, framealpha=0.5)
    title = fname.replace('_dist.xvg', '').replace('_', '–')
    ax.set_title(title, fontsize=12)
    ax.grid(True, alpha=0.3)

# Axis labels for fig A
for ax in axes_ts[-ncols:]:
    ax.set_xlabel("Time (ns)", fontsize=12)
for ax in axes_ts[::ncols]:
    ax.set_ylabel("Distance (nm)", fontsize=12)

# Hide any unused axes
for ax in axes_ts[len(pairs_data):]:
    ax.axis('off')

fig_ts.suptitle("Pairwise Distance vs Time with Mean (μ)", y=0.98, fontsize=14)
fig_ts.savefig(f"{OUT_DIR}/1bar_3kbar_200-500ns_pairwise_dists.png", dpi=300)
plt.tight_layout()


# ----------------------- FIGURE B: PROBABILITY vs DISTANCE (HISTOGRAMS) -----------------------
fig_h, axes_h = plt.subplots(nrows, ncols, figsize=(16, 10), sharex=True, sharey=False)
axes_h = axes_h.ravel()

for ax, entry in zip(axes_h, pairs_data):
    fname, d1, d3 = entry["fname"], entry["d1"], entry["d3"]

    # 1 bar histogram
    # Use same color family as time-series by making a small dummy plot to fetch color
    tmp_line, = ax.plot([], [])
    c1 = tmp_line.get_color()
    tmp_line.remove()

    ax.hist(d1, bins=bins, density=True, alpha=0.65, label="1 bar",
            color=c1, histtype="stepfilled")

    # 3 kbar histogram
    if d3 is not None:
        tmp_line3, = ax.plot([], [])
        c3 = tmp_line3.get_color()
        tmp_line3.remove()

        ax.hist(d3, bins=bins, density=True, alpha=0.55, label="3 kbar",
                color=c3, histtype="stepfilled")

    title = fname.replace('_dist.xvg', '').replace('_', '–')
    ax.set_title(title, fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, framealpha=0.5)

# Axis labels for fig B
for ax in axes_h[-ncols:]:
    ax.set_xlabel("Distance (nm)", fontsize=12)
for ax in axes_h[::ncols]:
    ax.set_ylabel("Probability", fontsize=12)

# Consistent x across all hist panels
for ax in axes_h:
    ax.set_xlim(hist_xmin, hist_xmax)

# Hide any unused axes
for ax in axes_h[len(pairs_data):]:
    ax.axis('off')

fig_h.suptitle("Normalized Distance Distributions (Probability vs Distance)", y=0.98, fontsize=14)
plt.tight_layout()
fig_h.savefig(f"{OUT_DIR}/1bar_3kbar_dist_histograms.png", dpi=300)



# ----------------------- TETRAHEDRA: VOLUMES -----------------------
# 1) infer residue set from pair_files
residues = sorted({r for fname in pair_files for r in parse_pair_fname(fname)})

# 2) generate all 4-combinations
tetra_list = list(combinations(residues, 4))  # 6C4 = 15

# 3) compute volume series for 1 bar (and 3 kbar if complete)
tet_stats_rows = []  # for CSV
vol_fig, vol_axes = plt.subplots(3, 5, figsize=(16, 10), sharex=True, sharey=True)
vol_axes = vol_axes.ravel()

def plot_tet(ax, tet, t_ps, vol, label):
    line, = ax.plot(t_ps/1000.0, vol, lw=1.2)
    mu, sd, s = stats_str(vol)
    ax.axhline(mu, ls='--', lw=0.9, alpha=0.7, color=line.get_color(), label="_nolegend_")
    return line, mu, sd, s

plotted = 0
for ax, tet in zip(vol_axes, tetra_list):
    handles, labels = [], []
    # 1 bar
    t1, v1 = compute_tetra_volume_timeseries(base_dir_1bar, tet)
    if t1 is not None:
        line1, mu1, sd1, s1 = plot_tet(ax, tet, t1, v1, "1 bar")
        handles.append(line1)
        labels.append(f"1 bar  (μ={mu1:.3f}, σ={sd1:.3f} nm³)")
        tet_stats_rows.append({
            "tetrahedron": "-".join(map(str, tet)),
            "pressure": "1bar",
            "mean_volume": f"{mu1:.6f}",
            "std_volume": f"{sd1:.6f}",
            "n_frames": f"{np.count_nonzero(~np.isnan(v1))}"
        })
    # 3 kbar
    t3, v3 = compute_tetra_volume_timeseries(base_dir_3kbar, tet)
    if t3 is not None:
        # align 3 kbar onto 1 bar time if both exist; else just plot native
        if t1 is not None and not np.array_equal(t3, t1):
            v3i = np.interp(t1, t3, v3, left=np.nan, right=np.nan)
            line3, mu3, sd3, s3 = plot_tet(ax, tet, t1, v3i, "3 kbar")
            n3 = np.count_nonzero(~np.isnan(v3i))
        else:
            line3, mu3, sd3, s3 = plot_tet(ax, tet, t3, v3, "3 kbar")
            n3 = np.count_nonzero(~np.isnan(v3))
        handles.append(line3)
        labels.append(f"3 kbar (μ={mu3:.3f}, σ={sd3:.3f} nm³)")
        tet_stats_rows.append({
            "tetrahedron": "-".join(map(str, tet)),
            "pressure": "3kbar",
            "mean_volume": f"{mu3:.6f}",
            "std_volume": f"{sd3:.6f}",
            "n_frames": f"{n3}"
        })

    ax.legend(handles, labels, loc="upper right", fontsize=8, framealpha=0.5)
    ax.set_title(f"Tet {tet}", fontsize=12)
    ax.grid(True, alpha=0.3)
    plotted += 1

# label axes
for ax in vol_axes[-5:]:
    ax.set_xlabel("Time (ns)", fontsize=12)
for ax in vol_axes[::5]:
    ax.set_ylabel("Volume (nm³)", fontsize=12)
# hide any unused
for ax in vol_axes[plotted:]:
    ax.axis('off')

vol_fig.suptitle("Tetrahedra Volumes via Cayley–Menger", y=0.98, fontsize=14)
plt.tight_layout()

# ----------------------- SUMMARY CSV -----------------------
if tet_stats_rows:
    with OUT_SUMMARY_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["tetrahedron","pressure","mean_volume","std_volume","n_frames"])
        w.writeheader()
        w.writerows(tet_stats_rows)
    print(f"[INFO] Wrote summary: {OUT_SUMMARY_CSV}")

# ----------------------- CHIMERAX SCRIPT -----------------------
# Emit a CXC that (1) draws all unique edges once, (2) colors residues per tetra,
# and (3) hides the protein so only tetrahedra (distance pseudobonds) are visible.

def top_by_rmsd(rows, pressure: str, k: int):
    sub = [r for r in rows if r["pressure"] == pressure]
    sub.sort(key=lambda r: float(r["std_volume"]), reverse=True)
    return sub[:k]


def _parse_tet_str(tet_str: str):
    # "406-413-476-514" -> (406, 413, 476, 514)
    t = tuple(int(x) for x in tet_str.split("-"))
    return tuple(sorted(t))

def _unique_edges_for_tets(tets):
    # tets: list of tuples like (406,413,476,514)
    edges = set()
    for tet in tets:
        for a, b in combinations(tet, 2):
            edges.add(tuple(sorted((a, b))))
    return sorted(edges)


def _write_topK_cxc_for_pressure(tet_rows, model: str, outfile: Path, label: str):
    """
    tet_rows: list of rows (each has key 'tetrahedron' like '406-413-476-514')
    model: "#1" or "#2"
    """
    if not tet_rows:
        print(f"[WARN] No tetrahedra rows for {label}; skipping {outfile.name}")
        return

    # Build tetra list & unique edges
    tets = [_parse_tet_str(r["tetrahedron"]) for r in tet_rows]
    edges = _unique_edges_for_tets(tets)
    residues = sorted({x for tet in tets for x in tet})

    color_cycle = [
        "gold","skyblue","orange","lime","magenta","cyan",
        "deeppink","cornflowerblue","tomato","springgreen",
        "violet","turquoise","goldenrod","plum","sandybrown"
    ]

    lines = [
        f"# Top-{len(tets)} tetrahedra by volume RMSD ({label}) on model {model}",
        "# Draw unique edges once, then color per tetra.",
        "",
        f"distance style {model} dashes 0 radius 0.25",
        "",
        f"# ===================== DRAW UNIQUE EDGES for {label} =====================",
        f"# Residues involved: {', '.join(map(str, residues))}",
        ""
    ]
    for a, b in edges:
        lines.append(f"distance {model}:{a}@CA {model}:{b}@CA")

    lines += [
        "",
        "# Hide labels (keeps scene clean)",
        "~label pseudobonds",
        "",
        f"# ===================== COLOR TOP TETRAHEDRA ({label}) =====================",
        ""
    ]
    for i, tet in enumerate(tets):
        color = color_cycle[i % len(color_cycle)]
        tet_str = ",".join(map(str, tet))
        lines += [
            f"# --- Tetrahedron {tet} ({label}) ---",
            f"select {model}:{tet_str}",
            f"color  {model}:{tet_str} {color}",
            "select clear",
            ""
        ]

    lines += [
        f"# ===================== SHOW ONLY TETRAHEDRA ({label}) =====================",
        f"#hide {model} atoms",
        f"#hide {model} cartoons",
        f"#hide {model} ribbons",
        "show pbonds",
        ""
    ]

    outfile.write_text("\n".join(lines))
    print(f"[INFO] Wrote ChimeraX script: {outfile}")


# ---- Build per-pressure selections from your computed stats ----
top1 = top_by_rmsd(tet_stats_rows, "1bar", TOP_K_TETS)
top3 = top_by_rmsd(tet_stats_rows, "3kbar", TOP_K_TETS)

# ---- Emit separate scripts ----
if top1:
    _write_topK_cxc_for_pressure(top1, MODEL_1BAR, OUT_CXC_1BAR, "1 bar")
if top3:
    _write_topK_cxc_for_pressure(top3, MODEL_3KBAR, OUT_CXC_3KBAR, "3 kbar")

# ----------------------- SHOW -----------------------
plt.show()
