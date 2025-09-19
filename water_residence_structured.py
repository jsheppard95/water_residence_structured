#!/usr/bin/env python3
"""
water_residence_structured.py

Compute residence times of hydration-shell water that ALSO satisfy a structural
criterion (tetrahedrality) near a protein surface.

Definitions
-----------
- Spatial criterion: water O within 'cutoff' nm of any protein atom
  (you should set cutoff to the 2nd minimum of the protein–water RDF).
- Structural criterion: tetrahedral order parameter q >= q_thresh
  (computed from 4 nearest neighbor water oxygens within rcut ~ 0.35 nm).

Outputs
-------
- <out_prefix>_lifetimes.csv: list of continuous lifetimes (ps) for all intervals
- <out_prefix>_summary.txt: human-readable summary
- <out_prefix>_survival.npy: survival function C(t) as a numpy array
- <out_prefix>_flags.npz: boolean flags[resid, frame] for debugging/reuse

Notes
-----
- Handles triclinic boxes (including rhombic dodecahedra) through MDAnalysis PBC.
- Intermittent tolerance (in ps) allows brief losses of the state to be ignored.
"""

import argparse
import logging
from typing import Dict, Tuple, List
import csv
import numpy as np
import MDAnalysis as mda
import math
from MDAnalysis.lib.distances import capped_distance
import water_properties as wp
import waterlib as wl


def parse_args():
    p = argparse.ArgumentParser(
        description="Residence times of structurally-filtered hydration water near protein"
    )
    p.add_argument("--top", required=True, help="Topology (e.g., topol.tpr, .psf, .pdb)")
    p.add_argument("--traj", required=True, help="Trajectory (e.g., .xtc, .dcd, .trr)")
    p.add_argument("--cutoff", type=float, required=True,
                   help="Hydration cutoff in A (use 2nd minimum of protein–water RDF)")
    p.add_argument("--rcut", type=float, default=3.5,
                   help="Neighbor cutoff (nm) for tetrahedrality q (default: 3.5 A)")
    p.add_argument("--q-thresh", type=float, default=0.60,
                   help="Tetrahedrality threshold q (default: 0.60)")
    p.add_argument("--sel-water", default="resname SOL and element O",
                   help="Selection for water oxygens (default: 'resname SOL and element O')")
    p.add_argument("--sel-protein", default="protein",
                   help="Selection for protein (default: 'protein')")
    p.add_argument("--stride", type=int, default=1,
                   help="Use every Nth frame (default: 1)")
    p.add_argument("--tmax-lag", type=int, default=200,
                   help="Max lag (frames) for survival function (default: 200)")
    p.add_argument("--intermittent-ps", type=float, default=0.0,
                   help="Allow brief OFF gaps up to this many ps (intermittent RT). Default 0 = continuous")
    p.add_argument("--out-prefix", default="rt_struct",
                   help="Output prefix (default: rt_struct)")
    p.add_argument("--verbose", action="store_true", help="Verbose logging")
    p.add_argument("--q-mode", choices=["python","wl"], default="wl",
                help="Use Fortran-backed q (wl) or Python q implementation")
    p.add_argument("--q-high-A", type=float, default=5.0,
                help="High cutoff (Å) for nearest-neighbor search in wl.getOrderParamq (default 5.0)")
    p.add_argument("--q-low-A", type=float, default=0.0,
                help="Low cutoff (Å) for nearest-neighbor search in wl.getOrderParamq (default 0.0)")
    p.add_argument("--geom-mode", choices=["q", "angles"], default="q",
                help="Use tetrahedral order parameter (q) or angle windows for geometry")
    p.add_argument("--angle-low", type=float, default=100.0,
                help="Lower bound of angle window in degrees (e.g., 100 for tetrahedral)")
    p.add_argument("--angle-high", type=float, default=120.0,
                help="Upper bound of angle window in degrees (e.g., 120 for tetrahedral)")
    p.add_argument("--angle-rule", choices=["any","count","median"], default="any",
                help="Reduce the 6 NN angles to a per-water flag: "
                        "'any'→any angle in window; 'count'→at least --angle-k in window; "
                        "'median'→median angle in window lies in range")
    p.add_argument("--angle-k", type=int, default=1,
                help="If --angle-rule=count, require at least K of 6 angles in the window")
    p.add_argument("--max-bridged-gaps-per-run", type=int, default=None,
                help="Max number of OFF gaps (<= intermittent_ps) allowed to be bridged inside one episode. "
                        "Default None = unlimited (subject to --max-cum-off-ps). 0 = continuous.")
    p.add_argument("--max-cum-off-ps", type=float, default=0.0,
                help="Max cumulative bridged OFF time per episode (ps). Default large -> none.")
    p.add_argument("--min-on-island-ps", type=float, default=20.0,
                help="Minimum ON island length (ps) to keep when chaining; shorter ON blips are ignored. Default 20.")
    p.add_argument("--region", choices=["shell", "bulk"], default="shell",
                help="Which region to flag: shell (around cutoff) or bulk (=not around). Default: shell.")
    p.add_argument("--ang-batch", type=int, default=2000,
                help="Batch size for angle computation in bulk/shell (default 2000)")
    p.add_argument("--by-residue", action="store_true",
                help="Compute per-residue residence times (compares all residues).")
    p.add_argument("--res-filter", default=None,
                help="Optional MDAnalysis selection to restrict residues (e.g. 'name VAL' or 'resid 7 14'). "
                        "Applied within --sel-protein.")
    p.add_argument("--per-res-out", default="rt_struct_perres",
                help="Output prefix for per-residue tables (default: rt_struct_perres)")

    return p.parse_args()


def setup_logging(verbose: bool):
    lvl = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=lvl, format="%(asctime)s | %(levelname)s | %(message)s")


def run_lengths_in_frames(arr: np.ndarray) -> np.ndarray:
    """Return an array of run lengths (in frames) for arr (bool/0-1), no bridging."""
    x = np.asarray(arr, dtype=np.uint8)
    if x.size == 0 or x.max() == 0:
        return np.empty(0, dtype=np.int32)
    on = x == 1
    starts = np.flatnonzero(on & np.r_[True, ~on[:-1]])
    ends   = np.flatnonzero(on & np.r_[~on[1:], True]) + 1  # exclusive
    return (ends - starts).astype(np.int32)

def lifetimes_continuous_all(flags: dict[int, np.ndarray], dt_ps: float) -> np.ndarray:
    """Concatenate lifetimes (ps) for all molecules, no bridging."""
    chunks = []
    for arr in flags.values():
        L = run_lengths_in_frames(arr)
        if L.size:
            chunks.append(L)
    if not chunks:
        return np.empty(0, float)
    Lall = np.concatenate(chunks, axis=0)
    return Lall.astype(float) * dt_ps


def _angles_flag_from_six(angles_deg: np.ndarray,
                          lo: float, hi: float,
                          rule: str = "any", k: int = 1) -> bool:
    """Reduce the 6 angles (deg) to a per-water boolean under a window [lo,hi]."""
    within = (angles_deg >= lo) & (angles_deg <= hi)
    if rule == "any":
        return bool(np.any(within))
    elif rule == "count":
        return bool(np.count_nonzero(within) >= k)
    elif rule == "median":
        return bool((np.median(angles_deg) >= lo) and (np.median(angles_deg) <= hi))
    else:
        raise ValueError(f"unknown angle rule: {rule}")

def _six_angles_for_center(apos: np.ndarray, nn_pos: np.ndarray, BoxDims_A: np.ndarray) -> np.ndarray:
    """
    Use your Fortran to get the 6 pairwise angles (deg) between the 4 NN vectors around center apos.
    nn_pos must be (4,3) in Å, already PBC-reimaged around apos.
    """
    # wl.tetracosang(center, neighbors(4,3), Box) -> (4,4) deg, symmetric, zero diagonal
    angMat = wl.tetracosang(apos, nn_pos, BoxDims_A)
    angs = angMat[np.triu_indices(4, k=1)].astype(float)  # 6 values, deg
    return angs



def _normalize_neighbors(dists, idxs):
    """For a SINGLE center: return 1D float distances and 1D int indices."""
    # object array (ragged) → first element
    if isinstance(idxs, np.ndarray) and idxs.dtype == object:
        return np.asarray(dists[0], dtype=float), np.asarray(idxs[0], dtype=int)
    # 2D arrays → first row
    if np.ndim(idxs) == 2:
        return np.asarray(dists[0], dtype=float), np.asarray(idxs[0], dtype=int)
    # already 1D
    return np.asarray(dists, dtype=float), np.asarray(idxs, dtype=int)


def dims_to_gro3_A(dim6):
    """
    MDAnalysis ts.dimensions = [a, b, c, alpha, beta, gamma] in Å / deg
    → GRO 3-number box (Å) suitable for rhombic/triclinic use:
       (a, b*sin(gamma), c*zcomp)
    """
    a_A, b_A, c_A, alpha_d, beta_d, gamma_d = dim6
    alpha = np.deg2rad(alpha_d); beta = np.deg2rad(beta_d); gamma = np.deg2rad(gamma_d)

    cos_a, cos_b, cos_g = np.cos(alpha), np.cos(beta), np.cos(gamma)
    sin_g = np.sin(gamma)

    # v3z factor for triclinic cell (clamp tiny negatives from FP)
    zfac_sq = 1.0 - cos_b**2 - ((cos_a - cos_b*cos_g) / max(sin_g, 1e-12))**2
    zfac_sq = max(zfac_sq, 0.0)

    v2y_A = b_A * sin_g
    v3z_A = c_A * np.sqrt(zfac_sq)
    return np.array([a_A, v2y_A, v3z_A], dtype=float)


def tetrahedral_q_for_one(local_idx: int, pos: np.ndarray, box: np.ndarray, rcut_A: float) -> tuple[float, int]:
    """
    Tetrahedral order parameter q for water O at `local_idx` using neighbors within `rcut_A` (Å).
    Returns:
        (q_scalar, cnt) where q_scalar is a Python float (or math.nan) and cnt is the # of neighbor O's (excl. self).
    Notes:
        - Robust to 1D/2D/object outputs from capped_distance.
        - Removes self before counting/sorting.
        - Picks the 4 NEAREST among neighbors within rcut_A.
    """
    center = pos[local_idx][np.newaxis, :]                      # shape (1,3)
    dists, idxs = capped_distance(center, pos, max_cutoff=rcut_A, box=box)
    d1, i1 = _normalize_neighbors(dists, idxs)                  # 1D arrays

    # remove self if present
    mask = (i1 != local_idx)
    i1 = i1[mask]
    d1 = d1[mask]

    cnt = int(i1.size)
    if cnt < 4:
        return (math.nan, cnt)

    # choose the 4 nearest neighbors
    order = np.argsort(d1)[:4]
    nn = np.array(i1[order], dtype=int).ravel()                 # (4,)
    vecs = pos[nn] - pos[local_idx]                             # (4,3)
    norms = np.linalg.norm(vecs, axis=1)

    if np.any(norms == 0.0):
        return (math.nan, cnt)

    qsum = 0.0
    for i in range(3):
        vi = vecs[i]
        ni = norms[i]
        for j in range(i+1, 4):
            vj = vecs[j]
            nj = norms[j]
            cospsi = float(np.dot(vi, vj) / (ni * nj))          # scalar
            qsum += (cospsi + 1.0/3.0) ** 2

    q = 1.0 - (3.0/8.0) * qsum
    return (float(q), cnt)


# --- Bootstrap utilities ---
def bootstrap_ci(values: np.ndarray, stat_fn, B: int = 5000, seed: int = 0, pct=(2.5, 97.5)):
    """
    Generic bootstrap CI for a 1D array of values (nan-safe).
    - stat_fn is a function mapping array -> scalar (e.g., np.nanmean, np.nanmedian).
    - Returns (stat, lo, hi, se) where se is the bootstrap std of the stat.
    """
    v = np.asarray(values, float)
    v = v[~np.isnan(v)]
    if v.size == 0:
        return (float("nan"), float("nan"), float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, v.size, size=(B, v.size))
    # gather and compute statistic along axis=1
    samples = v[idx]
    stats = np.apply_along_axis(stat_fn, 1, samples)
    stat = stat_fn(v)
    lo, hi = np.percentile(stats, pct)
    se = float(np.std(stats, ddof=1))
    return (float(stat), float(lo), float(hi), se)



def classify_frame_flags(
    u: mda.Universe,
    sel_protein: str,
    sel_water: str,
    cutoff: float,     # Å or nm as you’re using elsewhere; just be consistent with selection units
    rcut: float,       # neighbor search radius for q (Å if using MDAnalysis defaults)
    q_thresh: float,
    stride: int,
    geom_mode: str,
    q_mode: str,
    q_low_A: float,
    q_high_A: float,
    angle_low: float,
    angle_high: float,
    angle_rule: str,
    angle_k: int,
    region: str,
    ang_batch: int
) -> Tuple[Dict[int, np.ndarray], float, List[int]]:

    waters = u.select_atoms(sel_water)
    
    if region == "shell":
        region_sel = u.select_atoms(
            f"(around {cutoff} {sel_protein}) and ({sel_water})",
            updating=True
        )
    else:
        # BULK = not around protein within cutoff
        region_sel = u.select_atoms(
            f"({sel_water}) and not around {cutoff} ({sel_protein})",
            updating=True
        )

    # global -> local index map for the selected water oxygens (build once)
    water_atoms = waters.atoms
    g2l = {int(g): i for i, g in enumerate(water_atoms.indices)}

    # estimate dt (ps) from sampled frames
    times = [ts.time for ts in u.trajectory[::stride]]
    times = np.asarray(times, float)
    if len(times) >= 2:
        dt_ps = float(np.median(np.diff(times)))
    else:
        dt_ps = float(getattr(u.trajectory, "dt", 1.0))

    # containers
    flags: Dict[int, List[bool]] = {}    # KEYED BY GLOBAL O-ATOM INDEX
    frame_indices: List[int] = []

    # iterate frames
    u.trajectory[0]
    sampled = 0
    for abs_fi, ts in enumerate(u.trajectory):
        if abs_fi % stride != 0:
            continue
        sampled += 1
        frame_indices.append(abs_fi)
        box = ts.dimensions.copy()

        # Build current shell lists once
        gi_list, li_list = [], []
        for atom in region_sel.atoms:               # O atoms per your sel_water
            gi = int(atom.index)                   # global
            li = g2l.get(gi)                       # local in waters.positions
            if li is not None:
                gi_list.append(gi)
                li_list.append(li)
        current_keys = set(gi_list)

        pass_keys = set()
        qvals_for_log = []

        if geom_mode == "q":
            # === CHOOSE ONE MODE ===
            if q_mode == "wl":
                # Vectorized q via your Fortran-backed function
                subPos = waters.positions[np.asarray(li_list, dtype=int)]  # (Nshell,3) Å
                Pos    = waters.positions                                   # (Nall,3) Å
                Box    = dims_to_gro3_A(box)                                # A, GRO-3 number

                qVals = wp.getOrderParamqFourO(subPos, Pos, Box, lowCut=q_low_A, highCut=q_high_A)  # returns shape (Nshell,)
                # Threshold + logging
                for gi, q in zip(gi_list, qVals):
                    if not math.isnan(float(q)):
                        qvals_for_log.append(float(q))
                        if q >= q_thresh:
                            pass_keys.add(gi)

            elif q_mode == "python":
                # Python per-atom q (cutoff or k4 depending on your tetrahedral_q_for_one)
                for gi, li in zip(gi_list, li_list):
                    qval, cnt = tetrahedral_q_for_one(li, waters.positions, box, rcut)
                    if cnt >= 4 and not math.isnan(float(qval)):
                        qvals_for_log.append(float(qval))
                        if qval >= q_thresh:
                            pass_keys.add(gi)
            else:
                raise ValueError(f"Unknown q_mode: {q_mode}")

        elif geom_mode == "angles":
            # Find neighbors once via WL; for each center, pick 4 nearest and compute 6 angles
            # Use the same neighbor finder as your q path so definitions match
            li_arr = np.asarray(li_list, dtype=int)
            gi_arr = np.asarray(gi_list, dtype=int)

            # nearNeighbs: boolean mask per center over Pos rows (Å within [q_low_A, q_high_A])
            subPos = waters.positions[np.asarray(li_list, int)]  # (Nshell,3) Å
            Pos    = waters.positions                             # (Nall,3) Å
            BoxA3  = dims_to_gro3_A(box)                          # Å (GRO-3)
            B = max(1, ang_batch)

            # nothing to do if no candidates this frame
            if gi_arr.size == 0:
                pass

            else:
                try:
                    # process centers in batches to keep memory bounded
                    for s in range(0, gi_arr.size, B):
                        e = min(s + B, gi_arr.size)
                        sub_idx = li_arr[s:e]             # local indices into Pos
                        subPos  = Pos[sub_idx]            # (batch,3)
                        # positions of neighbors reimaged around center

                        # Fortran neighbor finder: boolean mask per center over Pos rows
                        # neighbors within [q_low_A, q_high_A] Å
                        nn_bool = wl.nearneighbors(subPos, Pos, BoxA3, q_low_A, q_high_A).astype(bool)

                        # Iterate rows in the batch
                        for r in range(e - s):
                            mask = nn_bool[r]
                            # need ≥ 4 neighbors to form 6 angles
                            if np.count_nonzero(mask) < 4:
                                continue

                            apos    = subPos[r]                  # (3,)
                            neigh   = Pos[mask]                  # (M,3)
                            # reimage neighbors around center for correct angles/distances
                            neighRI = wl.reimage(neigh, apos, BoxA3)   # (M,3)

                            # choose the 4 nearest
                            # (use squared distances to avoid sqrt)
                            dv   = neighRI - apos
                            d2   = np.einsum("ij,ij->i", dv, dv)
                            nn4  = np.argsort(d2)[:4]
                            nnpos = neighRI[nn4]                 # (4,3)

                            # 6 angles (deg) from Fortran
                            angMat  = wl.tetracosang(apos, nnpos, BoxA3)  # (4,4) symmetric, zero diag
                            six_deg = angMat[np.triu_indices(4, k=1)].astype(float)  # (6,)

                            # window rule
                            if _angles_flag_from_six(six_deg, angle_low, angle_high, rule=angle_rule, k=angle_k):
                                pass_keys.add(int(gi_arr[s + r]))

                    # drop references promptly for GC
                    del nn_bool
                except Exception as e:
                    logging.exception(f"Angle batch failed at frame {sampled} with {li_arr.size} candidates (batch={B})")
                    raise

            # log percentiles every 10th sampled frame
            if sampled % 10 == 0:
                logging.debug(
                    f"frame {sampled:4d}: region={region} candidates={gi_arr.size} "
                    f"batch={B} pass={len(pass_keys)}"
                )
        else:
            raise ValueError(f"Unknown geom_mode: {geom_mode}")
        # union of keys we must update this frame (all series kept same length)
        keys_to_update = set(flags.keys()) | current_keys

        # backfill any brand-new keys with False up to previous frame count
        backfill_len = sampled - 1
        for gi in current_keys:
            if gi not in flags:
                flags[gi] = [False] * backfill_len

        # append exactly one value per key for THIS frame
        for gi in keys_to_update:
            flags[gi].append(gi in pass_keys)

        logging.debug(
            f"frame {sampled:5d}: shell_atoms={len(current_keys):5d}, pass_q={len(pass_keys):5d}"
        )

    # safety: normalize lengths (should already match)
    final_len = sampled
    for gi, arr in flags.items():
        if len(arr) < final_len:
            arr.extend([False] * (final_len - len(arr)))

    flags_np = {gi: np.asarray(arr, dtype=bool) for gi, arr in flags.items()}
    return flags_np, dt_ps, frame_indices


def lifetimes_from_flags(
    arr: np.ndarray,
    dt_ps: float,
    intermittent_ps: float = 0.0,
    *,
    max_bridged_gaps_per_run: int | None = None,  # e.g., 1 for single-gap rule
    max_cum_off_ps: float | None = None,          # e.g., 80.0 caps total bridged OFF
    min_on_island_ps: float = 0.0                 # e.g., 20.0 ignores 1-frame ON blips
) -> list[float]:
    """
    Return ON-interval lifetimes (ps) from a boolean series.
    Bridging:
      - per-gap: merge OFF gaps <= intermittent_ps
      - optional: limit # of bridged gaps per run and/or cumulative bridged OFF time
      - optional: require ON islands to be at least min_on_island_ps to count/keep
    """
    x = arr.astype(np.int8)
    n = len(x)
    lifetimes: list[float] = []
    if n == 0:
        return lifetimes

    gap_max = int(round(intermittent_ps / dt_ps)) if intermittent_ps > 0 else 0
    min_on_frames = int(round(min_on_island_ps / dt_ps)) if min_on_island_ps > 0 else 0
    max_cum_off_frames = int(round(max_cum_off_ps / dt_ps)) if max_cum_off_ps else None

    i = 0
    while i < n:
        # find start of ON
        while i < n and x[i] == 0:
            i += 1
        if i >= n:
            break

        start = i
        bridged = 0
        cum_off = 0
        while i < n:
            # extend through ON island
            j = i + 1
            while j < n and x[j] == 1:
                j += 1
            on_len = j - i

            # optional: ignore too-short ON blips (don’t let 1-frame positives keep chaining)
            if min_on_frames and on_len < min_on_frames:
                # treat this short ON as OFF (erase it)
                x[i:j] = 0
                i = j
                # do not end the current run; keep searching from j
                continue

            # reached end or next is OFF
            k = j
            # measure OFF gap following this ON island
            off_len = 0
            while k < n and x[k] == 0:
                off_len += 1
                k += 1

            # if end, close the run
            if k >= n:
                i = j
                break

            # decide whether to bridge this OFF gap
            can_bridge = (gap_max > 0 and off_len > 0 and off_len <= gap_max)
            if can_bridge:
                # limits: number of gaps and cumulative OFF
                if (max_bridged_gaps_per_run is not None and bridged >= max_bridged_gaps_per_run):
                    # stop bridging due to gap-count limit
                    i = j  # end run before this OFF gap
                    break
                if (max_cum_off_frames is not None and (cum_off + off_len) > max_cum_off_frames):
                    # stop bridging due to cumulative OFF cap
                    i = j
                    break
                # bridge: include OFF gap and continue with next ON island
                bridged += 1
                cum_off += off_len
                i = k  # continue run after the gap
                continue
            else:
                # OFF gap too large: end run before the gap
                i = j
                break

        # record the run from 'start' to current i
        if i > start:
            lifetimes.append((i - start) * dt_ps)

    return lifetimes


def lifetimes_continuous_from_flags(flags: dict[int, np.ndarray], dt_ps: float) -> np.ndarray:
    """
    Continuous lifetimes from raw flags (no bridging).
    Robust to arrays that start/end ON or are all OFF.
    """
    all_runs = []
    for arr in flags.values():
        x = np.asarray(arr, dtype=np.uint8)
        if x.size == 0 or x.max() == 0:
            continue  # no ON

        on = x == 1
        # starts: ON where previous is OFF (or at index 0)
        starts = np.flatnonzero(on & np.r_[True, ~on[:-1]])
        # ends: ON where next is OFF (or at last index); use exclusive end index
        ends   = np.flatnonzero(on & np.r_[~on[1:], True]) + 1

        # lengths in frames (ends are exclusive)
        lengths_fr = ends - starts
        if lengths_fr.size:
            all_runs.extend(lengths_fr * dt_ps)

    return np.asarray(all_runs, float)


def run_lengths_in_frames(arr: np.ndarray) -> np.ndarray:
    x = np.asarray(arr, dtype=np.uint8)
    if x.size == 0 or x.max() == 0:
        return np.empty(0, dtype=np.int32)
    on = x == 1
    starts = np.flatnonzero(on & np.r_[True, ~on[:-1]])
    ends   = np.flatnonzero(on & np.r_[~on[1:], True]) + 1   # exclusive
    return (ends - starts).astype(np.int32)

def lifetimes_continuous_two_pass(flags: dict[int, np.ndarray], dt_ps: float,
                                  keep_array: bool = True):
    """
    Returns: lifetimes_ps (np.ndarray or None),
             C (start-conditioned survival, np.ndarray), tau_corr_ps (float)
    """
    # Pass 1: count runs and max length
    total_runs = 0
    max_len = 0
    for arr in flags.values():
        L = run_lengths_in_frames(arr)
        total_runs += int(L.size)
        if L.size:
            m = int(L.max())
            if m > max_len: max_len = m

    if total_runs == 0:
        return (np.empty(0,float) if keep_array else None,
                np.zeros(0,float), 0.0)

    # Survival from lengths via histogram (no need to store all lifetimes for C)
    hist = np.zeros(max_len + 1, dtype=np.int64)
    # Optional: allocate final lifetimes array once
    lifetimes_ps = (np.empty(total_runs, dtype=float) if keep_array else None)

    # Pass 2: fill histogram (and lifetimes array if requested)
    pos = 0
    for arr in flags.values():
        L = run_lengths_in_frames(arr)  # int frames
        if L.size == 0: continue
        # update histogram
        binc = np.bincount(L, minlength=hist.size)
        hist[:binc.size] += binc
        # optionally store lifetimes
        if keep_array:
            n = L.size
            lifetimes_ps[pos:pos+n] = L.astype(float) * dt_ps
            pos += n

    # Build start-conditioned survival C[k] = P(L >= k+1)
    # tail[k] = count of lengths >= k
    tail = np.cumsum(hist[::-1])[::-1]
    # C for k = 1..max_len  → index shift by 1
    C = (tail[1:max_len+1] / float(total_runs)).astype(float)
    tau_corr_ps = float(C.sum() * dt_ps)

    return lifetimes_ps, C, tau_corr_ps


def _pairs_to_wloc_indices(pairs) -> np.ndarray:
    p = np.asarray(pairs)
    if p.ndim == 2 and p.shape[1] == 2:
        # standard case: columns [i_ref, j_conf]
        return np.unique(p[:, 1].astype(int))
    elif p.ndim == 1:
        # degenerate case: reference is a single point → returns j_conf only
        return np.unique(p.astype(int))
    else:
        return np.empty(0, dtype=int)


def classify_frame_flags_per_res(
    u: mda.Universe,
    sel_protein: str,
    sel_water: str,
    cutoff: float,
    rcut: float,
    q_thresh: float,
    stride: int,
    geom_mode: str,
    q_mode: str,
    q_low_A: float,
    q_high_A: float,
    angle_low: float,
    angle_high: float,
    angle_rule: str,
    angle_k: int,
    region: str,
    ang_batch: int,
    res_filter: str | None = None
) -> Tuple[Dict[int, Dict[int, np.ndarray]], float, List[int], List[int]]:
    """
    Returns:
      flags_by_res: {resindex: {water_global_index: bool[np_frames]}}
      dt_ps:        frame spacing (ps)
      frame_indices: absolute trajectory frame indices sampled
      resindices:   list of protein residue indices used
    Notes:
      - Proximity is residue-centric: water O within cutoff of *that residue's atoms*.
      - Geometry is computed once per frame for all shell waters; then intersected per residue.
      - 'region'=='shell' or 'bulk' behaves as in your global version:
        * if 'shell': candidate waters = around whole protein; per-res subsets are
          the ones also within cutoff of that residue.
        * if 'bulk' : candidate waters = not around whole protein (typical use here is per-res shell; bulk per-res is uncommon but supported with the same logic by proximity to residue and 'bulk' global mask).
    """
    protein_all = u.select_atoms(sel_protein)
    if res_filter:
        # filter residue list without breaking chain topology
        prot_residues = protein_all.select_atoms(res_filter).residues
    else:
        prot_residues = protein_all.residues

    waters = u.select_atoms(sel_water)
    water_atoms = waters.atoms
    g2l = {int(g): i for i, g in enumerate(water_atoms.indices)}  # global->local map for waters

    # dt estimate
    times = np.asarray([ts.time for ts in u.trajectory[::stride]], float)
    dt_ps = float(np.median(np.diff(times))) if times.size >= 2 else float(getattr(u.trajectory, "dt", 1.0))

    # Pre-allocate per-res containers
    flags_by_res: Dict[int, Dict[int, List[bool]]] = {int(r.resindex): {} for r in prot_residues}
    frame_indices: List[int] = []
    resindices = [int(r.resindex) for r in prot_residues]

    # region masks (global)
    if region == "shell":
        region_sel = u.select_atoms(f"(around {cutoff} {sel_protein}) and ({sel_water})", updating=True)
    else:
        region_sel = u.select_atoms(f"({sel_water}) and not around {cutoff} ({sel_protein})", updating=True)

    # Iterate frames
    u.trajectory[0]
    sampled = 0
    for abs_fi, ts in enumerate(u.trajectory):
        if abs_fi % stride != 0:
            continue
        sampled += 1
        frame_indices.append(abs_fi)
        box6 = ts.dimensions.copy()
        BoxA3 = dims_to_gro3_A(box6)

        # ---- (1) GLOBAL CANDIDATES THIS FRAME (by region) ----
        gi_list, li_list = [], []
        for atom in region_sel.atoms:
            gi = int(atom.index)
            li = g2l.get(gi)
            if li is not None:
                gi_list.append(gi)
                li_list.append(li)

        # nothing to do this frame
        if not gi_list:
            # extend existing per-res dicts with False for all known keys
            for rid, rd in flags_by_res.items():
                # for keys already seen in this residue, append False
                for gi in rd.keys():
                    rd[gi].append(False)
            continue

        gi_arr = np.asarray(gi_list, dtype=int)
        li_arr = np.asarray(li_list, dtype=int)

        # ---- (2) GEOMETRY EVAL ONCE FOR ALL CANDIDATES ----
        pass_global: set[int] = set()

        if geom_mode == "q":
            if q_mode == "wl":
                subPos = waters.positions[li_arr]   # (Nshell,3)
                Pos    = waters.positions
                qVals  = wp.getOrderParamqFourO(subPos, Pos, BoxA3, lowCut=q_low_A, highCut=q_high_A)
                for gi, qv in zip(gi_arr, qVals):
                    qf = float(qv)
                    if not math.isnan(qf) and qf >= q_thresh:
                        pass_global.add(int(gi))
            elif q_mode == "python":
                for gi, li in zip(gi_arr, li_arr):
                    qval, cnt = tetrahedral_q_for_one(int(li), waters.positions, box6, rcut)
                    if cnt >= 4 and not math.isnan(float(qval)) and qval >= q_thresh:
                        pass_global.add(int(gi))
            else:
                raise ValueError(f"Unknown q_mode: {q_mode}")

        elif geom_mode == "angles":
            Pos = waters.positions
            B = max(1, ang_batch)
            for s in range(0, gi_arr.size, B):
                e = min(s + B, gi_arr.size)
                sub_idx = li_arr[s:e]
                centers = Pos[sub_idx]
                nn_bool = wl.nearneighbors(centers, Pos, BoxA3, q_low_A, q_high_A).astype(bool)
                for r in range(e - s):
                    mask = nn_bool[r]
                    if np.count_nonzero(mask) < 4:
                        continue
                    apos = centers[r]
                    neigh = Pos[mask]
                    neighRI = wl.reimage(neigh, apos, BoxA3)
                    dv = neighRI - apos
                    d2 = np.einsum("ij,ij->i", dv, dv)
                    nn4 = np.argsort(d2)[:4]
                    nnpos = neighRI[nn4]
                    angMat = wl.tetracosang(apos, nnpos, BoxA3)
                    six_deg = angMat[np.triu_indices(4, k=1)].astype(float)
                    if _angles_flag_from_six(six_deg, angle_low, angle_high, rule=angle_rule, k=angle_k):
                        pass_global.add(int(gi_arr[s + r]))
            # drop refs for GC
            # (no-op in CPython small scope)

        else:
            raise ValueError(f"Unknown geom_mode: {geom_mode}")

        # ---- (3) PER-RESIDUE PROXIMITY & FLAG UPDATES ----
        # We find, for each residue, which of the *global* candidate waters lie within cutoff of that residue's atoms.
        # Use capped_distance residue-atoms ↔ water positions (all waters), but only keep those in gi_arr.
        wpos = waters.positions
        wgi = water_atoms.indices  # global IDs in same order as wpos rows

        # For quick membership test of global candidates this frame:
        cand_gi_set = set(int(x) for x in gi_arr)

        for res in prot_residues:
            rid = int(res.resindex)
            # neighbors within cutoff Å of this residue (using *all* water O, then filter)
            pairs = capped_distance(res.atoms.positions, wpos, max_cutoff=cutoff, box=box6, return_distances=False)
            # unique local-water rows in wpos that are near this residue
            wloc_unique = _pairs_to_wloc_indices(pairs)
            if pairs.size == 0:
                # append False to all already-seen waters for this residue
                for gi in flags_by_res[rid].keys():
                    flags_by_res[rid][gi].append(False)
                continue


            # map local -> global
            gi_near = [int(wgi[j]) for j in wloc_unique if int(wgi[j]) in cand_gi_set]

            # Passing geometry *and* near this residue:
            res_pass = set(g for g in gi_near if g in pass_global)
            res_current = set(gi_near)  # seen near this residue this frame

            # backfill new keys for this residue
            backfill_len = sampled - 1
            for gi in res_current:
                if gi not in flags_by_res[rid]:
                    flags_by_res[rid][gi] = [False] * backfill_len

            # union of keys already tracked for this residue this run
            keys_to_update = set(flags_by_res[rid].keys()) | res_current
            for gi in keys_to_update:
                flags_by_res[rid][gi].append(gi in res_pass)

    # Normalize per-res lengths
    final_len = sampled
    flags_by_res_np: Dict[int, Dict[int, np.ndarray]] = {}
    for rid, rd in flags_by_res.items():
        rd_np: Dict[int, np.ndarray] = {}
        for gi, arr in rd.items():
            if len(arr) < final_len:
                arr.extend([False] * (final_len - len(arr)))
            rd_np[int(gi)] = np.asarray(arr, dtype=bool)
        flags_by_res_np[int(rid)] = rd_np

    return flags_by_res_np, dt_ps, frame_indices, resindices


def survival_from_starts(flags: dict[int, np.ndarray], tmax: int) -> np.ndarray:
    if not flags:
        return np.zeros(0, float)
    Ls = {len(a) for a in flags.values()}
    if len(Ls) != 1:
        raise ValueError("Flag arrays must all have same length")
    L = Ls.pop()
    tmax = min(tmax, L)

    C = np.zeros(tmax, dtype=float)
    n_runs = 0
    for arr in flags.values():
        x = np.asarray(arr, dtype=np.uint8)
        if x.size == 0:
            continue
        on = x == 1
        starts = np.flatnonzero(on & np.r_[True, ~on[:-1]])
        ends   = np.flatnonzero(on & np.r_[~on[1:], True]) + 1
        for s, e in zip(starts, ends):
            run_len = e - s
            m = min(run_len, tmax)
            C[:m] += 1.0
            n_runs += 1
    if n_runs > 0:
        C /= float(n_runs)
    return C


def survival_from_lengths(lengths_frames: np.ndarray, tmax: int | None = None) -> np.ndarray:
    """
    Start-conditioned survival C[k] = P(L >= k+1) from integer lengths (frames).
    """
    if lengths_frames.size == 0:
        return np.zeros(0, float)
    L = lengths_frames
    K = int(L.max())
    if tmax is not None:
        K = min(K, int(tmax))
    # histogram of lengths
    counts = np.bincount(L, minlength=K+1)  # index = length
    # tail sum for k = 1..K  (we want >= k)
    tail = np.cumsum(counts[::-1])[::-1]
    # C[k-1] = tail[k] / total, for k=1..K
    C = tail[1:K+1] / float(L.size)
    return C


def main():
    args = parse_args()
    setup_logging(args.verbose)
    logging.info("Loading trajectory...")
    u = mda.Universe(args.top, args.traj)

    if args.by_residue:
        flags_by_res, dt_ps, frame_idx, resindices = classify_frame_flags_per_res(
            u,
            sel_protein=args.sel_protein,
            sel_water=args.sel_water,
            cutoff=args.cutoff,
            rcut=args.rcut,
            q_thresh=args.q_thresh,
            stride=args.stride,
            geom_mode=args.geom_mode,
            q_mode=args.q_mode,
            q_low_A=args.q_low_A,
            q_high_A=args.q_high_A,
            angle_low=args.angle_low,
            angle_high=args.angle_high,
            angle_rule=args.angle_rule,
            angle_k=args.angle_k,
            region=args.region,
            ang_batch=args.ang_batch,
            res_filter=args.res_filter
        )

        # Summaries per residue
        rows = []
        for rid in resindices:
            res = u.select_atoms(args.sel_protein).residues[rid]
            reslabel = f"{res.segid}:{res.resname}{res.resid}"
            inner = flags_by_res[rid]

            # choose continuous fast path if eligible
            if args.intermittent_ps == 0.0 and args.max_cum_off_ps == 0.0 and args.min_on_island_ps == 0.0:
                lifetimes_ps, C, tau_corr_ps = lifetimes_continuous_two_pass(inner, dt_ps, keep_array=True)
            else:
                tmp = []
                for arr in inner.values():
                    tmp.extend(
                        lifetimes_from_flags(
                            arr, dt_ps,
                            intermittent_ps=args.intermittent_ps,
                            max_bridged_gaps_per_run=args.max_bridged_gaps_per_run,
                            max_cum_off_ps=args.max_cum_off_ps,
                            min_on_island_ps=args.min_on_island_ps
                        )
                    )
                lifetimes_ps = np.asarray(tmp, float)
                # survival & tau for bridged case:
                L_frames = np.rint(lifetimes_ps / dt_ps).astype(int) if lifetimes_ps.size else np.empty(0, int)
                C = survival_from_lengths(L_frames, tmax=None)
                tau_corr_ps = float(C.sum() * dt_ps) if C.size else 0.0

            N = lifetimes_ps.size
            mean_tau = float(np.nanmean(lifetimes_ps)) if N else 0.0
            med_tau  = float(np.nanmedian(lifetimes_ps)) if N else 0.0
            mean_stat, mean_lo, mean_hi, mean_se = bootstrap_ci(lifetimes_ps, np.nanmean, B=5000, seed=123)
            med_stat,  med_lo,  med_hi,  med_se  = bootstrap_ci(lifetimes_ps, np.nanmedian, B=5000, seed=123)

            rows.append((
                rid, reslabel, N, mean_tau, med_tau,
                mean_stat, mean_lo, mean_hi, mean_se,
                med_stat, med_lo, med_hi, med_se, tau_corr_ps, len(inner)
            ))

            # Optional per-residue artifacts (comment out if too heavy)
            np.save(f"{args.per_res_out}_rid{rid}_lifetimes.npy", lifetimes_ps)
            np.save(f"{args.per_res_out}_rid{rid}_survival.npy", C)
            np.savez_compressed(f"{args.per_res_out}_rid{rid}_flags.npz",
                                **{f"wat_{gi}": arr for gi, arr in inner.items()})

        # Write a single comparison CSV
        with open(f"{args.per_res_out}_summary.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["resindex","label","N_runs",
                        "mean_ps","median_ps",
                        "mean_BS_ps","mean_lo","mean_hi","mean_se",
                        "median_BS_ps","median_lo","median_hi","median_se",
                        "tau_corr_ps","n_series"])
            w.writerows(rows)

        logging.info(f"Wrote per-residue: {args.per_res_out}_summary.csv "
                    f"+ per-res flags/survival/lifetimes files")
        return

    else:
        flags, dt_ps, frame_idx = classify_frame_flags(
            u,
            sel_protein=args.sel_protein,
            sel_water=args.sel_water,
            cutoff=args.cutoff,
            rcut=args.rcut,
            q_thresh=args.q_thresh,
            stride=args.stride,
            geom_mode=args.geom_mode,
            q_mode=args.q_mode,
            q_low_A=args.q_low_A,
            q_high_A=args.q_high_A,
            angle_low=args.angle_low,
            angle_high=args.angle_high,
            angle_rule=args.angle_rule,
            angle_k=args.angle_k,
            region=args.region,
            ang_batch=args.ang_batch
        )

        logging.info(f"Computing lifetimes (intermittent_ps={args.intermittent_ps:.3f})...")


        if args.intermittent_ps == 0.0 and args.max_cum_off_ps == 0.0 and args.min_on_island_ps == 0.0:
            # FAST PATH: exact continuous RT, vectorized
            #all_lifetimes = lifetimes_continuous_all(flags, dt_ps)
            all_lifetimes, C, tau_corr_ps = lifetimes_continuous_two_pass(flags, dt_ps, keep_array=True)
            mean_tau_cont = float(all_lifetimes.mean()) if all_lifetimes.size else 0.0
        else:
            # fall back to your bridged logic
            lifetimes_list = []
            for arr in flags.values():
                lifetimes_list.extend(
                    lifetimes_from_flags(arr, dt_ps,
                                        intermittent_ps=args.intermittent_ps,
                                        max_bridged_gaps_per_run=args.max_bridged_gaps_per_run,
                                        max_cum_off_ps=args.max_cum_off_ps,
                                        min_on_island_ps=args.min_on_island_ps)
                )
            all_lifetimes = np.asarray(lifetimes_list, float)
            mean_tau_cont = np.mean(all_lifetimes) if np.any(all_lifetimes) else 0.0

        median_tau = np.median(all_lifetimes) if np.any(all_lifetimes) else 0.0
        n_intervals = len(all_lifetimes)
        n_series = len(flags)

        runs = np.array(all_lifetimes, float)  # ps
        mean_stat, mean_lo, mean_hi, mean_se = bootstrap_ci(runs, np.nanmean, B=5000, seed=123)
        med_stat,  med_lo,  med_hi,  med_se  = bootstrap_ci(runs, np.nanmedian, B=5000, seed=123)

        logging.info(f"Mean RT = {mean_stat:.2f} ps  (95% CI {mean_lo:.2f}–{mean_hi:.2f}; SE {mean_se:.2f})")
        logging.info(f"Median RT = {med_stat:.2f} ps (95% CI {med_lo:.2f}–{med_hi:.2f}; SE {med_se:.2f})")

        # CI Sanity Check
        N = runs.size
        s = float(np.std(runs, ddof=1))
        se = s / (N**0.5) if N else float("nan")
        ci_half = 1.96*se
        logging.info(f"N_runs={N}, stdev={s:.2f} ps, SE={se:.3f} ps, approx 95% half-width={ci_half:.3f} ps")

        logging.info("Computing survival function and correlation integral...")

        # Save outputs
        np.save(f"{args.out_prefix}_lifetimes.npy", np.array(all_lifetimes, dtype=float))
        np.save(f"{args.out_prefix}_survival.npy", C)
        np.savez_compressed(f"{args.out_prefix}_flags.npz", **{f"rid_{rid}": arr for rid, arr in flags.items()})

        with open(f"{args.out_prefix}_summary.txt", "w") as fh:
            fh.write("# Residence time summary\n")
            fh.write(f"topology           : {args.top}\n")
            fh.write(f"trajectory         : {args.traj}\n")
            fh.write(f"stride             : {args.stride}\n")
            fh.write(f"frames_sampled     : {len(frame_idx)}\n")
            fh.write(f"dt_ps              : {dt_ps:.6f}\n")
            fh.write(f"cutoff_A           : {args.cutoff:.3f}\n")
            fh.write(f"rcut_A             : {args.rcut:.3f}\n")
            fh.write(f"q_thresh           : {args.q_thresh:.3f}\n")
            fh.write(f"intermittent_ps    : {args.intermittent_ps:.3f}\n")
            fh.write(f"max_cum_off_ps     : {args.max_cum_off_ps:.3f}\n")
            fh.write(f"min_on_island_ps   : {args.min_on_island_ps:.3f}\n")
            fh.write(f"n_resid_series     : {n_series}\n")
            fh.write(f"n_intervals        : {n_intervals}\n")
            fh.write(f"mean_tau_ps        : {mean_tau_cont:.6f}\n")
            fh.write(f"mean_tau_BS_ps     : {mean_stat:.6f}\n")
            fh.write(f"mean_tau_95CI_ps   : [{mean_lo:.6f}, {mean_hi:.6f}]\n")
            fh.write(f"median_tau_ps      : {median_tau:.6f}\n")
            fh.write(f"median_tau_BS_ps   : {med_stat:.6f}\n")
            fh.write(f"median_tau_95CI_ps : [{med_lo:.6f}, {med_hi:.6f}]\n")
            fh.write(f"tau_corr_ps        : {tau_corr_ps:.6f}\n")
            fh.write(f"region             : {args.region}\n")
            fh.write(f"ang-batch          : {args.ang_batch}\n")

        logging.info("Done.")
        logging.info(f"Mean continuous lifetime (ps): {mean_tau_cont:.3f}")
        logging.info(f"Median continuous lifetime (ps): {median_tau:.3f}")
        logging.info(f"Correlation-integral lifetime (ps): {tau_corr_ps:.3f}")
        logging.info(f"Wrote: {args.out_prefix}_lifetimes.npy, {args.out_prefix}_survival.npy, "
                    f"{args.out_prefix}_flags.npz, {args.out_prefix}_summary.txt")


if __name__ == "__main__":
    main()
