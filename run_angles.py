#!/usr/bin/env python3
import os, re, shlex, subprocess, argparse, concurrent.futures as cf
from pathlib import Path
import csv

# === USER CONFIG ===
# Fill in your file paths (one top+traj per pressure)
PRESSURES = {
    "1bar": {"top": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/npt_ri_t200ns_renum.pdb", "traj": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/npt_ri_490-500ns.xtc"},
    "3kbar": {"top": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar/Analysis_200-500ns/npt_ri_t200ns.pdb", "traj": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar/Analysis_200-500ns/npt_ri_490-500ns.xtc"},
    # "3kbar0.030ns":  {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_0.030ns/npt_200ns.pdb",  "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_0.030ns/npt_pbc_490-500.xtc"},
    # "3kbar5ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns/npt_pbc_490-500.xtc"},
    # "3kbar10ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_10ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_10ns/npt_pbc_490-500.xtc"},
    # "3kbar24.320ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_24.320ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_24.320ns/npt_pbc_490-500.xtc"},
    # "3kbar55.740ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_55.740ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_55.740ns/npt_pbc_490-500.xtc"},
    # "3kbar106.170ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_106.170ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_106.170ns/npt_pbc_490-500.xtc"},
    # "3kbar142.750ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_142.750ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_142.750ns/npt_pbc_490-500.xtc"},
    # "3kbar200ns": {"top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_200ns/npt_200ns.pdb", "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_200ns/npt_pbc_490-500.xtc"}
}

# Angle windows to run (deg)
ANGLE_WINDOWS = [
    ("tetra_100_120", 100.0, 120.0),
    ("icosa_50_70",    50.0,  70.0),
    ("ang_120_140",   120.0, 140.0),
    ("ang_150_170",   150.0, 170.0),
]

# Analysis knobs (in Å / ps)
CUT_A      = 3.8      # hydration-shell cutoff (Å) — your RDF 2nd minimum
Q_LOW_A    = 0.0      # neighbor search low cut for NN finder (Å)
Q_HIGH_A   = 5.0      # high cut for NN finder (Å) — big enough to always get 4 NN
STRIDE     = 1        # use every frame
TMAX_LAG   = 1000000  # effectively "full" (script will clamp to series length)
INTERMITTENT_PS = 0   # set to 0 for continuous, else bridged gaps (ps)
MAX_CUM_OFF_PS = 0
MIN_ON_ISLAND_PS = 0  # Should be 10 -> 10 ps per frame
ANGLE_RULE = "any"    # 'any' | 'count' | 'median'
ANGLE_K    = 1        # used only if ANGLE_RULE == 'count'
REGION = "shell"
ANG_BATCH = 2000

SCRIPT = "water_residence_structured.py"  # path to your analysis script
OUTDIR = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/res_times"                 # where to put per-run outputs
JOBS   = 1                                # parallel jobs; set to 1 if you prefer serial

# ====================

def run_one(pressure_key, angle_key, lo, hi):
    cfg = PRESSURES[pressure_key]
    out_prefix = f"{OUTDIR}/{pressure_key}_{angle_key}_{REGION}"
    Path(OUTDIR).mkdir(parents=True, exist_ok=True)
    cmd = [
        "python", SCRIPT,
        "--top", cfg["top"],
        "--traj", cfg["traj"],
        "--cutoff", str(CUT_A),
        "--sel-water", "resname SOL and element O",
        "--sel-protein", "protein",
        "--stride", str(STRIDE),
        "--tmax-lag", str(TMAX_LAG),
        "--intermittent-ps", str(INTERMITTENT_PS),
#        "--max-cum-off-ps", str(MAX_CUM_OFF_PS),
        "--min-on-island-ps", str(MIN_ON_ISLAND_PS),
        "--geom-mode", "angles",
        "--angle-low", str(lo),
        "--angle-high", str(hi),
        "--angle-rule", ANGLE_RULE,
        "--angle-k", str(ANGLE_K),
        "--q-mode", "wl",
        "--q-low-A", str(Q_LOW_A),
        "--q-high-A", str(Q_HIGH_A),
        "--region", REGION,
        "--out-prefix", out_prefix,
        "--ang-batch", str(ANG_BATCH),
        "--by-residue",
        "--per-res-out", out_prefix
    ]
    print(">>", shlex.join(cmd))
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log_path = f"{out_prefix}.log"
    Path(log_path).write_text(res.stdout)
    if res.returncode != 0:
        raise RuntimeError(f"Run failed for {pressure_key}/{angle_key}. See {log_path}")
    return out_prefix

def parse_summary(path):
    """Parse *_summary.txt into a dict of key->value (floats when possible)."""
    d = {}
    if not Path(path).exists():
        return d
    for line in Path(path).read_text().splitlines():
        if ":" not in line: 
            continue
        k, v = line.split(":", 1)
        key = k.strip().replace(" ", "_")
        val = v.strip()
        # try float (handles plain floats and [lo, hi] lists)
        mlist = re.match(r"\[(.*),(.*)\]", val.replace(" ", ""))
        if mlist:
            try:
                d[key+"_lo"] = float(mlist.group(1))
                d[key+"_hi"] = float(mlist.group(2))
            except:
                d[key] = val
        else:
            try:
                d[key] = float(val)
            except:
                d[key] = val
    return d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=JOBS)
    args = ap.parse_args()

    tasks = []
    for pkey in PRESSURES:
        for (aname, lo, hi) in ANGLE_WINDOWS:
            tasks.append( (pkey, aname, lo, hi) )

    results = []
    with cf.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(run_one, p, a, lo, hi): (p, a) for (p,a,lo,hi) in tasks}
        for fut in cf.as_completed(futs):
            p, a = futs[fut]
            try:
                prefix = fut.result()
                summary = parse_summary(prefix + "_summary.txt")
                summary.update({"pressure": p, "angle_window": a, "out_prefix": prefix})
                results.append(summary)
            except Exception as e:
                print(f"[ERROR] {p}/{a}: {e}")

    # write aggregate CSV
    if results:
        keys = sorted({k for d in results for k in d.keys()})
        csv_path = Path(OUTDIR) / "aggregate_summary.csv"
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for d in results:
                w.writerow(d)
        print(f"Aggregate table → {csv_path}")

if __name__ == "__main__":
    main()
