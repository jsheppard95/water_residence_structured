import numpy as np
from pathlib import Path

def load_flags_npz(path):
    with np.load(path, allow_pickle=False) as z:
        return {int(k.split("_",1)[1]): z[k].astype(np.uint8) for k in z.files}

def slice_flags(flags, n_frames):
    return {k: v[:n_frames] for k, v in flags.items()}

# inputs
flags_path = Path("results_angles/3kbar200ns_tetra_100_120_flags.npz")


dt_ps = 10.0

# slice length for 1 ns
n_frames_1ns = int(round(1000.0 / dt_ps))  # 1000 ps = 1 ns

flags = load_flags_npz(flags_path)
flags_1ns = slice_flags(flags, n_frames_1ns)

# now run your lifetimes/survival on flags_1ns exactly as you already do
np.savez_compressed(f"results_angles/3kbar200ns_tetra_100_120_1ns_flags.npz", **{f"rid_{rid}": arr for rid, arr in flags_1ns.items()})
