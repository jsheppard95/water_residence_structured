import numpy as np
import matplotlib.pyplot as plt

# Plot distance file
infile = "/home/jsheppard/research/aslov2/implicit_solv/andrea/full_trajec/sim-3kbar/distances/dist_out/res406_res537_dist.xvg"

def read_xvg_xy(path):
    """Read a GROMACS XVG file containing '@TYPE xy' data into (x, y)."""
    xs, ys = [], []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("@"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
            except ValueError:
                continue
            xs.append(x)
            ys.append(y)
    if not xs:
        raise ValueError(f"No numeric xy data found in {path}")
    return np.asarray(xs), np.asarray(ys)


time, dist = read_xvg_xy(infile)  # time in ps
f, ax = plt.subplots()
ax.plot(time / 1000, dist, color="gray", linewidth=2, label="T406-E537")
ax.set_xlabel("Time (ns)", fontsize=18)
ax.set_ylabel("Distance (nm)", fontsize=18)
ax.legend(loc="upper left", frameon=True, fontsize=16)

plt.tight_layout()
plt.savefig("/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/t406_e537_dist.png", dpi=300, bbox_inches="tight")
plt.show()
