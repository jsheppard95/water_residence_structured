import os
import numpy as np
import MDAnalysis as mda
import matplotlib.pyplot as plt

# mapping three-letter → one-letter
three2one = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C',
    'GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
    'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P',
    'SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V',
    'HISE': 'H'
}

structure_dirs = [
    "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar",
    "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_0.030ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_10.000ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_55.740ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_106.170ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_142.750ns",
    # "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_200.000ns"
]

u0 = mda.Universe(
    structure_dirs[0] + "/Analysis_200-500ns" + "/npt_ri_protein_t200ns.pdb",
    structure_dirs[0] + "/Analysis_200-500ns" + "/npt_ri_protein.xtc"
)
ca0 = u0.select_atoms("protein and name CA")
resid     = [r.resid for r in ca0.residues]
one_codes = [three2one.get(r.resname, "X") for r in ca0.residues]


def process(dir_path, traj_fn, suffix):
    """
    dir_path: directory containing PDB + XTC
    traj_fn:  filename of the translationally-corrected trajectory
    suffix:   label to append for output files ("orig" or "fitted")
    returns:
        avg_disp_com   : 1D array of avg distances from frame-0 COM
        avg_disp_res4 : 1D array of avg distances from residue 4
        resids        : list of residue IDs
        one_codes     : list of one-letter codes
    """
    pdb = os.path.join(dir_path, "Analysis_200-500ns", "npt_ri_protein_t200ns.pdb")
    xtc = os.path.join(dir_path, "Analysis_200-500ns", traj_fn)

    u = mda.Universe(pdb, xtc)
    prot = u.select_atoms("protein")
    ca   = prot.select_atoms("name CA")

    # FRAME 0 COM
    u.trajectory[0]
    com0 = prot.center_of_mass()

    # find the Cα atom of residue 4 once
    res4_ca = ca.select_atoms("resid 4 and name CA")
    if len(res4_ca) != 1:
        raise ValueError(f"Expected exactly one CA atom for resid 4, found {len(res4_ca)}")
    # will index into this per frame
    # note: res4_ca.positions is shape (1,3)

    n_frames   = len(u.trajectory)
    n_residues = len(ca)
    disp_com = np.zeros((n_frames, n_residues))
    disp_res4  = np.zeros((n_frames, n_residues))

    # build list of residue IDs + one-letter codes
    resids   = [res.resid for res in ca.residues]
    one_codes = [three2one.get(res.resname, 'X') for res in ca.residues]
    one_codes_id = [one_codes[i] + str(i+403) for i in range(len(one_codes))]

    # loop over frames
    for ts in u.trajectory:
        # positions of all Cα at this frame
        ca_pos = ca.positions                # shape (n_residues, 3)
        # Distance from COM
        delta_com = ca_pos - com0          # (n_residues, 3)
        disp_com[ts.frame, :] = np.linalg.norm(delta_com, axis=1)

        # Distance from residue 4 CA at this frame
        # Extract single 3-vector
        res4_pos = res4_ca.positions[0]
        delta_r4 = ca_pos - res4_pos  # (n_residues, 3)
        disp_res4[ts.frame, :] = np.linalg.norm(delta_r4, axis=1)

    avg_disp_com = disp_com.mean(axis=0)
    avg_disp_res4 = disp_res4.mean(axis=0)

    # write out averages from COM
    out_com = os.path.join(dir_path, "Analysis_200-500ns", f"avg_distances_COM_{suffix}.txt")
    with open(out_com, "w") as f:
        for code, dist in zip(one_codes_id, avg_disp_com):
            f.write(f"{code} {dist:8.3f}\n")
    # write out averages from residue 4
    out_r4 = os.path.join(dir_path, "Analysis_200-500ns", f"avg_distances_res4_{suffix}.txt")
    with open(out_r4, "w") as f:
        for code, dist in zip(one_codes_id, avg_disp_res4):
            f.write(f"{code} {dist:8.3f}\n")

    return avg_disp_com, avg_disp_res4, resids

# 1) Process “orig” (only translation removed)
orig_results = {}
for d in structure_dirs:
    avg, _, resid = process(d, "npt_ri_protein.xtc", suffix="orig")
    orig_results[d] = avg

# 2) (Optional) Fit rotation with GROMACS first, then process “fitted”
#   --- you can run this loop on the command line or within Python:
for d in structure_dirs:
    os.system(
        f"echo 3 0 | gmx_mpi trjconv -s {d}/Analysis_200-500ns/npt_ri_protein_t200ns.pdb "
        f"-f {d}/Analysis_200-500ns/npt_ri_protein.xtc "
        f"-o {d}/Analysis_200-500ns/traj_fit.xtc -fit rot+trans"
    )

fit_results = {}
for d in structure_dirs:
    avg, _, resid = process(d, "traj_fit.xtc", suffix="fitted")
    fit_results[d] = avg

# assume you already have:
#   structure_dirs
#   orig_results: dict dir → np.array(avg_orig)
#   fit_results:  dict dir → np.array(avg_fitted)
# and that resid & one_codes refer to your residue numbers & 1‐letter codes
base = structure_dirs[0]
base_orig = orig_results[base]
base_fit  = fit_results[base]

for d in structure_dirs[1:]:
    # compute the per‐residue difference from 1 bar
    diff_orig = orig_results[d] - base_orig
    diff_fit  = fit_results[d]  - base_fit

    # write them out
    out_orig = os.path.join(d, "Analysis_200-500ns/diff_from_1bar_orig.txt")
    out_fit  = os.path.join(d, "Analysis_200-500ns/diff_from_1bar_fitted.txt")

    with open(out_orig, "w") as f:
        for c, v in zip(one_codes, diff_orig):
            f.write(f"{c}    {v:7.3f}\n")

    with open(out_fit, "w") as f:
        for c, v in zip(one_codes, diff_fit):
            f.write(f"{c}    {v:7.3f}\n")


# 3) Plotting orig vs fitted in a 4×2 grid (orig only shown here)
nrows, ncols = 4, 2
fig, axes = plt.subplots(nrows, ncols, figsize=(12, 20))
axes = axes.flatten()

for i, d in enumerate(structure_dirs):
    ax = axes[i]
    ax.plot(np.arange(403, 547), orig_results[d] - base_orig, lw=1.2, label="orig")
    ax.plot(np.arange(403, 547), fit_results[d] - base_fit, lw=1.2, ls='--', label="fitted")
    ax.text(
        0.05, 0.95,
        os.path.basename(d),
        transform=ax.transAxes,
        fontsize=10,
        va='top', ha='left',
        backgroundcolor='white',
        alpha=0.8
    )
    if i == 6 or i == 7:
        ax.set_xlabel("Residue Index")
    ax.set_ylabel(r"$\Delta$(Average Distance) (Å)")
    ax.set_ylim(-15, 25)
    ax.legend(frameon=False, loc="upper center")

#fig.delaxes(axes[0])
plt.show()
