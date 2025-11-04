import numpy as np
import matplotlib.pyplot as plt

# Plot radial distribution functions
# File paths for each pressure
rdf_files = {
    "1 bar": "output_plots/explicit_solv/1bar/water_struct/rdf/rdf.xvg",
    "3 kbar": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/rdf.xvg"
}


# Create a 1×2 subplot (shared y-axis)
fig, axes = plt.subplots(1, 2, sharey=True, figsize=(12, 6))

for ax, (pressure, path) in zip(axes, rdf_files.items()):
    # load r (nm) and g(r) (Nsolvent/nm)
    r, gr = np.loadtxt(path, comments=["#", "@"], unpack=True)
    
    ax.plot(r, gr, label=f"g(r) at {pressure}")
    ax.axvline(0.38, linestyle="--", linewidth=1.2, color="red", label="Local Water Cutoff")
    
    # label the vertical line
    ylim = ax.get_ylim()
    ax.text(
        0.56, 
        ylim[1] * 0.9, 
        "0.38 nm", 
        rotation=-90, 
        va="top", 
        ha="right",
        fontsize=16
    )
    
    #ax.set_ylabel(r"$g(r)\,(N_{\mathrm{solvent}}/\mathrm{nm})$")
    ax.set_xlabel(r"$r$ (nm)", fontsize=14)
    #ax.set_title(f"Protein–Solvent Radial Distribution Function at {pressure}")
    ax.legend(fontsize=14)


# only label the x-axis on the bottom plot
#axes[-1].set_xlabel(r"$r$ (nm)")
axes[0].set_ylabel(r"$g(r)\,(N_{\mathrm{solvent}}/\mathrm{nm})$", fontsize=16)
fig.suptitle("Protein–Solvent Radial Distribution Function", fontsize=18)

plt.tight_layout()
plt.savefig("paper_plots/rdf_1bar3kbar.png", dpi=300, bbox_inches="tight")
plt.show()
