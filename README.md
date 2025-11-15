# water_residence_structured
**Structured Water Residence Times**

Tools for computing residence times of hydration-shell water near a protein,
with an additional structural filter (tetrahedrality / angle windows), and
for analyzing how “intermittent bridging” affects the apparent residence time.

## 1. Conceptual Overview (Main Script)
### 1.1 What this script computes
`water_residence_structured.py` measures how long water molecules stay in a
particular state near a protein:

1. Spatial criterion (region):
A water oxygen must be within a cutoff distance of the protein.
- `region="shell"`: water O around the protein: `around cutoff sel_protein`
- `region="bulk"`: water O not around the protein: `sel_water and not around cutoff sel_protein`

2. Structural criterion (geometry):
Among water molecules in the chosen region, only those that look “tetrahedral”
(or obey a chosen angle window) are considered ON:
- `geom-mode q`: tetrahedral order parameter q built from 4 nearest neighbor water oxygens.
- `geom-mode angles`: use the 6 pairwise angles between the 4 nearest neighbors and apply an
angle-window rule.

3. Time series ⇒ residence times:
For each water oxygen, the script builds a boolean series over frames:
- `True` (ON) = in the chosen region AND passes the geometric filter.
- `False` (OFF) = otherwise.
Continuous stretches of ON define residence episodes. Their lengths (in ps) are the residence times.

4. Intermittent bridging (optional):
Realistic trajectories often have short OFF blips (e.g., a water leaves the shell
for 10 ps then returns). You can:
- Allow OFF gaps up to `--intermittent-ps` to be bridged (treated as part of a single episode).
- Optionally:
  - Limit the number of bridged gaps per episode.
  - Limit the total bridged OFF time per episode.
  - Ignore very short ON blips that would otherwise chain episodes together.

The final outputs are:
- Distributions of residence times (mean, median, bootstrap CIs).
- A start-conditioned survival function $C(t)=P(L\geq t)$.
- A correlation-integral lifetime $\tau_{corr} = \int C(t) dt $ (discrete sum).

**Important**: For purely continuous residence times (`--intermittent-ps 0` and no other bridging tweaks),
the correlation integral and the mean residence time have the usual relationship. Once you introduce
intermittent bridging, you’re effectively changing the definition of “episode,” so use care when interpreting
$\tau$ vs mean.

## 2. Dependencies
- Python 3
- MDAnalysis (for trajectories, selections, PBC, distances)
- NumPy
- Matplotlib
- Local Fortran-backed libraries:
  - `water_properties` (`import water_properties as wp`)
    - Used for fast order parameter $q$: `getOrderParamqFourO`
  - `waterlib` (`import waterlib as wl`)
    - Neighbor search under PBC, reimaging, and tetrahedral angles:
      - `nearneighbors`, `reimage`, `tetracosang`

## 3. Units & Selections
MDAnalysis represents coordinates in Å internally. The script uses these values directly.
- `--cutoff` is passed directly to MDAnalysis selections like:
  - `"around {cutoff} sel_protein"`, so treat cutoff as Å (even though some comments mention nm).
- `--rcut` and `--q-low-A`, `--q-high-A` are also in Å.
- Time:
  - `dt_ps` is estimated from the trajectory (`ts.time`) and is treated as picoseconds.
  - `--intermittent-ps` and related options are in ps.

  ## 4. Example Usage
  Basic run with angle-based geometry
  ```
  python water_residence_structured.py \
  --top 2V1A_FMN/full_trajec/start_200ns_renum.pdb \
  --traj 2V1A_FMN/full_trajec/npt_pbc_200-205ns.xtc \
  --cutoff 3.8 \
  --stride 1 \
  --tmax-lag 1000000 \
  --intermittent-ps 40 \
  --geom-mode angles \
  --angle-low 150 \
  --angle-high 170 \
  --out-prefix rt_angles_150_170_1bar_ips40 \
  --verbose
  ```

This means:
- Hydration shell: water oxygens within 3.8 Å of any protein atom.
- Geometry: angle-based, a water passes if any of its 6 NN angles lies in
[150°, 170°] (default `--angle-rule any`).
- Time resolution: use every frame (`--stride 1`).
- Intermittent bridging: OFF gaps up to 40 ps between ON segments can be bridged
into a single episode.
- Outputs will start with `rt_angles_150_170_1bar_ips40_*`

For a pure continuous residence time run (recommended as a baseline):
```
python water_residence_structured.py \
  --top ... \
  --traj ... \
  --cutoff 3.8 \
  --geom-mode angles \
  --angle-low 150 \
  --angle-high 170 \
  --intermittent-ps 0 \
  --out-prefix rt_angles_150_170_1bar_continuous
```

## 5. `water_residence_structured.py` – Behavior and CLI Options
### 5.1 High-level workflow
1. Load trajectory
```
u = mda.Universe(args.top, args.traj)
```

2. Region selection (shell vs bulk)
For each frame, define candidate water O atoms in either:
- Shell: `(around cutoff sel_protein) and (sel_water)`
- Bulk: `(sel_water) and not around cutoff (sel_protein)`

3. Structural filter
- `geom-mode q`:
  - Use either:
    - `q-mode wl` (default): Fortran-backed `wp.getOrderParamqFourO`
    - `q-mode python`: Pure Python implementation (`tetrahedral_q_for_one`)
  - For each candidate water, extract its 4 nearest water neighbors within a
  radius window (`q-low-A`, `q-high-A`) and compute tetrahedral order parameter $q$.
  - Accept if `q >= q_thresh`.
- `geom-mode angles` (recommended):
  - Using `wl.nearneighbors`, get neighbors for each candidate water.
  - Reimage them around the center with `wl.reimage`.
  - For the 4 nearest neighbors, compute 6 angles using `wl.tetracosang`.
  - Apply an angle rule:
    - `angle-rule any` (default): at least one angle in [`angle-low`, `angle-high`].

4. Flags
- For each water O (global atom index), build a time series: `flags[global_id] = bool[frame]`

5. Residence times
- Continuous path (no bridging):
  - Fast, vectorized path: `lifetimes_continuous_two_pass`.
  - Produces:
    - `lifetimes_ps` – array of continuous residence times.
    - `C` – start-conditioned survival, from the length histogram.
    - `tau_corr_ps` – correlation-integral lifetime.
- Bridged path (intermittent):
  - For each boolean series, call `lifetimes_from_flags` with:
    - `intermittent_ps`
    - `max_bridged_gaps_per_run`
    - `max_cum_off_ps`
    - `min_on_island_ps`
  - Convert the resulting lifetimes to integer frame lengths and rebuild a survival function
  via `survival_from_lengths`.

6. Statistics
- Mean and median residence times.
- Bootstrap CIs for mean and median via `bootstrap_ci` (default 5000 samples, seed 123).
- Sanity-check approximate CI from standard error.

### 5.2 Important options
1. Inputs & basic settings
- `--top` (required): topology file (`.pdb`).
- `--traj` (required): trajectory file (`.xtc`).
- `--stride` (int, default 1): use every Nth frame.
- `--verbose`: turn on DEBUG-level logging.

2. Region/Selections
- `--sel-water` (default `"resname SOL and element O"`): MDAnalysis selection for water oxygens.
- `--sel-protein` (default `"protein"`): protein selection.
- `--cutoff` (float, required): distance in Å used for:
  - Shell: `around cutoff sel_protein`
  - Bulk: `not around cutoff sel_protein`
- `--region` (`shell` or `bulk`, default `shell`):
  - Which region to treat as ON candidates.

3. Geometry: q-based
- `--geom-mode q`
- `--q-thresh` (default 0.60): threshold on tetrahedral order parameter.
- `--q-mode` (`wl` or `python`, default `wl`):
  - `wl`: Fortran-backed `water_properties.getOrderParamqFourO` (fast, vectorized).
  - `python`: pure Python `tetrahedral_q_for_one`.
- `--q-low-A`, `--q-high-A` (defaults 0.0 and 5.0 Å):
  - Neighbor search radius window for the q calculation when using the Fortran path.

4. Geometry: angle-based
- `--geom-mode angles`
- `--angle-low`, `--angle-high` (deg, defaults 100.0 and 120.0):
  - Angular window used to define “tetrahedral” (or whatever structural motif you want).
- `--angle-rule` (`any`, `count`, `median`):
  - `any` (default): at least one of the 6 NN angles in the window.
  - `count`: at least `--angle-k` in the window.
  - `median`: median angle lies in the window.
- `--angle-k` (int, default 1): used when `angle-rule=count`.
- `--ang-batch` (int, default 2000): batch size for neighbor/angle computation
to avoid blowing up memory.

5. Intermittent bridging & ON blips
- `--intermittent-ps` (float, default 0.0 ps):
  - Maximum OFF gap that can be bridged inside a single ON episode.
  - `0` = strict continuous.
- `--max-bridged-gaps-per-run` (int or None, default None):
  - Limit how many OFF gaps you can bridge within one episode.
  - `0` = strictly continuous.
- `--max-cum-off-ps` (float, default 0.0):
  - Maximum total OFF time you allow to be bridged inside one episode.
  - 0.0 or very large ≈ no cumulative cap.
- `--min-on-island-ps` (float, default 20.0 ps):
  - Ignore short ON blips (< this threshold) when chaining.
  - Very useful to avoid 1-frame spikes causing fake long episodes.

6. Per-residue analysis
- `--by-residue`: switch into per-residue mode.
  - For each residue, define ON as: water O within `cutoff` Å of that residue’s
  atoms and passing the global geometric filter.
- `--res-filter`: MDAnalysis selection applied inside `--sel-protein` to restrict which
residues are analyzed (e.g. `"name VAL"` or `"resid 7 14"`).
- `--per-res-out` (default `rt_struct_perres`): prefix for per-residue output files.

7. Other
`--tmax-lag` (default 200): intended max lag (frames) for survival, but the current implementation
builds survival based on the actual lengths and does not explicitly use this parameter. Consider
this reserved / legacy.

## 6. Output Files
### 6.1 Global (non-`--by-residue`) mode
With `--out-prefix PREFIX`, main writes:

1. `PREFIX_lifetimes.npy`
- 1D NumPy array (`float64`) of all residence times in ps.

2. `PREFIX_survival.npy`
- 1D NumPy array `C` of start-conditioned survival values:
  - `C[k] = P(L >= (k+1) frames)` for k = 0, 1, … in frame units, scaled internally to ps via `dt_ps`.

3. `PREFIX_flags.npz`
- Compressed npz of boolean series per water oxygen:
  - Keys: `rid_<global_atom_index>`
  - Values: `bool[ n_frames_sampled ]`
- These flags are the raw ON/OFF time series, useful for later re-analysis or different bridging settings.

4. `PREFIX_summary.txt`
- Human-readable summary. Contains, among others:
- Input info:
  - `topology`, `trajectory`
  - `stride`, `frames_sampled`
  - `dt_ps`
- Geometry & region parameters:
  - `cutoff_A`, `rcut_A`, `q_thresh`, `region`, `ang-batch`
  - Intermittent parameters: `intermittent_ps`, `max_cum_off_ps`, `min_on_island_ps`
- Aggregate statistics:
  - `n_resid_series` (number of water series)
  - `n_intervals` (number of episodes)
  - `mean_tau_ps`, `median_tau_ps` (simple means of the continuous or bridged lifetimes)
  - `mean_tau_BS_ps`, `median_tau_BS_p`s + 95% bootstrap CI ranges and SEs
  - `tau_corr_ps` – correlation-integral lifetime from the survival function

These statistics are what you’ll usually plot vs pressure, temperature, etc.

### 6.2 Per-residue mode (`--by-residue`)
With `--per-res-out BASE`:

For each residue index `rid` used in the analysis:
- `BASE_rid<RID>_lifetimes.npy`
  - Residence times (ps) for water episodes associated with this residue.
- `BASE_rid<RID>_survival.npy`
  - Survival function for this residue.
- `BASE_rid<RID>_flags.npz`
  - Compressed boolean flags per water oxygen associated with this residue:
    - Keys: `wat_<global_atom_index>`
    - Values: `bool[ n_frames_sampled ]`

And a global summary:
- `BASE_summary.csv`
  - CSV with one row per residue and the following columns:
    - `resindex` – numeric MDAnalysis residue index.
    - `label` – string like `"SEGID:RESNAMERESID"`.
    - `N_runs` – number of residence episodes.
    - `mean_ps`, `median_ps` – simple mean / median lifetimes.
    - `mean_BS_ps`, `mean_lo`, `mean_hi`, `mean_se` – bootstrap mean & 95% CI.
    - `median_BS_ps`, `median_lo`, `median_hi`, `median_se` – bootstrap median & CI.
    - `tau_corr_ps` – correlation-integral lifetime.
    - `n_series` – number of water time series that contributed for that residue.

This mode is especially useful for comparing side chains, identifying “sticky” sites, etc.

CLI Example:
```
python water_residence_structured.py \
  --top 2V1A_FMN/full_trajec/start_200ns_renum.pdb \
  --traj 2V1A_FMN/full_trajec/npt_pbc_499-500ns.xtc \
  --cutoff 3.8 \
  --tmax-lag 1000000 \
  --geom-mode angles \
  --region shell \
  --by-residue \
  --per-res-out rt_tetra_perres_shell \
  --verbose
```

## 7. `sweep_bridge.py` - Brdinging Window Analysis
### 7.1 Purpose
`water_residence_structured.py` gives you one set of residence times for a single
`--intermittent-ps choice`. In practice, you might want to:
- Examine the distribution of OFF-gap durations between ON episodes.
- Decide a physically reasonable bridging window (e.g. capturing 90% of short gaps).
- Sweep intermittent-ps from small to large values to see where the mean residence time converges.

`sweep_bridge.py` is designed to work on the saved `*_flags.npz` and `*_summary.txt` produced by
the main script.

### 7.2 Inputs and basic usage
The script expects:
- `PREFIX_flags.npz` – from `water_residence_structured.py` (`--out-prefix PREFIX`).
- `PREFIX_summary.txt` – from the same run (to read `dt_ps`).

Run:
```
python sweep_bridge.py --prefix rt_angles_150_170_1bar_ips40
```

This will:
1. Parse `dt_ps` from `rt_angles_150_170_1bar_ips40_summary.txt`.
2. Load all boolean series from `rt_angles_150_170_1bar_ips40_flags.npz`.
3. Compute OFF-gap lengths (in frames) between ON episodes for each series,
then convert to ps.
4. Build a cumulative distribution of OFF-gap durations and plot:
- x-axis: OFF-gap duration (ps)
- y-axis: cumulative fraction P(gap ≤ t)
5. Draw vertical guide lines at candidate windows (currently hard-coded every 200 ps from 100 to 900 ps)
with labels showing the fraction of gaps shorter than that window.

You can use this plot to pick a bridging window that:
- Captures most short, likely “intermittent” excursions.
- Leaves long OFF gaps unbridged (so episodes remain distinct).

### 7.3 OFF-gap definition
The helper `off_gaps_between_on(arr_bool)`:
- Walks through a boolean series.
- Identifies ON runs (contiguous 1s).
- For each such run, measures the length of the following OFF gap (contiguous 0s),
only if another ON run follows afterwards.
- Returns a list of OFF-gap lengths (in frames).

Thus the gaps describe breaks between ON episodes where the state temporarily goes OFF
and then comes back ON.

### 7.4 Sweeping bridging windows (CSV mode)
`sweep_bridge.py` also contains commented-out code to sweep `intermittent-ps`
and output a CSV summarizing how the mean and median RT change with the bridging window:
- Loop over windows from `--min-ps` to `--max-ps` in steps of `--step-ps`.
- For each window, re-run `lifetimes_from_flags` on all series using that `intermittent_ps`.
- Compute:
  - `N_runs`: number of episodes
  - `mean_ps` and bootstrap CI
  - `median_ps` and bootstrap CI
- Write to `<PREFIX>_bridge_summary.csv`.

To turn this on, you can uncomment the block in `main()` that starts with:
```
    # windows = np.arange(args.min_ps, args.max_ps + 1e-9, args.step_ps)
    # rows = []
    # for w in windows:
    #     runs = []
    #     ...
    # out_csv = out_csv_prefix.with_suffix(".csv")
    # ...
    # print(f"Wrote {out_csv}")
```
Then run, for example:
```
python sweep_bridge.py \
  --prefix rt_angles_150_170_1bar_continuous \
  --min-ps 0 \
  --max-ps 200 \
  --step-ps 10
```

You can then plot `mean_ps` vs `bridge_ps` and look for a plateau: a region where increasing
the bridge window further does not appreciably change the mean residence time. That plateau
is a good candidate for a physically reasonable bridging definition.

## 8. Suggested Workflow
1. Pick geometric definition
- Choose `geom-mode` (`q` or `angles`) and parameters (`q_thresh` or `[angle-low, angle-high]`, etc.).
2. Run continuous baseline
- Use `--intermittent-ps 0` (and default `max_*` & `min_on_island_ps 0`) to get a set of continuous
residence times and τ.
3. Inspect OFF-gap distribution
- Run `sweep_bridge.py --prefix <continuous_prefix>` and look at the CDF of OFF gaps.
- Choose a candidate range of bridging windows where:
  - The CDF is, say, 70–95%, so you are capturing “short” OFF periods but not huge excursions.
4. Sweep bridging windows
- Enable the sweep portion of `sweep_bridge.py` or re-run water_residence_structured.py
with different `--intermittent-ps`.
- Identify where the mean/median RT converge as a function of `intermittent-ps`.
5. Finalize production runs
- Use your chosen `intermittent-ps` (plus `min_on_island_ps`, etc.) for production analyses across systems
(pressure, temperature, ligand, etc.).
- Use the per-residue mode `--by-residue` to pinpoint residues that show the largest changes in structured
hydration dynamics.

## 9. Driver script: `run_angles.py`
### 9.1 Purpose
`run_angles.py` is a driver that automates running `water_residence_structured.py`:
- over multiple pressures / trajectories, and
- over a set of angle windows (e.g. tetrahedral, icosahedral, wide-angle windows),

and then collects:
- per-run outputs (per-residue residence times, survival functions, flags), and
- a single aggregate CSV summarizing all runs.

It always runs `water_residence_structured.py` in:
- angle-based geometry mode (`--geom-mode angles`), and
- per-residue mode (`--by-residue`).

So this script is your “grid sweep” over `(pressure, angle window)`.

### 9.2 What it sweeps
The key two dimensions are:

1. Pressure / system – via the `PRESSURES` dict:
```
PRESSURES = {
    "3kbar142.750ns": {
        "top": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_142.750ns/npt_200ns.pdb",
        "traj": "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_142.750ns/npt_pbc_490-500.xtc"
    },
    # add more systems here...
}
```
- Key (e.g. `"3kbar142.750ns"`) is a human-readable label that will appear in the aggregate CSV
as the pressure column.
- Value is a dict with:
  - `"top"` – topology file path
  - `"traj"` – trajectory file path
To add runs, uncomment or add entries.

2. Angle windows – via `ANGLE_WINDOWS`:
```
ANGLE_WINDOWS = [
    ("tetra_100_120", 100.0, 120.0),
    ("icosa_50_70",    50.0,  70.0),
    ("ang_120_140",   120.0, 140.0),
    ("ang_150_170",   150.0, 170.0),
]
```
Each entry is `(name, angle_low_deg, angle_high_deg)` and becomes:
- a call to `water_residence_structured.py` with
  - `--angle-low`, `--angle-high`, and
  - `--angle-rule` (see below), and
- a label `angle_window` in the aggregate CSV (e.g. `"tetra_100_120"`).

Together, `run_angles.py` creates the Cartesian product:
 - all `pressure_key` in `PRESSURES` × all `angle_window` in `ANGLE_WINDOWS`.

Each such combination is one run of `water_residence_structured.py`.

### 9.3 Analysis settings
These correspond directly to the CLI options of `water_residence_structured.py`.
You normally only edit them at the top of `run_angles.py`.
```
# Analysis knobs (in Å / ps)
CUT_A      = 3.8      # hydration-shell cutoff (Å) — RDF 2nd minimum
Q_LOW_A    = 0.0      # NN search low cut (Å)
Q_HIGH_A   = 5.0      # NN high cut (Å), large enough to get 4 neighbors
STRIDE     = 1        # use every frame
TMAX_LAG   = 1000000  # effectively "full"; main script clamps as needed
INTERMITTENT_PS = 0   # 0 = continuous; >0 = bridged gaps (ps)
MAX_CUM_OFF_PS = 0
MIN_ON_ISLAND_PS = 0  # e.g. set to 10 to ignore 1-frame ON spikes
ANGLE_RULE = "any"    # 'any' | 'count' | 'median'
ANGLE_K    = 1        # only used if ANGLE_RULE == 'count'
REGION     = "shell"  # 'shell' or 'bulk'
ANG_BATCH  = 2000
```

These are passed through to the main script as:
- `--cutoff CUT_A`
- `--q-low-A`, `--q-high-A`
- `--stride`, `--tmax-lag`
- `--intermittent-ps`, `--min-on-island-ps`
- `--geom-mode angles`
- `--angle-low`, `--angle-high`, `--angle-rule`, `--angle-k`
- `--q-mode wl` (Fortran-backed NN definition)
- `--region`, `--ang-batch`
- `--by-residue` and `--per-res-out` (per-res outputs, see below)

Note: `MAX_CUM_OFF_PS` is currently commented out in the command list;
you can enable it by uncommenting that line if you want to cap cumulative
OFF time inside bridged episodes.

### 9.4 Paths and parallelism
```
SCRIPT = "water_residence_structured.py"      # path to main script
OUTDIR = "results_angles_per_res/last_10ns"   # output directory
JOBS   = 1                                    # default parallel jobs
```
- `SCRIPT` must point to `water_residence_structured.py` (relative or absolute).
- `OUTDIR` is the parent directory where all per-run outputs and logs are written.
  - The driver automatically creates this directory if it does not exist.
- Parallelization is done via a `ThreadPoolExecutor` with `--jobs` worker threads.

Typical usage (serial):
```
python run_angles.py --jobs 1
```

### 9.5 What each sub-run does
For each combination `(pressure_key, angle_key, lo_deg, hi_deg)`:
- `run_one(pressure_key, angle_key, lo, hi)` constructs:
```
out_prefix = f"{OUTDIR}/{pressure_key}_{angle_key}_{REGION}"
```
and runs:
```
python water_residence_structured.py \
  --top        <PRESSURES[pressure_key]["top"]> \
  --traj       <PRESSURES[pressure_key]["traj"]> \
  --cutoff     CUT_A \
  --sel-water  "resname SOL and element O" \
  --sel-protein "protein" \
  --stride     STRIDE \
  --tmax-lag   TMAX_LAG \
  --intermittent-ps     INTERMITTENT_PS \
  --min-on-island-ps    MIN_ON_ISLAND_PS \
  --geom-mode  angles \
  --angle-low  lo \
  --angle-high hi \
  --angle-rule ANGLE_RULE \
  --angle-k    ANGLE_K \
  --q-mode     wl \
  --q-low-A    Q_LOW_A \
  --q-high-A   Q_HIGH_A \
  --region     REGION \
  --out-prefix out_prefix \
  --ang-batch  ANG_BATCH \
  --by-residue \
  --per-res-out out_prefix
```
- All stdout/stderr from this call is captured and written to:
```
<out_prefix>.log
```
- If the process returns a non-zero exit code, `run_one` raises an error:
```
Run failed for <pressure>/<angle>. See <out_prefix>.log
```
Each successful run writes, via `water_residence_structured.py` in per-residue mode:
- `out_prefix_summary.txt`
- `out_prefix_summary.csv` (per-residue comparison)
- `out_prefix_rid<RID>_lifetimes.npy`, `out_prefix_rid<RID>_survival.npy`, `out_prefix_rid<RID>_flags.npz`
for each residue.
(See main script documentation for details on these per-residue files.)

### 9.6 Parsing summaries and aggregate table
After all futures complete, the driver:
1. Calls `parse_summary(prefix + "_summary.txt")` for each successful run
- It parses `key: value pairs` from the text summary.
- keys are normalized:
  - spaces replaced with underscores.
  - bracketed intervals like `[lo, hi]` are split into two fields:
  ```
  mean_tau_95CI_ps : [12.345678, 67.890123]
  ```
  becomes:
  ```
  "mean_tau_95CI_ps_lo": 12.345678
  "mean_tau_95CI_ps_hi": 67.890123
  ```
  - For non-interval values, it tries to cast to `float`; otherwise leaves as string.

2. It adds three extra fields to each result dict:
```
summary.update({
    "pressure":      p,       # e.g. "3kbar142.750ns"
    "angle_window":  a,       # e.g. "tetra_100_120"
    "out_prefix":    prefix   # full path prefix used for that run
})
```

3. It collects all dictionaries into `results` and writes them as a single CSV:
```
<OUTDIR>/aggregate_summary.csv
```
- Columns are all unique keys seen across runs (sorted alphabetically).
- Each row corresponds to one `(pressure, angle_window)` combination.

This aggregate table is ideal for:
- plotting mean / median residence times vs pressure and angle window,
- filtering on specific geometries or regions,
- correlating $\tau$, mean, median, and bootstrap CIs across systems.

### 9.7 Typical workflow with `run_angles.py`
1. Edit `PRESSURES`
- Add one entry per system/pressure you want to analyze (top + traj).
2. Check `ANGLE_WINDOWS`
- Keep or change the window set:
  - e.g. tetrahedral 100–120°, icosahedral 50–70°, or broader 120–140°, 150–170°.
3. Adjust analysis knobs if needed
- `CUT_A`, `INTERMITTENT_PS`, `MIN_ON_ISLAND_PS`, etc.
4. Set parallelism and output directory
- `OUTDIR` to something descriptive like `"results_angles_per_res/1bar_vs_3kbar"`
- `JOBS` according to available cores / cluster policy.
5. Run the driver
```
python run_angles.py
```
6. Inspect outputs
- Per-run log: `<OUTDIR>/<pressure>_<angle>_<REGION>.log`
- Per-run summaries and per-res outputs: `<OUTDIR>/<pressure>_<angle>_<REGION>_*`
- Aggregate CSV: `<OUTDIR>/aggregate_summary.csv`
7. Downstream plotting/analysis
- Load `aggregate_summary.csv` in Python
- Plot e.g. `mean_tau_BS_ps` or `median_tau_BS_ps` vs `pressure` for each `angle_window`.
- For any interesting combination, dive into per-residue files.

## 10. Quantile-based bridging: `bridged_rt_by_quantile.py`
### 10.1 Purpose
`bridged_rt_by_quantile.py` automates per-system, per-angle residence time
calculations using a quantile-based OFF-gap cap.

Given raw ON/OFF flags from earlier runs (`*_flags.npz`) and their summaries
(`*_summary.txt`), it:

1. Collects all OFF-gap durations (the times between ON episodes) across all
water series for each (system, angle) result.

2. For each requested quantile $ q \in (0,1)$, (e.g. 0.50, 0.75, 0.90), it:
  - Computes a bridging cap
$$
\text{cap}_{\text{ps}} = \text{quantile}(\text{OFF-gap durations}, q)
$$
  - Uses `cap_ps` as both:
    - `intermittent_ps` - maximum OFF gap that can be bridged, and
    - `max_cum_off_ps` - maximum cumulative OFF Time allowed to be bridged within
    an episdoe.

3. Recomputes bridged residence times for that system/angle using:
- `intermittent_ps = cap_ps`
- `max_cum_off_ps = cap_ps`
- `max_bridged_gaps_per_run = None` (unlimited number of gaps, subject to
cumulative cap)
- `min_on_island_ps` (user-specified; optional)

4. Bootstraps the mean residence time to obtain 95% confidence intervals.

5. Writes:
- A CSV with all quantile-based results
- A Markdown table summarizing them.

This gives you an objective way to choose “how much bridging is allowed” based on
the OFF-gap distribution itself, rather than picking a single intermittent_ps by
hand.

### 10.2 Inputs and assumptions
The script expects a directory (default `results_angles`) containing pairs of
files produced by `water_residence_structured.py` (typically via `run_angles.py`):
- `*_summary.txt` – text summary, must contain a `dt_ps` line.
- `*_flags.npz` – compressed boolean time series per water (ON/OFF).

For each `*_summary.txt` it finds:
- The prefix is defined as the filename without `_summary`, e.g.
`3kbar142.750ns_tetra_100_120_shell_summary.txt` → prefix `3kbar142.750ns_tetra_100_120_shell`.
- It looks for the corresponding `prefix + "_flags.npz"`.

Angle information is obtained from:
- `angle_low` / `angle_high` lines in the summary, if present, or
- fallback regex on the filename (e.g. `100_120` → `"100-120"`).

A human-readable system label is derived from the summary stem by stripping the
angle token and normalizing things like "1bar" → "1 bar", "3kbar" → "3 kbar".

### 10.3 Command-line interface
```
python bridged_rt_by_quantile.py \
  --base results_angles \
  --quantiles 0.50,0.60,0.70,0.75,0.80,0.85,0.90 \
  --min-on-island-ps 0.0 \
  --bootstrap 5000 \
  --seed 123
```
Options:
- `--base` (default: `results_angles`)
  - Directory containing `*_flags.npz` / `*_summary.txt` pairs.
- `--quantiles` (default: `"0.50,0.60,0.70,0.75,0.80,0.85,0.90"`)
  - Comma-separated list of quantiles $ 0 < q < 1 $ Invalid values are ignored;
  if none remain, the script exits.
- `--min-on-island-ps` (default: `0.0`)
  - Minimum ON-island length (ps) to keep when chaining episodes.
  - Shorter ON blips are treated as OFF and cannot artificially link two longer
  episodes.
- `--bootstrap` (default: `5000`)
  - Number of bootstrap resamples for the mean RT.
- `--seed` (default: `123`)
  - RNG seed for reproducible bootstraps.
- `--out-csv` (optional)
  - Override CSV output path. Default: `<base>/rt_quantile_table.csv`.
- `--out-md` (optional)
  - Override Markdown output path. Default: `<base>/rt_quantile_table.md`.

### 10.4 OFF-gap and bridging definition
For each (system, angle) combo:
1. OFF gaps
For every boolean series `arr_bool` in the flags file:
- `off_gaps_between_on(arr_bool)` walks through the series:
- Finds an ON run (contiguous 1s),
- Measures the subsequent OFF gap,
- Keeps OFF-gap lengths only if another ON run follows (i.e. gaps between ON episodes).
- Returns OFF-gap lengths in frames. These are converted to ps via `dt_ps`.

2. Quantile-based cap
For each quantile `q` in `q_list`:
- Compute `cap_ps = quantile(gaps_ps, q)` where `gaps_ps` is all OFF gaps in ps.

3. Bridged lifetimes
For each water series:
- Call `lifetimes_from_flags(arr, dt_ps, intermittent_ps=cap_ps, max_cum_off_ps=cap_ps, max_bridged_gaps_per_run=None, min_on_island_ps=args.min_on_island_ps)`.

This function:
- Bridges any OFF gap ≤ `intermittent_ps` as long as:
  - the cumulative OFF time bridged so far in the episode is ≤ `max_cum_off_ps`,
  - gap count is unrestricted (`max_bridged_gaps_per_run = None`).
- Treats ON islands shorter than `min_on_island_ps` as OFF.

The returned lifetimes are the bridged residence episodes in ps.

### 10.5 Outputs
After processing all available `(summary, flags)` pairs and all quantiles:

#### 10.5.1 CSV: `rt_quantile_table.csv`
Default path: `<base>/rt_quantile_table.csv`.

Columns:
- `system` – cleaned system label (e.g. `"3 kbar142.750ns"`, `"1 bar"`).
- `angle` – angle window in `"low-high"` form (e.g. `"100-120"`).
- `dt_ps` – frame spacing in ps.
- `q` – quantile used (e.g. `0.75`).
- `cap_ps` – quantile-based OFF-gap cap (ps) used for bridging.
- `N_runs` – number of bridged residence episodes.
- `mean_ps` – mean bridged residence time (ps).
- `mean_95lo_ps`, `mean_95hi_ps` – 95% bootstrap CI for the mean.
- `median_ps` – median bridged residence time (ps).
- `iqr_lo_ps`, `iqr_hi_ps` – 25th and 75th percentiles of lifetimes (IQR).
- `flags_file` – name of the flags file used.
- `summary_file` – name of the summary file used.

#### 10.5.2 Markdown: `rt_quantile_table.md`
Default path: `<base>/rt_quantile_table.md`.
- Simple Markdown table with columns:
  - `System`, `Angle`, `q`, `cap (ps)`, `mean RT [95% CI] (ps)`, `N_runs`
- One row per `(system, angle, q)` combination, for quick viewing or notes.

### 10.6 Typical Usage
1. Generate `*_flags.npz` and `*_summary.txt` for a given set of systems / angles (e.g. via `run_angles.py`).
2. Run:
```
python bridged_rt_by_quantile.py --base results_angles --min-on-island-ps 10
```
3. Inspect `rt_quantile_table.csv`:
  - Plot `mean_ps` vs `q` for each (system, angle).
  - Compare quantile-based caps `cap_ps` across systems to see how “bursty” the OFF gaps are.

4. Use `test_quantile_robustness.py` (next section) to visualize robustness of angle/system
ordering to the choice of `q`.

## 11. Robustness plots: `test_quantile_robustness.py`
### 11.1 Purpose
`test_quantile_robustness.py` builds Matplotlib plots from the CSV produced by `bridged_rt_by_quantile.py`
to assess how robust your conclusions are to:
- the choice of OFF-gap quantile `q`, and
- the choice of system / pressure,
for each geometry (angle window).

It consumes `rt_quantile_table.csv` and outputs two PNGs:
1. `plot_within_system_angles.png`
- For each system: RT vs quantile, with one line per angle window.
2. `plot_across_systems_per_angle.png`
- For each angle window: RT vs system, with one line per quantile.

These help answer questions like:
- “Do tetrahedral vs icosahedral waters consistently rank the same across
quantile choices?”
- “Is system ordering (e.g. 1 bar vs 3 kbar) robust to moving `q` from 0.5 to 0.9?”

### 11.2 Command-line interface
```
python test_quantile_robustness.py \
  --csv results_angles/rt_quantile_table.csv \
  --outdir results_angles \
  --dpi 200
```
Options:
- `--csv` (required)
  - Path to the quantile table CSV (`rt_quantile_table.csv` from `bridged_rt_by_quantile.py`).
- `--outdir` (default: `results_angles`)
  - Directory where PNGs will be written.
- `--dpi` (default: `200`)
  - Figure DPI.

### 11.3 Input expectations
The CSV must contain at least these columns (as produced by `bridged_rt_by_quantile.py`):
- `system`
- angle (e.g. `"50-70"`, `"100-120"`, etc.)
- `q`
- `mean_ps`
- `mean_95lo_ps`
- `mean_95hi_ps`

The script uses `pandas` to load the CSV and then:
- Creates a human-friendly `angle_label` column via a small mapping:
```
angle_map = {
    "50-70":   "Icosa (50–70°)",
    "100-120": "Tetra (100–120°)",
    "120-140": "120–140°",
    "150-170": "150–170°",
}
```
Any angles not in this map fall back to the raw string.

- Defines a hypothesized system order (for x-axis ordering in plot 2):
```
hypothesized_system_order = [
    "3 kbar", "3 kbar200ns", "3 kbar142.750ns", "3 kbar106.170ns",
    "3 kbar55.740ns", "3 kbar24.320ns", "3 kbar10ns", "3 kbar5ns",
    "3 kbar0.030ns", "1 bar"
]
```
It then keeps only those that actually appear in the CSV; if none, it falls back to
alphabetical ordering of the systems present.

### 11.4 Plot 1: Within-system angle ordering
File: `<outdir>/plot_within_system_angles.png`
- Layout:
  - One subplot per system.
  - Rows/columns chosen to have ~3 panels per row.
- For each system:
  - x-axis: quantile `q` (e.g. 0.5–0.9).
  - y-axis: mean bridged RT (ps).
  - For each `angle_label`:
    - Plot a line: `mean_ps` vs `q`.
    - Add a shaded band between `mean_95lo_ps` and `mean_95hi_ps` to show the 95% CI.
- Result: per-system plots showing how each angle window behaves as you change the OFF-gap quantile.
  - You can quickly see if angle ordering (e.g. tetrahedral > icosa) is stable across `q`.

### 11.5 Plot 2: System ordering acrowss quantiles
File: `<outdir>/plot_across_systems_per_angle.png`
- Layout:
  - One subplot per angle window (e.g. tetra, icosa, etc.).
  - Each panel:
    - x-axis: systems in `present_systems` order (from the hypothesized list).
    - y-axis: mean bridged RT (ps).
    - One line per quantile `q`.
- For each angle window:
  - Subset the dataframe to that angle.
  - Treat `system` as a categorical with the hypothesized order.
  - For each quantile:
    - Plot mean RT across systems.
    - Add a thin shaded band for the CI (within each quantile line).
- Result: or each angle window, you get a picture of system ordering (e.g. 3 kbar vs 1 bar)
and whether it’s stable as you vary `q`.

### 11.6 Typical workflow
1. Run your structured water analysis with `water_residence_structured.py` (via `run_angles.py`)
to obtain `*_flags.npz` and `*_summary.txt`.
2. Run `bridged_rt_by_quantile.py` to get quantile-based RTs:
```
python bridged_rt_by_quantile.py --base results_angles --min-on-island-ps 10
```
3. Generate robustness plots:
```
python test_quantile_robustness.py \
  --csv results_angles/rt_quantile_table.csv \
  --outdir results_angles \
  --dpi 200
```
4. Inspect:
- `plot_within_system_angles.png` → Are angle-based trends within each system robust across quantiles?
- `plot_across_systems_per_angle.png` → For each angle window, is system ordering (e.g. 1 bar vs 3 kbar) consistent across q?

## 12. First-passage residence times (global): `first_passage_rt.py`
### 12.1 Concept: "first-passagtte" vs standard RT
Standard residence time analysis (what `water_residence_structured.py` does) counts all ON episodes
for each water: every time a molecule enters the state (shell + geometry), you measure how long it
stays until it leaves.

First-passage flavors:
- Per-episode first passage
  - Each ON episode is treated independently: you start a clock when the episode begins and stop it
  at the first exit (OFF) from that episode.
    - With `episolon_ps = 0`, this is exactly the continuous RT distribution.
    - With epsilon_ps > 0, you allow tiny OFF “flickers” ($\leq \epsilon$) to be bridged inside a single episode.
- Per-molecule first passage (recommended)
  - For each water molecule time series:
    - You only keep the first ON episode it ever experiences.
    - Later visits to the state are ignored.
    - This answers: “Given that a water molecule eventually enters the state,
    how long does its very first visit last before first exit?”

Both flavors use only OFF gaps inside an episode, never bridging long OFF periods
between distinct episodes.

### 12.2 Script purpose
`first_passage_rt.py` scans a directory of global flags (one file per (system, angle) analysis
from `water_residence_structured.py`) and computes:
- First-passage RT distribution (episode or molecule mode),
- Mean, median, IQR, and 95% bootstrap CI for the mean,
- One small CSV + one Markdown summary per file prefix.

Typical input directory: `results_angles` created by `run_angles.py`.

### 12.3 Inputs and assumptions
For each file in `--base` matching `*_summary.txt`, the script expects:
- `*_summary.txt`
  - Must contain a line starting with `dt_ps` (frame spacing in ps).
- `*_flags.npz`
  - Same prefix, but with `_flags.npz` instead of `_summary.txt`.
  - Contains boolean arrays (per molecule) keyed by some identifier (e.g. `"rid_123"`, etc.).

The angle window is read from:
- `angle_low` / `angle_high` lines inside the summary, if present; or
- as a fallback, extracted from the filename (e.g. `100_120` → `"100-120"`).

### 12.4 Command-line interface
```
# Per-episode first-passage RTs for all systems/angles
python first_passage_rt.py \
  --base results_angles \
  --mode episode

# Per-molecule first-passage RTs with 10 ps micro-tolerance
python first_passage_rt.py \
  --base results_angles \
  --mode molecule \
  --epsilon-ps 10
```

Options:
- `--base` (default: `results_angles`)
  - Directory containing `*_summary.txt` and `*_flags.npz pairs`.
- `--mode` (default: `episode`)
  - `episode`: use all episodes for each molecule.
  - `molecule`: only the first episode per molecule (later revisits ignored).
- `--epsilon-ps` (default: `0.0`)
  - Within-episode OFF-gap tolerance (ps):
    - 0 → strict: any OFF frame ends the episode.
    - 0 → OFF gaps ≤ ε are treated as tiny flickers inside the same episode (bridged);
    the episode ends at the first OFF gap that exceeds ε (or at trajectory end).
- `--bootstrap` (default: `5000`)
  - Number of bootstrap resamples for the mean RT.
- `--seed` (default: `123`)
  - RNG seed for reproducible CIs.

### 12.5 How the first-passage is computed
For each boolean series `arr_bool` (one water molecule):
1. Convert to $x \in [0, 1]$

2. In episode mode:
- Walk through the series, detecting every ON episode.
- For each episode:
  - Start at the first 1.
  - Allow tiny OFF gaps ≤ `eps_frames = round(epsilon_ps/dt_ps)` to be bridged within the episode if
  they are followed by ON.
  - As soon as you hit an OFF gap > `eps_frames` (or reach the end of time), you stop the episode.
- `(end_index - start_index) * dt_ps` is that episode’s first-passage.

3. In molecule mode:
- Find only the first ON episode using the same bridging logic.
- Return a single value `(end_index - start_index) * dt_ps` for that molecule (or nothing if it
never turns ON).

All first-passage samples across molecules/episodes are pooled into `fps`.

### 12.6 Outputs (per prefix)
For each prefix (e.g. `3kbar142.750ns_tetra_100_120_shell`), the script writes:

1. CSV:
```
<prefix>_firstpass_<mode>.csv
```
One row per file, with columns:
- `file` – original summary filename.
- `angle` – angle window string, e.g. `100-120`.
- `mode` – `"episode"` or `"molecule"`.
- `epsilon_ps` – micro-tolerance used (ps).
- `N` – number of first-passage samples.
- `mean_ps` – mean first-passage RT.
- `mean_95lo_ps`, `mean_95hi_ps` – 95% bootstrap CI.
- `median_ps` – median first-passage.
- `iqr_lo_ps`, `iqr_hi_ps` – 25th and 75th percentiles.

2. Markdown:
```
<prefix>_firstpass_<mode>.md
```
Simple one-table summary:
- Metadata (mode, ε, `dt_ps`, angle),
- One row with N, mean [CI], median, and IQR.

### 12.7 Typical workflow
1. Run your main RT analysis (e.g. `run_angles.py`) to get `*_flags.npz` + `*_summary.txt`.
2. For continuous first-passage (episode mode, strict):
```
python first_passage_rt.py --base results_angles --mode episode
```
3. For molecule-based first-passage:
```
python first_passage_rt.py --base results_angles --mode molecule --epsilon-ps 10
```
4. Compare the per-episode and per-molecule distributions:
- Per-episode gives you the standard continuous RT distribution.
- Per-molecule emphasizes “first encounter” behavior and can be more sensitive to
initial hydration structure.

## 13. Per-residue first-passage RTs: `first_passage_rt_perres.py`
### 13.1 Purpose
`first_passage_rt_perres.py` extends first-passage analysis to per-residue water flags:
- Input: one `*_rid<rid>_flags.npz` file per residue, each containing boolean ON/OFF series for all
waters associated with that residue.
- Output: per-residue first-passage statistics in **molecule mode**:
  - For each residue, collect one first-passage time per water (first episode only).
  - Compute mean, median, IQR, and 95% CI per residue.
  - Optional per-residue `.npy `with all raw first-passage samples.

This is typically used after running `water_residence_structured.py` with `--by-residue`, which
generates per-residue flags.

### 13.2 Inputs and assumptions
Expected contents of `--base`:
- `*_rid<rid>_flags.npz`
  - Each file corresponds to one residue with index `<rid>`.
  - Contains boolean arrays keyed by water IDs (e.g. `"wat_12345"`), each a 1D ON/OFF series.
- `*_summary.txt` (optional but recommended)
  - At least one such file is used to infer `dt_ps` if `--dt-ps` is not given.
- `*_perres_summary.csv` (optional)
  - Per-res summary produced by `water_residence_structured.py` in per-res mode.
  - Must contain columns `resindex` and `label`.
  - Used to map `resindex` → human-readable label (e.g. `A:VAL7`); otherwise the script uses `rid<id>`.

Residue index is extracted from filenames via `_rid<rid>_` pattern (or `_rid<rid>` at the end of the stem).

### 13.3 Command-line interface
```
# Basic: per-res first-passage, epsilon=0
python first_passage_rt_perres.py \
  --base rtq_perres_shell \
  --out-prefix rtq_perres_shell

# Manually set dt_ps (when not present in summary)
python first_passage_rt_perres.py \
  --base results_angles_per_res/last_10ns/3kbar200ns_tetra_100_120 \
  --dt-ps 10

# Include 10 ps flicker tolerance and save raw per-res samples
python first_passage_rt_perres.py \
  --base rtq_perres_shell \
  --epsilon-ps 10 \
  --save-perres \
  --out-prefix rtq_perres_shell
```

Options:
- `--base` (required)
  - Directory with per-residue `*_rid*_flags.npz` (and optional summaries).
- `--glob` (default: `*_rid*_flags.npz`)
  - Glob pattern to find per-res flags.
- `--epsilon-ps` (default: `0.0`)
  - Within-episode OFF-gap tolerance for the first episode per molecule (same concept as in the global script).
- `--dt-ps` (optional)
  - Manually override `dt_ps`.
  - If not provided, `dt_ps` is inferred from the first `*_summary.txt` found in `--base`.
- `--bootstrap` (default: `5000`)
  - Bootstrap resamples for the mean per residue.
- `--seed` (default: `123`)
  - RNG seed.
- `--out-prefix` (default: `"perres"`)
  - Prefix for per-res outputs.
- `--save-perres`
  - If set, writes per-res `.npy` files with all first-passage samples for that residue.

### 13.4 First-passage definition (per residue)
For each per-res flags file:
1. Load `flags = {water_key: bool_array}`.
2. For each `arr_bool`:
  - Compute `first_passage_molecule_length(arr_bool, dt_ps, epsilon_ps)`:
    - Find the first ON episode.
    - Allow OFF gaps ≤ `epsilon_ps` to be bridged if they’re followed by ON.
    - Stop at the first OFF gap > ε (or trajectory end).
  - Return a single first-pass length (ps) for that water, or nothing if it never enters.
3. Collect all first-pass lengths for that residue into `fps` (one per water).
4. Compute (per residue):
  - `N` – number of waters contributing (size of `fps`).
  - `mean_ps`, `mean_95lo_ps`, `mean_95hi_ps` – mean RT and 95% bootstrap CI.
  - `median_ps` – median RT.
  - `iqr_lo_ps`, `iqr_hi_ps` – 25th and 75th percentiles.
5. Optionally, save fps as `<out_prefix>_rid<rid>_firstpass_molecule.npy`.

Residues are then sorted by descending mean RT so that the longest first-passages appear first.

### 13.5 Outputs
All outputs are written into `--base`:
1. Per-residue CSV
```
<base>/<out_prefix>_firstpass_molecule_perres.csv
```
Columns:
- `resindex` – numerical residue index (rid).
- `label` – human-readable label if available (from `*_perres_summary.csv`), else `rid<rid>`.
- `N` – number of waters contributing.
- `mean_ps` – mean first-passage RT for that residue.
- `mean_95lo_ps`, `mean_95hi_ps` – 95% CI for the mean.
- `median_ps` – median.
- `iqr_lo_ps`, `iqr_hi_ps` – 25th / 75th percentiles.

2. Markdown summary
```
<base>/<out_prefix>_firstpass_molecule_perres.md
```
Contains:
- Metadata:
  - `base`, `dt_ps`, `epsilon_ps`,
  - number of residues, total N across all residues.
- A Markdown table with one row per residue (sorted by mean RT).

3. Optional per-res `.npy` files (if `--save-perres`)
```
<base>/<out_prefix>_rid<rid>_firstpass_molecule.npy
```
Each contains the full array of first-passage times (ps) for that residue.

### 13.6 Typical per-res workflow
1. Run `water_residence_structured.py` in `--by-residue` mode (or via `run_angles.py` with `--by-residue`)
to generate:
- `*_rid<rid>_flags.npz`
- `*_perres_summary.csv` (optional but helpful for labels)
- `*_summary.txt` (for `dt_ps`)

2. Run:
```
python first_passage_rt_perres.py \
  --base rtq_perres_shell \
  --epsilon-ps 10 \
  --save-perres \
  --out-prefix rtq_perres_shell
```

3. Inspect:
- `rtq_perres_shell_firstpass_molecule_perres.csv` for per-res ranking of first-pass RT.
- `rtq_perres_shell_firstpass_molecule_perres.md` for a quick overview.
- Individual `*_firstpass_molecule.npy` for detailed per-residue distributions
(e.g. plotting violin plots, comparing key sites).

This gives you a clean first-passage view of which residues have long-lived first visits
from structurally-selected hydration water, complementary to the continuous and bridged RT analyses.

## 14. Plotting scripts for first-passage residence times
These scripts all sit downstream of the first-passage analysis scripts:
- `first_passage_rt.py` → per-file CSVs
- `first_passage_rt_perres.py` → per-residue CSVs

All plots use Matplotlib, with:
- Y-axis = first-passage RT (ps), typically the mean
- Error bars = 95% bootstrap CI for the mean (when available)
- X-axis = systems, geometries (angle windows), or residues, depending on the script
- Input CSVs must contain at least:
  - `"mean_ps"`, `"mean_95lo_ps"`, `"mean_95hi_ps"`
  - `"angle"` / `"system"` or `"resindex"` / `"label"`for per-res plots

Angle labels are normalized to canonical windows like `"50-70"`, `"100-120"`, and then pretty-printed
(e.g. `"Icosa (50–70°)"`).

### 14.1 System x geometry barplots (global FP RT)
Script: `first_passage_barplots.py`

Goal:

Visualize global first-passage RTs across systems and angle windows (geometries),
using the per-file outputs from `first_passage_rt.py`.

Expected Inputs:
- Folder (default `results_angles/`) containing CSVs like:
  - `<prefix>_firstpass_episode.csv`
  - `<prefix>_firstpass_molecule.csv`
- Schema (one summary row per prefix):
```
file,angle,mode,epsilon_ps,N,
mean_ps,mean_95lo_ps,mean_95hi_ps,
median_ps,iqr_lo_ps,iqr_hi_ps
```

The script infers:
- System name from the `file` column (or the CSV filename) via `prettify_system_from_filename`:
  - strips geometry tokens (`ang`, `tetra`, `icosa`, `bulk`, `shell`),
  - normalizes pressures (`3kbar` → `3 kbar`, `1bar` → `1 bar`),
  - collapses `_` / `-` into spaces, etc.
- Angle window from the `angle` column:
  - everything is normalized to strings like `"50-70"`, `"100-120"`, etc.,
  - then mapped to pretty labels: `"Icosa (50–70°)"`, `"Tetra (100–120°)"`, etc.

How grouping works

`first_passage_barplots.py` creates two grouped bar charts per mode:
1. First-passage vs System
- X-axis: System (e.g. `3 kbar`, `3 kbar142.750ns`, `1 bar`), ordered by `SYSTEM_ORDER_HYP` when present.
- Grouping: for each system, bars are grouped by angle window:
  - one bar per geometry: `"150-170"`, `"50-70"`, `"120-140"`, `"100-120"`, etc.
  - Height: `mean_ps` for that `(system, angle)` pair.
  - Error bars: asymmetric ±(mean − CI_lo, CI_hi − mean).

Output:
```
firstpass_by_system_mode-<mode>.png
```

2. First-passage vs Geometry
- X-axis: Angle window (geometry), in `ANGLE_ORDER` or sorted if missing.
- Grouping: for each angle window, bars are grouped by system:
  - one bar per system (e.g. `3 kbar`, `3 kbar55.740ns`, `1 bar`).
  - Height & error bars as above.

Output:
```
firstpass_by_geometry_mode-<mode>.png
```

Mode / epsilon filters
```
# Episode mode, all epsilons
python first_passage_barplots.py --base results_angles --mode episode

# Molecule mode, only epsilon_ps = 10 (ps)
python first_passage_barplots.py --base results_angles \
  --mode molecule \
  --epsilon-ps 10

# Plot both episode and molecule, each with their own PNGs
python first_passage_barplots.py --mode both
```

Internally:
- `--mode` filters `df["mode"]` if present.
- `--epsilon-ps` filters `epsilon_ps` via `np.isclose`.
- A `region_filter` exists inside `load_firstpass` (default `"shell"`):
  - you can switch it to `"bulk"` or `None` in the code if you want to re-use
  the same script for bulk data.

### 14.2 Shell vs bulk comparison across systems / geometries
Script: `first_pass_barplots_shell_bulk.py`

Goal:

Directly compare shell vs bulk first-passage RTs using grouped bar charts.

This script is structurally similar to `first_passage_barplots.py`, but:
- It explicitly tracks a `"region"` column (`"shell"` / `"bulk"`) inferred from
filenames (e.g. `_shell_` or `_bulk_` tokens).
- It never merges shell and bulk entries during deduplication.
- It builds combined bar groups where geometry and region are both encoded.

Expected inputs:
- A directory containing CSVs from `first_passage_rt.py` for both shell and bulk, 
typically named like:
```
..._shell_firstpass_molecule.csv
..._bulk_firstpass_molecule.csv
```
- The CSVs should contain at least:
  - `angle`, `mean_ps`, `mean_95lo_ps`, `mean_95hi_ps`,
  - optional `mode`, `epsilon_ps`.

`load_firstpass`:
- Infers region from filename (`"_bulk_"` → `"bulk"`, `"_shell_"` → `"shell"`).
- Infers system from the filename only (to avoid leaking `shell`/`bulk` from the file column).
- Normalizes angles to `angle_norm = "A-B"`.

Plots produced
1. By system (shell vs bulk within each angle)

`plot_by_system_shell_bulk(...)`:
- X-axis: System (e.g. `3 kbar`, `3 kbar200ns`, `1 bar`).
- For each angle in `ANGLE_ORDER`, you get a group of bars whose colors/labels
encode region:
  - e.g. `"Tetra (100–120°) (shell)"`, `"Tetra (100–120°) (bulk)"`.
- So each system gets (`#angles × 2`) narrow bars (angle × region).

Output:
```
firstpass_shell_bulk_by_system_mode-<mode>.png
```

2. By geometry (shell vs bulk within each system)

`plot_by_geometry_shell_bulk(...)`:
- X-axis: Angle windows (pretty labels for `50-70`, `100-120`, etc.).
- For each system, two bars per angle are drawn: `(system, shell)` and `(system, bulk)`.
- Legend shows `System / Region` pairs (e.g. `"3 kbar (shell)"`, `"3 kbar (bulk)"`).

Output:
```
firstpass_shell_bulk_by_geometry_mode-<mode>.png
```

Usage:
```
python first_pass_barplots_shell_bulk.py \
  --base results_angles \
  --mode molecule \
  --epsilon-ps 10
```
The script prints a small sanity table listing which files were matched, their inferred regions,
and which systems/angles were included.

### 14.3 Single-geometry per-residue barplotsa
Script: `first_pass_barplots_perres.py`

Goal:

Plot per-residue first-passage RTs from a single per-residue CSV (for one system / geometry),
optionally focusing on:
- Top `N` residues by mean RT,
- Minimum number of samples per residue,
- Different sort keys (mean RT vs residue index).

Expected inputs
A CSV produced by `first_passage_rt_perres.py`, e.g.:
```
resindex,label,N,
mean_ps,mean_95lo_ps,mean_95hi_ps,
median_ps,iqr_lo_ps,iqr_hi_ps
```

Grouping & axes
- X-axis: Residues (labels from `"label"` column, or `rid<resindex>` if missing).
- Y-axis: Mean first-passage RT (ps).
- Bars: one bar per residue.
- Error bars: 95% CI (asymmetric).
- Each bar is annotated with `N` (number of water molecules contributing) above the bar.

Primary function
```
plot_rt_bar(
    csv_path,
    out_png=None,
    sort_by="mean_ps",   # or "resindex"
    ascending=False,
    top=None,
    min_N=None,
    label_col="label",
)
```

Typical usage (as in script):
```
plot_rt_bar(
    "results_angles_per_res/last_10ns/3kbar200ns_tetra_100_120/perres_firstpass_molecule_perres.csv",
    out_png="results_angles_per_res/last_10ns/3kbar200ns_tetra_100_120/rt_firstpass_molecule_perres_bar.png",
    sort_by="resindex",
    ascending=True,
    top=None,
    min_N=5,
)
```
You can also import this utility into a notebook and call `plot_rt_bar` with different
`sort_by` or `top` values.

### 14.4 Grouped per-residue barplots across geometries
Script: `plot_grouped_rt_perres.py`

Goal:

Compare per-residue first-passage RTs across multiple geometries (or multiple datasets) in a single panel:
- One bar group per residue,
- One bar per dataset (geometry) in the group.

Expected inputs

Multiple CSVs from `first_passage_rt_perres.py`, e.g.:
- `rtq_perres_shell_firstpass_molecule_perres.csv`
- `rtang_100_120_perres_shell_firstpass_molecule_perres.csv`
- `rtang_120_140_perres_shell_firstpass_molecule_perres.csv`
- `rticosa_50_70_perres_shell_firstpass_molecule_perres.csv`

Each must have at least:
```
resindex,label,N,
mean_ps,mean_95lo_ps,mean_95hi_ps,median_ps
```

How grouping / merge works
- The script builds the union of all residues across all input files (`resindex` union).
- For each dataset `k`, it merges stats onto this union as columns:
- `N_k`, `mean_ps_k`, `mean_lo_k`, `mean_hi_k`, `median_ps_k`.
- Missing residues in a dataset remain `NaN` and are simply not plotted for that dataset.

Plot structure
- X-axis: Residues (labels from `label`, unified across datasets).
- Grouping: for each residue, there are M bars (one per CSV / geometry).
- Y-axis: `mean_ps` or `median_ps` per dataset (controlled by `--metric`).
- Error bars: 95% CI (if metric = `mean_ps` and CI columns present).
- Legend: dataset labels, from `--labels` or filename stems.

CLI usage
```
python plot_grouped_rt_perres.py \
  --csv rtq_perres_shell_firstpass_molecule_perres.csv \
        rtang_100_120_perres_shell_firstpass_molecule_perres.csv \
        rtang_120_140_perres_shell_firstpass_molecule_perres.csv \
        rticosa_50_70_perres_shell_firstpass_molecule_perres.csv \
  --labels q 100-120 120-140 50-70 \
  --metric mean_ps \
  --min-N 10 \
  --sort-by resindex \
  --top 60 \
  --out grouped_perres.png
```

Key options:
- `--metric`: `mean_ps` (with CI) or `median_ps`.
- `--min-N`: keep residues with at least `N` samples in all datasets
(missing data allowed if you want to relax this).
- `--sort-by`:
  - `resindex` (numeric ascending),
  - `label` (alphabetical),
  - `mean_ps:<k>` (sort by mean RT from dataset index k, descending).
- `--top`: restrict to first K residues after sorting.

### 14.5 Stacked grouped per-residue plots (for long sequences)
Script: `plot_grouped_rt_perres_stacked.py`

Goal:

Same idea as `plot_grouped_rt_perres.py`, but for long sequences you want to:
- Keep grouped comparisons across geometries,
- Avoid a 300-residue X-axis in a single cramped panel,
- Add structural annotations (e.g. A′α, Jα helices).

This script produces a vertically stacked set of subplots, each showing a contiguous
block of residues.

Expected inputs

Same CSV format as 14.4 (`*_firstpass_molecule_perres.csv`), passed via `--csv`.

Key behaviors
- Builds a merged union table exactly as in `plot_grouped_rt_perres.py`.
- Applies global filters/sorting:
  - `--min-N` (per dataset),
  - `--sort-by` (e.g., `resindex`),
  - `--top` (global).
- Splits the sorted residues into chunks of size `--chunk-size` (default 29 residues per panel):
  - Panel 1: residues 1–29,
  - Panel 2: 30–58,
  - etc.

Plot structure
- X-axis (per panel): residues in that chunk.
  - Tick labels are AA letter + absolute index, using the AsLOV2 sequence and `RESID_OFFSET = 403`,
  e.g. `F403`, `L404`, ...
- For each dataset:
  - One point+line (`errorbar` with `"o:"`) per residue in the chunk,
  - Height = `mean_ps` or `median_ps`,
  - Optional 95% CI from `mean_lo_k` / `mean_hi_k` for `mean_ps`.
- Colors:
  - Either passed via `--colors` (one hex per dataset, in CSV order),
  - Or inferred from labels like `"50-70"`, `"100-120"` via `DEFAULT_COLOR_BY_LABEL`.

The y-limits are coordinated across all panels using a global ymax so comparisons are
visually consistent.

Structural annotations

You can annotate residue ranges (e.g. helices) via `--annot`, e.g.:
```
--annot '4-8:A\alpha' '119-141:J\alpha'
```

Each annotation is parsed as `start-end:label` and:
- A dashed horizontal line is drawn spanning the residues in that range (for each panel
where they appear),
- The label is placed above the line on that panel.

Additional controls:
- `--annot-pad-frac`: vertical padding fraction for annotations,
- `--annot-linewidth`, `--annot-dash`: style of annotation lines.

CLI (example)
```
# Simple
python plot_grouped_rt_perres_stacked.py \
  --csv results_angles_per_res/last_10ns/3kbar_icosa_50_70/perres_firstpass_molecule_perres.csv \
        results_angles_per_res/last_10ns/3kbar_tetra_100_120/perres_firstpass_molecule_perres.csv \
        results_angles_per_res/last_10ns/3kbar_ang_120_140/perres_firstpass_molecule_perres.csv \
        results_angles_per_res/last_10ns/3kbar_ang_150_170/perres_firstpass_molecule_perres.csv \
  --labels 50°-70° 100°-120° 120°-140° 150°-170° \
  --min-N 10 \
  --out results_angles_per_res/last_10ns/3kbar_plots/grouped_geom_perres_stacked.png \
  --chunk-size 30 \
  --annot "4-8:A'\\alpha" "122-141:J\\alpha" \
  --title "3 kbar First-Passage Residence Time (RT)" 

# More complex
python plot_grouped_rt_perres_stacked.py \
  --csv rtq_perres_shell_firstpass_molecule_perres.csv \
        rtang_100_120_perres_shell_firstpass_molecule_perres.csv \
        rtang_120_140_perres_shell_firstpass_molecule_perres.csv \
        rticosa_50_70_perres_shell_firstpass_molecule_perres.csv \
  --labels q 100-120 120-140 50-70 \
  --min-N 10 \
  --chunk-size 29 \
  --sort-by resindex \
  --colors #0080FE #EA4E9D #63B7B7 #0018F9 \
  --annot '4-8:A\alpha' '119-141:J\alpha' \
  --out grouped_perres_stacked.png
```
You get:
- One multi-panel PNG (`grouped_perres_stacked.png`),
- A single legend at the top (“Geometry” = datasets),
- Shared y-scale across panels, with each panel capturing a manageable
slice of the sequence.

## 15. Example Workflows

### First Passage RT by Residue
1. Make Flags:
```
python water_residence_structured.py \
  --top 2V1A_FMN/full_trajec/start_200ns_renum.pdb \
  --traj 2V1A_FMN/full_trajec/npt_pbc_499-500ns.xtc \
  --cutoff 3.8 \
  --tmax-lag 1000000 \
  --geom-mode angles \
  --region shell \
  --by-residue \
  --per-res-out rt_tetra_perres_shell \
  --verbose
```

2. Compute First-Passage Times
```
python first_passage_rt_perres.py \
  --base results_angles_per_res/last_10ns/3kbar200ns_tetra_100_120 \
  --dt-ps 10
```

3. Plot First-Passage Times
```
python plot_grouped_rt_perres_stacked.py \
  --csv results_angles_per_res/last_10ns/3kbar_icosa_50_70/perres_firstpass_molecule_perres.csv \
        results_angles_per_res/last_10ns/3kbar_tetra_100_120/perres_firstpass_molecule_perres.csv \
        results_angles_per_res/last_10ns/3kbar_ang_120_140/perres_firstpass_molecule_perres.csv \
        results_angles_per_res/last_10ns/3kbar_ang_150_170/perres_firstpass_molecule_perres.csv \
        --labels 50°-70° 100°-120° 120°-140° 150°-170° \
        --min-N 10 \
        --out results_angles_per_res/last_10ns/3kbar_plots/grouped_geom_perres_stacked.png \
        --chunk-size 30 \
        --annot "4-8:A'\\alpha" "122-141:J\\alpha" \
        --title "3 kbar First-Passage Residence Time (RT)" 
```