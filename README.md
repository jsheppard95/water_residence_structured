# water_residence_structured
**Structured Water Residence Times**

Tools for computing residence times of hydration-shell water near a protein,
with an additional structural filter (tetrahedrality / angle windows), and
for analyzing how “intermittent bridging” affects the apparent residence time.

Currently includes:
- `water_residence_structured.py` – main analysis script
- `sweep_bridge.py` – helper for analyzing OFF-gap distributions and
(optionally) sweeping bridging windows

## 1. Conceptual Overview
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
  - Maximum OFF gap that can be bridged inside a single ON episode. `0` = strict continuous.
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