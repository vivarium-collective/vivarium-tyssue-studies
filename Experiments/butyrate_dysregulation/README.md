# Butyrate dysregulation and crypt homeostasis

Reproduces Darrigade et al. 2022 (*J. Math. Biol.* 84:7) **Sect. 6.1** and the
luminal-butyrate sweep of **Fig. 11b** on the vertex-model Gillespie crypt.

Every run starts from the settled healthy crypt (`workspace/datasets/crypt_cylinder_stable.hf5`).
It runs the complete Wnt + butyrate model, built by
`discrete_events.build_gillespie_spec(..., butyrate=True)` with Table 11 rates, under
one of these conditions:

| condition | c_b,lum (mM) | K_div,pc[z] (µm) | |
|---|---|---|---|
| `lum5.0` | 5 | 40 | healthy |
| `lum2.0` `lum1.0` `lum0.5` `lum0.1` | 2, 1, 0.5, 0.1 | 40 | dysbiosis (Sect. 6.1 uses 0.5) |
| `high_wnt` | 5 | 160 | raised Wnt, Citrobacter-like |
| `infected` | 0.5 | 160 | both: Sect. 6.2's "fully infected" crypt |

How the model is set up:
- **Butyrate profile:** prescribed and linear, scaled with the lumen so the healthy
  1:5 base-to-top ratio is kept: `c_b(z) = c_lum·(0.2 + 0.8·z/44)`.
  - It is passed per run through the Gillespie config,
    `regulation_args={"butyrate": {"lumen": c}}`.
- **Raised Wnt:** moves `K_div,pc[z]` together with `K_pc,ent[z]` and `K_pc,gc[z]`,
  which Table 11 ties together.
- **Not modelled:** oxygen and the microbiota/pathogen feedback (Sect. 6.2).

## Run

```bash
conda activate vivarium-tyssue
cd Experiments/butyrate_dysregulation
python butyrate_dysregulation.py --list --reps 1        # task table
python butyrate_dysregulation.py --all --tf 72          # every condition, one replicate
python butyrate_dysregulation.py --condition lum0.5 --rep 2 --tf 300
```

On HPC, one task is one (condition, replicate):

```bash
REPS=5 TF=300 sbatch --array=0-34 submit_sweep.sbatch   # 7 conditions x 5 reps
```

How runs are recorded:
- **Seeds:** each task seeds both numpy and the stdlib `random` from its condition and
  replicate. BLAS is pinned to one thread.
- **Memory:** the History records only as many frames as are archived
  (`--archive-frames`, default 1500). Memory therefore stays at about 0.5 GB per run
  whatever `--tf` is.

Outputs go to `outputs/<condition>/rep<r>/` as `history.hf5`, `events.csv` and `run.json`.

## Analysis

`butyrate_dysregulation_analysis.ipynb` writes `outputs/figures/`:
- `butyrate_profiles.png`: the profile and butyrate rate factors per lumen.
- `composition_over_time.png`
- `steady_state_vs_lumen.png`: composition, undifferentiated fraction and per-capita
  sc/pc division rates.
- `occupancy_along_z.png`: Fig. 15 analogue.
- `events_along_z.png`
- `steady_state_*.csv`

It averages over whatever replicates exist and shows their spread.

## compose-api sweep (one document)

`compose_sweep.py` builds the whole Wnt × butyrate grid as **one** process-bigraph
document for compose-api (https://compose.cam.uchc.edu, `/ui/simulations/new`):

- **Grid:** full factorial, c_b,lum {5, 2, 1, 0.5, 0.1} mM × K_div,pc[z] {40, 160} µm, so 10 crypts. Tags look like
  `lum0.5_K160`.
- **Per crypt:** each crypt is `build_spec(lumen, k_div_pc_um)` with its stores renamed: `Tyssue <c>`,
  `Gillespie <c>`, `Tissue State <c>`, `Behaviors <c>`, and so on. Crypts share only `global_time`.
- **Recording:** `emitter <c>` (a RAMEmitter) records `face_df` (`unique_id, cell_type, x, y, z, area`) about once
  per simulated hour.
- **Top-level `parallel_processes: true`:** each tick's solver steps run on a thread pool, one per crypt
  (`--serial` turns it off).
- **What the cluster needs:**
  - `backend: python`, because compose-api does not build the Rust kernels;
  - registry-form addresses;
  - `record_history: false`;
  - the mesh named by its bare file name. The runner rewrites it to the copy inside the archive.

```bash
python compose_sweep.py                                       # outputs/compose/sweep.omex (10 crypts)
python compose_sweep.py --grid lum5_K40,lum0.5_K160 --name mini
python compose_results.py results_*.pber --csv sweep.csv      # composition + replacement per crypt
```

Upload the **`.omex`**, which zips `document.pbg` with `crypt_cylinder_stable.hf5`. A bare `.pbg` has no mesh.
Sign in first, because an anonymous run is public. Fetch results with
`compose-api results <id> --extract <dir>`.

**Run length (production).** Run until the initial cells are completely replaced by divisions and extrusions. That
takes about two weeks: `interval` ≈ **336** (1 time unit = 1 h). It is under compose-api's 1000-unit cap, but well
past its default 30-minute SLURM limit, so it needs the `long-runs` role.

How to check replacement:
- In `compose_results.py`, `initial_intact` must reach 0 in every crypt.
- `initial_intact` counts the t=0 cells that are still present and were never seen `dividing`.
- Plain `unique_id` survival does not work for this: a mother keeps its id through division.
- In a local 6 h single-crypt run, `initial_intact` fell 1.00 → 0.95.

**Local check (2026-12-18).** The check used compose-api's own `runner.py` (release 0.7.133). It ran in a venv that
mirrors the cluster:
- engine 0.1.2 (`ae2c5b0`);
- process-bigraph 1.11.2 and bigraph-schema 1.8.4;
- pandas 3.1.2 and numpy 2.5.5;
- no Rust kernels.

Results:
- **Correctness:** the 2-crypt `mini.omex` ran for 0.2 h, both threaded and serial. Each emitter kept its own
  history, all values were finite, Gillespie committed cells, and the two conditions diverged.
- **Single crypt, 6 h:** 704 → 729 faces, about 0.24 GB RSS.
- **Throughput:** about 7–8 s of wall time per crypt per simulated hour on this Mac.
- **Threads give no speedup.** Four crypts took 30.5 s serial and 37.8 s threaded per hour, and two crypts took
  15.3 s and 17.8 s. User time equals wall time: the solver and Gillespie hold the GIL, so a threaded document uses
  one core, with about 20% thread overhead.

Projected cost of the full sweep, serial, from the early-run rate: 10 crypts × 336 h ≈ 6.5 h of wall time. Cell
numbers drift later in a run, so treat this as approximate. A pilot submission measures the cluster's own rate.

Emission timing: the emitter subsamples by tick count, not by time. Rows therefore land about every 0.9 h, not on
exact hours. Each row carries its `global_time`.

Not reproducible run to run: threads share the global RNGs, so crypts cannot be seeded individually. Compare
aggregates across runs.
