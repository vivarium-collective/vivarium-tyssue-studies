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
