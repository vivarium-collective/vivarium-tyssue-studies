# SBML cell cycle in every cell

A demonstration of two things:

1. **SBML integration with tyssue.** A BioModels SBML file is read directly and
   compiled once into a vectorised numpy right-hand side
   (`vivarium_tyssue/sbml/vectorized.py`, `VectorizedSBML`). There is no
   COPASI/roadrunner call per cell. The whole population's ODEs are one
   `(n_species, n_cells)` array operation.
2. **A subcellular model running in every cell.** The `SBMLCellCycle` process
   (`vivarium_tyssue/processes/cell_cycle.py`) gives each face its own copy of the
   model. Each cell moves through G1 → S → G2 → M at molecular events of its own
   Cdk network: the cyclin E peak, E2F switching off, the cyclin B peak, and
   cyclin B falling back to half its peak (Gérard & Goldbeter 2009). Phase lengths
   are what the model produces, not targets. A cell grows through interphase,
   holds its size in M and divides at the end of M. A daughter inherits her
   mother's molecular state.

The full write-up, with single-cell analysis and figures, is in
`sbml_cell_cycle_analysis.ipynb`.

## The model — Gérard & Goldbeter 2011 skeleton ([BIOMD0000000941](https://www.ebi.ac.uk/biomodels/BIOMD0000000941))

C. Gérard & A. Goldbeter, *A skeleton model for the network of cyclin-dependent
kinases driving the mammalian cell cycle*, Interface Focus 1:24–35 (2011).

This is a single-cell, deterministic ODE model of the mammalian Cdk network. It is
the stripped-down backbone of the authors' 39-variable model and keeps only the
feedback loops that make the cycle oscillate and switch. The SBML has six
variables:

| symbol | SBML species | meaning |
|---|---|---|
| $M_d$ | `cyclin_D_Cdk4_6` | cyclin D/Cdk4–6 (G1) |
| $E2F$ | `transcription_factor_E2F_active` | active E2F |
| $M_e$ | `cyclin_E_Cdk2` | cyclin E/Cdk2 (G1/S) |
| $M_a$ | `cyclin_A_Cdk2` | cyclin A/Cdk2 (S/G2) |
| $M_b$ | `cyclin_B_Cdk1` | cyclin B/Cdk1 (G2/M) |
| $Cdc20$ | `Cdc20_active` | active Cdc20 (APC/C, mitotic exit) |

$$
\begin{aligned}
\frac{dM_d}{dt} &= v_{sd}\,\frac{GF}{K_{gf}+GF} - V_{dd}\,\frac{M_d}{K_{dd}+M_d}\\
\frac{dE2F}{dt} &= V_{1e2f}\,\frac{E2F_{tot}-E2F}{K_{1e2f}+E2F_{tot}-E2F}\,(M_d+M_e) - V_{2e2f}\,\frac{E2F}{K_{2e2f}+E2F}\,M_a\\
\frac{dM_e}{dt} &= v_{se}\,E2F - V_{de}\,M_a\,\frac{M_e}{K_{de}+M_e}\\
\frac{dM_a}{dt} &= v_{sa}\,E2F - V_{da}\,Cdc20\,\frac{M_a}{K_{da}+M_a}\\
\frac{dM_b}{dt} &= v_{sb}\,M_a - V_{db}\,Cdc20\,\frac{M_b}{K_{db}+M_b}\\
\frac{dCdc20}{dt} &= V_{1cdc20}\,M_b\,\frac{Cdc20_{tot}-Cdc20}{K_{1cdc20}+Cdc20_{tot}-Cdc20} - V_{2cdc20}\,\frac{Cdc20}{K_{2cdc20}+Cdc20}
\end{aligned}
$$

$E2F_{tot}=3$ and $Cdc20_{tot}=5$ are conserved totals. The only external input is
the growth factor $GF$.

**The loop:**
1. GF drives cyclin D.
2. Cyclin D, and then cyclin E, flip E2F on. Cyclin E feeds back positively, which
   makes this the G1/S switch.
3. E2F makes cyclins E and A.
4. Cyclin A switches E2F off and removes cyclin E (negative feedback), and it drives
   cyclin B.
5. Cyclin B activates Cdc20, which destroys cyclins A and B. That is mitotic exit,
   and the loop resets.

**Behaviour** (measured with this engine):
- Units (Gérard & Goldbeter 2011, Table 2): concentrations in µM ("tentatively"),
  time in hours. The SBML file declares COPASI's mmol / mL / h defaults instead.
- The period is **23.6 h** at GF = 1, and it barely depends on GF
  above threshold.
- A full cycle needs **GF > 0.072**. Below that the cell sits in a stable G0 steady
  state, so GF acts as an on/off switch rather than a rate dial.
- The decision about the next cycle is made ~3 h before the previous
  mitotic exit. A cell that loses GF after that point divides at the end of its
  current cycle, and its two daughters divide once more. Arrest therefore lags by
  one to two rounds, up to 4× the cells.

## Coupling to the vertex model

- **Growth factor.** GF = 1 in every cell, so every cell cycles.
  - The process can also drive any SBML constant per cell from a `face_df` column,
    or from a ratio such as `"area/prefered_area"` (`input_columns` /
    `input_functions` / `input_args`).
  - It's unused here. The model's late commitment (below) makes such couplings lag
    by one to two division rounds.
- **Model → mesh: phases decide growth and division.** Each cell moves through
  G1 → S → G2 → M → G1 (`phase_order`). Each rule in `phases` is the **entry
  event** of its phase: a cell stays in a phase until the next phase's event
  fires. So phases never skip or go backwards, and each transition happens once
  per cycle. Rules can test a species or its current rate of change (`d_<species>`,
  from the model's own right-hand side).

  | phase entered | rule | event in the model | grounding |
  |---|---|---|---|
  | S | E2F > 1.5 and cyclin E falling | cyclin E/Cdk2 peaks while E2F is on: cyclin A-driven degradation of cyclin E overtakes its synthesis | the cyclin E/Cdk2 peak "is associated with the G1/S transition" (Gérard & Goldbeter 2009) |
  | G2 | E2F < 1.5 | cyclin A/Cdk2 switches E2F off | end of E2F-driven transcription; cyclin A–Cdk2 phosphorylates E2F1/DP1 to shut it off (Krek et al. 1994, *Cell* 78:161; 1995, *Cell* 83:1149) |
  | M | cyclin B falling and > 1.5 | cyclin B/Cdk1 peaks: APC/C-Cdc20 destruction overtakes synthesis | "the peak in cyclin B/Cdk1 brings about the G2/M transition" (2009) |
  | G1 | cyclin B < 1.5 | cyclin B/Cdk1 falls to half its peak; the cell divides | "the midpoint of the decrease in the preceding peak in Cdk1" is "the end of the preceding cell cycle" (2009, Fig. 3) |

  - **Where the numbers come from.** Each threshold is a property of the model
    rather than a fit:
    - **E2F.** E2F is a Goldbeter–Koshland switch ($K_{1e2f} = K_{2e2f} = 0.01$)
      that flips between ~0 and $E2F_{tot} = 3$, so 1.5 is its switch point. Any
      level in between gives nearly the same times.
    - **The cyclin E peak** always falls at cyclin A ≈ 1.87, for GF from 0.1 to
      3. With E2F saturated, $dM_e/dt = 0$ is where $V_{de} M_a pprox v_{se} E2F_{tot}$:
      cyclin A takes over from cyclin E.
    - **Cyclin B 1.5** is half the full-cycle peak (2.73–3.0 for any GF above
      threshold). Below the GF threshold (~0.072) the model still oscillates, but
      cyclin B peaks at ≤ 0.6. The M gate sits in that gap, so a cell that isn't
      cycling never enters M. The same level ends M, which is the paper's "end of
      the cycle".
  - **The phase lengths are model output.** At GF = 1 (23.6 h cycle) they are:

    | phase | G1 | S | G2 | M |
    |---|---|---|---|---|
    | single cell, GF = 1 | 11.3 h (48%) | 4.0 h (17%) | 3.9 h (16%) | 4.4 h (19%) |
    | single cell, GF = 0.1 | 13.8 h | 2.9 h | 4.2 h | 4.3 h |
    | 150 noisy cells, GF = 1 | 11.6 ± 1.1 h | 4.1 ± 1.3 h | 3.8 ± 1.0 h | 4.3 ± 0.5 h |

    - Lowering GF delays the cyclin E peak, which lengthens G1 and shortens S.
      G2 and M hardly change.
    - **M is long.** Real cells spend ~1 h in M; the model spends 4.4 h, because
      its cyclin B peak is broad. The 2009 paper notes the same of its own Cdk1
      peak. There, only the ATR/Chk1 replication checkpoint narrows it and brings
      the phase lengths "closer to those measured experimentally". The skeleton
      model doesn't have that checkpoint.
    - **The 2009 paper doesn't split S from G2.** Its Fig. 2B labels only G1 |
      S-G2 | G2/M. The S/G2 boundary here is the model's E2F switch-off.
    - **The paper's Fig. 4 decomposition does not carry over.** There, cyclin A
      pushes the Cdk1 module into an oscillatory, bistable domain (Cdc25/Wee1
      feedback). The skeleton's cyclin B/Cdc20 module is a stable focus at every
      cyclin A level, so the skeleton has no such switch to mark.
    - E2F switches on 5.5 h after the end of the previous cycle, in G1 and before
      the cyclin E peak, as the paper's restriction point is (2.6 h after the end
      of the previous cycle, in its 19 h cycle).
  - **Earlier versions** fitted the S and G2 cut-points (`cyclin B > 0.93`,
    `cyclin A < 1.47`) to textbook phase lengths of 11/8/4/1 h. Those cut-points
    had no molecular meaning.
  - **Growth.** Cells grow through interphase, G1, S and G2 (Tzur et al. 2009,
    *Science* 325:167; Son et al. 2012, *Nat Methods* 9:910). Each such cell gets
    the `grow_cells` behavior each step. `prefered_area` grows at
    `growth_rate` = ln 2 / (0.81 × cycle), so it doubles over interphase (81% of
    the cycle), and
    `prefered_perimeter` grows as its square root.
  - **Division at the end of M.** A cell gets `split_cells` when it leaves M for G1
    (`division_exit_to`), i.e. when cyclin B has fallen to half its peak. Both
    halves restart from target area 1 and the matching perimeter.
  - **Size cap (a guard only).** `max_prefered_area` = 3. About 0.1% of noisy cells
    fall into the skeleton model's runaway state: cyclin E climbs to ~9 with E2F
    stuck on, so they stall in S and would otherwise grow without limit. A cycling cell reaches ~2 before it divides.
  - **Initial sizes.** The initial cells start at the target size their phase
    implies, so a cell seeded late in G2 doesn't split at birth size.
  - Neither uses `grow_divide`, which grows a cell to `crit_area` and then splits it.
- **Inheritance.**
  - Every step, each state variable is written to a `face_df` column `cc_<species>`,
    plus `cc_phase` and `cc_last_division`.
  - The mother keeps her `unique_id`. `split_cells` stamps the daughter's
    `mother_uid`, and the process starts the daughter from her mother's live state.
  - It can't use the copied `cc_*` row. tyssue's EventManager shuffles queued
    behaviors, so the split can run before that step's state write. The daughter
    would then start in M, leave it and split again at half size.
- **Heterogeneity.**
  - Initial cells get random phases along the limit cycle.
  - Each cell gets its own lognormal factor (CV 0.1) on `vsa`, `vse` and `Vde`, the
    rates the period is most sensitive to. Sister cells therefore drift apart.
- **Time.** `time_scale = 1.18` h of model time per sim unit, so one cycle is ~20 sim
  time units.

## The run: a growing sheet

The flat square sheet (`test_square.hf5`, 206 cells) runs with a **free border**:
`model_factory`, not `model_factory_bound`, which zeroes the force on every
`boundary` vertex. The sheet spreads as it grows.

| | |
|---|---|
| GF | 1 in every cell |
| mechanics | viscosity 0.02 (dt 0.002), `prefered_perimeter` 3.5, `perimeter_elasticity` 0.5, area elasticity 1 |
| rosettes | 4-fold vertices resolve after a 10 min mean wait (`p_4` 7.08, `p_5p` 0.708 per sim unit); tyssue's defaults gave ~12 h |
| cell cycle | ≈ 20 time units (measured 20.06); grow in G1/S/G2 at 0.043, divide at the end of M |
| run | to 1200 cells (t = 49.75, 1001 divisions, 206 → 1207 cells), snapshot every 0.25 |
| final mesh | 0 folded, 0 invading vertices, 0 overlapping pairs (`find_intersections(strict=True)`, checked on every frame) |

**Why it stays clean, and why it stops at 1200 cells.**
- A freely growing vertex sheet eventually folds, because nothing in the model
  resists self-intersection.
- How large it gets first is set by how fast the mechanics relax compared with
  growth, i.e. area elasticity ÷ viscosity. With the earlier grow-then-split
  coupling, the first fold came at ~400 cells at viscosity 0.2 and at ~1500–1600 at
  0.02, so the run stops at 1200.
- The parameter sweeps behind this are in `SWEEPS.md`. Division rate, perimeter
  target, line tension, the T1 threshold and the rosette detachment rate matter far
  less. About 1 seed in 10 folds before 1200 cells at any detachment rate tried.
- The low viscosity needs a 10× smaller time step, so the run takes ~10 minutes.
  The solver's per-step History would hold ~30,000 frames, so `run()` advances
  one 0.25-unit frame at a time and snapshots the mesh itself.

**Checked in the run's snapshots:**
- **Phase lengths per cell** (complete visits, 0.3 h frame resolution): G1
  11.5 ± 1.0 h, S 4.0 ± 0.9 h, G2 3.8 ± 0.8 h, M 4.4 ± 0.3 h, cycle 23.7 h, i.e.
  48.4 / 17.1 / 16.0 / 18.5%. These match the single-cell values in the phase table.
- **Phase counts in the tissue are not phase lengths.** A snapshot of the growing
  tissue has 57 / 16 / 13 / 14% of its cells in G1 / S / G2 / M, because an
  exponentially growing population has more young cells than old ones. A phase
  spanning cell-cycle ages a₁–a₂ holds 2(2^−a₁ − 2^−a₂) of the cells, which
  predicts 57.0 / 16.0 / 13.3 / 13.7%.
- **Every split follows M.** All 1001 daughters seen in the snapshots have a mother
  that was in M one frame (0.25) earlier.
- **Phases always follow G1 → S → G2 → M.** The one exception in the snapshots is
  a slow-cycling noisy cell. Its E2F switched off so late that cyclin B had already
  peaked, so its G2 lasted less than one frame.
- **Growth.** Target area grows in G1, S and G2 at the configured rate (~1.1% per
  frame). It grows in M only during the first time unit, while seeded cells catch
  up to their phase's size.
- **Division timing.** Division-to-division time is 20.06 on average (minimum
  16.5, maximum 24.5). 19 of 1207 cells, all slow cyclers, ever reach a target
  area above 2.2. One cell (uid 364) stalls in S in the runaway state and stops at
  the cap of 3.

**The notebook also makes two GIFs** (`outputs/figures/growth_phase.gif` and
`growth_cyclinB.gif`).
- The axes are fixed to the union of all frames' extents, so the growing tissue
  stays in view. The snapshot figures instead zoom each panel to its own tissue, with
  a common 5-unit scale bar, so the small early sheet isn't lost in empty space.
- `growth_phase.gif` colours cells by their phase (G1 / S / G2 / M), read from each
  cell's own cyclins. `growth_cyclinB.gif` colours them by cyclin B.
- Cells that divided within the last time unit have a magenta outline.

## Running

```bash
conda activate vivarium-tyssue
cd Experiments/sbml_cell_cycle
python sbml_cell_cycle.py
jupyter nbconvert --to notebook --execute --inplace sbml_cell_cycle_analysis.ipynb
```

- `--seed N` writes `outputs/growth_seed<N>/` instead.
- `outputs/growth/history.hf5` holds vert/edge/face snapshots every 0.25 time
  units, including every cell's `cc_*` state.
- `python sweep_folding.py ...` reruns the folding sweeps; see `SWEEPS.md`.
- `outputs/growth/summary.csv` holds the per-time summary.
- The figures and GIFs are in `outputs/figures/`.
- Both `data/` and `outputs/` are git-ignored.

## Limitations

- **No size checkpoint.** The cycle runs on its own clock. Growth is prescribed by
  phase, and a cell divides at mitotic exit whatever size it has actually reached.
- **M lasts 4.4 h, not ~1 h.** The skeleton model's cyclin B peak is broad, and it
  has no ATR/Chk1 checkpoint or Cdc25/Wee1 switch to sharpen it. The phase
  boundaries are the model's own events, so they inherit this.
- **No DNA-replication variable.** S is "cyclin E has peaked and E2F is still
  on", not "DNA is being replicated".
- **No CKIs (p21/p27) or pRB**, so there is no DNA-damage checkpoint.
- **Commitment is set before the previous mitotic exit.** Any signal coupled to GF
  acts one to two division rounds late. Models with a G1 restriction point
  (BIOMD0000000730, Conradie 2010 BIOMD0000000265) are drop-in replacements through
  `model_source`.
- **Deterministic** apart from the random initial phases and per-cell parameter
  noise. Runs are reproducible: `seed_all()` seeds numpy and Python's `random`, which
  tyssue's EventManager uses, and BLAS is pinned to one thread.
- **The vertex model has no anti-self-intersection term.** A free, growing sheet
  folds eventually: at ~1500–1600 cells with these mechanics. That is what bounds
  the run length.
