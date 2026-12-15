"""Butyrate dysregulation of crypt homeostasis (SIMULATION).

Darrigade et al. 2022 (J. Math. Biol. 84:7), Sect. 6.1 and Fig. 11b, on the vertex-
model Gillespie crypt: a settled healthy crypt (``crypt_cylinder_stable.hf5``) runs
under the complete Wnt + butyrate model (``discrete_events.build_gillespie_spec(...,
butyrate=True)``) with one of these perturbations:

  * a luminal butyrate sweep, c_b,lum = 5 (healthy), 2, 1, 0.5, 0.1 mM. The
    prescribed linear profile scales with the lumen, keeping the healthy 1:5
    base-to-top ratio;
  * **high_wnt**: raised Wnt signalling, K_div,pc[z] = 160 µm instead of 40 (Citrobacter-like).
    Table 11 ties K_pc,ent[z] = K_pc,gc[z] = K_div,pc[z], so the differentiation
    thresholds move with it;
  * **infected**: both together (c_b,lum = 0.5 mM, K_div,pc = 160 µm), the "fully
    infected" state of Sect. 6.2.

Each run is one (condition, replicate) task, so the sweep maps directly onto an HPC
job array (see ``submit_sweep.sbatch``):

    python butyrate_dysregulation.py --list                 # tasks for --reps
    python butyrate_dysregulation.py --task 3 --reps 5 --tf 300
    python butyrate_dysregulation.py --all --tf 72          # local: every condition, rep 0

Outputs: ``outputs/<condition>/rep<r>/{history.hf5, events.csv, run.json}``. The
analysis lives in ``butyrate_dysregulation_analysis.ipynb``.
"""
from __future__ import annotations

import argparse
import copy
import json
import os
import random
import sys
from pathlib import Path

# Parallel tasks read the same input mesh; HDF5's file lock would refuse all but one.
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT_DIR = HERE / "outputs"
DATASET = REPO / "workspace" / "datasets" / "crypt_cylinder_stable.hf5"
LENGTH_SCALE = 44 / 200   # paper µm -> model z (same as jump_rates' Wnt constants)

sys.path.insert(0, str(HERE.parent / "discrete_events"))
import discrete_events as de  # noqa: E402

CONDITIONS = {
    "lum5.0": {"lumen": 5.0, "k_div_pc_um": 40.0},     # healthy
    "lum2.0": {"lumen": 2.0, "k_div_pc_um": 40.0},
    "lum1.0": {"lumen": 1.0, "k_div_pc_um": 40.0},
    "lum0.5": {"lumen": 0.5, "k_div_pc_um": 40.0},     # Sect. 6.1 low butyrate
    "lum0.1": {"lumen": 0.1, "k_div_pc_um": 40.0},
    "high_wnt": {"lumen": 5.0, "k_div_pc_um": 160.0},  # Sect. 6.1 high Wnt
    "infected": {"lumen": 0.5, "k_div_pc_um": 160.0},  # Sect. 6.2 start state
}


def tasks(reps: int) -> list[tuple[str, int]]:
    return [(c, r) for c in CONDITIONS for r in range(reps)]


def build_spec(lumen: float, k_div_pc_um: float) -> dict:
    spec = de.build_gillespie_spec(DATASET, butyrate=True)
    cfg = spec["Gillespie"]["config"]
    cfg["regulation_args"] = {"butyrate": {"lumen": lumen}}
    cfg["michaelis_constants"] = K = copy.deepcopy(cfg["michaelis_constants"])
    for key in ("pc_wnt", "ent_wnt", "gc_wnt"):   # K_div,pc = K_pc,ent = K_pc,gc
        K["pc"][key] = k_div_pc_um * LENGTH_SCALE
    return spec


def run_task(core, condition: str, rep: int, tf: float, archive_frames: int):
    params = CONDITIONS[condition]
    out = OUT_DIR / condition / f"rep{rep}"
    out.mkdir(parents=True, exist_ok=True)
    seed = de.SEED + 1000 * list(CONDITIONS).index(condition) + rep
    np.random.seed(seed)
    random.seed(seed)   # tyssue's EventManager shuffles with the stdlib RNG

    # Record no more frames than are archived: the History is held in memory, so
    # this (not tf) is what bounds a long run's footprint.
    record_every = max(de.GILL_RECORD_EVERY, int(round(tf / de.GILL_SOLVER_DT)) // archive_frames)
    print(f"[{condition}/rep{rep}] {params} tf={tf} seed={seed} "
          f"record_every={record_every}", flush=True)
    history, events, _ = de.run(core, build_spec(**params), tf,
                                capture_behaviors=True, record_every=record_every)
    n = de.save_history(history, out / "history.hf5", archive_frames)
    pd.DataFrame(events).to_csv(out / "events.csv", index=False)
    (out / "run.json").write_text(json.dumps(
        {"condition": condition, "rep": rep, "seed": seed, "tf": tf, **params}, indent=2))
    print(f"[{condition}/rep{rep}] {len(events)} events, {n} frames -> {out}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tf", type=float, default=de.GILL_TF)
    ap.add_argument("--reps", type=int, default=1)
    ap.add_argument("--archive-frames", type=int, default=de.GILL_ARCHIVE_FRAMES)
    which = ap.add_mutually_exclusive_group(required=True)
    which.add_argument("--list", action="store_true", help="print the task table")
    which.add_argument("--task", type=int, help="task index (SLURM_ARRAY_TASK_ID)")
    which.add_argument("--condition", choices=list(CONDITIONS))
    which.add_argument("--all", action="store_true", help="every task, sequentially")
    ap.add_argument("--rep", type=int, default=0, help="replicate, with --condition")
    a = ap.parse_args()

    table = tasks(a.reps)
    if a.list:
        for i, (c, r) in enumerate(table):
            print(i, c, r, CONDITIONS[c])
        return
    todo = (table if a.all else [table[a.task]] if a.task is not None
            else [(a.condition, a.rep)])

    sys.path.insert(0, str(REPO))
    from vivarium_tyssue.core import build_core
    core = build_core()
    for condition, rep in todo:
        run_task(core, condition, rep, a.tf, a.archive_frames)


if __name__ == "__main__":
    main()
