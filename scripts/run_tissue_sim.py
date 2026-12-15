"""Run a tyssue composite and record a runs.db the study viz read.

Generic sibling of the engine's scripts/run_lumen_sims.py: builds a catalog
composite, steps it, and writes the per-step mesh (vert/edge/face/cell df) into
workspace/studies/<study>/runs.db under run_id ``<spec_id>__<sim_name>``. The
mesh-based visualizations (TissueSheetGif / TissueSheetSnapshots) read this via
their Path-C ``_runs_db_path`` loader, keyed by the sim name == the viz
``sources:`` entry.

Why a bespoke runner instead of ``vivarium-workbench run study``: the rust
backend keeps the mesh in Rust and does not materialize the DataFrames into the
process-bigraph state tree that the generic run harness records, so its runs.db
history holds only ``global_time`` (empty ``Datasets``) and the mesh viz render
blank. This runner reads ``eptm.vert_df`` etc. directly, so it works regardless
of backend.

Usage:
  python scripts/run_tissue_sim.py <study> <sim_name> <composite_id> <steps> [interval] [max_frames]
e.g.
  python scripts/run_tissue_sim.py anisotropic-tension anisotropic \
      vivarium_tyssue.composites.anisotropic 150 0.1

An optional committed ``workspace/studies/<study>/run_overrides.json`` patches
the composite's Tyssue parameters before building (see ``_apply_run_overrides``)
— the file-based analogue of the engine tests' run-time parameter sets.
"""
from __future__ import annotations

import json
import sqlite3
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def _jsonable(df):
    """vert/edge/face/cell DataFrame -> dict[col -> list] with plain scalars."""
    out = {}
    if df is None:
        return out
    for col in df.columns:
        vals = df[col].tolist()
        out[col] = [
            None if (isinstance(v, float) and np.isnan(v))
            else (v.item() if isinstance(v, np.generic) else v)
            for v in vals
        ]
    return out


def _spec_path(composite_id: str) -> Path:
    """Resolve a catalog composite id to its installed .composite.yaml."""
    import vivarium_tyssue
    leaf = composite_id.split(".")[-1]
    p = Path(vivarium_tyssue.__file__).parent / "composites" / f"{leaf}.composite.yaml"
    if not p.exists():
        raise SystemExit(f"composite spec not found: {p}")
    return p


def _apply_run_overrides(spec: dict, study: str) -> dict:
    """Apply a committed, per-study ``run_overrides.json`` to the composite's
    Tyssue parameters before building — the file-based analogue of the engine
    tests' run-time parameter sets (e.g. run_test_gradient setting migration).

    Shape: ``{"face_df": {"prefered_perimeter": 0.0}, "edge_df": {...}}`` —
    each df's keys replace entries under
    ``state.Tyssue.config.parameters.<df>``. Recorded in runs_meta.params_json
    for provenance. Absent file → no change.
    """
    ov_path = ROOT / "workspace" / "studies" / study / "run_overrides.json"
    if not ov_path.exists():
        return {}
    overrides = json.loads(ov_path.read_text())
    params = (((spec.get("state") or {}).get("Tyssue") or {})
              .get("config", {}).get("parameters"))
    if params is None:
        raise SystemExit(f"run_overrides.json present but spec has no Tyssue.config.parameters: {ov_path}")
    applied = {}
    for df_name, kv in overrides.items():
        if df_name.startswith("_") or not isinstance(kv, dict):
            continue  # skip `_comment` and other annotations
        params.setdefault(df_name, {})
        for key, val in kv.items():
            params[df_name][key] = val
        applied[df_name] = kv
    return applied


def run(study: str, sim_name: str, composite_id: str, steps: int,
        interval: float = 0.1, max_frames: int = 40, seed: int = 0) -> None:
    from discovery_engine.composite_spec import load_spec, build_composite_from_spec
    from vivarium_tyssue.core import build_core

    np.random.seed(seed)
    core = build_core()
    spec = load_spec(_spec_path(composite_id))
    run_overrides = _apply_run_overrides(spec, study)
    comp = build_composite_from_spec(spec, overrides={"interval": interval}, core=core)

    def eptm():
        return comp.state["Tyssue"]["instance"].eptm

    db_path = ROOT / "workspace" / "studies" / study / "runs.db"
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(db_path))
    conn.executescript(
        """
        CREATE TABLE IF NOT EXISTS runs_meta (run_id TEXT PRIMARY KEY, spec_id TEXT NOT NULL,
            label TEXT, params_json TEXT, started_at REAL NOT NULL, completed_at REAL,
            n_steps INTEGER, status TEXT NOT NULL, sim_name TEXT);
        CREATE TABLE IF NOT EXISTS history (simulation_id TEXT NOT NULL, step INTEGER NOT NULL,
            global_time REAL, state TEXT NOT NULL, PRIMARY KEY (simulation_id, step));
        CREATE TABLE IF NOT EXISTS simulations (simulation_id TEXT PRIMARY KEY, name TEXT,
            started_at TEXT NOT NULL, completed_at TEXT, elapsed_seconds REAL,
            composite_config TEXT, metadata TEXT);
        """
    )
    spec_id = spec.get("name", study)
    run_id = f"{spec_id}__{sim_name}"
    conn.execute("DELETE FROM history WHERE simulation_id=?", (run_id,))
    conn.execute("DELETE FROM runs_meta WHERE run_id=?", (run_id,))
    conn.execute("DELETE FROM simulations WHERE simulation_id=?", (run_id,))
    t0 = time.time()
    conn.execute(
        "INSERT INTO runs_meta (run_id, spec_id, label, params_json, started_at, n_steps, status, sim_name)"
        " VALUES (?,?,?,?,?,?,?,?)",
        (run_id, spec_id, sim_name,
         json.dumps({"interval": interval, "steps": steps, "run_overrides": run_overrides}),
         t0, steps, "running", sim_name),
    )
    conn.execute(
        "INSERT INTO simulations (simulation_id, name, started_at, composite_config) VALUES (?,?,?,?)",
        (run_id, sim_name, str(t0), json.dumps({"composite": spec_id, "interval": interval})),
    )

    snapshot_every = max(1, steps // max_frames)
    for step in range(steps + 1):
        if step > 0:
            comp.run(1)
        e = eptm()
        gt = float(comp.state.get("global_time", step * interval))
        state = {"global_time": gt}
        if step % snapshot_every == 0 or step == steps:
            datasets = {
                "vert_df": _jsonable(e.vert_df),
                "edge_df": _jsonable(e.edge_df),
                "face_df": _jsonable(e.face_df),
            }
            if getattr(e, "cell_df", None) is not None and len(e.cell_df) > 0:
                datasets["cell_df"] = _jsonable(e.cell_df)
            state["Datasets"] = datasets
        conn.execute(
            "INSERT OR REPLACE INTO history (simulation_id, step, global_time, state) VALUES (?,?,?,?)",
            (run_id, step, gt, json.dumps(state)),
        )

    conn.execute("UPDATE runs_meta SET status='complete', completed_at=? WHERE run_id=?",
                 (time.time(), run_id))
    conn.commit()
    nverts = len(eptm().vert_df)
    print(f"{study}/{sim_name}: {steps} steps (interval {interval}) -> {db_path} "
          f"[{nverts} verts final]")


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) < 4:
        raise SystemExit(__doc__)
    study, sim_name, composite_id, steps = a[0], a[1], a[2], int(a[3])
    interval = float(a[4]) if len(a) > 4 else 0.1
    max_frames = int(a[5]) if len(a) > 5 else 40
    run(study, sim_name, composite_id, steps, interval, max_frames)
