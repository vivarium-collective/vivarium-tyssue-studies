"""Wnt x butyrate crypt sweep as ONE compose-api document (SIMULATION SETUP).

Builds a single process-bigraph document holding one Gillespie crypt per grid point,
side by side, and packs it with its mesh into an ``.omex`` for compose-api
(https://compose.cam.uchc.edu, ``/ui/simulations/new``).

Grid (full factorial): luminal butyrate c_b,lum in {5, 2, 1, 0.5, 0.1} mM x Wnt
threshold K_div,pc[z] in {40, 160} um -> 10 crypts. Each crypt is exactly the node
``butyrate_dysregulation.build_spec(lumen, k_div_pc_um)`` builds (Wnt + butyrate,
Table 11 rates), with its stores renamed so crypts share nothing but ``global_time``.

Layout, for crypt ``<c>`` (e.g. ``lum0.5_K160``):

    Tyssue <c>        EulerSolver   -> Tissue State <c>, Network Changed <c>, Behaviors <c>
    Gillespie <c>     Gillespie     -> Behaviors <c>, Gillespie Trigger <c>
    emitter <c>       RAMEmitter    <- Tissue State <c>/face_df, global_time

How the crypts run side by side (``--transport``):
  * ``threads`` (default): ``local:`` addresses and a top-level ``parallel_processes: true``,
    so each tick's due processes go to a thread pool. They share the GIL, so this is no
    faster than serial (measured; see README).
  * ``serial``: the same document with ``parallel_processes: false``.
  * ``ray``: the solver and Gillespie get ``ray:<module>.<Class>`` addresses. process-bigraph's
    Ray protocol runs each one on a pooled Ray actor, a separate OS process, and sends a
    tick's due updates together. There is no ``parallel_processes`` key. Emitters stay
    ``local:`` (the runner gathers only top-level local emitters). The pool size per class
    is ``RAY_SHARDS_DEFAULT`` (default ``os.cpu_count()``): set it to the crypt count. Ray
    output is named ``<name>_ray`` so it never overwrites a threads/serial document.
    The Ray shadow process in process-bigraph 1.11.2 does not forward ``initial_state()``,
    so EulerSolver could not fill ``Tissue State <c>`` from the mesh and the first solver
    step fails (``KeyError: 'behaviors'``). A Ray document therefore carries each crypt's
    initial ``Tissue State`` (EulerSolver's own ``initial_state()``, computed here) and
    ``Behaviors: []``.

What the cluster does differently from a local study run, and so what this sets:
  * no Rust kernels on compose-api -> ``backend: python`` (explicit, so a local run matches);
  * the mesh travels in the archive; the runner rewrites the bare file name
    ``crypt_cylinder_stable.hf5`` to its absolute path;
  * addresses in compose-api's registry form (``local:<module>.<Class>``);
  * ``record_history: false`` -- results come from the emitters, not tyssue's History;
  * the solver outputs only the columns Gillespie and the analysis read.

Production runs must be long enough for complete replacement of the initial cells
(divisions + extrusions), about two weeks: ``interval`` ~336 (1 time unit = 1 h).
That needs the ``long-runs`` role (or a SLURM limit above 30 min). See README.

    python compose_sweep.py                                  # full grid -> outputs/compose/sweep.omex
    python compose_sweep.py --grid lum5_K40,lum0.5_K160 --name mini
    python compose_sweep.py --serial --name sweep_serial     # same, without threads
    python compose_sweep.py --transport ray                  # -> outputs/compose/sweep_ray.omex
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import butyrate_dysregulation as bd  # noqa: E402  (also puts discrete_events on sys.path)

de = bd.de
MESH = bd.DATASET                    # workspace/datasets/crypt_cylinder_stable.hf5
OUT_DIR = HERE / "outputs" / "compose"

LUMENS = (5.0, 2.0, 1.0, 0.5, 0.1)  # mM
K_DIV_PC_UM = (40.0, 160.0)         # um

CLASSES = {
    "local:EulerSolver": "vivarium_tyssue.processes.eulersolver.EulerSolver",
    "local:Gillespie": "vivarium_tyssue.processes.gillespie.Gillespie",
}
TRANSPORTS = ("threads", "serial", "ray")
# What the solver writes to Tissue State: Gillespie reads face_df's unique_id,
# cell_type, z and area; the analysis adds x/y. Listing every frame keeps the
# per-step snapshot copy small (an unlisted frame is copied whole).
OUTPUT_COLUMNS = {
    "face_df": ["unique_id", "cell_type", "x", "y", "z", "area"],
    "vert_df": ["x", "y", "z"],
    "edge_df": ["srce", "trgt", "face"],
}
STORES = ("Tissue State", "Network Changed", "Behaviors", "Gillespie Trigger")


def tag(lumen: float, k_um: float) -> str:
    return f"lum{lumen:g}_K{k_um:g}"


def full_grid() -> dict[str, tuple[float, float]]:
    return {tag(lum, k): (lum, k) for k in K_DIV_PC_UM for lum in LUMENS}


def _rewire(wires: dict, suffix: str) -> dict:
    return {port: [f"{path[0]} {suffix}", *path[1:]] if path and path[0] in STORES else list(path)
            for port, path in wires.items()}


def crypt_nodes(c: str, lumen: float, k_um: float, *, backend: str,
                emit_every: int, full_frames: bool, protocol: str = "local") -> dict:
    spec = copy.deepcopy(bd.build_spec(lumen, k_um))
    solver, gillespie = spec["Tyssue"], spec["Gillespie"]

    cfg = solver["config"]
    cfg["eptm"] = MESH.name
    cfg["backend"] = backend
    cfg["record_history"] = False
    cfg["bounds"] = {}
    if not full_frames:
        cfg["output_columns"] = copy.deepcopy(OUTPUT_COLUMNS)

    nodes = {}
    for name, node in (("Tyssue", solver), ("Gillespie", gillespie)):
        node["address"] = f"{protocol}:{CLASSES[node['address']]}"
        node["inputs"] = _rewire(node["inputs"], c)
        node["outputs"] = _rewire(node["outputs"], c)
        nodes[f"{name} {c}"] = node
    nodes[f"Network Changed {c}"] = False
    nodes[f"Behaviors {c}"] = {}
    nodes[f"emitter {c}"] = {
        "_type": "step",
        "address": "local:RAMEmitter",
        "config": {"emit": {"face_df": "node", "global_time": "float"},
                   "subsample": emit_every},
        "inputs": {"face_df": [f"Tissue State {c}", "face_df"],
                   "global_time": ["global_time"]},
    }
    return nodes


def seed_initial_state(state: dict) -> None:
    """Write each solver's ``initial_state()`` into its stores (Ray documents only)."""
    from process_bigraph import allocate_core
    from vivarium_tyssue.processes.eulersolver import EulerSolver

    core, cache = allocate_core(), {}
    for key, node in list(state.items()):
        if not (key.startswith("Tyssue ") and isinstance(node, dict)
                and node.get("address", "").endswith(".EulerSolver")):
            continue
        c = key[len("Tyssue "):]
        cfg = copy.deepcopy(node["config"])
        cfg["eptm"] = str(MESH)
        sig = json.dumps(cfg, sort_keys=True, default=repr)
        if sig not in cache:  # crypts share one solver config: build it once
            cache[sig] = json.loads(json.dumps(EulerSolver(cfg, core=core).initial_state()["datasets"]))
        state[f"Tissue State {c}"] = copy.deepcopy(cache[sig])
        state[f"Behaviors {c}"] = []


def build_document(grid: dict[str, tuple[float, float]], *, transport: str = "threads",
                   backend: str = "python", emit_every_h: float = 1.0,
                   full_frames: bool = False) -> dict:
    if transport not in TRANSPORTS:
        raise ValueError(f"transport {transport!r} not in {TRANSPORTS}")
    emit_every = max(1, int(round(emit_every_h / de.GILL_SOLVER_DT)))
    protocol = "ray" if transport == "ray" else "local"
    state = {}
    for c, (lumen, k_um) in grid.items():
        state.update(crypt_nodes(c, lumen, k_um, backend=backend, emit_every=emit_every,
                                 full_frames=full_frames, protocol=protocol))
    if transport == "ray":
        seed_initial_state(state)
        return {"state": state}
    return {"state": state, "parallel_processes": transport == "threads"}


def write(document: dict, name: str, out_dir: Path = OUT_DIR) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    pbg = out_dir / f"{name}.pbg"
    pbg.write_text(json.dumps(document, indent=1))
    omex = out_dir / f"{name}.omex"
    with zipfile.ZipFile(omex, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("document.pbg", json.dumps(document))
        z.write(MESH, MESH.name)
    return pbg, omex


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--grid", default="full",
                    help="'full' or comma-separated crypt tags, e.g. lum5_K40,lum0.5_K160")
    ap.add_argument("--name", default=None,
                    help="output name (default sweep); --transport ray appends _ray")
    ap.add_argument("--transport", choices=TRANSPORTS, default=None,
                    help="threads (default): parallel_processes; serial; ray: ray: addresses")
    ap.add_argument("--serial", action="store_true", help="alias for --transport serial")
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--backend", default="python", choices=["python", "rust"])
    ap.add_argument("--emit-every-h", type=float, default=1.0,
                    help="simulated hours between emitted face_df rows, per crypt")
    ap.add_argument("--full-frames", action="store_true",
                    help="solver outputs every column (default: only what is read)")
    a = ap.parse_args()

    grid = full_grid()
    if a.grid != "full":
        wanted = [t.strip() for t in a.grid.split(",") if t.strip()]
        unknown = [t for t in wanted if t not in grid]
        if unknown:
            sys.exit(f"unknown crypt tags {unknown}; known: {list(grid)}")
        grid = {t: grid[t] for t in wanted}

    if a.serial and a.transport not in (None, "serial"):
        sys.exit("--serial conflicts with --transport " + a.transport)
    transport = "serial" if a.serial else (a.transport or "threads")
    name = a.name or "sweep"
    if transport == "ray" and not name.endswith("_ray"):
        name += "_ray"  # a Ray document never overwrites a threads/serial one

    doc = build_document(grid, transport=transport, backend=a.backend,
                         emit_every_h=a.emit_every_h, full_frames=a.full_frames)
    pbg, omex = write(doc, name, a.out_dir)
    print(f"{len(grid)} crypts: {', '.join(grid)}")
    print(f"transport={transport} backend={a.backend} emit every {a.emit_every_h:g} h")
    if transport == "ray":
        print(f"set RAY_SHARDS_DEFAULT={len(grid)} (else one actor per CPU per class)")
    print(f"document {pbg}\narchive  {omex}  (upload this; mesh {MESH.name} inside)")
    print("submit interval: ~336 for complete cell replacement (needs long-runs)")


if __name__ == "__main__":
    main()
