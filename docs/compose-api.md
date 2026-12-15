# Running these studies on compose-api

[compose-api](https://compose.cam.uchc.edu) runs process-bigraph simulations on the UCHC cluster. The workbench in
this repository sends a run there when it is started with a backend. Nothing about the studies changes; only
where a run executes.

Statements marked "checked" were run on 2026-12-15 from a fresh clone of this branch, with workbench 0.6.24 (this
repository tracks the workbench's `main` and has no lockfile, so a later install may differ), signed in to
compose-api as a student-role account. What was not checked is listed in the last section.

## Where vivarium-tyssue is on the site

- **Catalog** (`/ui/catalog`): the entry `vivarium-tyssue`, level `tested`. This is where it is listed.
- **Environments** (`/ui/environments`) lists where composites run. There is no environment called
  `vivarium-tyssue`: compose-api composes one for an entry on demand, a mash-up with a hash name. The one for
  vivarium-tyssue alone is `mash-66ce760a00`, listed among the other mash-ups, so it cannot be found there by name.
- The website can run an uploaded document (`/ui/simulations/new`), but these studies are launched from the
  workbench, which builds the document on your machine and sends it.

## Set up

```bash
git clone https://github.com/vivarium-collective/vivarium-tyssue-studies
cd vivarium-tyssue-studies
uv run --extra sim vivarium-workbench serve --workspace . --backend-base-url https://compose.cam.uchc.edu
```

- `--extra sim` is required. It installs `tyssue` (the vivarium-collective fork). The workbench builds the
  composite's document on your machine before sending it, so without the extra a run is refused with
  `could not export composite 'vivarium_tyssue.composites.monolayer_liftoff' as a document: No module named 'tyssue'`
  (checked).
- `uv run` also installs the workbench's sign-in support (`compose-api-signin`).
- The server prints its address (`http://127.0.0.1:<port>`); add `--port <n>` to choose it.
- At startup it warns that `viva-emitters` 0.3.0 is below the workbench's 0.4.2 floor. The pin is in
  `pyproject.toml`. The warning did not stop any run below. Raising the pin to 0.4.8 removed the warning and
  changed nothing else that was compared (the emitted rows and the observables of a local run; checked).
- Without `--backend-base-url`, runs stay on your machine.

## Sign in

compose-api accepts runs from anyone, but a run you submit without signing in is **public**, and a signed-in run
is **private** to you (unless you make it public). Sign in before you run.

- On the workbench's **Branch** page, open **Advanced — compose-api**: its row has a **Sign in** chip, shown only
  when the server was started with `--backend-base-url`. It opens your browser, or shows a code to enter on any
  device. (From the workbench source, `templates/index.html.j2` and `static/compose-signin.js`; not clicked, see
  the last section.)
- Composite cards also show **Sign in** beside their **Runs: Cloud** badge, but this workspace lists no composite
  cards (`GET /api/composites` returns an empty list), so the Branch page is the place.
- The login is stored in the operating system's credential store and is shared with the `compose-api` command
  line client (`compose-api auth login`).
- The workbench reports whether it sees a login at `GET /api/auth/compose-api/status` on its address
  (`"signed_in": true`; checked).

## Run a study

With the server running, in a second terminal in the same clone:

```bash
uv run --extra sim vivarium-workbench run study lumen-liftoff --server http://127.0.0.1:<port> --workspace .
```

It prints a run id such as `compose-14382`. The run is on compose-api from then on. `run study` posts to the
workbench's `/api/study-run-baseline`; the study page's **Run current spec** button posts to the same route (from
the workbench source; not clicked). `--steps N` becomes compose-api's `interval_time`, in time units; without it a
remote run covered 1.0 and a local run of the same study 5.0.

To follow the run and fetch its results, install the compose-api command line client on its own:

```bash
uv tool install 'compose-api-client[cli]'
compose-api status 14382
compose-api results 14382 --extract results-14382
```

- The client takes the number (`14382`), not `compose-14382`.
- Install it as a tool (checked: this installs 0.7.126 and it runs). The copy that `uv run` puts in this
  repository's `.venv` crashes at startup (`TypeError: Option() got an unexpected keyword argument 'click_type'`)
  because a newer typer resolves than that client allows.
- Use `--extract` (or `--out`): without either, `results` writes its zip into the current directory.

Running a study writes into the clone: a `remote-pending-compose-<n>` record (listed by
`vivarium-workbench runs lumen-liftoff` as `running`, steps 0), and tracked files are rewritten
(`workspace/reports/index.html` after the remote run; also `study.yaml` and `investigation.yaml` after a local one).
Whether and when the remote record lands in the dashboard was not followed.

## What runs where

A compose-api run uses the environment compose-api builds from its registry, **not your checkout**. For
vivarium-tyssue that means the engine commit recorded in the environment's default version, currently
`mash-66ce760a00@3`, made from engine tag 0.1.1 (`a81bc9e`). A registry pin that moves never rebuilds an existing
version; an administrator makes a new one. A run's events name the simulator it ran in: simulations 14382 and 14383 ran in
simulator 336, which is `mash-66ce760a00@3`.

So:

- Editing `vivarium_tyssue` in a local clone changes your local runs only. Run those locally (no
  `--backend-base-url`) while you work.
- To put an engine change on compose-api, it goes into the registry: a pull request to
  [biosimulations/compose-api](https://github.com/biosimulations/compose-api) that moves the pin in
  `compose_api/registry/manifest.yaml`, then a release, then an administrator makes a new version of the
  environment and makes it the default. [compose-api#630](https://github.com/biosimulations/compose-api/pull/630)
  is an example (engine tag 0.1.1).
- Each study's `simulator.ref` is `0.1.0` while `pyproject.toml` pins tag 0.1.1; the engine's `[project].version`
  at that tag is 0.1.0. How the workbench uses `ref` was not checked.

## Checked runs (2026-12-15)

A signed-in run is private: an anonymous request for run 14382 gets a 404.

| Run | compose-api | Result |
|---|---|---|
| `lumen-liftoff` baseline, `run study`, default steps | simulation 14382, then again 14383 from this commit; both `mash-66ce760a00@3` (simulator 336) | both completed, no error; 14383: SLURM job 5032155, the model task took 7 s (12:45:25 to 12:45:33 UTC); 51 emitted rows, `global_time` 0.0 to 1.0 |
| the same document run locally (Python 3.14, bigraph-schema 1.9.1) against run 14383 on the cluster (Python 3.12, bigraph-schema 1.8.4); also against 14382 | | final positions of all 820 vertices identical: largest difference 0 in x, y and z |
| `epithelium_2d` through the composite-card route (`/api/composite-test-run`), 20 steps | not submitted | refused by the workbench: `the study declares nothing to record (no observables) and its composite has 0 emitters, not one, so a compose-api run would have no single history to land` |

## Open issues found while checking

Neither is caused by compose-api, and neither is fixed here.

- **The six `lumen-liftoff` measurements are empty.** `apical_mean_z`, `apical_min_z`, `apical_amplitude`,
  `boundary_cell_z`, `interior_cell_z` and `dome_height` come back empty in the remote run and null in a local run
  of the same study in a fresh clone, where the study's behavior tests stay PENDING. Only
  `scripts/run_lumen_sims.py` computes them: it builds the composite in-process, reads the live solver object, and
  writes the study's `runs.db`. So it cannot run on compose-api, and the workbench's `run study` records only what
  the composite's emitter receives, which nothing writes for these names. The script also takes a composite spec
  YAML path, and no such file exists in this repository since the split: given the composite id it fails with
  `FileNotFoundError`. How the measurements should be computed now is undecided.
- **The shipped composites are not listed in this workspace** (they live in the installed engine package), so they
  have no card to run from. Run through the card route without declared observables, `epithelium_2d` is refused
  (table above). Setting emit paths was not tried.

## Limits

- **Run length.** A run may ask for up to 1,000 time units (`interval_time`, in the document's own units); longer
  needs the `long-runs` role on your account. Every job also has a SLURM time limit (30 minutes for a run within
  1,000), and a job past it ends with status `timeout`.
- **Active runs.** At most 20 of your runs are active at once; the rest wait in the queue.
- **Meshes.** An HDF5 mesh is checked when it is submitted, and one that holds pickled object columns is refused,
  because pandas would unpickle it. All seven meshes in `workspace/datasets/` pass compose-api's own check (re-run
  on 2026-12-15). A mesh you save with object columns will be refused; save it without them.
- **Who can run it.** vivarium-tyssue is a public entry: no repository role is needed. Signing in is optional, but
  an unsigned run is public.

## Not checked

- How the **Sign in** chip on the Branch page renders and completes: the machine used was already signed in.
- The study page's **Run current spec** button (only the command-line route was run).
- That the account used holds no administrator role beyond the student role it was given.
- Whether a remote run's record lands in the dashboard, and when.
