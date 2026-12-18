"""Read a compose-api results file of the Wnt x butyrate sweep (``compose_sweep.py``).

    python compose_results.py path/to/results_*.pber            # summary per crypt
    python compose_results.py path/to/results_*.pber --csv out.csv

``load(path)`` returns one long DataFrame: a row per (crypt, emitted time) with the
cell-type proportions (the transient ``dividing``/``extruding`` labels are excluded
from the denominator and counted separately), the face count, and two measures of
how much of the t=0 crypt is left:

* ``initial_intact``: the fraction of t=0 cells (by ``unique_id``) still present and
  never seen ``dividing``. A division keeps the mother's ``unique_id`` (only the
  daughter gets a fresh one, and Gillespie's division path records no
  ``mother_uid``), so a cell that has divided counts as replaced through the
  ``dividing`` label it carries while it grows to the division area. That takes
  hours, and rows are emitted about hourly, so every division is seen. This is the
  replacement measure: a production run is long enough when it reaches 0 in every
  crypt (complete replacement, about two weeks of model time).
* ``initial_present``: the fraction of t=0 ``unique_id`` values still present at all
  (falls only through extrusion).
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd

CELL_TYPES = ("sc", "pc", "ent", "gc")
TRANSIENT = ("dividing", "extruding")
_TAG = re.compile(r"lum(?P<lumen>[\d.]+)_K(?P<k>[\d.]+)")


def _crypt(key: str) -> str:
    """'emitter lum0.5_K160' (or "('emitter lum0.5_K160',)") -> 'lum0.5_K160'."""
    m = _TAG.search(key)
    return m.group(0) if m else key


def load(path: str | Path) -> pd.DataFrame:
    results = json.loads(Path(path).read_text())
    records = []
    for key, rows in results.items():
        crypt = _crypt(key)
        m = _TAG.fullmatch(crypt)
        initial = None
        divided = set()
        for row in rows:
            face = row["face_df"]
            types = pd.Series(face["cell_type"])
            uids = set(face["unique_id"])
            if initial is None:
                initial = uids
            divided |= set(pd.Series(face["unique_id"])[types.eq("dividing").to_numpy()])
            counts = types.value_counts()
            settled = sum(int(counts.get(t, 0)) for t in CELL_TYPES)
            rec = {
                "crypt": crypt,
                "lumen": float(m["lumen"]) if m else None,
                "k_div_pc_um": float(m["k"]) if m else None,
                "time": float(row["global_time"]),
                "n_faces": len(types),
                "initial_intact": len((initial & uids) - divided) / len(initial),
                "initial_present": len(initial & uids) / len(initial),
            }
            for t in CELL_TYPES:
                rec[f"frac_{t}"] = counts.get(t, 0) / settled if settled else float("nan")
            for t in TRANSIENT:
                rec[f"n_{t}"] = int(counts.get(t, 0))
            records.append(rec)
    return pd.DataFrame.from_records(records).sort_values(["crypt", "time"], ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("results")
    ap.add_argument("--csv")
    a = ap.parse_args()
    df = load(a.results)
    last = df.groupby("crypt").tail(1).set_index("crypt")
    cols = ["time", "n_faces", "initial_intact", "initial_present", *(f"frac_{t}" for t in CELL_TYPES)]
    with pd.option_context("display.width", 160, "display.max_columns", 20, "display.precision", 3):
        print(f"{df['crypt'].nunique()} crypts, {len(df)} rows; last row per crypt:")
        print(last[cols])
    if a.csv:
        df.to_csv(a.csv, index=False)
        print(f"-> {a.csv}")


if __name__ == "__main__":
    main()
