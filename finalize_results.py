#!/usr/bin/env python3
"""Score every finished start of a round on its dataset's training and held-out points.

    python3 finalize_results.py output --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina

Reads every ``<results_dir>/models/<id>.txt`` written by ``optimize.py`` and
writes ``<results_dir>/<name>.csv`` (``--csv`` overrides the path), a 3-row
comma-separated array with one column per start:

    row 0: start id
    row 1: training cost (SSE over the training points)
    row 2: training + validation cost (SSE over training and held-out points)

Row 2 is the combined cost, not validation alone; subtract row 1 to get the
held-out cost.
"""

import argparse
import ctypes
import os

import numpy as np
from tqdm import tqdm

from model_io import init_dataset, load_topology
from objective_bindings import load_objective


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results_dir", help="directory holding models/<id>.txt (e.g. output)")
    ap.add_argument("--dataset", required=True, help="the dataset the round was fitted to")
    ap.add_argument("--model", required=True, help="model name in models/ (e.g. 1991-ina), or a model file path")
    ap.add_argument("--csv", default=None, help="output path (default: <results_dir>/<results_dir name>.csv)")
    args = ap.parse_args()

    base = os.path.normpath(args.results_dir)
    models_dir = os.path.join(base, "models")
    out_path = args.csv or os.path.join(base, f"{os.path.basename(os.path.abspath(base))}.csv")
    if os.path.exists(out_path):
        raise SystemExit(f"{out_path} already exists; remove it or pass --csv.")

    objective = load_objective()
    topo = load_topology(args.model)
    n = objective.num_model_params(*topo.args())
    init_dataset(objective, args.dataset)

    ids, trains, combined = [], [], []
    names = [f for f in os.listdir(models_dir) if f.endswith(".txt") and f[:-4].isdigit()]
    for name in tqdm(sorted(names, key=lambda f: int(f[:-4]))):
        with open(os.path.join(models_dir, name)) as f:
            lines = f.read().splitlines()
        x = [float(v) for v in lines[1].split(",")]
        c_x = (ctypes.c_double * n)(*x)
        train = objective.cost_custom_model(*topo.args(), c_x, False, False, None)
        val = objective.validation_cost_custom_model(*topo.args(), c_x, False, False, None)
        ids.append(int(name[:-4]))
        trains.append(train)
        combined.append(train + val)
    objective.batch_cleanup()

    np.savetxt(out_path, np.vstack([ids, trains, combined]), delimiter=",")
    print(f"wrote {out_path} ({len(ids)} starts)")


if __name__ == "__main__":
    main()
