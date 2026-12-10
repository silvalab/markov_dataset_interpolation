#!/usr/bin/env python3
"""Evaluate one parameter vector on one dataset: training and validation cost.

    python3 evaluate.py --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina \\
        --params output/models/0.txt

``--params`` takes either a result file written by ``optimize.py`` (cost on the
first line, comma-separated vector on the second) or a file holding just the
comma-separated vector. Without ``--params`` a random vector inside the
optimizer's bounds is drawn, which is enough to check that the build works.
"""

import argparse
import ctypes

import numpy as np

from model_io import init_dataset, load_topology
from objective_bindings import load_objective
from optimize import parameter_bounds


def read_vector(path):
    with open(path) as f:
        lines = [line.strip() for line in f if line.strip()]
    return np.array([float(x) for x in lines[-1].split(",")])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, help="dataset directory containing protocolsWT.lst")
    ap.add_argument("--model", required=True, help="model name in models/ (e.g. 1991-ina), or a model file path")
    ap.add_argument("--params", help="result file or comma-separated parameter vector file")
    ap.add_argument("--seed", type=int, default=0, help="seed for the random vector (no --params)")
    args = ap.parse_args()

    objective = load_objective()
    topo = load_topology(args.model)
    n = objective.num_model_params(*topo.args())
    if args.params:
        x = read_vector(args.params)
        if len(x) != n:
            raise SystemExit(f"Vector has {len(x)} entries; model {args.model} takes {n}.")
    else:
        lo, hi = parameter_bounds(n)
        x = np.random.default_rng(args.seed).uniform(lo, hi)

    init_dataset(objective, args.dataset)
    c_x = (ctypes.c_double * n)(*x)
    train = objective.cost_custom_model(*topo.args(), c_x, False, False, None)
    val = objective.validation_cost_custom_model(*topo.args(), c_x, False, False, None)
    objective.batch_cleanup()

    print(f"parameters:      {n}")
    print(f"training cost:   {train:.6g}")
    print(f"validation cost: {val:.6g}")


if __name__ == "__main__":
    main()
