#!/usr/bin/env python3
"""Fit one Markov model to one dataset from one random start with CMA-ES.

    python3 optimize.py --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina --run-id 0

Each run draws a scrambled-Sobol starting point inside the parameter bounds,
then runs CMA-ES (population 50, step size 1) until 1e6 function evaluations;
every other termination criterion is disabled. Candidates are scored in
parallel by the C++ objective's ``batch_cost`` on the dataset's training
points. Every 10,000 evaluations the current best is also scored on the
held-out validation points and a line is appended to ``<output>/logs/<id>.txt``:

    evaluations:train_cost,train_plus_val_cost,generalization_loss,progress,ratio

The final result goes to ``<output>/models/<id>.txt``: best training cost on the
first line, best parameter vector (comma-separated) on the second. A paper-scale
fit is many independent starts per dataset; see ``submit_slurm.py``.
"""

import argparse
import ctypes
import math
import multiprocessing
import os
import shutil
import sys
import warnings

import cma
import numpy as np
from scipy.stats import qmc

from model_io import DEFAULT_SOLVER, REPO_ROOT, init_dataset, load_topology, resolve_dataset
from objective_bindings import load_objective

warnings.filterwarnings("ignore", category=UserWarning)

# Bounds: every rate parameter is searched in [RATE_MIN, RATE_MAX]; the last
# two parameters are voltages in mV, searched in [V_MIN, V_MAX].
RATE_MIN, RATE_MAX = -10, 10
V_MIN, V_MAX = -80, 60

LOG_EVERY = 10000  # evaluations between validation log lines


def parameter_bounds(num_params):
    """Lower and upper bound arrays for a model with num_params parameters."""
    lower = np.full(num_params, float(RATE_MIN))
    upper = np.full(num_params, float(RATE_MAX))
    lower[-2:] = V_MIN
    upper[-2:] = V_MAX
    return lower, upper


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True,
                    help="dataset directory containing protocolsWT.lst (relative to the repo or absolute)")
    ap.add_argument("--model", required=True, help="model name in models/ (1991-ina = INa, 111-ito = Ito) or a model file")
    ap.add_argument("--run-id", type=int, required=True, help="integer id of this start; names the output files")
    ap.add_argument("--output", default=os.path.join(REPO_ROOT, "output"),
                    help="output root; logs/ and models/ are created under it (default: ./output)")
    ap.add_argument("--threads", type=int, default=None,
                    help="threads for batch evaluation (default: $SLURM_CPUS_PER_TASK, else all cores)")
    ap.add_argument("--seed", type=int, default=None,
                    help="seed for the Sobol starting point and CMA-ES (default: unseeded, as in the paper runs)")
    ap.add_argument("--maxfevals", type=float, default=1e6, help="evaluation budget (default: 1e6)")
    ap.add_argument("--popsize", type=int, default=50, help="CMA-ES population size (default: 50)")
    ap.add_argument("--scratch", default=None,
                    help="optional fast local directory; the dataset is copied to <scratch>/markovtrainer<id> "
                         "for the run and removed afterwards")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    run_id = args.run_id
    dataset_dir = resolve_dataset(args.dataset)
    threads = args.threads or int(os.environ.get("SLURM_CPUS_PER_TASK", multiprocessing.cpu_count()))

    logs_dir = os.path.join(args.output, "logs")
    models_dir = os.path.join(args.output, "models")
    os.makedirs(logs_dir, exist_ok=True)
    os.makedirs(models_dir, exist_ok=True)

    scratch_dir = None
    solver = DEFAULT_SOLVER
    if args.scratch:
        scratch_dir = os.path.join(args.scratch, f"markovtrainer{run_id}")
        try:
            if os.path.exists(scratch_dir):
                shutil.rmtree(scratch_dir)
            os.makedirs(scratch_dir)
            shutil.copy2(DEFAULT_SOLVER, os.path.join(scratch_dir, "solver.txt"))
            dataset_dir = shutil.copytree(dataset_dir, os.path.join(scratch_dir, os.path.basename(dataset_dir)))
            solver = os.path.join(scratch_dir, "solver.txt")
        except OSError as error:
            sys.exit(f"[CMAES-{run_id}] could not populate scratch directory {scratch_dir}: {error}")

    objective = load_objective()
    topo = load_topology(args.model)
    num_params = int(objective.num_model_params(*topo.args()))
    init_dataset(objective, dataset_dir, solver)

    lower, upper = parameter_bounds(num_params)

    def cost_train(x):
        c_x = (ctypes.c_double * num_params)(*x)
        return float(objective.cost_custom_model(*topo.args(), c_x, False, False, None))

    def cost_val(x):
        c_x = (ctypes.c_double * num_params)(*x)
        return float(objective.validation_cost_custom_model(*topo.args(), c_x, False, False, None))

    def batch_eval(solutions):
        flat = np.ascontiguousarray(np.asarray(solutions, dtype=np.float64).ravel())
        results = np.zeros(len(solutions), dtype=np.float64)
        objective.batch_cost(
            *topo.args(),
            flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.c_int(len(solutions)), ctypes.c_int(num_params),
            results.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.c_int(threads))
        return results.tolist()

    def log_progress(x, f, evals, vals, train_costs):
        """Score the current best on train + held-out points and append a log line."""
        validation = cost_train(x) + cost_val(x)
        vals.append(validation)
        generalization_loss = validation / min(vals) - 1
        progress = 1000 * (sum(train_costs[-1000:]) / (1000 * min(train_costs)) - 1)
        if progress == 0:
            progress = 10e-6
        ratio = generalization_loss / progress
        with open(os.path.join(logs_dir, f"{run_id}.txt"), "a") as log:
            log.write(f"{evals}:{f},{validation},{generalization_loss},{progress},{ratio}\n")

    options = cma.CMAOptions()
    options.set("popsize", args.popsize)
    options.set("bounds", [lower, upper])
    options.set("maxfevals", args.maxfevals)
    # Run the full evaluation budget: disable every other stopping rule.
    for opt in ["mindx", "minstd", "tolfun", "tolfunhist", "tolfunrel", "tolx"]:
        options.set(opt, 0)
    for opt in ["tolconditioncov", "tolfacupx", "tolflatfitness", "tolstagnation", "tolupsigma", "maxiter"]:
        options.set(opt, math.inf)
    options.set("tolxstagnation", False)
    if args.seed is not None:
        options.set("seed", args.seed)

    sobol = qmc.Sobol(num_params, scramble=True, seed=args.seed)
    start = qmc.scale(sobol.random(), lower, upper)
    es = cma.CMAEvolutionStrategy(start, 1, options=options)

    train_costs, vals = [], []
    while not es.stop():
        solutions = es.ask()
        es.tell(solutions, batch_eval(solutions))
        x, f, _ = es.best.get()
        evals = es.result.evaluations
        train_costs.append(f)
        if evals % LOG_EVERY == 0:
            log_progress(x, f, evals, vals, train_costs)
        es.disp()

    x, f, _ = es.best.get()
    log_progress(x, f, es.result.evaluations, vals, train_costs)
    print(es.result)

    with open(os.path.join(models_dir, f"{run_id}.txt"), "w") as out:
        out.write(str(es.result[1]) + "\n")
        out.write(",".join(map(str, es.result[0])))

    objective.batch_cleanup()
    if scratch_dir:
        shutil.rmtree(scratch_dir)


if __name__ == "__main__":
    main()
