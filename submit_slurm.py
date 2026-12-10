#!/usr/bin/env python3
"""Submit a round of independent CMA-ES starts to a SLURM cluster and wait for it.

    python3 submit_slurm.py --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina \\
        --account MY_ACCOUNT --partition MY_PARTITION [--container markov.sif]

Writes one job script per start to ``<output>/job_files/`` and submits it with
``sbatch``; each job runs ``optimize.py --run-id <i>``. At most ``--max-jobs``
jobs are in flight at once (counted with ``squeue``, so a job killed by its time
limit cannot hold a slot forever). The script blocks until the round finishes,
so fitting several datasets is a shell loop calling it once per dataset with a
separate ``--output`` each.

Re-running resubmits only the starts whose ``<output>/models/<i>.txt`` is
missing. Conversely, leftover results in ``<output>/models/`` are treated as
finished work: use a fresh ``--output`` for a new round.

Defaults reproduce the paper's rounds: 500 starts, 10 cores and a 1 h limit
per start, 18 jobs in flight. On the cluster used, a 1e6-evaluation start took
about 10-11 minutes at 10 cores; 10 divides the population of 50 evenly, which
matters for batch_cost's thread scheduling.
"""

import argparse
import os
import shlex
import subprocess
import sys
import time

from tqdm import tqdm

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
JOB_PREFIX = "CMAES-"


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, help="dataset directory containing protocolsWT.lst")
    ap.add_argument("--model", required=True, help="model name in models/ (1991-ina = INa, 111-ito = Ito) or a model file")
    ap.add_argument("--output", default=os.path.join(REPO_ROOT, "output"), help="output root (default: ./output)")
    ap.add_argument("--starts", type=int, default=500, help="number of independent starts (default: 500)")
    ap.add_argument("--max-jobs", type=int, default=18, help="jobs in flight at once (default: 18)")
    ap.add_argument("--account", default=None, help="SLURM account (-A)")
    ap.add_argument("--partition", default=None, help="SLURM partition (-p)")
    ap.add_argument("--cpus", type=int, default=10, help="cores per start (default: 10)")
    ap.add_argument("--mem", default="4G", help="memory per start (default: 4G; a start peaks near 250 MB)")
    ap.add_argument("--time", default="01:00:00", help="wall-clock limit per start (default: 01:00:00)")
    ap.add_argument("--container", default=None,
                    help="Apptainer/Singularity image to run optimize.py in (default: run on the host)")
    ap.add_argument("--scratch", default=None, help="node-local scratch directory passed to optimize.py")
    ap.add_argument("--exclude", default=None, help="comma-separated nodes to exclude")
    return ap.parse_args()


def main():
    args = parse_args()
    dataset_dir = os.path.normpath(os.path.join(REPO_ROOT, args.dataset))
    if not os.path.isfile(os.path.join(dataset_dir, "protocolsWT.lst")):
        sys.exit(f"Dataset directory does not contain protocolsWT.lst: {dataset_dir}")
    output = os.path.abspath(args.output)
    job_dir = os.path.join(output, "job_files")
    models_dir = os.path.join(output, "models")
    for d in (job_dir, models_dir, os.path.join(output, "logs")):
        os.makedirs(d, exist_ok=True)

    if args.container:
        # The repo is bound via the working directory; anything outside it is bound explicitly.
        binds = [p for p in (dataset_dir, output, args.scratch)
                 if p and not os.path.abspath(p).startswith(REPO_ROOT + os.sep)]
        bind_args = " ".join(f"--bind {shlex.quote(p)}:{shlex.quote(p)}" for p in binds)
        runner = f"apptainer exec {bind_args} {shlex.quote(args.container)} python3"
    else:
        runner = "python3"

    def submit_job(i):
        lines = [
            "#!/bin/sh",
            f"#SBATCH -J {JOB_PREFIX}{i}",
            "#SBATCH -N 1",
            "#SBATCH -n 1",
            f"#SBATCH -c {args.cpus}",
            f"#SBATCH --mem={args.mem}",
            f"#SBATCH --time={args.time}",
            f"#SBATCH -o {job_dir}/{JOB_PREFIX}{i}-out",
        ]
        if args.account:
            lines.append(f"#SBATCH -A {args.account}")
        if args.partition:
            lines.append(f"#SBATCH -p {args.partition}")
        if args.exclude:
            lines.append(f"#SBATCH --exclude={args.exclude}")
        cmd = (f"{runner} {shlex.quote(os.path.join(REPO_ROOT, 'optimize.py'))}"
               f" --dataset {shlex.quote(dataset_dir)} --model {shlex.quote(str(args.model))}"
               f" --run-id {i} --output {shlex.quote(output)}")
        if args.scratch:
            cmd += f" --scratch {shlex.quote(args.scratch)}"
        lines += ["export OPENBLAS_NUM_THREADS=1", f"cd {shlex.quote(REPO_ROOT)}", cmd]
        path = os.path.join(job_dir, f"job_{i}")
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")
        subprocess.run(["sbatch", path], check=True, stdout=subprocess.DEVNULL)

    def jobs_in_flight():
        """This user's queued or running CMAES-* jobs. Fails closed: an squeue error counts as a full queue."""
        result = subprocess.run(["squeue", "-h", "-u", os.environ.get("USER", ""), "-o", "%j"],
                                capture_output=True, text=True)
        if result.returncode != 0:
            return 10**6
        return sum(1 for name in result.stdout.split() if name.startswith(JOB_PREFIX))

    def finished_ids():
        return {int(n[:-4]) for n in os.listdir(models_dir) if n.endswith(".txt") and n[:-4].isdigit()}

    done = finished_ids()
    todo = [i for i in range(args.starts) if i not in done]
    print(f"Model {args.model} on {dataset_dir}: {len(done)} starts already finished, {len(todo)} to submit.")

    start_time = time.time()
    for i in tqdm(todo):
        while jobs_in_flight() >= args.max_jobs:
            time.sleep(5)
        submit_job(i)

    print("All jobs submitted. Waiting for completion...")
    missing = []
    while len(finished_ids()) < args.starts:
        if jobs_in_flight() == 0:
            missing = sorted(set(range(args.starts)) - finished_ids())
            if missing:
                print(f"Queue empty but {len(missing)} results missing: {missing}")
                print("Re-run this script with the same arguments to resubmit exactly those starts.")
            break
        time.sleep(30)

    h, rem = divmod(time.time() - start_time, 3600)
    print(f"{args.starts - len(missing)}/{args.starts} starts finished in {int(h)}h {int(rem // 60)}m.")
    sys.exit(1 if missing else 0)


if __name__ == "__main__":
    main()
