import subprocess
import os
import shlex
import time
import argparse
from tqdm import tqdm

home_directory = os.getcwd()

#TEMPORARY: List of "banned hosts" that don't work reliably with scratch.
#banned_hosts = ["amd128-2303.engr.wustl.edu"]
banned_hosts = []

# Parse command line arguments
parser = argparse.ArgumentParser(description='CMAES optimization job submission script')
parser.add_argument('model_number', type=int, help='Model number to optimize')
parser.add_argument('stochastic_objective', type=int, help='Stochastic objective flag (0 or 1)')
parser.add_argument('use_scratch', type=int, help='Use scratch directory flag (0 or 1)')
parser.add_argument('--dataset', default='datasets/EINaDataset',
                    help='Dataset directory (relative to repo root or absolute). '
                         'Must contain protocolsWT.lst. Default: datasets/EINaDataset')
args = parser.parse_args()

model_number = args.model_number
stochastic_objective = args.stochastic_objective
use_scratch = bool(args.use_scratch)
dataset_arg = args.dataset

# Resolve dataset path and fail-fast if it's missing or malformed.
dataset_dir_abs = os.path.normpath(os.path.join(home_directory, dataset_arg))
if not os.path.isfile(os.path.join(dataset_dir_abs, "protocolsWT.lst")):
    raise SystemExit(f"Dataset path does not contain protocolsWT.lst: {dataset_dir_abs}")

# Build apptainer bind list. Datasets outside the repo root must be explicitly
# bound or the container won't see them (the repo root is bound implicitly via cwd).
binds = ["/scratch:/scratch"] if use_scratch else []
if not dataset_dir_abs.startswith(home_directory + os.sep):
    binds.append(f"{dataset_dir_abs}:{dataset_dir_abs}")
bind_args = " ".join(f"--bind {b}" for b in binds)

output_job_files_dir = "output/job_files"
output_models_dir = "output/models"
output_logs_dir = "output/logs"

if not os.path.isdir(output_job_files_dir):
    os.makedirs(output_job_files_dir)

if not os.path.isdir(output_models_dir):
    os.makedirs(output_models_dir)

if not os.path.isdir(output_logs_dir):
    os.makedirs(output_logs_dir)

def submit_job(i):
    job_file = open(f"output/job_files/job_{i}","+w")
    jobfile_data = []
    jobfile_data.append("#!/bin/sh\n")
    jobfile_data.append(f"#SBATCH -J CMAES-{i}\n")
    jobfile_data.append("#SBATCH -A engr-lab-jonsilva\n")
    jobfile_data.append("#SBATCH -n 1\n")
    # 10, not 25 and not 16.  Measured 2026-08-25 on milan, post-optimization,
    # EINa/1991 at popsize 50: a generation takes 207.4 ms at 1 thread, 23.8 at
    # 10, 18.3 at 16 and 11.1 at 25, so parallel efficiency runs
    # 100 / 87 / 71 / 75 percent.  16 is the WORST point on the whole curve
    # because 50 solutions do not divide by 16: schedule(dynamic) needs four
    # waves for 3.125 waves of work and 22% of the slots sit idle.  10 and 25
    # both divide 50 exactly and pay no such penalty.
    #
    # The choice between 10 and 25 is made on ROUND wall clock under the
    # 200-CPU quota, not per-job wall clock.  Measured end to end on real
    # 1e6-feval runs: 11.31 min/run at 10 cores (113 core-min) against
    # 6.25 min/run at 25 (156 core-min), so 10 costs 28% less compute per run.
    # A 500-start round at 18 concurrent jobs (180 CPUs, deliberately under
    # quota) takes ~5.2 h against ~6.5 h for 25 cores at 8 concurrent (200
    # CPUs, the width the 25-core arm was measured at) -- 20% faster on 10%
    # fewer cores.  Note that 8 is the measurement's concurrency, NOT what this
    # driver used to run: the old `> 8` bound admitted 9 jobs in flight (see
    # the comment on that loop), i.e. 9 x 25 = 225 CPUs, over the 200-CPU
    # quota.
    #
    # Below 10 the curve keeps improving but slowly (5 cores would buy a
    # further ~12%) while the job count doubles to 40 and the 24G-per-job
    # memory request below -- a ~100x over-request against a measured MaxRSS of
    # ~220 MB -- would reserve ~1 TB across the partition.  Revisit the core
    # count only together with that request.
    jobfile_data.append("#SBATCH -c 10\n")
    jobfile_data.append("#SBATCH -p general-cpu\n")
    jobfile_data.append(f"#SBATCH -o {home_directory}/output/job_files/CMAES-{i}-out\n")
    jobfile_data.append("#SBATCH -N 1\n")
    jobfile_data.append("#SBATCH --mem=24G\n")
    # Wall clock bound so a wedged run cannot hold cores for the partition
    # maximum of 7 days.  A healthy run measured 9.6 min solo and 11.3 min
    # median under a full round's own load, both on milan.  This template does
    # NOT pin the architecture, so a job can land on int36, which measured
    # ~1.6x slower, and co-tenancy has been seen to add a further ~40%; the
    # slowest plausible healthy run is therefore ~25 min.  One hour is ~2.4x
    # that and ~5x the median -- generous enough that it cannot kill real work,
    # while capping a hung job at 10 core-hours instead of 1680.
    #
    # A job killed by this limit dies WITHOUT writing output/models/<id>.txt,
    # so result files alone can never account for it.  Both loops below
    # therefore ask SLURM what is actually alive (cmaes_jobs_in_flight) rather
    # than inferring it from the file count: the submit gate throttles on live
    # jobs, and the final wait exits reporting the missing starts once the
    # queue has drained.  Note `#SBATCH --requeue` would NOT have closed this
    # -- it covers node failure and preemption, not a wall-clock TIMEOUT.
    #
    # One conflation remains: the poll counts every CMAES-* job owned by this
    # user, so two concurrent rounds are counted together.  That is the same
    # conflation the file-based accounting already had -- concurrent rounds
    # share output/models -- and running two rounds at once was never
    # supported.
    jobfile_data.append("#SBATCH --time=01:00:00\n")
    if banned_hosts:
        jobfile_data.append(f"#SBATCH --exclude={','.join(banned_hosts)}\n")
    jobfile_data.append("export OPENBLAS_NUM_THREADS=1\n")
    jobfile_data.append("cd /home/research/meschoening/markov_stochastic_objective\n")
    #copy data to scratch before optimizing. Need quick access to objective, solver config, training data
    #BELOW LINE STARTS OPTIMIZER THREAD - CURRENTLY SET TO STANDALONE_DROPOUT.py
    jobfile_data.append(f"apptainer exec {bind_args} /home/research/meschoening/containers/markov_spaces_stripped.sif python3 /home/research/meschoening/markov_stochastic_objective/optimize.py {home_directory} {i} {model_number} {stochastic_objective} {use_scratch} {shlex.quote(dataset_arg)}\n")
    job_file.writelines(jobfile_data)
    job_file.close()
    os.system(f"sbatch /home/research/meschoening/markov_stochastic_objective/output/job_files/job_{i} >/dev/null 2>&1")


def cmaes_jobs_in_flight():
    """Count this user's CMAES-* jobs that SLURM still has queued or running.

    This is the only in-flight measure that survives a job dying without
    writing a result file (a --time TIMEOUT, an OOM kill, a node failure).

    Fail CLOSED: a squeue that errors out returns a huge count, never 0.  A
    transient squeue failure read as "queue empty" would make the final wait
    declare a still-running round finished.
    """
    result = subprocess.run(
        ["squeue", "-h", "-u", os.environ.get("USER", "meschoening"), "-o", "%j"],
        capture_output=True, text=True)
    if result.returncode != 0:
        return 10**6
    return sum(1 for name in result.stdout.split() if name.startswith("CMAES-"))


def completed_start_ids():
    """Start ids that have written a result file, as a set of ints.

    Only `<int>.txt` counts.  optimize.py writes output/models/<id>.txt with an
    integer id over range(num_starts), but the directory can also collect
    .DS_Store and macOS `._` sidecars, and a bare int() over those raises.
    """
    ids = set()
    for name in os.listdir(output_models_dir):
        stem, ext = os.path.splitext(name)
        if ext == ".txt" and stem.isdigit():
            ids.add(int(stem))
    return ids


#setup variables
num_starts = 500

starts = range(num_starts)

print("Starting CMAES optimization with settings:")
print(f"Model number: {model_number}")
print(f"Stochastic objective: {bool(stochastic_objective)}")


finished = completed_start_ids()
if finished:
    #determine which starts are left
    starts = [x for x in list(starts) if x not in finished]
    if starts:
        print("Found in-progress results, resuming at:")
        print(starts[0])
    else:
        print(f"All {num_starts} results already present, nothing to submit.")

good_finish = True
missing = []

starts = list(starts)

i=0

start_time = time.time()

with tqdm(total=len(starts)) as progress:
    while i<len(starts):
        # Raised from 8 alongside the drop from 25 cores to 10.  The bound is
        # one less than the intended concurrency: the loop submits once the
        # count is <= the bound, so `> 17` admits 18 jobs in flight, i.e. 180
        # CPUs against the 200-CPU quota.
        #
        # The old `> 8` was NOT under quota, contrary to what a reader might
        # assume: by the same arithmetic it admitted 9 jobs, and 9 x 25 = 225
        # CPUs, over the 200-CPU limit.  So this is the first time the driver
        # actually stays inside it, not a continuation.
        #
        # The count comes from squeue, not from result files: a job killed by
        # the --time limit leaves the queue without writing one, and the old
        # len(active_threads) - len(finished) accounting would have kept
        # charging it a slot forever.
        while cmaes_jobs_in_flight() > 17:
            time.sleep(5)
        to_submit = starts[i]
        #print(f"Submitting {to_submit}")
        submit_job(to_submit)
        #os.system(f"bsub -n 10 apptainer exec /home/research/meschoening/containers/markov_spaces_stripped.sif python3 /home/research/meschoening/modular_markov_trainer/standalone.py {i}")
        #subprocess.run(["xfce4-terminal",f"--title={i}","--execute","apptainer","exec","/home/research/meschoening/containers/markov_spaces_stripped.sif","python3","standalone.py",str(i)])
        i+=1
        progress.update(1)

print("All jobs submitted. Waiting for completion...")
# Bounded by the queue, not just by the file count: a job killed by --time
# never writes its result, so waiting on the count alone would never return.
# Once nothing named CMAES-* is left in the queue, whatever is still missing
# is never going to arrive, so report it and stop.
while len(completed_start_ids()) < num_starts:
    if cmaes_jobs_in_flight() == 0:
        missing = sorted(set(range(num_starts)) - completed_start_ids())
        if not missing:
            break  # last job landed between the two checks
        print(f"Queue empty but {len(missing)} results missing: {missing}")
        print("Re-run this script to resubmit exactly those starts.")
        good_finish = False
        break
    time.sleep(30)

elapsed = time.time() - start_time
hours, remainder = divmod(elapsed, 3600)
minutes, seconds = divmod(remainder, 60)
if good_finish:
    msg = f"All {num_starts} optimizations complete for model {model_number}. Time elapsed: {int(hours)}h {int(minutes)}m {int(seconds)}s"
else:
    # Truncated: the full list is already on stdout, and a 100-id list makes an
    # unreadable telegram message.
    shown = ", ".join(map(str, missing[:20])) + (", ..." if len(missing) > 20 else "")
    msg = (f"PARTIAL: {num_starts - len(missing)}/{num_starts} optimizations complete for model "
           f"{model_number}; {len(missing)} start(s) died without a result: {shown}. "
           f"Re-run the driver to resubmit them. "
           f"Time elapsed: {int(hours)}h {int(minutes)}m {int(seconds)}s")
subprocess.run(["python3", f"{home_directory}/telegram_push.py", msg])
