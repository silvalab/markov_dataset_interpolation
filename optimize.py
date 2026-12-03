import cma
import multiprocessing
import subprocess
from scipy.stats import qmc
import numpy as np
import ctypes
import sys
import os
import shutil
import warnings
import math
import socket
from objective_bindings import load_objective

warnings.filterwarnings("ignore",category=UserWarning)

#Command line arguments
home_directory = str(sys.argv[1])
id = int(sys.argv[2])
model_number = int(sys.argv[3])
stochastic_objective = int(sys.argv[4])
noise_enabled = bool(stochastic_objective)
use_scratch = bool(sys.argv[5]) if len(sys.argv) > 5 else False
scratch_location = f"/scratch/meschoening.markovtrainer{id}" if use_scratch else None

#Dataset directory: 6th positional arg, defaults to datasets/EINaDataset.
#os.path.join handles absolute paths correctly (absolute wins over home_directory).
#normpath strips trailing slashes so basename returns the folder name.
dataset_arg = sys.argv[6] if len(sys.argv) > 6 else "datasets/EINaDataset"
dataset_dir_abs = os.path.normpath(os.path.join(home_directory, dataset_arg))
dataset_basename = os.path.basename(dataset_dir_abs)
if not os.path.isfile(os.path.join(dataset_dir_abs, "protocolsWT.lst")):
    raise SystemExit(f"[CMAES-{id}] Dataset path does not contain protocolsWT.lst: {dataset_dir_abs}")


#This part omitted for RIS version
#copy working data into scratch
if use_scratch:
    if os.path.exists(f"/scratch/meschoening.markovtrainer{id}"):
        shutil.rmtree(f"/scratch/meschoening.markovtrainer{id}")

    try:
        os.makedirs(f"/scratch/meschoening.markovtrainer{id}")
    except OSError as error:
        current_host = socket.gethostname()
        msg = f"[CMAES-{id}] Scratch directory error on {current_host}: {error}"
        print(msg)
        subprocess.run(["python3", f"{home_directory}/telegram_push.py", msg])
        exit()

    #Populate scratch workspace with necessary files
    try:
        shutil.copy2(f"{home_directory}/cpp/bin/libhERGPSO.so",
                     f"/scratch/meschoening.markovtrainer{id}/libhERGPSO.so")
        shutil.copy2(f"{home_directory}/cpp/solver.txt",
                     f"/scratch/meschoening.markovtrainer{id}/solver.txt")
        shutil.copytree(dataset_dir_abs,
                        f"/scratch/meschoening.markovtrainer{id}/{dataset_basename}")
    except (OSError, shutil.Error) as error:
        current_host = socket.gethostname()
        msg = f"[CMAES-{id}] Scratch population error on {current_host}: {error}"
        print(msg)
        subprocess.run(["python3", f"{home_directory}/telegram_push.py", msg])
        exit()

rmin = -10
rmax = 10
vmin = -80
vmax = 60

objective = load_objective(os.path.join(home_directory, "cpp/bin/libhERGPSO.so"))

num_threads = 1

#Read data from model file
model_file = open(os.path.join(home_directory,"models",f"{model_number}.txt"),"r")
model_file_data = model_file.readlines()
model_file.close()

#Configure objective variables
model_id = ctypes.c_int(int(model_file_data[0].strip('\n')))
num_states = ctypes.c_int(int(model_file_data[1].strip('\n')))
num_edges = ctypes.c_int(int(model_file_data[2].strip('\n')))
temp_edges = []
for i in model_file_data[3].strip('\n').split(','):
    temp_edges.append(int(i))
edges = (ctypes.c_int*len(temp_edges))(*temp_edges)
model_root = ctypes.c_int(int(model_file_data[4].strip('\n')))

num_params = int(objective.num_model_params(id,num_states,num_edges,edges,model_root))

# Initialize batch evaluation cache
if use_scratch:
    protocols_path = os.path.join(scratch_location, dataset_basename, "protocolsWT.lst").encode()
    solver_path = os.path.join(scratch_location, "solver.txt").encode()
else:
    protocols_path = os.path.join(dataset_dir_abs, "protocolsWT.lst").encode()
    solver_path = os.path.join(home_directory, "cpp/solver.txt").encode()
objective.batch_init(ctypes.c_char_p(protocols_path), ctypes.c_char_p(solver_path))

lower_bounds = np.zeros(num_params)
upper_bounds = np.zeros(num_params)

lower_bounds[:num_params-2]=rmin
upper_bounds[:num_params-2]=rmax
lower_bounds[-2:]=vmin
upper_bounds[-2:]=vmax

def cost_single_dropout(params):
    c_params = (ctypes.c_double*len(params))(*params)
    c_scratch_location = ctypes.c_char_p(scratch_location.encode()) if scratch_location else None
    cost = objective.dropout_cost_custom_model(id,num_states,num_edges,edges,model_root,c_params,ctypes.c_bool(False),ctypes.c_bool(use_scratch),c_scratch_location)
    return float(cost)

def cost_single(params):
    c_params = (ctypes.c_double*len(params))(*params)
    c_scratch_location = ctypes.c_char_p(scratch_location.encode()) if scratch_location else None
    cost = objective.cost_custom_model(id,num_states,num_edges,edges,model_root,c_params,ctypes.c_bool(False),ctypes.c_bool(use_scratch),c_scratch_location)
    return float(cost)

def cost_validation(params):
    c_params = (ctypes.c_double*len(params))(*params)
    c_scratch_location = ctypes.c_char_p(scratch_location.encode()) if scratch_location else None
    cost = objective.validation_cost_custom_model(id,num_states,num_edges,edges,model_root,c_params,ctypes.c_bool(False),ctypes.c_bool(use_scratch),c_scratch_location)
    return float(cost)

def batch_eval(solutions):
    n = len(solutions)
    flat_params = np.ascontiguousarray(np.array(solutions, dtype=np.float64).flatten())
    c_params = flat_params.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    results = np.zeros(n, dtype=np.float64)
    c_results = results.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    objective.batch_cost(
        model_id, num_states, num_edges, edges, model_root,
        c_params, ctypes.c_int(n), ctypes.c_int(num_params),
        c_results, ctypes.c_int(int(os.environ.get('SLURM_CPUS_PER_TASK', multiprocessing.cpu_count())))
    )
    return results.tolist()

#Save validation / gen loss at current iteration
def log_progress(x,f,iters,vs,gls,tx):
    raw_cost = cost_single(x)
    validation = cost_validation(x)
    validation+=raw_cost
    vs.append(validation) #current validation to all array of all vals
    generalization_loss = (validation/min(vs))-1
    progress = 1000*((sum(tx[-1000:])/(1000*min(tx)))-1)
    if progress==0: progress=10e-6
    ratio = generalization_loss/progress
    gls.append(ratio) #overfitting ratio
    
    logfile = open(f"{home_directory}/output/logs/{id}.txt","+a")
    logfile.write(f"{iters}:{f},{validation},{generalization_loss},{progress},{ratio}\n")
    logfile.close()
    return vs,gls

options = cma.CMAOptions()
options.set('popsize',50)
options.set('bounds',[lower_bounds,upper_bounds])
options.set('maxfevals',1000000)

#disable early termination for other reasons
zero_term_options = ["mindx","minstd","tolfun","tolfunhist","tolfunrel","tolx"]
for opt in zero_term_options:
    options.set(opt,0)
inf_term_options = ["tolconditioncov","tolfacupx","tolflatfitness","tolstagnation","tolupsigma","maxiter"]
for opt in inf_term_options:
    options.set(opt,math.inf)
options.set('tolxstagnation',False)


sobol_sampler = qmc.Sobol(num_params,scramble=True)
sobol_pt = sobol_sampler.random()
starting_pos = qmc.scale(sobol_pt,lower_bounds,upper_bounds)

cmaes = cma.CMAEvolutionStrategy(starting_pos,1,options=options)

#CMA-ES loop
if __name__=="__main__":
    train_costs = []
    vs,gls = [],[] #val costs, generalization loss

    while not cmaes.stop():
        solutions = cmaes.ask()
        costs = batch_eval(solutions)
        cmaes.tell(solutions, costs)
        x,f,_ = cmaes.best.get()
        iters = cmaes.result.evaluations
        train_costs.append(f)

        if iters%10000==0:
            vs,gls = log_progress(x,f,iters,vs,gls,train_costs) #calculate validation and write to logfile

        cmaes.disp() #Print progress to console

    x,f,_ = cmaes.best.get()
    discard = log_progress(x,f,cmaes.result.evaluations,vs,gls,train_costs)
    print(cmaes.result)

    output_file = open(os.path.join(home_directory,"output","models",f"{id}.txt"),"w+")
    output_file.write(str(cmaes.result[1]) + "\n")
    output_file.write(",".join(map(str,cmaes.result[0])))
    output_file.close()

objective.batch_cleanup()

#Clean scratch workspace
if use_scratch:
    shutil.rmtree(f"/scratch/meschoening.markovtrainer{id}")
