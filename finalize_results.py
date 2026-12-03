import argparse
import os
import ctypes
import numpy as np
from tqdm import tqdm
from objective_bindings import load_objective

parser = argparse.ArgumentParser(description='Finalize results by computing costs for all models in a directory')
parser.add_argument('base_path', type=str, help='Base path to the results directory')
args = parser.parse_args()

base_path = args.base_path

# Normalize path to handle trailing slashes
base_path = os.path.normpath(base_path).rstrip(os.sep)
folder_name = os.path.basename(base_path)

# Auto-determine model number from folder name (first number before underscore)
model_number = int(folder_name.split('_')[0])

results_path = os.path.join(base_path,f"models")
output_path = os.path.join(base_path,f"{folder_name}.csv")

# Check if simulation results already exist
if os.path.exists(output_path):
    print(f"Warning: Simulation results already exist at {output_path}")
    input("Press Enter to continue: ")

objective = load_objective()

#Read data from model file
model_file = open(f"/home/research/meschoening/modular_markov_trainer/data/models/{model_number}.txt","r")
model_file_data = model_file.readlines()
model_file.close()

scratch_location = os.path.join(os.getcwd(), "datasets")
#os.makedirs(scratch_location, exist_ok=True)

# Precompute ctypes pointer for scratch location
c_scratch_location = ctypes.c_char_p(scratch_location.encode())

#Configure objective variables
id=0
model_id = ctypes.c_int(int(model_file_data[0].strip('\n')))
num_states = ctypes.c_int(int(model_file_data[1].strip('\n')))
num_edges = ctypes.c_int(int(model_file_data[2].strip('\n')))
temp_edges = []
for i in model_file_data[3].strip('\n').split(','):
    temp_edges.append(int(i))
edges = (ctypes.c_int*len(temp_edges))(*temp_edges)
model_root = ctypes.c_int(int(model_file_data[4].strip('\n')))

def cost_single(params):
    c_params = (ctypes.c_double*len(params))(*params)
    cost = objective.cost_custom_model(id,num_states,num_edges,edges,model_root,c_params,ctypes.c_bool(False),ctypes.c_bool(True),c_scratch_location)
    return float(cost)

def cost_validation(params):
    c_params = (ctypes.c_double*len(params))(*params)
    cost = objective.validation_cost_custom_model(id,num_states,num_edges,edges,model_root,c_params,ctypes.c_bool(False),ctypes.c_bool(True),c_scratch_location)
    return float(cost)

ids,trains,vals = [],[],[]

print("Parsing results...")

for filename in tqdm(os.listdir(results_path)):
    file = open(os.path.join(results_path,filename),"r")
    data = file.readlines()
    file.close()

    idx = int(filename.split(".txt")[0])

    pos = list(map(float,data[1].strip().split(',')))

    train = cost_single(pos)
    val = train+cost_validation(pos)

    ids.append(idx)
    trains.append(train)
    vals.append(val)

ids = np.array(ids)
trains = np.array(trains)
vals = np.array(vals)

combined_data = np.vstack([ids,trains,vals])

print("Saving output...")
np.savetxt(output_path,combined_data,delimiter=",")
