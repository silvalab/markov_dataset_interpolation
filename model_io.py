"""Shared helpers for loading a model topology and a dataset into the objective.

A model file (``models/<number>.txt``) has five lines::

    model id
    number of states
    number of edges
    edge list, comma-separated state pairs
    root (initial) state
"""

import ctypes
import os
from dataclasses import dataclass

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
DEFAULT_SOLVER = os.path.join(REPO_ROOT, "cpp", "solver.txt")


@dataclass
class Topology:
    """ctypes arguments describing one Markov model topology."""

    model_id: ctypes.c_int
    num_states: ctypes.c_int
    num_edges: ctypes.c_int
    edges: ctypes.Array
    root: ctypes.c_int

    def args(self):
        """The (id, num_states, num_edges, edges, root) prefix every cost call takes."""
        return (self.model_id, self.num_states, self.num_edges, self.edges, self.root)


def resolve_model_path(model):
    """Accept a model name (``1991-ina``) or a path to a model file."""
    if os.path.isfile(model):
        return model
    path = os.path.join(REPO_ROOT, "models", f"{model}.txt")
    if not os.path.isfile(path):
        raise SystemExit(f"No model file at {path}")
    return path


def load_topology(model):
    """Read a model file into ctypes arguments for the objective."""
    with open(resolve_model_path(model)) as f:
        lines = [line.strip() for line in f]
    edge_list = [int(x) for x in lines[3].split(",")]
    return Topology(
        model_id=ctypes.c_int(int(lines[0])),
        num_states=ctypes.c_int(int(lines[1])),
        num_edges=ctypes.c_int(int(lines[2])),
        edges=(ctypes.c_int * len(edge_list))(*edge_list),
        root=ctypes.c_int(int(lines[4])),
    )


def resolve_dataset(dataset):
    """Absolute path of a dataset directory; it must contain protocolsWT.lst."""
    path = os.path.normpath(os.path.join(REPO_ROOT, dataset)) if not os.path.isabs(dataset) else dataset
    if not os.path.isfile(os.path.join(path, "protocolsWT.lst")):
        raise SystemExit(f"Dataset directory does not contain protocolsWT.lst: {path}")
    return path


def init_dataset(objective, dataset, solver=DEFAULT_SOLVER):
    """Load a dataset's protocols into the objective. Required before any cost call."""
    protocols = os.path.join(resolve_dataset(dataset), "protocolsWT.lst")
    objective.batch_init(protocols.encode(), solver.encode())
