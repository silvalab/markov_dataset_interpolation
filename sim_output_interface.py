"""Python wrappers that return per-protocol simulated outputs alongside the cost.

Call ``model_io.init_dataset(objective, dataset)`` (i.e. ``batch_init``) first:
every cost entry point reads its protocols from the set it loaded. The
``use_scratch`` and ``scratch_location`` arguments are kept for compatibility
with the C signatures and are ignored.
"""

import ctypes
import numpy as np


def cost_with_outputs(objective, id, num_states, num_edges, edges, model_root,
                      params, use_scratch=True, scratch_location=None):
    """
    Call cost_with_sim_outputs and return clean Python data.

    Args:
        objective: CDLL handle from objective_bindings.load_objective()
        id, num_states, num_edges, edges, model_root: model topology (same as cost_custom_model)
        params: array-like of model parameters
        use_scratch, scratch_location: ignored; kept for signature compatibility

    Returns:
        total_cost (float): Total weighted cost
        proto_costs (dict): {protocol_name: cost_value}
        sim_outputs (dict): {protocol_name: np.ndarray shaped (rows, cols)}
        state_occupancy (dict): {protocol_name: np.ndarray shaped (n_traces, n_states, n_timepoints)}
    """
    c_params = (ctypes.c_double * len(params))(*params)
    c_scratch = ctypes.c_char_p(scratch_location.encode()) if scratch_location else None

    sim_data_ptr = ctypes.POINTER(ctypes.c_double)()
    metadata_ptr = ctypes.POINTER(ctypes.c_int)()
    costs_ptr = ctypes.POINTER(ctypes.c_double)()
    names_ptr = ctypes.POINTER(ctypes.c_char)()
    names_len = ctypes.c_int()
    n_proto = ctypes.c_int()

    # State occupancy output pointers
    state_data_ptr = ctypes.POINTER(ctypes.c_double)()
    state_metadata_ptr = ctypes.POINTER(ctypes.c_int)()

    total_cost = objective.cost_with_sim_outputs(
        id, num_states, num_edges, edges, model_root,
        c_params,
        ctypes.c_bool(use_scratch), c_scratch,
        ctypes.byref(sim_data_ptr), ctypes.byref(metadata_ptr),
        ctypes.byref(costs_ptr), ctypes.byref(names_ptr),
        ctypes.byref(names_len), ctypes.byref(n_proto),
        ctypes.byref(state_data_ptr), ctypes.byref(state_metadata_ptr),
    )

    n = n_proto.value
    sim_outputs = {}
    proto_costs = {}
    state_occupancy = {}
    try:
        # Parse names: null-separated byte string
        raw_names = ctypes.string_at(names_ptr, names_len.value)
        names = raw_names.decode().split('\0')
        names = [name for name in names if name]

        # Unpack sim_data into per-protocol arrays using metadata
        # metadata layout: [n_protocols, rows0, cols0, rows1, cols1, ...]
        total_sim_size = sum(metadata_ptr[1 + 2 * i] * metadata_ptr[2 + 2 * i]
                             for i in range(n))
        sim_flat = (np.ctypeslib.as_array(sim_data_ptr, shape=(total_sim_size,))
                    if total_sim_size > 0 else np.empty(0))
        offset = 0
        for i in range(n):
            rows = metadata_ptr[1 + 2 * i]
            cols = metadata_ptr[2 + 2 * i]
            size = rows * cols
            sim_outputs[names[i]] = sim_flat[offset:offset + size].reshape(rows, cols).copy()
            proto_costs[names[i]] = costs_ptr[i]
            offset += size

        # Unpack state occupancy into per-protocol 3D arrays
        # state_metadata layout: [n_protocols, n_traces0, n_states0, n_timepoints0, ...]
        # n_state_protocols == n_protocols by C-side invariant (one add() per protocol).
        total_state_size = sum(
            state_metadata_ptr[1 + 3 * i] * state_metadata_ptr[2 + 3 * i] * state_metadata_ptr[3 + 3 * i]
            for i in range(n)
        )
        state_flat = (np.ctypeslib.as_array(state_data_ptr, shape=(total_state_size,))
                      if total_state_size > 0 else np.empty(0))
        state_offset = 0
        for i in range(n):
            n_traces = state_metadata_ptr[1 + 3 * i]
            n_states = state_metadata_ptr[2 + 3 * i]
            n_timepoints = state_metadata_ptr[3 + 3 * i]
            size = n_traces * n_states * n_timepoints
            if size > 0:
                state_occupancy[names[i]] = (
                    state_flat[state_offset:state_offset + size]
                    .reshape(n_traces, n_states, n_timepoints).copy()
                )
            else:
                state_occupancy[names[i]] = np.empty((n_traces, n_states, 0))
            state_offset += size
    finally:
        # Free C++ allocated memory
        objective.free_sim_outputs(sim_data_ptr, metadata_ptr, costs_ptr, names_ptr,
                                   state_data_ptr, state_metadata_ptr)

    return total_cost, proto_costs, sim_outputs, state_occupancy


def validation_with_outputs(objective, id, num_states, num_edges, edges, model_root,
                            params, use_scratch=True, scratch_location=None):
    """
    Call validation_cost_with_sim_outputs and return clean Python data.

    Mirrors cost_with_outputs but exercises the validation pathway (valid_run=1
    inside the underlying cost() function), so the per-protocol sim outputs and
    state occupancy reflect the validation-mode branches.

    Args:
        objective: CDLL handle from objective_bindings.load_objective()
        id, num_states, num_edges, edges, model_root: model topology (same as validation_cost_custom_model)
        params: array-like of model parameters
        use_scratch, scratch_location: ignored; kept for signature compatibility

    Returns:
        total_cost (float): Total weighted validation cost
        proto_costs (dict): {protocol_name: cost_value}
        sim_outputs (dict): {protocol_name: np.ndarray shaped (rows, cols)}
        state_occupancy (dict): {protocol_name: np.ndarray shaped (n_traces, n_states, n_timepoints)}
    """
    c_params = (ctypes.c_double * len(params))(*params)
    c_scratch = ctypes.c_char_p(scratch_location.encode()) if scratch_location else None

    sim_data_ptr = ctypes.POINTER(ctypes.c_double)()
    metadata_ptr = ctypes.POINTER(ctypes.c_int)()
    costs_ptr = ctypes.POINTER(ctypes.c_double)()
    names_ptr = ctypes.POINTER(ctypes.c_char)()
    names_len = ctypes.c_int()
    n_proto = ctypes.c_int()

    # State occupancy output pointers
    state_data_ptr = ctypes.POINTER(ctypes.c_double)()
    state_metadata_ptr = ctypes.POINTER(ctypes.c_int)()

    total_cost = objective.validation_cost_with_sim_outputs(
        id, num_states, num_edges, edges, model_root,
        c_params,
        ctypes.c_bool(use_scratch), c_scratch,
        ctypes.byref(sim_data_ptr), ctypes.byref(metadata_ptr),
        ctypes.byref(costs_ptr), ctypes.byref(names_ptr),
        ctypes.byref(names_len), ctypes.byref(n_proto),
        ctypes.byref(state_data_ptr), ctypes.byref(state_metadata_ptr),
    )

    n = n_proto.value
    sim_outputs = {}
    proto_costs = {}
    state_occupancy = {}
    try:
        # Parse names: null-separated byte string
        raw_names = ctypes.string_at(names_ptr, names_len.value)
        names = raw_names.decode().split('\0')
        names = [name for name in names if name]

        # Unpack sim_data into per-protocol arrays using metadata
        # metadata layout: [n_protocols, rows0, cols0, rows1, cols1, ...]
        total_sim_size = sum(metadata_ptr[1 + 2 * i] * metadata_ptr[2 + 2 * i]
                             for i in range(n))
        sim_flat = (np.ctypeslib.as_array(sim_data_ptr, shape=(total_sim_size,))
                    if total_sim_size > 0 else np.empty(0))
        offset = 0
        for i in range(n):
            rows = metadata_ptr[1 + 2 * i]
            cols = metadata_ptr[2 + 2 * i]
            size = rows * cols
            sim_outputs[names[i]] = sim_flat[offset:offset + size].reshape(rows, cols).copy()
            proto_costs[names[i]] = costs_ptr[i]
            offset += size

        # Unpack state occupancy into per-protocol 3D arrays
        # state_metadata layout: [n_protocols, n_traces0, n_states0, n_timepoints0, ...]
        # n_state_protocols == n_protocols by C-side invariant (one add() per protocol).
        total_state_size = sum(
            state_metadata_ptr[1 + 3 * i] * state_metadata_ptr[2 + 3 * i] * state_metadata_ptr[3 + 3 * i]
            for i in range(n)
        )
        state_flat = (np.ctypeslib.as_array(state_data_ptr, shape=(total_state_size,))
                      if total_state_size > 0 else np.empty(0))
        state_offset = 0
        for i in range(n):
            n_traces = state_metadata_ptr[1 + 3 * i]
            n_states = state_metadata_ptr[2 + 3 * i]
            n_timepoints = state_metadata_ptr[3 + 3 * i]
            size = n_traces * n_states * n_timepoints
            if size > 0:
                state_occupancy[names[i]] = (
                    state_flat[state_offset:state_offset + size]
                    .reshape(n_traces, n_states, n_timepoints).copy()
                )
            else:
                state_occupancy[names[i]] = np.empty((n_traces, n_states, 0))
            state_offset += size
    finally:
        # Free C++ allocated memory
        objective.free_sim_outputs(sim_data_ptr, metadata_ptr, costs_ptr, names_ptr,
                                   state_data_ptr, state_metadata_ptr)

    return total_cost, proto_costs, sim_outputs, state_occupancy
