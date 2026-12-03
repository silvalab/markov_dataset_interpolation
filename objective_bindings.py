"""Single source of truth for the ctypes boundary into libhERGPSO.so.

Every exported symbol in ``cpp/main.hpp`` is mirrored here with both a
``restype`` and an ``argtypes``. Declaring ``argtypes`` is what makes the
boundary checkable: without it ctypes builds the call frame from whatever
Python values it is handed, so calling a C function with the wrong number of
arguments is not an error -- it constructs a malformed frame and jumps. A
compiled ``.so`` carries no parameter-count metadata and Python never reads
``main.hpp``, so nothing else in the stack can catch the mismatch.

Scripts should call ``load_objective()`` rather than ``ctypes.CDLL(...)``
directly. When a C prototype changes, update the matching entry below and
every call site starts raising ``ctypes.ArgumentError`` at the call rather
than corrupting a stack frame.
"""

import ctypes
import os

# Path of the shared library relative to the repository root.
LIB_RELATIVE_PATH = os.path.join("cpp", "bin", "libhERGPSO.so")

_REPO_ROOT = os.path.dirname(os.path.abspath(__file__))

# Resolved path -> CDLL handle. dlopen already refcounts to a single image;
# caching keeps batch_init's process-global C++ state attached to one Python
# object rather than to whichever handle a caller happens to hold.
_HANDLES = {}

_BUILD_HINT = ('cd cpp && cmake -G "Unix Makefiles" . && make && '
               'mkdir -p bin && cp libhERGPSO.so bin/')

# --- ctypes shorthands -------------------------------------------------------

_INT = ctypes.c_int
_INT_P = ctypes.POINTER(ctypes.c_int)
_INT_PP = ctypes.POINTER(ctypes.POINTER(ctypes.c_int))
_DBL = ctypes.c_double
_DBL_P = ctypes.POINTER(ctypes.c_double)
_DBL_PP = ctypes.POINTER(ctypes.POINTER(ctypes.c_double))
_CHAR_P = ctypes.POINTER(ctypes.c_char)
_CHAR_PP = ctypes.POINTER(ctypes.POINTER(ctypes.c_char))
_BOOL = ctypes.c_bool
_STR = ctypes.c_char_p

# (id, num_states, num_edges, edges, root) -- the topology prefix every
# model-evaluating entry point takes.
_MODEL = [_INT, _INT, _INT, _INT_P, _INT]

# Trailing (save_output, use_scratch, scratch_location) shared by the four
# legacy cost entry points.
_LEGACY_TAIL = [_BOOL, _BOOL, _STR]

# The six output pointers cost_with_sim_outputs fills and free_sim_outputs
# releases.
_SIM_OUT_TAIL = [
    _DBL_PP,   # sim_data
    _INT_PP,   # metadata
    _DBL_PP,   # proto_costs
    _CHAR_PP,  # names_buf
    _INT_P,    # names_buf_len
    _INT_P,    # n_protocols
    _DBL_PP,   # state_data
    _INT_PP,   # state_metadata
]

# --- signature table ---------------------------------------------------------
#
# Mirrors cpp/main.hpp exactly. Keep the two in step: a symbol listed here that
# the library does not export raises AttributeError at load time, which is the
# intended failure -- it means the .so is stale relative to the header.

_SIGNATURES = {
    "cost_custom_model": (_DBL, _MODEL + [_DBL_P] + _LEGACY_TAIL),
    "validation_cost_custom_model": (_DBL, _MODEL + [_DBL_P] + _LEGACY_TAIL),
    "dropout_cost_custom_model": (_DBL, _MODEL + [_DBL_P] + _LEGACY_TAIL),
    "stiffness_penalty": (_DBL, _MODEL + [_DBL_P] + _LEGACY_TAIL),
    "num_model_params": (_INT, list(_MODEL)),
    "manual_drop_cost_custom_model": (
        _DBL, _MODEL + [_DBL_P, _INT_P, _INT_P, _BOOL]),
    "cost_with_sim_outputs": (
        _DBL, _MODEL + [_DBL_P, _BOOL, _STR] + _SIM_OUT_TAIL),
    "validation_cost_with_sim_outputs": (
        _DBL, _MODEL + [_DBL_P, _BOOL, _STR] + _SIM_OUT_TAIL),
    "free_sim_outputs": (
        None, [_DBL_P, _INT_P, _DBL_P, _CHAR_P, _DBL_P, _INT_P]),
    "batch_init": (None, [_STR, _STR]),
    "batch_cost": (
        None, _MODEL + [_DBL_P, _INT, _INT, _DBL_P, _INT]),
    "batch_cleanup": (None, []),
}


def default_lib_path():
    """Absolute path to the library shipped with this checkout.

    Resolved from this module's own location, so it does not depend on the
    working directory a script happens to be run from.
    """
    return os.path.join(_REPO_ROOT, LIB_RELATIVE_PATH)


def load_objective(lib_path=None):
    """Load libhERGPSO.so with every exported signature declared.

    Args:
        lib_path: explicit path to the shared library. Defaults to the copy in
            this checkout. Pass it explicitly when the library lives elsewhere
            -- a scratch copy, or a worker process that was handed a path.

    Returns:
        ctypes.CDLL with restype and argtypes set for all twelve exported
        functions. Repeated calls for the same resolved path return the same
        handle.

    Raises:
        FileNotFoundError: if the library is not where it was looked for.
    """
    path = os.path.abspath(lib_path or default_lib_path())

    handle = _HANDLES.get(path)
    if handle is not None:
        return handle

    if not os.path.exists(path):
        raise FileNotFoundError(
            f"libhERGPSO.so not found at {path}. Build it with:\n"
            f"    {_BUILD_HINT}")

    objective = ctypes.CDLL(path)
    declare_signatures(objective)
    _HANDLES[path] = objective
    return objective


def declare_signatures(objective):
    """Attach restype and argtypes to every exported symbol on a handle.

    Exposed for the rare caller that obtained its own CDLL and wants the same
    checking; ``load_objective`` applies it already.
    """
    for name, (restype, argtypes) in _SIGNATURES.items():
        func = getattr(objective, name)
        func.restype = restype
        func.argtypes = argtypes
    return objective
