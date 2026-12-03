# Datasets

Each folder is one dataset that the objective loads through its
`protocolsWT.lst`. Every `.dat` value is a normalized mean, and its error
column is the standard deviation (SD).

| Folder | Channel | Contents |
| --- | --- | --- |
| `EINaTrueTau-Base_SD` | INa | Measured points (`*_raw.dat`), the input to interpolation and splitting |
| `EINaTrueTau-Base-Split_SD` | INa | Measured points split into training and validation |
| `EINaTrueTau-Interp-Split_SD` | INa | Measured points plus cubic-spline midpoints, split into training and validation |
| `ItoDataset-Base_SD` | Ito | Measured points (`*_raw.dat`) |
| `ItoDataset-Base-Split_SD` | Ito | Measured points split into training and validation |
| `ItoDataset-Interp-Split_SD` | Ito | Measured points plus cubic-spline midpoints, split into training and validation |

The models are fitted to the `-Split_SD` folders. The `-Base_SD` folders are
the source from which those are generated (see the top-level README).

## Protocols

| INa | Ito | Measurement (x, y) |
| --- | --- | --- |
| `gvE` | `WTgv` | Conductance-voltage: test potential (mV), normalized peak conductance |
| `ssiE` | `WTinac` | Steady-state inactivation: conditioning potential (mV), normalized available current |
| `tauE` | — | Inactivation timing: test potential (mV), time from 99% to 50% of peak current (ms) |
| — | `WTtau` | Decay: test potential (mV), time from the current peak to 90% of peak (ms) |
| `recoveryE` | `WTrecovery` | Recovery from inactivation: interpulse interval (ms), fractional recovery |
| `peak` | `peak` | Time to peak: one row of test potential (mV), time to peak (ms), SD |

The Ito `WTtau` targets (+20, +40, +60 mV) were measured directly off averaged
current traces.

## File formats

**`<name>.dat`, `<name>_val.dat`, `<name>_raw.dat`**: whitespace-separated rows
of `x  y  SD`, one row per point. `<name>.dat` holds training points and
`<name>_val.dat` holds the held-out validation points. `<name>_raw.dat` holds
every point before splitting. The objective reads `<name>_val.dat` only when the
protocol's header sets `has_validation: 1`.

**`peak.dat`**: one row, `V  T  SD`. These are the test voltage in mV, the time
to peak in ms, and its SD. The objective scores the simulated current at sample
`k = round(T / stepsize)`, which falls at `t = (k + 1) * stepsize`, so a `T` of
1.0 ms is scored at 1.05 ms with the 0.05 ms step.

**`<name>.prototxt`**: a header of `key: value` lines followed by one or more
`step { ... }` blocks describing the voltage-clamp protocol. The header is read
by key, so order does not matter:

| Key | Meaning |
| --- | --- |
| `name`, `source` | Protocol name and the `.dat` file it scores against (required) |
| `v0` | Holding potential in mV (required) |
| `normalize` | `1` divides each simulated curve by its signed extremum so it peaks at +1 (required) |
| `FLAG` | Data-reading mode; `-5` marks the swept-voltage time-to-peak protocol (required) |
| `weight` | Weight of this protocol in the total cost (required) |
| `has_validation` | `1` also scores `<name>_val.dat` as the validation cost (default `0`) |
| `erev` | Reversal potential in mV (default `-90`; `60` for the sodium protocols) |

Each step sets a duration (`dt`, ms), an optional voltage (`vm`, mV), a step
type (`stype`; these datasets use `NONE`, `PEAK`, `TAU` and `TRACE`), an integration `stepsize` in
ms, and any `extra_args`. For `stype: TAU` the two `extra_args` are the start
and end fractions of the peak (for example `1.0` and `0.9` for peak to 90% of
peak).

**`protocolsWT.lst`**: the protocol headers the objective loads, one per line.
The `*_val.prototxt` files and `validationWT.lst` are not read by the objective.
Validation points come from `<name>_val.dat` through `has_validation`. Both are
kept because the dataset scripts copy them through.
