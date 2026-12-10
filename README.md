# markov_dataset_interpolation

Code and data for fitting Markov models of cardiac ion channels to voltage-clamp
summary data, comparing fits to the measured points alone ("Base") with fits to
the same data augmented by cubic-spline interpolation ("Interp"). Two channels
are included: the sodium current (INa, `models/1991-ina.txt`) and the transient outward
potassium current (Ito, `models/111-ito.txt`).

The pipeline has four steps:

1. **Interpolate.** `cubicspline_interpolate_dataset.py` inserts the cubic-spline
   value at the midpoint between each pair of adjacent measured points.
   Recovery protocols are fitted against log(x).
2. **Split.** `markov_test_train_split.py` holds out a fraction of each
   protocol's points for validation.
3. **Fit.** `optimize.py` runs CMA-ES from a random start against the C++
   objective in `cpp/`. `submit_slurm.py` runs many starts on a cluster.
4. **Score.** `finalize_results.py` evaluates every finished start on the
   training and held-out points.

## Contents

| Path | What it is |
| --- | --- |
| `cpp/` | C++ objective: simulates each voltage-clamp protocol by matrix-exponential integration of the Markov model and returns the weighted sum of squared errors. Built as `cpp/bin/libhERGPSO.so`. |
| `objective_bindings.py` | The only loader of the shared library; declares every C signature. |
| `model_io.py` | Reads model files and loads a dataset into the objective. |
| `evaluate.py` | Scores one parameter vector on one dataset. |
| `optimize.py` | One CMA-ES start. |
| `submit_slurm.py` | Submits a round of starts to SLURM and waits for it. |
| `finalize_results.py` | Training and validation cost for every start of a round. |
| `cubicspline_interpolate_dataset.py` | Cubic-spline midpoint interpolation of a dataset. |
| `markov_test_train_split.py` | Train/validation split of a dataset. |
| `sim_output_interface.py` | Optional: returns per-protocol simulated curves alongside the cost. |
| `models/` | Model topologies: `1991-ina.txt` (INa), `111-ito.txt` (Ito). |
| `datasets/` | The six datasets used in the paper. See [`datasets/README.md`](datasets/README.md). |
| `results/` | The top 20 parameter sets from each of the four fits in the paper. See [`results/README.md`](results/README.md). |

## Requirements

- A C++11 compiler, CMake 3.5 or newer, BLAS, LAPACK, LAPACKE, Eigen 3 and OpenMP
- Python 3.9 or newer with the packages in `requirements.txt`

On Debian or Ubuntu:

```bash
sudo apt-get install build-essential cmake libopenblas-dev liblapacke-dev libeigen3-dev
python3 -m pip install -r requirements.txt
```

On an Apple-silicon Mac, `brew install cmake openblas libomp eigen` and use
`tools/macbuild/build_mac.sh`, which sets the Homebrew paths.

## Build

```bash
cmake -S cpp -B build
cmake --build build -j
```

The build installs the library to `cpp/bin/libhERGPSO.so`, which is where every
script loads it from. It defaults to a Release build with
`-O3 -march=x86-64-v3` (AVX2, Haswell or newer). To target older CPUs, edit
`CMAKE_CXX_FLAGS_RELEASE` in `cpp/CMakeLists.txt`. The flags are forced into
the cache, so a `-D` override on the command line does not take effect. If
LAPACKE is somewhere unusual, pass `-DLAPACKE_LIBRARY=/path/to/liblapacke.so`.

Check the build:

```bash
python3 evaluate.py --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina
```

This scores a random parameter vector and prints its training and validation
cost.

## Fitting

One start:

```bash
python3 optimize.py --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina --run-id 0
```

Each start writes `output/models/<id>.txt`, which holds the best training cost
on line 1 and the parameter vector on line 2. It also writes
`output/logs/<id>.txt`, a line every 10,000 evaluations with the current best
scored on training and held-out points. A start runs 1e6 evaluations with
population 50. That took about 10 minutes on 10 cores of an AMD EPYC (Milan) node. To
try the code on a laptop, pass `--maxfevals 20000`.

The paper fits 500 independent starts per dataset and model. On a SLURM cluster:

```bash
for arm in Base Interp; do
  python3 submit_slurm.py --dataset datasets/EINaTrueTau-$arm-Split_SD --model 1991-ina \
      --output output/ina_$arm --account MY_ACCOUNT --partition MY_PARTITION
  python3 submit_slurm.py --dataset datasets/ItoDataset-$arm-Split_SD --model 111-ito \
      --output output/ito_$arm --account MY_ACCOUNT --partition MY_PARTITION
done
```

`submit_slurm.py` blocks until its round finishes. If you re-run it, it
resubmits only the starts that have no result file. Pass `--container image.sif`
to run each start inside an Apptainer image. Then score every start:

```bash
python3 finalize_results.py output/ina_Interp --dataset datasets/EINaTrueTau-Interp-Split_SD --model 1991-ina
```

This writes `output/ina_Interp/ina_Interp.csv`. Row 0 is the start id, row 1
the training cost, and row 2 the training plus validation cost.

## Regenerating the interpolated datasets

The interpolated folders were built from the raw `*-Base_SD` folders:

```bash
python3 cubicspline_interpolate_dataset.py datasets/EINaTrueTau-Base_SD /tmp/EINa-Interp_SD
python3 markov_test_train_split.py /tmp/EINa-Interp_SD /tmp/EINa-Interp-Split_SD --test-size 0.2
```

The first command reproduces the interpolated values exactly. The union of
training and validation points in `datasets/*-Interp-Split_SD` matches its
output to floating-point rounding. The split is random, and the committed split
folders were made by an earlier, unseeded version of the split script. Treat
the committed `*-Split_SD` folders as the canonical record of which points were
held out. Use `--seed` for new splits.

## License

MIT; see [`LICENSE`](LICENSE). `cpp/modified_sobol.cc` and
`cpp/modified_sobol.hpp` are adapted from the Sobol sequence generator of
Frances Y. Kuo and Stephen Joe and remain under their BSD-style licence, which
is reproduced in `cpp/modified_sobol.hpp`.

If you use this code or data, please cite it as described in
[`CITATION.cff`](CITATION.cff).
