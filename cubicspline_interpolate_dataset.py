import argparse
import glob
import os
import shutil
import sys
from typing import Callable

import numpy as np
from scipy.interpolate import CubicSpline


def fit_cubic_spline(x: np.ndarray, y: np.ndarray) -> Callable:
    """
    Fit a CubicSpline interpolation to (x, y).
    Requires at least 2 data points. Returns the interpolation function.
    """
    # Sort data by x values (required for CubicSpline)
    sort_idx = np.argsort(x)
    x_sorted = x[sort_idx]
    y_sorted = y[sort_idx]

    return CubicSpline(x_sorted, y_sorted)


def protocol_uses_log_x(protocol: str) -> bool:
    """True for recovery protocols, which are fitted against log(x).

    Recovery x values are inter-pulse intervals spanning three decades, so a
    spline fitted on linear x is governed by the widest gap and overshoots
    hard inside it.  The match is on the substring so it covers both naming
    conventions -- EINa's `recoveryE` and Ito's `WTrecovery`.

    This was `startswith("recoveryE")` until 2026-09-01, which silently left
    every Ito recovery dataset fitted on linear x.  `protocol` is the file
    stem, with the `_raw.dat` suffix already stripped.
    """
    return "recovery" in protocol.lower()


def interpolate_file_polynomial(input_file: str, output_file: str, use_log_x: bool = False, multiplier: int = 1) -> None:
    """Interpolate a single .dat file and write to output using CubicSpline interpolation.

    Args:
        multiplier: Number of interpolated points to insert between each pair of original points.
    """
    with open(input_file, "r") as file:
        pts = file.readlines()

    x_vals, y_vals, err_vals = [], [], []
    for line in pts:
        a, b, c = line.split()
        x_vals.append(float(a))
        y_vals.append(float(b))
        err_vals.append(float(c))

    n = len(x_vals)
    if n == 0:
        with open(output_file, "w") as out:
            out.write("")
        return

    # If fewer than 2 points, just write original data unchanged (no midpoints)
    if n < 2:
        with open(output_file, "w") as out:
            for i in range(n):
                out.write(f"{x_vals[i]}\t{y_vals[i]}\t{err_vals[i]}\n")
        return

    # Handle log scaling of x values if requested
    x_np = np.asarray(x_vals, dtype=float)
    if use_log_x:
        if not (x_np > 0).all():
            raise ValueError(f"Error in {input_file}: log scaling requires all x values to be positive")
        x_np_for_fit = np.log(x_np)
    else:
        x_np_for_fit = x_np

    # Fit CubicSpline interpolation to (possibly log-transformed) points
    y_np = np.asarray(y_vals, dtype=float)
    interp_func = fit_cubic_spline(x_np_for_fit, y_np)

    stride = multiplier + 1
    num_total_pts = n + multiplier * (n - 1)

    interp_x = np.zeros(num_total_pts, dtype=float)
    interp_y = np.zeros(num_total_pts, dtype=float)
    interp_err = np.zeros(num_total_pts, dtype=float)

    # Fill original data at stride intervals
    for idx in range(n):
        pos = idx * stride
        interp_x[pos] = x_vals[idx]
        interp_y[pos] = y_vals[idx]
        interp_err[pos] = err_vals[idx]

    # Insert multiplier evenly-spaced points between each pair of originals
    for idx in range(n - 1):
        x_left = x_vals[idx]
        x_right = x_vals[idx + 1]
        err_left = err_vals[idx]
        err_right = err_vals[idx + 1]
        base_pos = idx * stride

        for k in range(1, multiplier + 1):
            frac = k / stride
            pos = base_pos + k
            # x at evenly-spaced fraction between originals (rounded to 4 decimal places)
            interp_x[pos] = round(x_left + frac * (x_right - x_left), 4)
            # y from CubicSpline evaluated at the new x
            if use_log_x:
                x_for_eval = np.log(interp_x[pos])
            else:
                x_for_eval = interp_x[pos]
            interp_y[pos] = float(interp_func(x_for_eval))
            # error linearly interpolated between original neighbors
            interp_err[pos] = err_left + frac * (err_right - err_left)

    # Write result
    with open(output_file, "w") as out:
        for i in range(num_total_pts):
            out.write(f"{interp_x[i]}\t{interp_y[i]}\t{interp_err[i]}\n")


def main(argv: list) -> int:
    parser = argparse.ArgumentParser(
        description="Interpolate *_raw.dat files using CubicSpline midpoint interpolation."
    )
    parser.add_argument("input_folder", type=str, help="Path to input folder containing *_raw.dat files")
    parser.add_argument("output_folder", type=str, help="Path to output folder")
    parser.add_argument("--multiplier", type=int, default=1,
                        help="Number of interpolated points to insert between each pair of original points (default: 1)")
    args = parser.parse_args(argv)

    input_folder = args.input_folder
    output_folder = args.output_folder
    multiplier = args.multiplier

    os.makedirs(output_folder, exist_ok=True)

    # Find all files ending with "_raw.dat" in the input folder
    raw_dat_files = glob.glob(os.path.join(input_folder, "*_raw.dat"))
    print(f"Found {len(raw_dat_files)} '_raw.dat' files to interpolate (multiplier={multiplier})")

    # Process each _raw.dat file
    for raw_file in raw_dat_files:
        base_name = os.path.basename(raw_file)
        output_filename = base_name  # Keep _raw.dat suffix
        output_path = os.path.join(output_folder, output_filename)

        # Recovery protocols are fitted against log(x); see protocol_uses_log_x.
        protocol = base_name[: -len("_raw.dat")]
        use_log_x = protocol_uses_log_x(protocol)

        extras = []
        if use_log_x:
            extras.append("log-scaled x")
        if multiplier > 1:
            extras.append(f"multiplier={multiplier}")
        suffix = f" ({', '.join(extras)})" if extras else ""
        print(f"Interpolating {base_name} -> {output_filename}{suffix}")

        try:
            interpolate_file_polynomial(raw_file, output_path, use_log_x, multiplier)
        except ValueError as e:
            print(f"Error: {e}")
            return 1

    # Copy all remaining files from input folder to output folder
    print(f"\nCopying remaining files from {input_folder} to {output_folder}")
    all_files = os.listdir(input_folder)
    raw_dat_basenames = {os.path.basename(f) for f in raw_dat_files}

    for filename in all_files:
        input_path = os.path.join(input_folder, filename)

        # Skip directories and _raw.dat files (already processed)
        if os.path.isdir(input_path):
            continue
        if filename in raw_dat_basenames:
            continue

        output_path = os.path.join(output_folder, filename)

        # Don't overwrite files we just created (e.g., if there's already a .dat file)
        if not os.path.exists(output_path):
            print(f"Copying {filename}")
            shutil.copy2(input_path, output_path)
        else:
            print(f"Skipping {filename} (already exists in output)")

    print("\nInterpolation and file copying complete!")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))


