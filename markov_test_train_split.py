"""Split each *_raw.dat in a dataset folder into training (<name>.dat) and
held-out validation (<name>_val.dat) points, and copy the protocol files.

    python3 markov_test_train_split.py datasets/EINaTrueTau-Base_SD /tmp/split --test-size 0.2 --seed 0

The first and last point of every protocol always stay in training.
"""

import argparse
import glob
import os
import numpy as np
import sys
import shutil


def main(argv: list) -> int:
    parser = argparse.ArgumentParser(
        description="Split *_raw.dat files into training and validation sets, and copy protocol files."
    )
    parser.add_argument("input_folder", type=str, help="Path to input folder containing *_raw.dat files")
    parser.add_argument("output_folder", type=str, help="Path to output folder")
    parser.add_argument(
        "--test-size",
        type=float,
        default=0.2,
        help="Fraction of datapoints to set aside for validation (default: 0.2)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Seed for choosing the held-out points (default: unseeded)",
    )
    args = parser.parse_args(argv)
    rng = np.random.default_rng(args.seed)

    baseline_data_loc = args.input_folder
    output_dir = args.output_folder
    test_size = args.test_size

    os.makedirs(output_dir, exist_ok=True)

    # Auto-detect protocol names from *_raw.dat files
    raw_dat_files = glob.glob(os.path.join(baseline_data_loc, "*_raw.dat"))
    if not raw_dat_files:
        print(f"Error: No *_raw.dat files found in {baseline_data_loc}")
        return 1

    protocols = []
    for raw_file in raw_dat_files:
        base_name = os.path.basename(raw_file)
        if base_name.endswith("_raw.dat"):
            protocol_name = base_name[:-8]  # Remove "_raw.dat" suffix
            protocols.append(protocol_name)

    protocols.sort()  # Sort for consistent ordering
    print(f"Found {len(protocols)} protocol(s): {', '.join(protocols)}")

    # Process each protocol
    for name in protocols:
        raw_file_path = os.path.join(baseline_data_loc, f"{name}_raw.dat")
        
        try:
            with open(raw_file_path, "r") as datfile:
                filedata = datfile.readlines()
        except FileNotFoundError:
            print(f"Warning: {name}_raw.dat not found, skipping...")
            continue
        except Exception as e:
            print(f"Error reading {name}_raw.dat: {e}")
            return 1

        numpy_rows = np.array(filedata)
        
        num_rows = len(filedata)
        if num_rows < 3:
            print(f"Warning: {name}_raw.dat has fewer than 3 points, skipping train/test split...")
            # Just copy the file as-is
            shutil.copy2(raw_file_path, os.path.join(output_dir, f"{name}.dat"))
            continue

        # Sample indices to use as validation pts, never the first or last pt.
        # Drawn WITHOUT replacement over 1..num_rows-2 inclusive.  This was
        # np.random.randint(1, num_rows - 2, num_test_pts), which drew WITH
        # replacement -- so collisions silently shrank the held-out set below
        # the requested fraction -- and whose exclusive upper bound meant index
        # num_rows-2 could never be held out at all.  The -Split_SD datasets
        # in datasets/ were split by that earlier version and are the canonical
        # record of which points were held out; re-splitting with this version
        # will not reproduce them.
        eligible = np.arange(1, num_rows - 1)
        num_test_pts = min(int(np.floor(test_size * num_rows)), len(eligible))

        if num_test_pts > 0:
            test_pt_ids = rng.choice(eligible, size=num_test_pts, replace=False)
            test_pt_mask = np.isin(np.arange(num_rows), test_pt_ids)
        else:
            print(f"Warning: {name}_raw.dat has too few points for test split, using all for training...")
            test_pt_mask = np.zeros(num_rows, dtype=bool)

        # Separate points
        training_pts = numpy_rows[~test_pt_mask]
        test_pts = numpy_rows[test_pt_mask]

        print(f"Writing {len(training_pts)} training and {len(test_pts)} test points for {name}.")
        
        # Write out
        try:
            with open(os.path.join(output_dir, f"{name}.dat"), "w") as train:
                train.writelines(training_pts)

            if len(test_pts) > 0:
                with open(os.path.join(output_dir, f"{name}_val.dat"), "w") as test:
                    test.writelines(test_pts)
        except Exception as e:
            print(f"Error writing output files for {name}: {e}")
            return 1

    # Copy protocol list if it exists
    print("\nCopying protocol files...")
    protocols_lst_path = os.path.join(baseline_data_loc, "protocolsWT.lst")
    if os.path.exists(protocols_lst_path):
        shutil.copy2(protocols_lst_path, os.path.join(output_dir, "protocolsWT.lst"))
        print("Copied protocolsWT.lst")
    else:
        print("Warning: protocolsWT.lst not found, skipping...")

    # Copy optional files with warnings if missing
    optional_files = ["validationWT.lst", "peak.dat", "peak.prototxt"]
    for filename in optional_files:
        src_path = os.path.join(baseline_data_loc, filename)
        if os.path.exists(src_path):
            shutil.copy2(src_path, os.path.join(output_dir, filename))
            print(f"Copied {filename}")
        else:
            print(f"Warning: {filename} not found, skipping...")

    # Copy protocol prototxt files
    for name in protocols:
        prototxt_path = os.path.join(baseline_data_loc, f"{name}.prototxt")
        prototxt_val_path = os.path.join(baseline_data_loc, f"{name}_val.prototxt")
        
        if os.path.exists(prototxt_path):
            shutil.copy2(prototxt_path, os.path.join(output_dir, f"{name}.prototxt"))
            print(f"Copied {name}.prototxt")
        else:
            print(f"Warning: {name}.prototxt not found, skipping...")
        
        if os.path.exists(prototxt_val_path):
            shutil.copy2(prototxt_val_path, os.path.join(output_dir, f"{name}_val.prototxt"))
            print(f"Copied {name}_val.prototxt")
        else:
            print(f"Warning: {name}_val.prototxt not found, skipping...")

    # Copy all remaining files from input folder to output folder
    print(f"\nCopying remaining files from {baseline_data_loc} to {output_dir}")
    all_files = os.listdir(baseline_data_loc)
    raw_dat_basenames = {os.path.basename(f) for f in raw_dat_files}
    created_files = {f"{name}.dat" for name in protocols}
    created_files.update({f"{name}_val.dat" for name in protocols})

    for filename in all_files:
        input_path = os.path.join(baseline_data_loc, filename)

        # Skip directories and _raw.dat files (already processed)
        if os.path.isdir(input_path):
            continue
        if filename in raw_dat_basenames:
            continue
        # Skip files we just created
        if filename in created_files:
            continue

        output_path = os.path.join(output_dir, filename)

        # Don't overwrite files we just created or copied
        if not os.path.exists(output_path):
            print(f"Copying {filename}")
            shutil.copy2(input_path, output_path)
        else:
            print(f"Skipping {filename} (already exists in output)")

    print("\nTrain/test split and file copying complete!")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
