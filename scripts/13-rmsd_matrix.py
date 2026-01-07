import gzip
import os
import glob
import math
import pandas as pd
import argparse
import time
import sys
import pickle as pkl

sys.path.insert(1, '/home/tnguyen/Extracted_data/scripts/AlGDock')
import ranking as fts

# Set working directory
os.chdir('/home/tnguyen/Extracted_data')

# Define available schemes
schemes = ['Docking', 'Full_Xtal', 'Random_Xtal']

# Argument parser
parser = argparse.ArgumentParser(description='RMSD matrix Cals')
parser.add_argument('--sel_scheme', type=int, choices=[0, 1, 2], default=0,
                    help="Selected scheme for calculations. Choose the index corresponding "
                         "to the order of the selected scheme in the list [Docking, Full_Xtal, Random_Xtal]")
args = parser.parse_args()

# Start time tracking
time_start = time.time()

# Define directories
dt_dir = os.path.join('analysis', schemes[args.sel_scheme])  # Fix: Use args.sel_scheme

# Ensure the analysis directory exists
os.makedirs(dt_dir, exist_ok=True)

# Get list of crystal names
xtals = [os.path.basename(path) for path in glob.glob(f'POSES/{schemes[args.sel_scheme]}/*')]

# Check if there are no xtals found
if not xtals:
    print(f"Warning: No directories found in 'POSES/{schemes[args.sel_scheme]}/'. Exiting.")
    sys.exit(1)

# Collect SDF filenames
sdf_fns = {}
for xtal in xtals:
    sdf_path = os.path.abspath(f'POSES/{schemes[args.sel_scheme]}/{xtal}/{xtal}.sdf')
    if os.path.exists(sdf_path):
        sdf_fns[xtal] = sdf_path
    else:
        print(f"Warning: Missing file {sdf_path}, skipping.")

# Check if there are no valid SDF files
if not sdf_fns:
    print("Error: No valid .sdf files found for RMSD calculation.")
    sys.exit(1)

# Save RMSD matrix
h5_file = os.path.join(dt_dir, 'full_rmsd_matrix_e.h5')

# >>> REQUIRED MULTIPROCESSING GUARD <<<
if __name__ == '__main__':
    rmsd_matrix = fts.cal_rmsd_matrix(sdf_fns, h5_file)

    # End time tracking
    time_end = time.time()

    # Print job completion time
    print(f'Job took {(time_end - time_start) / 60:.2f} minutes')
    print("Done")

