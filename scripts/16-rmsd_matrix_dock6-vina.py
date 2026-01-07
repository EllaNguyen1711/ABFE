import os
import glob
import h5py as h5
import time
import sys
import argparse
import pickle as pkl

parser = argparse.ArgumentParser(
    description='RMSD matrix calculation of DOCK6 or VinaDock predicted poses'
)
parser.add_argument('--docking_method', type = str, default = 'dock6', 
        help = 'Name of docking method used for rmsd matrix cals')
args = parser.parse_args()

if __name__ == "__main__":
    docking_ = args.docking_method
    # Load custom RMSD module
    sys.path.insert(1, '/home/tnguyen/Extracted_data/scripts/AlGDock')
    import ranking as fts  

    # === Set working directory ===
    os.chdir('/home/tnguyen/Extracted_data')

    # === Track time ===
    time_start = time.time()

    # === Collect SDF files ===
    sdf_fns = glob.glob(f'{docking_}/analysis/POSES/*.sdf')
    dic_fns = {
        os.path.basename(fn).split('.')[0]: fn for fn in sdf_fns
    }

    # === Output HDF5 path ===
    outfn = f'{docking_}/analysis/full_rmsd_matrix.h5'

    # === Run RMSD matrix calculation ===
    try:
        written_xtals = fts.cal_rmsd_matrix(dic_fns, outfn, multi_rmsd=True, num_workers=6, chunk_size=10)
    except Exception as e:
        print(f"RMSD matrix calculation failed: {e}")
        sys.exit(1)

    # === Time summary ===
    time_end = time.time()
    print(f"Job completed in {(time_end - time_start)/60:.2f} minutes")
    print(f"Total systems written: {len(written_xtals)}")

