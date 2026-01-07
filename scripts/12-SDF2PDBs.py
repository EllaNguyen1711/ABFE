import os
import glob
import sys
import time
from rdkit import Chem
from multiprocessing import Pool, cpu_count
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('--storing_dir', default = None, type = str, help = 'Path to dir for saving or storing temporarily data')
parser.add_argument('--sel_scheme', default=0, type=int, help='Selected scheme for calculations')
args = parser.parse_args()

def fix_protonated_nitrogen(mol):
    """Fix protonated nitrogen atoms in a molecule."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 7 and atom.GetExplicitValence() == 4:  # Nitrogen with 4 bonds
            atom.SetFormalCharge(1)  # Set formal charge to +1
    return mol

def convert_sdf_file(args):
    """Helper function to process a single SDF file in parallel."""
    sdf_fn, storage, _type, sel_indx = args
    path = os.path.dirname(os.path.abspath(sdf_fn))
    lig = path.split('/')[-1]
    scheme = path.split('/')[-2]
    if storage is None:
        output_dir = os.path.join(path, 'PDBs')
    else:
        print ('Data will be temporarily stored in /anvil/scratch/x-ellanguyen')
        output_dir = os.path.join(storage, scheme, lig, 'PDBs')
    os.makedirs(output_dir, exist_ok=True)

    # Read molecules with sanitization disabled
    molecules = Chem.SDMolSupplier(sdf_fn, sanitize=False, removeHs=False)
    if not molecules:
        print(f"Warning: No valid molecules found in {sdf_fn}")
        return

    sel_indx = set(sel_indx) if sel_indx is not None else set(range(len(molecules)))

    for i, mol in enumerate(molecules):
        if mol is None or i not in sel_indx:
            continue

        # Fix protonated nitrogen atoms
        mol = fix_protonated_nitrogen(mol)

        # Re-enable sanitization to ensure chemical validity
        try:
            Chem.SanitizeMol(mol)
        except Exception as e:
            print(f"Error sanitizing molecule {i} in {sdf_fn}: {e}")
            continue

        output_fn = os.path.join(output_dir, f"{i:04d}.{_type}")

        try:
            if _type == 'pdb':
                Chem.MolToPDBFile(mol, output_fn)
            elif _type == 'mol2':
                Chem.MolToMolFile(mol, output_fn)
            else:
                raise ValueError("Unsupported output format. Use 'pdb' or 'mol2'.")
        except Exception as e:
            print(f"Error processing {sdf_fn}, molecule {i}: {e}")

    print(f"Completed: {sdf_fn}")

def convert_multiple_sdf(sdf_files, storage = None, _type='pdb', sel_indx=None, num_workers=None):
    """
    Convert multiple SDF files in parallel using RDKit.

    Parameters
    ----------
    sdf_files : list[str]
        List of SDF file paths to process.
    _type : str, optional
        Output file format ('pdb' or 'mol2'). Default is 'pdb'.
    sel_indx : list[int] or None, optional
        Indices of selected conformations. If None, all conformations are processed.
    num_workers : int, optional
        Number of parallel processes. Default uses all available CPUs.

    Returns
    -------
    None
        Writes files containing molecules' conformations from AlGDock POSE prediction.
    """
    num_workers = num_workers or min(cpu_count(), len(sdf_files))

    args_list = [(sdf_fn, storage, _type, sel_indx) for sdf_fn in sdf_files]

    with Pool(num_workers) as pool:
        pool.map(convert_sdf_file, args_list)

    print(f"Processed {len(sdf_files)} SDF files in parallel using {num_workers} workers.")

# Define docking schemes
schemes = ['Docking', 'Full_Xtal', 'Random_Xtal']

# Validate scheme index
if args.sel_scheme < 0 or args.sel_scheme >= len(schemes):
    print(f"Error: Invalid selection ({args.sel_scheme}). Choose between 0-{len(schemes)-1}.")
    sys.exit(1)

# Assign scheme
sel_scheme = args.sel_scheme
print(f'Working on {schemes[sel_scheme]} scheme')

# Timing start
time_start = time.time()

# Find SDF files
target_dir = os.path.abspath(os.path.join('POSES', schemes[sel_scheme]))
sdf_fns = glob.glob(target_dir + '/*/*.sdf')
storage = '/anvil/scratch/x-ellanguyen/Targets/Extracted_data/POSES'
# Convert SDF files in parallel
convert_multiple_sdf(sdf_fns, storage, _type="pdb", sel_indx=None, num_workers=5)

# Timing end
time_end = time.time()
print(f'Job took {(time_end - time_start) / 60:.2f} minutes')
print('Done!')
