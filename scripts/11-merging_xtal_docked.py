import glob
import os
import gzip
import argparse

# ------------------------- Argument Parsing ------------------------- #
parser = argparse.ArgumentParser(description='Merge xtal minimized and docked poses for selected ligands.')
parser.add_argument('--xtal_minimized_dir', default='xtal_minimized', help='Directory containing minimized crystal structures.')
parser.add_argument('--docked_dir', default='dock6', help='Directory containing docked poses.')
parser.add_argument('--discard', nargs='+', default=None, help='Ligand codes (3 uppercase letters) to discard, e.g., EAA.')
parser.add_argument('--select_keys', nargs='+', default=None, help='Select specific ligand groups to process. Default is all.')
parser.add_argument('--rec_name', default='Mpro', help='Name prefix of the receptor/target.')
args = parser.parse_args()

# ------------------------- Setup Directories ------------------------- #
docked_dir = os.path.abspath(args.docked_dir)
xtal_minimized_dir = os.path.abspath(args.xtal_minimized_dir)

# Define libraries to process
if args.select_keys:
    libs = list(args.select_keys)
else:
    libs = [
        os.path.basename(d)
        for d in glob.glob(os.path.join(docked_dir, '*'))
        if os.path.basename(d).startswith(f'{args.rec_name}')
    ]

# Gather ligand directories
ligs_dirs = []
for lib in libs:
    ligs_dirs.extend(glob.glob(os.path.join(docked_dir, lib, '*')))

# Discard list
discards = set(args.discard) if args.discard else set()

# ------------------------- Processing Ligands ------------------------- #
for lig_dir in ligs_dirs:
    lig = os.path.basename(lig_dir)
    lib = os.path.basename(os.path.dirname(lig_dir))

    if lig in discards:
        continue

    xtal_docked_fns = glob.glob(os.path.join(lig_dir, '*.mol2.gz'))

    for xtal_docked_fn in xtal_docked_fns:
        name = os.path.basename(xtal_docked_fn)

        # Skip if it is already a combined xtal- file
        if name.startswith('xtal-'):
            continue

        xtal_minimized_fn = os.path.join(xtal_minimized_dir, lib, lig, name)
        out_filename = os.path.join(lig_dir, f'xtal-{name[:-3]}')
        out_gz_filename = out_filename + '.gz'

        if os.path.isfile(out_gz_filename):
            # If merged file exists, check how many models are inside
            with gzip.open(out_gz_filename, 'rt') as combined:
                models = combined.read().strip().split('########## Name:')
            models.pop(0)  # remove header
            if len(models) > 1:
                os.rename(out_gz_filename, xtal_docked_fn)

        else:
            # Merge xtal minimized and docked files
            with gzip.open(xtal_minimized_fn, 'rt') as f_xtal:
                mol2_xtal = f_xtal.read()
            with gzip.open(xtal_docked_fn, 'rt') as f_docked:
                mol2_docked = f_docked.read()

            merged_content = mol2_xtal + mol2_docked

            # Save and compress
            with open(out_filename, 'w') as f_out:
                f_out.write(merged_content)
            os.system(f'gzip -f {out_filename}')

