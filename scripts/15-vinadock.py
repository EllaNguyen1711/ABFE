import os
import pickle as pkl
import pandas as pd
import glob
import time
import argparse
import numpy as np
from multiprocessing import Pool

# === Argument Parser ===
parser = argparse.ArgumentParser(description='Vina Docking')

parser.add_argument('--in_prot_dir', default='VinaDock/receptors', type=str, help='Input directory of receptors for docking')
parser.add_argument('--in_lig_dir', default='VinaDock/ligands/Mpro.active.E__', type=str, help='Input directory of ligands for docking')
parser.add_argument('--in_prot_list', nargs='+', type=str, default=None, help='Optional list of specific receptor files')
parser.add_argument('--in_lig_list', nargs='+', type=str, default=None, help='Optional list of specific ligand files')

parser.add_argument('--prepare', choices=['ligand', 'protein'], default=None, help='Whether to prepare ligands or proteins')
parser.add_argument('--protein', default='receptor/3-models/pdb_wH', type=str, help='Directory of protein PDBs for preparing PDBQT')
parser.add_argument('--ligand', default='ligand/dock_in', type=str, help='Directory of ligand MOL2s for preparing PDBQT')
parser.add_argument('--box', nargs=6, type=float, default=None, help='Box info [x y z a b c], where x/y/z are center coords and a/b/c are box size')
parser.add_argument('--boxname', default='mpro', help='Name of box config file')
parser.add_argument('--docking', action='store_true', help='Enable docking')
parser.add_argument('--num_samp', type=int, default=50, help='Number of samples (poses) to collect')
parser.add_argument('--outdir', type=str, default='VinaDock/docked/Mpro.active.E__', help='Output directory')
parser.add_argument('--outfn', type=str, default=None, help='Optional specific output file name')

args = parser.parse_args()

start = time.time()

print("Parsed Arguments:")
for k, v in vars(args).items():
    print(f"  {k}: {v}")

# === Preparation ===

def run_preparation(args_):
    if len(args_) == 2:
        ligand_fn, out_fn = args_
        if not os.path.isfile(out_fn):
            os.system(f"mk_prepare_ligand.py -i {ligand_fn} -o {out_fn}")
    elif len(args_) == 4:
        path2rec, path2pdbqt, dims, center = args_
        if not os.path.isfile(path2pdbqt):
            os.system(
                f"mk_prepare_receptor.py --read_pdb {path2rec} -o {path2pdbqt} -p -j -g "
                f"--box_size {dims[0]} {dims[1]} {dims[2]} "
                f"--box_center {center[0]} {center[1]} {center[2]}"
            )
    else:
        print(" WRONG INPUTs! Expected 2 or 4 arguments.")

def run_docking(args_):
    rec, lig, config_box, num_samp, outfn = args_
    if not os.path.isfile(outfn):
        os.system(f'vina --receptor {rec} --ligand {lig} --config {config_box} --num_modes={num_samp} --out {outfn}')

def run_multiprocess(func, tasks, num_workers=8):
    with Pool(processes=num_workers) as pool:
        pool.map(func, tasks)

# === Ligand/Protein Preparation ===

if args.prepare == 'ligand':
    ligands = glob.glob(os.path.join(args.ligand, '*.mol2'))
    if len(ligands) == 0:
        ligands = glob.glob(os.path.join(args.ligand, '*', '*.mol2'))

    ligpre_tasks = []
    for lig in ligands:
        name = os.path.basename(lig).split('.')[0]
        basedir = os.path.dirname(lig).split('/')[-1]
        if basedir != 'dock_in':
            outdir = os.path.join(args.in_lig_dir, basedir)
            os.makedirs(outdir, exist_ok=True)
            outfn = os.path.join(outdir, name + '.pdbqt')
        else:
            outfn = os.path.join(args.in_lig_dir, name + '.pdbqt')
        
        if not os.path.isfile(outfn):
            ligpre_tasks.append((lig, outfn))

    run_multiprocess(run_preparation, ligpre_tasks)

if args.prepare == 'protein':
    proteins = glob.glob(os.path.join(args.protein, '*.pdb'))
    recpre_tasks = []
    box = np.array(args.box) if args.box else np.array([15, 15, 15, 15, 15, 15])
    for prot in proteins:
        rec_name = os.path.basename(prot).split('.')[0]
        outfn = os.path.join(args.in_prot_dir, rec_name)
        box_size = box[3:]
        box_center = box[:3]
        recpre_tasks.append((prot, outfn, box_size, box_center))

    run_multiprocess(run_preparation, recpre_tasks)

# === Docking ===

if args.docking:
    box = np.array(args.box) if args.box else np.array([15, 15, 15, 15, 15, 15])
    box_config = (
        f"center_x = {box[0]}\n"
        f"center_y = {box[1]}\n"
        f"center_z = {box[2]}\n"
        f"size_x = {box[3]}\n"
        f"size_y = {box[4]}\n"
        f"size_z = {box[5]}"
    )
    grid_fn = os.path.join(args.in_prot_dir, f'{args.boxname}.adt.box.txt')
    with open(grid_fn, 'w') as f:
        f.write(box_config)

    vina_ligs = glob.glob(os.path.join(args.in_lig_dir, '*.pdbqt'))
    if len(vina_ligs) == 0:
        vina_ligs = glob.glob(os.path.join(args.in_lig_dir, '*', '*.pdbqt'))
        if len(vina_ligs) == 0:
            raise ValueError("No ligand PDBQT files found")

    vina_recs = glob.glob(os.path.join(args.in_prot_dir, '*.pdbqt'))

    total = 0
    for lig in vina_ligs:
        docking_tasks = []
        name_lig = os.path.basename(lig).split('.')[0]
        lib = os.path.dirname(lig).split('/')[-1]
        outdir = os.path.join(args.outdir, lib, name_lig) if lib != 'ligands' else os.path.join(args.outdir, name_lig)
        os.makedirs(outdir, exist_ok=True)

        for rec in vina_recs:
            name_rec = os.path.basename(rec).split('.')[0]
            docked_fn = os.path.join(outdir, name_rec + '.pdbqt')
            if not os.path.isfile(docked_fn):
                docking_tasks.append((rec, lig, grid_fn, args.num_samp, docked_fn))
                total += 1

        run_multiprocess(run_docking, docking_tasks)

    end = time.time()
    duration = (end - start) / 60
    print(f"Docking completed: {total} jobs")
    print(f"Total time: {duration:.2f} minutes")

