#!/usr/bin/env python3
import os, sys, json, time, argparse, pickle as pkl
import numpy as np
import pandas as pd
import h5py

# --- locate ../scripts so we can import ALGDOCK ---
try:
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:
    BASE_DIR = os.getcwd()

dir_scripts = os.path.abspath(os.path.join(BASE_DIR, 'AlGDock'))
if dir_scripts not in sys.path:
    sys.path.insert(1, dir_scripts)

# Import ranking module
try:
    import ranking as fts
except Exception as e:
    raise ImportError(f"Failed to import 'ranking' from {dir_scripts}: {e}")

# ------------------------ CLI ------------------------
parser = argparse.ArgumentParser(
    description='Ranking binding poses predicted by AlGDock'
)
parser.add_argument(
    '--type_ranking',
    type=str,
    choices=['lowest_en', 'cluster_based'],
    required=True,
    help='Ranking method'
)
parser.add_argument(
    '--sel_scheme',
    type=int,
    choices=[0, 1, 2],
    default=0,
    help='Index in [Docking, Full_Xtal, Random_Xtal]'
)
parser.add_argument(
    '--energies',
    type=float,
    nargs='+',
    default=[6.0, 4.0, 2.0, 1.0, 1e-5],
    help='Energy cutoffs; default: 6 4 1 1e-5'
)
parser.add_argument(
    '--threshold_clustering',
    type=float,
    default=None,
    help='RMSD threshold for clustering (required when --type_ranking cluster_based)'
)
parser.add_argument(
    '--workdir',
    type=str,
    default='/home/tnguyen/Extracted_data',
    help='Working directory that contains analysis/*'
)
parser.add_argument(
    '--medoid_based',
    type=bool, 
    default=False, 
    help='Using medoid based method or lowest score for selecting presentatives from clusters'
)
parser.add_argument(
    '--include_E',
    type=bool,
    default=True,
    help='In case the compounds E included in ranking'
)
args = parser.parse_args()

# ------------------ helpers & IO ---------------------
def convert_ndarray_to_list(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, dict):
        return {k: convert_ndarray_to_list(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [convert_ndarray_to_list(x) for x in obj]
    return obj

def load_rmsd_matrix(file_name):
    """
    Loads RMSD matrices from an HDF5 file into a dict {xtal_name: condensed_RMSD_1D_numpy_array}
    """
    rmsd_matrix = {}
    with h5py.File(file_name, 'r') as h5:
        for xtal in h5.keys():
            arr = np.asarray(h5[xtal][:])
            # Support both stored condensed 1D and full square NxN
            if arr.ndim == 2 and arr.shape[0] == arr.shape[1]:
                # Convert square to condensed form expected by downstream funcs if needed
                # Keep square if fts expects square; here we pass dict as-is to fts
                rmsd_matrix[xtal] = arr
            else:
                rmsd_matrix[xtal] = arr
    return rmsd_matrix

# ------------------ main script ----------------------
time_start = time.time()

# Ensure workdir exists
if not os.path.isdir(args.workdir):
    raise FileNotFoundError(f"--workdir not found: {args.workdir}")
os.chdir(args.workdir)

schemes = ['Docking', 'Full_Xtal', 'Random_Xtal']
sel_scheme = args.sel_scheme
scheme_name = schemes[sel_scheme]
dt_dir = os.path.join('analysis', scheme_name)

# Load core data
def _pkl(path):
    return pkl.load(open(path, 'rb'), encoding='latin1')

if args.include_E:
    tag = '_ABCE'
else:
    tag = ''

score = _pkl(os.path.join(dt_dir, f'extracted_E{tag}.pkl'))
CD_data = _pkl(os.path.join(dt_dir, f'extracted_confs{tag}.pkl'))
bpmfs = _pkl(os.path.join(dt_dir, f'extracted_B{tag}.pkl'))
R_w   = _pkl(os.path.join('weights', 'MSM_weights_per_snapshots.pkl'))
snaps = _pkl(os.path.join(dt_dir, f'extracted_corresponding_snaps{tag}.pkl'))

xtals = list(score.keys())
if not xtals:
    raise ValueError("Empty 'score' dictionary—no xtals found.")

# Flexible FF key discovery from the first xtal available
probe_xtal = xtals[0]
FFs = list(score[probe_xtal].keys())
# Drop RMSD-like fields if present
for kdrop in ('rmsd', 'spyrmsd'):
    if kdrop in FFs:
        FFs.remove(kdrop)

# Select only OpenMM FFs (fallback to all if none match)
selects = [k for k in FFs if 'OpenMM' in k]
if not selects:
    selects = FFs[:]  # fallback

energies = list(args.energies)
# For printing later: map 1e-5 -> 0 for the last level, but keep computation numeric
energies_print = energies[:]
if abs(energies_print[-1] - 1e-5) < 1e-12:
    energies_print[-1] = 0

counts = None
ranks = None
top_ranking_poses = None
snaps_corr = None

if args.type_ranking == 'lowest_en':
    # Returns: deltaG_pose, scores, counts, ranks, native, top_ranking_poses, snaps_corr
    deltaG_pose, _, counts, ranks, xtal_dic, _, top_ranking_poses, snaps_corr = fts.ranking_based_lowest_energy(
        score, bpmfs, snaps, CD_data, R_w,
        type_rmsd='spyrmsd',
        en_range=energies,
        to_Show=10
    )

    if args.include_E:
        tag = '.abce'
    else:
        tag = ''

    # Save a compact pkl for downstream reuse (only once)
    out_pkl = os.path.join('analysis', scheme_name, f'lowest_pose-specific_BPMF-scores_rmsds_ifps{tag}.pkl')
    if not os.path.isfile(out_pkl):
        valid_indexes = fts.extract_notinf_ind(score)
        sel_ffs = list(valid_indexes[probe_xtal].keys())
        score_data = {xtal: {ff: {} for ff in sel_ffs} for xtal in xtals}
        for xtal in deltaG_pose:
            for ff in sel_ffs:
                score_data[xtal][ff]['score'] = deltaG_pose[xtal][ff]
        score_data['valid_indx'] = valid_indexes
        with open(out_pkl, 'wb') as f:
            pkl.dump(score_data, f, protocol=2)
        print('Data saved:', out_pkl)

elif args.type_ranking == 'cluster_based':
    if args.threshold_clustering is None:
        raise ValueError("Please provide --threshold_clustering for cluster_based ranking.")
    if args.include_E:
        tag = '.abce'
    else:
        tag = ''
    rmsd_fn = os.path.join('analysis', scheme_name, f'full_rmsd_matrix{tag}.h5')
    if not os.path.isfile(rmsd_fn):
        raise FileNotFoundError(f"RMSD matrix file not found: {rmsd_fn}")

    rmsd_matrix = load_rmsd_matrix(rmsd_fn)
    # Returns: counts, ranks, top_ranking_poses, snaps_corr, data_save
    counts, ranks, xtal_dic, top_ranking_poses, snaps_corr, data_save = fts.ranking_based_clusters(
        score, bpmfs, snaps, CD_data, rmsd_matrix, R_w,
        type_rmsd='spyrmsd',
        d_threshold=float(args.threshold_clustering),
        to_show=10,
        en_range=energies,
        medoid=args.medoid_based, 
        w_medoid = False     # Use weighted medoid
    )
    if args.medoid_based:
        medoid_based = '_w-medoid'
    else:
        medoid_based = '_wo-medoid'

    out_pkl = os.path.join('analysis', scheme_name, f'cluster_based-scores_rmsds_{args.threshold_clustering}{medoid_based}{tag}.pkl')
    with open(out_pkl, 'wb') as f:
        pkl.dump(data_save, f, protocol=2)
    print('Data saved:', out_pkl)
else:
    # argparse requires one of the choices, so this is unreachable—kept for safety
    raise ValueError("--type_ranking must be one of ['lowest_en', 'cluster_based'].")

# ------------------ summary table & JSON ------------------
if counts is None or ranks is None:
    raise RuntimeError("Internal error: counts/ranks not computed.")

total = len(xtals)
if total == 0:
    raise ValueError("No xtals to summarize.")

# Build per-FF success rates dataframe
data = {ff: [round(c / total, 3) for c in counts[ff]] for ff in selects}
df = pd.DataFrame(data, index=energies_print).T

dic_data = {
        'general_ranking': {'counts': counts, 'ranking': ranks, 'xtal_ranking': xtal_dic},
    'top_ranking_poses': top_ranking_poses,
    'snaps_corr_top_poses': snaps_corr
}
dic_data = convert_ndarray_to_list(dic_data)

# Ensure output dirs
out_root = os.path.join('ranking_poses', scheme_name)
os.makedirs(out_root, exist_ok=True)

if args.type_ranking == 'cluster_based':
    base = f'{args.type_ranking}_{args.threshold_clustering}{medoid_based}'
else:
    base = args.type_ranking

if args.include_E:
    tag = '.abce'
else:
    tag = ''

csv_fn  = os.path.join(out_root, f'{base}{tag}.csv')
json_fn = os.path.join(out_root, f'{base}{tag}.json')

df.to_csv(csv_fn, index=True)
with open(json_fn, 'w') as f:
    json.dump(dic_data, f, indent=4)

time_end = time.time()
print(f'Job took {(time_end - time_start) / 60:.2f} minutes')
print('Wrote:', csv_fn)
print('Wrote:', json_fn)
print('Done!')

