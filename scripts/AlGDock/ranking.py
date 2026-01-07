import numpy as np
import concurrent.futures
from scipy.spatial.distance import cdist
from sklearn.cluster import AgglomerativeClustering as hierarchy
from sklearn.cluster import AgglomerativeClustering
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, fcluster
import math 
import h5py as h5
import spyrmsd
from spyrmsd import io, rmsd
import os
import multiprocessing as mp
from itertools import combinations, islice

# === Shared globals for multiprocessing RMSD ===
_coords = None
_anum = None
_adj = None

def _init_worker(coords, anum, adj):
    global _coords, _anum, _adj
    _coords = coords
    _anum = anum
    _adj = adj

def compute_rmsd_pair(i, j):
    try:
        value = rmsd.symmrmsd(_coords[i], _coords[j], _anum, _anum, _adj, _adj)
        return value * 0.1
    except Exception as e:
        print(f"Error computing RMSD between conf {i} and {j}: {e}")
        return np.nan

def serial_PairwiseSPYRMSD(poses_fn):
    mols = io.loadallmols(poses_fn)
    if not mols:
        raise ValueError("Error: No molecules loaded from the SDF file.")

    for mol in mols:
        mol.strip()

    coords = [mol.coordinates for mol in mols]
    anum = mols[0].atomicnums
    adj = mols[0].adjacency_matrix

    for mol in mols:
        if not np.array_equal(mol.atomicnums, anum):
            raise ValueError("Atomic numbers do not match across valid conformations.")

    n_confs = len(coords)
    rmsd_matrix_flat = []
    for i in range(n_confs):
        for j in range(i + 1, n_confs):
            try:
                val = rmsd.symmrmsd(coords[i], coords[j], anum, anum, adj, adj)
                rmsd_matrix_flat.append(val * 0.1) #nm as the unit
            except Exception as e:
                print(f"Error computing RMSD between conf {i} and {j}: {e}")
                rmsd_matrix_flat.append(np.nan)

    return np.array(rmsd_matrix_flat)

def multiprocess_PairwiseSPYRMSD(poses_fn):
    mols = io.loadallmols(poses_fn)
    if not mols:
        raise ValueError("Error: No molecules loaded from the SDF file.")

    for mol in mols:
        mol.strip()

    coords = [mol.coordinates for mol in mols]
    anum = mols[0].atomicnums
    adj = mols[0].adjacency_matrix

    for mol in mols:
        if not np.array_equal(mol.atomicnums, anum):
            raise ValueError("Atomic numbers do not match across valid conformations.")

    n_confs = len(coords)
    pairs = list(combinations(range(n_confs), 2))

    with mp.get_context("spawn").Pool(
        processes=min(4, mp.cpu_count()),
        initializer=_init_worker,
        initargs=(coords, anum, adj)
    ) as pool:
        rmsd_matrix_flat = pool.starmap(compute_rmsd_pair, pairs)

    return np.array(rmsd_matrix_flat)

def process_rmsd_matrix(args):
    xtal, sdf, multi = args
    try:
        if multi:
            rmsd_mat = multiprocess_PairwiseSPYRMSD(sdf)
        else:
            rmsd_mat = serial_PairwiseSPYRMSD(sdf)
        print(f"RMSD matrix calculation done for {xtal}")
        return (xtal, rmsd_mat)
    except Exception as e:
        print(f"Error computing RMSD for {xtal}: {e}")
        return (xtal, None)

def chunked_iterable(iterable, size):
    it = iter(iterable)
    while chunk := list(islice(it, size)):
        yield chunk

def cal_rmsd_matrix(dic_fns, output, multi_rmsd=True, num_workers=4, chunk_size=10, overwrite = False):
    """
    Calculates RMSD matrices in chunks and writes them to HDF5 immediately.
    Parameters:
    - dic_fns: dict mapping xtal -> sdf path
    - output: HDF5 file path
    - multi_rmsd: True = parallel RMSD calculation per xtal; False = use outer multiprocessing instead
    - num_workers: number of parallel xtal jobs (if multi_rmsd=False)
    - chunk_size: systems per chunk (only applies to outer multiprocessing)
    """
    in_xtals = list(dic_fns.keys())
    
    if os.path.isfile(output):
        if not overwrite:
            with h5.File(output, "a") as check:
                xtals = [xtal for xtal in in_xtals if xtal not in check or check[xtal].size == 0]
                print ('RMSD matrix calculation for systems not done yet!')
    else:
        xtals = in_xtals.copy()
        print ('RMSD matrix calculation for all systems!')
                
    tasks = [(xtal, dic_fns[xtal], multi_rmsd) for xtal in xtals]
    written_xtals = []

    if multi_rmsd:
        # Run serial loop over systems, but allow each RMSD calculation to use its own Pool
        for xtal, sdf, _ in tasks:
            xtal, rmsd_mat = process_rmsd_matrix((xtal, sdf, True))
            if rmsd_mat is not None:
                with h5.File(output, "a") as f:
                    if xtal in f:
                        if overwrite:
                            del f[xtal]
                        else:
                            continue

                    f.create_dataset(xtal, data=rmsd_mat)
                    written_xtals.append(xtal)
                    print(f"Written {xtal} to HDF5")
            else:
                print(f"Skipped {xtal} due to RMSD error.")
    else:
        # Outer multiprocessing on xtals, use serial RMSD inside
        for chunk in chunked_iterable(tasks, chunk_size):
            with mp.get_context("spawn").Pool(processes=num_workers) as pool:
                results = pool.map(process_rmsd_matrix, chunk)
            with h5.File(output, "a") as f:
                for xtal, rmsd_mat in results:
                    if rmsd_mat is not None:
                        if xtal in f:
                            if overwrite:
                                del f[xtal]
                            else:
                                continue

                        f.create_dataset(xtal, data=rmsd_mat)
                        written_xtals.append(xtal)
                        print(f"Written {xtal} to HDF5")
                    else:
                        print(f"Skipped {xtal} due to RMSD error.")

    return written_xtals

def _cluster_samples(rmsd_flat, valid_indx, distance_threshold=0.25):
    """
    Clusters samples using Agglomerative Clustering with a precomputed triangular RMSD matrix.

    Parameters:
    - rmsd_flat: 1D NumPy array, flattened upper-triangle of pairwise RMSD matrix.
    - n_confs: int, number of conformations (used to determine full matrix size).
    - distance_threshold: float, the distance threshold (in nm) for clustering.

    Returns:
    - assignments: NumPy array of cluster labels for each conformation.
    """
    # Perform hierarchical clustering directly on the triangular distance matrix
    linkage_matrix = linkage(rmsd_flat, method="complete")  # Other options: 'ward', 'single', 'average'

    # Assign clusters based on the threshold distance
    assignments = fcluster(linkage_matrix, distance_threshold, criterion='distance')
    assignments = assignments[valid_indx]
    
    return assignments

def find_medoids(rmsd_matrix, valid_indx, rmsd_u, d_threshold = 0.1, distance_metric='precomputed'):
    """
    Identifies medoids for clusters using a pairwise RMSD matrix.

    Parameters:
    - rmsd_matrix: 1D NumPy array, triangular pairwise RMSD matrix.
    - rmsd_u: 1D NumPy array, RMSD values of each conformation against the reference (crystal pose).
    - distance_metric: str, distance metric for pairwise computation (default: 'precomputed').

    Returns:
    - medoid_dict: Dictionary mapping cluster IDs to medoid information.
    - assignments: Cluster assignments for each input.
    """
    rmsd_matrix = np.array(rmsd_matrix)
    rmsd_u = np.array(rmsd_u)

    if len(valid_indx) != len(rmsd_u):
        raise ValueError("WRONG INPUT DATA, len(valid_indx) not matching to len(rmsd_u)")

    rmsd_matrix_full = squareform(rmsd_matrix)
    valid_rmsd_matrix = rmsd_matrix_full[np.ix_(valid_indx, valid_indx)]
    assignments = _cluster_samples(rmsd_matrix, valid_indx, d_threshold)

    medoid_dict = {}
    unique_clusters = np.unique(assignments)

    for cluster_id in unique_clusters:
        cluster_indices_filtered = np.where(assignments == cluster_id)[0]
        cluster_rmsd_matrix = valid_rmsd_matrix[np.ix_(cluster_indices_filtered, cluster_indices_filtered)]
        sum_distances = np.sum(cluster_rmsd_matrix, axis=1)
        medoid_idx_within_cluster = np.argmin(sum_distances)
        medoid_idx = cluster_indices_filtered[medoid_idx_within_cluster]

        medoid_dict[cluster_id] = {
            "medoid_index": medoid_idx,
            "medoid_value": rmsd_u[medoid_idx]
        }

    return medoid_dict, assignments

R = 8.3144621  # J/mol/K
T_TARGET = 300
KB = R / 4184  # kcal/mol/K

def find_weighted_medoid(rmsd_matrix, valid_indx, rmsd_u, R_w, snaps_u, pose_bpmfs, d_threshold=0.1, distance_metric='precomputed'):
    """
    Identifies medoids for clusters using a pairwise RMSD matrix and Boltzmann-weighted binding site energies.

    Parameters:
    - rmsd_matrix: 1D NumPy array, condensed pairwise RMSD matrix.
    - valid_indx: list of indices of valid poses (global indices).
    - rmsd_u: 1D NumPy array, RMSD values (same length as valid_indx).
    - R_w: dict, maps binding site ID to its weight.
    - snaps_u: list of pose identifiers (same length as valid_indx).
    - pose_bpmfs: 1D NumPy array, pose BPMFs (same length as valid_indx).
    - d_threshold: float, clustering threshold.
    - distance_metric: str, default 'precomputed' (not used currently).

    Returns:
    - medoid_dict: Dictionary mapping cluster IDs to medoid pose info.
    - assignments: Cluster assignments for each pose.
    """
    rmsd_matrix = np.array(rmsd_matrix)
    rmsd_u = np.array(rmsd_u)

    if len(valid_indx) != len(rmsd_u):
        raise ValueError("WRONG INPUT DATA: len(valid_indx) does not match len(rmsd_u)")

    rmsd_matrix_full = squareform(rmsd_matrix)
    valid_rmsd_matrix = rmsd_matrix_full[np.ix_(valid_indx, valid_indx)]

    # Cluster poses
    assignments = _cluster_samples(rmsd_matrix, valid_indx, d_threshold)
    unique_clusters = np.unique(assignments)

    medoid_dict = {}

    for cluster_id in unique_clusters:
        cluster_indices = np.where(assignments == cluster_id)[0]

        min_score = float('inf')
        best_pose_idx = None

        for i_idx in cluster_indices:
            numerator = 0.0
            denominator = 0.0

            for j_idx in cluster_indices:
                binding_site_id = snaps_u[j_idx][0][:-2]
                weight_j = R_w[binding_site_id]
                energy_j = pose_bpmfs[j_idx]
                boltzmann_weight = weight_j * np.exp(-energy_j / (KB * T_TARGET))

                numerator += boltzmann_weight * valid_rmsd_matrix[i_idx, j_idx]
                denominator += boltzmann_weight

            score = numerator / denominator if denominator != 0 else float('inf')
            if score < min_score:
                min_score = score
                best_pose_idx = i_idx

        medoid_dict[cluster_id] = {
            'medoid_index': best_pose_idx,  # return valid index here
            'medoid_value': rmsd_u[best_pose_idx]
        }

    return medoid_dict, assignments

def find_highest_score_within_clusters(rmsd_matrix, valid_indx, rmsd_u, d_threshold, scores):
    """
    Finds the highest-scored (lowest value) pose within each RMSD cluster.

    Parameters:
    - rmsd_matrix: 1D NumPy array, condensed pairwise RMSD matrix.
    - valid_indx: 1D NumPy array, valid indexes after removing invalid scores.
    - rmsd_u: 1D NumPy array, RMSD values vs reference.
    - d_threshold: float, distance cutoff for clustering.
    - scores: 1D NumPy array, scores of valid poses (same length as valid_indx).

    Returns:
    - highest_sc: dict mapping cluster IDs to highest score info.
    - assignments: cluster assignments for each input.
    """
    rmsd_matrix = np.array(rmsd_matrix)
    rmsd_u = np.array(rmsd_u)
    scores = np.array(scores)

    if len(valid_indx) != len(rmsd_u):
        raise ValueError("WRONG INPUT DATA: len(valid_indx) does not match len(rmsd_u)")

    assignments = _cluster_samples(rmsd_matrix, valid_indx, d_threshold)

    highest_sc = {}
    unique_clusters = np.unique(assignments)

    for cluster_id in unique_clusters:
        cluster_indices_filtered = np.where(assignments == cluster_id)[0]
        sc_filtered = scores[cluster_indices_filtered]
        best_idx_in_cluster = np.argmin(sc_filtered)

        global_idx = cluster_indices_filtered[best_idx_in_cluster]
        rmsd_value = float(rmsd_u[global_idx])
        best_score = float(scores[global_idx])
        original_idx = int(valid_indx[global_idx])

        highest_sc[cluster_id] = {
            "highestsc_indx": global_idx,  # index in original dataset
            "rmsd": rmsd_value,
            "score": best_score
        }

    return highest_sc, assignments

# === Shared globals for ALGDOCK RANKING ===
R = 8.3144621  # J/mol/K
T_TARGET = 300
KB = R / 4184  # kcal/mol/K

def calculate_cluster_score(assignments, scores):
    """
    Calculate average weight for each cluster.

    Parameters:
    - assignments: List of cluster assignments.
    - scores: List of poses' score 

    Returns:
    - cluster_sc: Dictionary mapping cluster IDs to scores.
    """
    R = 8.3144621  # J/mol/K
    T_TARGET = 300
    B = R / 4184  # kcal/mol/K

    unique_clusters = np.unique(assignments)
    cluster_sc = {cluster_id: None for cluster_id in unique_clusters}

    denominator = 0
    for i, a in enumerate(assignments):
        denominator += np.exp(-scores[i]/(KB*T_TARGET))
        
    for cluster_id in unique_clusters:
        cluster_indices = [i for i, a in enumerate(assignments) if a == cluster_id]
        numerator = 0

        for ind in cluster_indices:
            numerator += np.exp(-scores[ind]/(KB*T_TARGET))

        # Avoid division by zero
        if denominator > 0:
            cluster_sc[cluster_id] = -KB * T_TARGET * np.log(numerator / denominator)
        else:
            cluster_sc[cluster_id] = float('inf')

    return cluster_sc


def get_indexes_of_the_lowest_numbers(numbers, n=10):
    """
    Returns indexes of the lowest n numbers.

    Parameters:
    - numbers: List of numbers to evaluate.
    - n: Number of lowest values to find.

    Returns:
    - lowest_indexes: List of indexes for the n lowest numbers.
    """
    return sorted(range(len(numbers)), key=lambda x: numbers[x])[:n]

def ranking_based_lowest_energy(score, bpmfs, snaps, configs, R_w, type_rmsd, to_Show, b='OpenMM_OBC2_MBAR', en_range=None, discards=None):
    """
    Calculates ranking of receptor-ligand poses based on scores.
    """
    R = 8.3144621  # J/mol/K
    T_TARGET = 300
    KB = R / 4184  # kcal/mol/K    
    
    xtals = score.keys()
    FFs = list(next(iter(score.values())).keys())  # Dynamically get force fields
    FFs = [ff for ff in FFs if ff not in ['rmsd', 'spyrmsd', 'ifp']]  # Remove RMSD fields
    
    ens = en_range if en_range else [8, 4, 2, 1E-5]
    counts = {ff: np.zeros(len(ens)) for ff in FFs}
    deltaG_pose, scores, ranks = {}, {}, {ff: {xtal: [] for xtal in xtals} for ff in FFs}
    xtal_dic = {ff: {xtal: [] for xtal in xtals} for ff in FFs}
    
    # Initialize native dictionaries
    native = {key: {xtal: {ff: [] for ff in FFs} for xtal in xtals} for key in ['native_configs', 'scores', 'rank']}
    top_ranking_poses = {xtal: {ff: [] for ff in FFs} for xtal in xtals}
    snaps_corr = {xtal: {ff: [] for ff in FFs} for xtal in xtals}
    
    for xtal in xtals:
        if discards and xtal in discards:
            continue
        deltaG_pose[xtal] = {key: [] for key in FFs}
        scores[xtal] = {ff: [] for ff in FFs}

        for ff in FFs:
            # print ('Working on {0} with ff {1}'.format(xtal, ff))
            raw_scores = np.array(score[xtal][ff])
            inf_nan_mask = np.isinf(raw_scores) | np.isnan(raw_scores)
            
            if inf_nan_mask.any():
                raw_scores = raw_scores[~inf_nan_mask]
                bpmf_updated = np.concatenate([np.array(b) for b in bpmfs[xtal][b]])[~inf_nan_mask].reshape(-1, 1)
                snaps_updated = np.concatenate([np.array(snap) for snap in snaps[xtal]])[~inf_nan_mask].reshape(-1, 1)
                rmsd_updated = np.array(score[xtal][type_rmsd])[~inf_nan_mask].reshape(-1, 1)
                configs_updated = [cfg for i, cfg in enumerate(configs[xtal]) if not inf_nan_mask[i]]
            else:
                bpmf_updated = np.concatenate([np.array(b) for b in bpmfs[xtal][b]]).reshape(-1, 1)
                snaps_updated = np.concatenate([np.array(snap) for snap in snaps[xtal]]).reshape(-1, 1)
                rmsd_updated = np.array(score[xtal][type_rmsd]).reshape(-1, 1)
                configs_updated = configs[xtal]
            
            ws = np.exp(-raw_scores/(R*T_TARGET)) # Should or should not / R*T_TARGET 
            native_mask = (rmsd_updated < 0.3).flatten()
            
            ## BUG
            #Normalize weight of each pose for the corresponding snapshot used for BPMF estimation of ligand "xtal"
            """
            ### OLOD CODE

            uniq_snapshots = set(snaps_updated.flatten())
            ws_updated = np.concatenate([
                np.array([ws[j] for j, p in enumerate(snaps_updated) if sn == p]) / sum(ws[snaps_updated.flatten() == sn])
                for sn in uniq_snapshots
            ]).reshape(-1, 1) #normalized weights each pose within a snapshot
            """
            ## FIXED    

            ws_updated = np.zeros_like(ws)
            snaps_flat = snaps_updated.flatten()
            
            for sn in np.unique(snaps_flat):
                mask = snaps_flat == sn
                ws_updated [mask] = ws[mask] / np.sum(ws[mask])

            sc = np.array([-KB * T_TARGET * (np.log(ws_updated[j]) + np.log(R_w[p[0][:-2]]) - bpmf_updated[j][0]) #kcal/mol
                      for j, p in enumerate(snaps_updated)])
            
            deltaG_pose[xtal][ff] = np.array(sc)
            scores[xtal][ff] = np.array(sc)
            scores[xtal][ff] = scores[xtal][ff] - np.min(scores[xtal][ff])  # Normalize scores
            
            if native_mask.any():
                native_scores = scores[xtal][ff][native_mask]
                native_coords = np.array(configs_updated)[native_mask]
                
                all_sorted_indices = np.argsort(scores[xtal][ff].flatten())
                native_ranks = np.where(np.isin(all_sorted_indices, np.where(native_mask)[0]))[0]
                
                sorted_indices = np.argsort(native_scores)
                native['native_configs'][xtal][ff] = native_coords[sorted_indices]
                native['scores'][xtal][ff] = native_scores[sorted_indices]
                native['rank'][xtal][ff] = native_ranks[sorted_indices]
            
            sorted_ranking_poses_indexes = get_indexes_of_the_lowest_numbers(sc.flatten(), to_Show)
            top_ranking_poses[xtal][ff] = [configs_updated[n] for n in sorted_ranking_poses_indexes]
            snaps_corr[xtal][ff] = [snaps_updated[n] for n in sorted_ranking_poses_indexes]
            
            min_native_score = scores[xtal][ff][native_mask].min() if native_mask.any() else np.inf
            ranks[ff][xtal] = np.sum(scores[xtal][ff][~native_mask] <= min_native_score)
            
            counts[ff] += np.array([np.any(native_mask & (scores[xtal][ff].flatten() < t * KB * T_TARGET)) for t in ens])
            xtal_dic[ff][xtal] = np.array([np.any(native_mask & (scores[xtal][ff].flatten() < t * KB * T_TARGET)) for t in ens])

    return deltaG_pose, scores, counts, ranks, xtal_dic, native,top_ranking_poses, snaps_corr

def extract_notinf_ind(score, ff_selects = None, discards = None):
    """
    Extract the valid indexes of data which is not inf.
    """
    xtals = list(score.keys())
    FFs = list(next(iter(score.values())).keys())  # Dynamically get force fields
    if ff_selects:
        FFs = [ff for ff in FFs if ff in ff_selects]  # Remove RMSD fields
    else:
        selects=[]

        for key in FFs:
            if 'OpenMM' in key:
                selects.append(key)
        FFs = [ff for ff in FFs if ff in selects]
    
    indexes = {}
    for xtal in xtals:
        if discards and xtal in discards:
            continue
        indexes[xtal] = {ff: [] for ff in FFs}
    
        for ff in FFs:
            # print ('Working on {0} with ff {1}'.format(xtal, ff))
            raw_scores = np.array(score[xtal][ff])
            valid_indices = np.where(~np.isinf(raw_scores))[0]
            indexes[xtal][ff] = valid_indices
    return indexes

def ranking_based_clusters(
    score, bpmfs, snaps, configs, rmsd_matrix, R_w, type_rmsd, d_threshold, to_show=10, 
    b='OpenMM_OBC2_MBAR', en_range=None, discards=None, medoid = False, w_medoid = False
):
    """
    Ranks receptor-ligand poses by score, identifies native configurations, 
    and returns statistics.

    Parameters:
    - score (dict): Scores for receptor-ligand pairs.
      Format: {xtal: {force_field: score_array}}.
    - bpmfs (dict): Binding potential of mean force values.
      Format: {xtal: {b: bpmf_array}}.
    - snaps (dict): Ligand snapshot coordinates during simulations.
      Format: {xtal: snaps_array}.
    - configs (dict): Ligand configurations (poses).
      Format: {xtal: list_of_configs}.
    - R_w (dict): Receptor snapshot weights.
    - type_rmsd (str): RMSD type (e.g., "rmsd", "spyrmsd").
    - to_show (int): Number of top-ranking poses to display.
    - b (str): Binding potential type. Default: 'OpenMM_OBC2_MBAR'.
    - en_range (list, optional): Energy thresholds. Default: None.
    - discards (list, optional): Excluded `xtal`. Default: None.
    - medoid (bool): Representative chosen based on medoid (True) or score (False). Default: False.

    Returns:
    - deltaG_pose: Dictionary of ΔG values for poses.
    - scores: Cluster scores for each xtal and force field.
    - counts: Threshold counts for native configurations.
    - ranks: Rank of native configurations.
    - native: Mask for native configurations.
    - top_ranking_poses: Top-ranked ligand configurations.
    - snaps_corr: Corresponding snapshots for top-ranked configurations.
    """
    R, T, KB = 8.3144621, 300, 8.3144621 / 4184
    xtals = list(score.keys())
    force_fields = [
        ff for ff in score[next(iter(score))] 
        if ff not in ["rmsd", "spyrmsd", "ifp"]
    ]
    thresholds = en_range if en_range else [8, 4, 2, 1, 1e-5]
    # Initialize outputs
    counts = {ff: np.zeros(len(thresholds)) for ff in force_fields}
    ranks = {ff: {x: [] for x in xtals} for ff in force_fields}
    xtal_dic = {ff: {x: [] for x in xtals} for ff in force_fields}
    top_ranking_poses = {x: {ff: [] for ff in force_fields} for x in xtals}
    snaps_corr = {x: {ff: [] for ff in force_fields} for x in xtals}
    data_save = {x: {ff: {} for ff in force_fields} for x in xtals}

    for xtal in xtals:
        if discards and xtal in discards:
            continue
        
        rmsd_mx = rmsd_matrix[xtal]
        for ff in force_fields:
            # print ('Working on {0} with ff {1}'.format(xtal, ff))
            # Filter out infinite scores
            inf_mask = np.isinf(score[xtal][ff])
            valid_indices = ~inf_mask
            valid_indx = np.where(~np.isinf(score[xtal][ff]))[0]
            ws = np.exp(-np.array(score[xtal][ff])[valid_indices]/(R*T)) # 
            bpmf_u = np.delete(np.concatenate(bpmfs[xtal][b]), inf_mask).reshape(-1, 1)
            snaps_u = np.delete(np.concatenate(snaps[xtal]), inf_mask).reshape(-1, 1)
            rmsd_u = np.delete(np.array(score[xtal][type_rmsd]), inf_mask).reshape(-1, 1)
            configs_u = [configs[xtal][i] for i in range(len(configs[xtal])) if i not in np.where(inf_mask)[0]]            
            
            ## BUG
            """
            #Normalize weight of each pose for the corresponding snapshot used for BPMF estimation of ligand "xtal"
            uniq_snapshots = set(snaps_u.flatten())
            ws_updated = np.concatenate([
                np.array([ws[j] for j, p in enumerate(snaps_u) if sn == p]) / sum(ws[snaps_u.flatten() == sn])
                for sn in uniq_snapshots
            ]).reshape(-1, 1) #normalized the weights of poses within a snapshot
            """

            ## FIXED

            ws_updated = np.zeros_like(ws)
            snaps_flat = snaps_u.flatten()

            for sn in np.unique(snaps_flat):
                mask = snaps_flat == sn
                ws_updated [mask] = ws[mask] / np.sum(ws[mask])

            # Pose scoring
            pose_bpmfs = [-KB * T * (np.log(ws_updated[j]) - bpmf_u[j][0]) for j, p in enumerate(snaps_u)] #eq. 7

            sc = [-KB * T * (np.log(ws_updated[j]) + np.log(R_w[p[0][:-2]]) - bpmf_u[j][0]) #kcal/mol, bpmf_u in KT unit
                      for j, p in enumerate(snaps_u)] # eq. 8

            # Clustering and medoid identification
            if medoid:
                if w_medoid:
                    print ('Use weighted medoid to pick representatives for clusters!')
                    medoid_dict, assignments = find_weighted_medoid(rmsd_mx, valid_indx, rmsd_u, R_w, snaps_u, pose_bpmfs, d_threshold)
                else:
                    print ('Use medoid to pick representatives for clusters!')
                    medoid_dict, assignments = find_medoids(rmsd_mx, valid_indx, rmsd_u, d_threshold)
            else:
                print ('Use lowest energy to pick representatives for clusters!')
                highest_sc, assignments = find_highest_score_within_clusters(rmsd_mx, valid_indx, rmsd_u, d_threshold, sc)


            # Cluster scoring
            cluster_sc = calculate_cluster_score(assignments, sc)
            

            # Collect cluster info
            cluster_info = {}
            if medoid:
                for cluster_id, medoid_data in medoid_dict.items():
                    cluster_info[cluster_id] = {
                        "medoid_index": valid_indx[medoid_data["medoid_index"]],
                        "score": cluster_sc[cluster_id],
                        "snaps": snaps_u[medoid_data["medoid_index"]],
                        "configs": configs_u[medoid_data["medoid_index"]],
                        "rmsd": medoid_data["medoid_value"],  
                        }
            else:
                for cluster_id, highest_sc_data in highest_sc.items():
                    cluster_info[cluster_id] = {
                            "highestsc_indx": highest_sc_data["highestsc_indx"], 
                            "score": highest_sc_data["score"],
                            "rmsd": highest_sc_data["rmsd"],
                            "configs": configs_u[highest_sc_data["highestsc_indx"]],
                            "snaps": snaps_u[highest_sc_data["highestsc_indx"]] 
                            }


            # Rank configurations
            ordered_scores = [
                cluster_info[cluster_id]["score"] for cluster_id in sorted(cluster_info)
            ]
            ordered_snaps = [
                cluster_info[cluster_id]["snaps"] for cluster_id in sorted(cluster_info)
            ]
            ordered_configs = [
                cluster_info[cluster_id]["configs"] for cluster_id in sorted(cluster_info)
            ]
            ordered_rmsds = [
                cluster_info[cluster_id]["rmsd"] for cluster_id in sorted(cluster_info)
            ]
            
            data_save[xtal][ff]['score'] = ordered_scores
            data_save[xtal][ff]['snaps'] = ordered_snaps
            data_save[xtal][ff]['configs'] = ordered_configs
            data_save[xtal][ff]['rmsd'] = ordered_rmsds

            if medoid:
                data_save[xtal][ff]['id'] = [
                        cluster_info[cluster_id]["medoid_index"] for cluster_id in sorted(cluster_info)
                        ]
            else:
                data_save[xtal][ff]['id'] = [
                        cluster_info[cluster_id]["highestsc_indx"] for cluster_id in sorted(cluster_info)
                        ]

            data_save[xtal][ff]['valid_indx'] = valid_indx

            scores = np.array(ordered_scores) - np.min(ordered_scores)
            native_mask = (np.array(ordered_rmsds) < 0.3).flatten()
            to_show = min(to_show, len(ordered_scores))
            top_indexes = get_indexes_of_the_lowest_numbers(ordered_scores, to_show)

            top_ranking_poses[xtal][ff] = [ordered_configs[i] for i in top_indexes]
            snaps_corr[xtal][ff] = [ordered_snaps[i] for i in top_indexes]

            # Threshold counts for native poses
            counts[ff] += [
                any(native_mask[scores.flatten() < t * KB * T]) for t in thresholds
            ]

            xtal_dic[ff][xtal] = np.array([np.any(native_mask[scores.flatten() < t * KB * T]) for t in thresholds])

            # Native configuration ranks
            if native_mask.any():
                min_native_score = scores[native_mask].min()
                ranks[ff][xtal] = np.sum(scores[~native_mask] <= min_native_score)
            else:
                ranks[ff][xtal] = np.inf


    return counts, ranks, xtal_dic, top_ranking_poses, snaps_corr, data_save

class dock6_mol2:
    """Handles mol2 from UCSF DOCK 6

    Reads output files and writes similar mol2 files
    """
    def __init__(self):
        pass

    def read(self, FN, reorder=None, multiplier=None):
        confs = []
        E = {}

        if (FN is None) or (not os.path.isfile(FN)):
            return (confs, E)

        # Specifically to read output from UCSF dock6
        if FN.endswith('.mol2'):
            mol2F = open(FN, 'r')
        elif FN.endswith('.mol2.gz'):
            import gzip
            mol2F = gzip.open(FN, 'rt')  # Open in text mode for Python 3
        else:
            raise Exception('Unknown file type')

        models = mol2F.read().strip().split('########## Name:')
        mol2F.close()
        models.pop(0)

        if len(models) > 0:
            for line in models[0].split('\n'):
                if line.startswith('##########'):
                    label = line[11:line.find(':')].strip()
                    E[label] = []

            for model in models:
                fields = model.split('<TRIPOS>')

                conf = np.array([l.split()[2:5] for l in fields[2].split('\n')[1:-1]],
                               dtype=float)
                if multiplier is not None:
                    conf = multiplier * conf
                if reorder is not None:
                    conf = conf[reorder, :]

                for line in fields[0].split('\n'):
                    if line.startswith('##########'):
                        label = line[11:line.find(':')].strip()
                        if label not in E:
                            E[label] = [0] * len(confs)
                        E[label].append(float(line.split()[-1]))

                confs.append(conf)
        return (confs, E)

    def write(self, templateFN, confs, FN, reorder=None, multiplier=None):
        if (templateFN is None) or not os.path.isfile(templateFN):
            raise Exception('Template required')

        # Read the first model from the template
        if templateFN.endswith('.mol2'):
            mol2F = open(templateFN, 'r')
        elif templateFN.endswith('.mol2.gz'):
            import gzip
            mol2F = gzip.open(templateFN, 'rt')  # Open in text mode for Python 3
        else:
            raise Exception('Template for mol2 is unknown file type')
        template = mol2F.read().strip()
        mol2F.close()

        if template.find('########## Name:') > -1:
            template = template.split('########## Name:')[1]
        template = template[template.find('@<TRIPOS>'):]

        header = template[template.find('@<TRIPOS>MOLECULE')
                                        :template.find('@<TRIPOS>ATOM') + 14]
        body = template[template.find('@<TRIPOS>ATOM') +
                        14:template.find('\n@<TRIPOS>BOND')].split('\n')
        footer = template[template.find('\n@<TRIPOS>BOND'):] + '\n'

        with open(FN, 'w') as F:
            for conf in confs:
                if multiplier is not None:
                    conf = multiplier * conf
                if reorder is not None:
                    conf = conf[reorder, :]
                F.write(header + \
                        '\n'.join([body[ind][:16] + \
                                   ''.join(['%10.4f' % x for x in conf[ind]]) + \
                                   body[ind][46:] for ind in range(len(body))]) \
                        + footer)
    
    def update_bond_section(self, mol2_file, bond_reference, output_file):
        """
        Updates the @<TRIPOS>BOND section in a .mol2 file with multiple models based on a reference.
    
        Parameters:
            mol2_file (str): Path to the input .mol2 file containing models.
            bond_reference (str): Path to the reference .mol2 file with correct bond information.
            output_file (str): Path to save the updated .mol2 file.
        """
        if not os.path.isfile(mol2_file):
            raise Exception(f"Input mol2 file {mol2_file} not found.")
    
        if not os.path.isfile(bond_reference):
            raise Exception(f"Bond reference file {bond_reference} not found.")
    
        # Load the reference bond section
        if bond_reference.endswith('.mol2'):
            ref_content = open(bond_reference, 'r').read()
        elif bond_reference.endswith('.mol2.gz'):
            import gzip
            ref_content = gzip.open(bond_reference, 'rt').read()
        else:
            raise Exception('Unknown file type')
    
        ref_bond_start = ref_content.find('@<TRIPOS>BOND')
        if ref_bond_start == -1:
            raise Exception("@<TRIPOS>BOND section not found in the reference file.")
    
        ref_bond_end = ref_content.find('@<TRIPOS>SUBSTRUCTURE', ref_bond_start)
        ref_bond_section = (
            ref_content[ref_bond_start:ref_bond_end].strip()
            if ref_bond_end != -1
            else ref_content[ref_bond_start:].strip()
        )
    
        # Process the input mol2 file
        if mol2_file.endswith('.mol2'):
            with open(mol2_file, 'r') as f:
                models = f.read().strip().split('@<TRIPOS>MOLECULE')
        elif mol2_file.endswith('.mol2.gz'):
            import gzip
            with gzip.open(mol2_file, 'rt') as f:
                models = f.read().strip().split('@<TRIPOS>MOLECULE')
        else:
            raise Exception('Unknown file type')
    
        # The first part before @<TRIPOS>MOLECULE is file metadata
        header = models.pop(0)
    
        updated_models = []
        for model in models:
            bond_start = model.find('@<TRIPOS>BOND')
            if bond_start == -1:
                raise Exception("@<TRIPOS>BOND section not found in one of the models.")
    
            bond_end = model.find('@<TRIPOS>SUBSTRUCTURE', bond_start)
            updated_model = (
                model[:bond_start] +
                ref_bond_section + '\n' +
                model[bond_end:] if bond_end != -1 else model[:bond_start] + ref_bond_section
            )
            updated_models.append('@<TRIPOS>MOLECULE' + updated_model)
    
        # Combine header and updated models
        updated_content = header + '\n'.join(updated_models)
    
        # Save the updated file
        with open(output_file, 'w') as f:
            f.write(updated_content)


def Mol2ToSDF(mol2_file, sdf_file, sanitize=True):
    """
    Converts a .mol2 file containing multiple models into a .sdf file.

    Parameters:
        mol2_file (str): Path to the input .mol2 file.
        sdf_file (str): Path to the output .sdf file.
        sanitize (bool): Whether to sanitize molecules during conversion.
    """
    mols = []
    with open(mol2_file, 'r') as f:
        doc = [line for line in f.readlines()]

    # Identify molecule blocks
    start = [index for index, line in enumerate(doc) if '@<TRIPOS>MOLECULE' in line]
    finish = start[1:] + [len(doc)]

    # Iterate through each molecule block and convert
    for i, j in zip(start, finish):
        block = "".join(doc[i:j])  # Extract the molecular block as a string
        mol = Chem.MolFromMol2Block(block, sanitize=sanitize)
        if mol is not None:
            mols.append(mol)
        else:
            print(f"Failed to parse model starting at line {i}.")

    # Write valid molecules to the .sdf file
    with SDWriter(sdf_file) as writer:
        for mol in mols:
            writer.write(mol)

    print(f"Converted {len(mols)} valid models to {sdf_file}. Skipped {len(start) - len(mols)} invalid models.")

def ranking_DOCK6_apoXtals(score, en_range=None, discards=None):
    """
    Calculates the ranking of receptor-ligand poses based on their scores, identifies native configurations, 
    and returns various statistics.

    **Arguments:**
    - `score` (dict): A dictionary containing scores for receptor-ligand pairs. 
      Structure: `{xtal: {force_field: score_array, 'spyrmsd': rmsd_array}}`.
    - `en_range` (list or None): Energy thresholds for counting native poses (default: [40, 30, 20, 10, 1E-5]).
    - `discards` (list or None): A list of `xtal` to exclude from the ranking (default: None).

    **Returns:**
    - `scores` (dict): Normalized scores for receptor-ligand pairs.
    - `counts` (dict): Number of native poses falling within certain energy thresholds.
    - `native` (dict): Information on native poses (mask and normalized scores).
    """
    R = 8.3144621  # J/mol/K
    T_TARGET = 300
    KB = R / 4184  # kcal/mol/K

    if en_range is None:
        en_range = [8, 6, 2, 1, 1E-5]

    xtals = score.keys()
    FFs = list(next(iter(score.values())).keys())  # Extract force fields from the first xtal
    FFs = [ff for ff in FFs if 'Grid' in ff]  # Keep only force fields containing 'Grid'

    scores = {}
    counts = {ff: np.zeros(len(en_range), dtype=int) for ff in FFs}
    native = {}
    ranks = {ff: {xtal: [] for xtal in xtals} for ff in FFs}
    
    for xtal in xtals:
        if discards is not None and xtal in discards:
            continue

        scores[xtal] = {}
        native[xtal] = {}

        for ff in FFs:
            rmsd_array = np.array(score[xtal]['spyrmsd'])  # RMSD array
            native_mask = rmsd_array < 3.0  # Define native poses

            ff_scores = np.array(score[xtal][ff])  # Scores for this force field
            normalized_scores = ff_scores - ff_scores.min()  # Normalize scores

            scores[xtal][ff] = normalized_scores
            native[xtal][ff] = native_mask

            # Count native poses within energy thresholds
            for i, threshold in enumerate(en_range):
                energy_cutoff = threshold * KB * T_TARGET
                counts[ff][i] += native_mask[normalized_scores < energy_cutoff].any()

            if native_mask.any():
                rank = np.sum(scores[xtal][ff][~native_mask] <= scores[xtal][ff][native_mask].min())
            else:
                rank = np.inf
            
            ranks[ff][xtal] = rank

    return scores, counts, ranks, native
    
def SPYRMSD(ref_fn, poses_fn):
    ref = io.loadmol(ref_fn)
    mols = io.loadallmols(poses_fn)
    ref.strip()
    for mol in mols:
        mol.strip()

    coords_ref = ref.coordinates
    anum_ref = ref.atomicnums
    adj_ref = ref.adjacency_matrix

    coords = [mol.coordinates for mol in mols]
    anum = mols[0].atomicnums
    adj = mols[0].adjacency_matrix

    RMSD = rmsd.symmrmsd(
        coords_ref,
        coords,
        anum_ref,
        anum,
        adj_ref,
        adj,
    )   
    return RMSD
