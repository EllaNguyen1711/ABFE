import os
import argparse
import glob 

parser = argparse.ArgumentParser()
parser.add_argument('--lig_FN', help = 'Input .MOL2 ligand')
parser.add_argument('--grid_FN', help = 'Input GRID files')
parser.add_argument('--out_dir', help = 'Directory of output files')
args = parser.parse_args()

scripts_dir = '/anvil/projects/x-mcb150144/ellanguyen/Targets/Pipeline'
exec(open(os.path.join(scripts_dir,'_external_paths.py')).read())
command_paths = findPaths(['dock6'])
dock6_dir = os.path.abspath(os.path.join(\
          os.path.dirname(command_paths['dock6']),'..'))
print (dock6_dir)

lig_path = os.path.abspath(os.path.dirname(args.lig_FN))
grid_path = os.path.abspath(os.path.dirname(args.grid_FN))
xtal = os.path.basename(args.lig_FN).split('.')[0]
out_dir = os.path.abspath(args.out_dir)
if not os.path.isdir('{0}/jobs'.format(out_dir)):
    os.mkdir('{0}/jobs'.format(out_dir))

in_FN = os.path.join(out_dir, 'jobs', '{0}.in'.format(xtal))
F = open(in_FN, 'w')
F.write('''
conformer_search_type                                        rigid
use_internal_energy                                          yes
internal_energy_rep_exp                                      12
internal_energy_cutoff                                       100.0
ligand_atom_file                                             {0}/{1}.mol2
limit_max_ligands                                            no
skip_molecule                                                no
read_mol_solvation                                           no
calculate_rmsd                                               yes
use_rmsd_reference_mol                                       yes
rmsd_reference_filename                                      {0}/{1}.mol2
use_database_filter                                          no
orient_ligand                                                no
bump_filter                                                  no
score_molecules                                              yes
contact_score_primary                                        no
contact_score_secondary                                      no
grid_score_primary                                           yes
grid_score_secondary                                         no
grid_score_rep_rad_scale                                     1
grid_score_vdw_scale                                         1
grid_score_es_scale                                          1
grid_score_grid_prefix                                       {2}/{1}_bound
multigrid_score_secondary                                    no
dock3.5_score_secondary                                      no
continuous_score_secondary                                   no
footprint_similarity_score_secondary                         no
pharmacophore_score_secondary                                no
descriptor_score_secondary                                   no
gbsa_zou_score_secondary                                     no
gbsa_hawkins_score_secondary                                 no
SASA_score_secondary                                         no
amber_score_secondary                                        no
minimize_ligand                                              yes
simplex_max_iterations                                       1000
simplex_tors_premin_iterations                               0
simplex_max_cycles                                           1
simplex_score_converge                                       0.1
simplex_cycle_converge                                       1.0
simplex_trans_step                                           1.0
simplex_rot_step                                             0.1
simplex_tors_step                                            10.0
simplex_random_seed                                          0
simplex_tors_step                                            10.0
simplex_random_seed                                          0 
vdw_defn_file                                                {3}/parameters/vdw_AMBER_parm99.defn
flex_defn_file                                               {3}/parameters/flex.defn
flex_drive_file                                              {3}/parameters/flex_drive.tbl
ligand_outfile_prefix                                        {4}/{1}-xtal
write_orientations                                           no
num_scored_conformers                                        1
rank_ligands                                                 no
'''.format(lig_path, xtal, grid_path, dock6_dir, out_dir))
F.close()
command = '{0}/bin/dock6 -i {1}'.format(dock6_dir, in_FN)
os.system(command)
