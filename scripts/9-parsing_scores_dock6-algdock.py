import os 
import pickle 
import netCDF4 
import gzip
import glob 
import argparse 
import sys 
import time

os.chdir('/anvil/projects/x-mcb150144/ellanguyen/Targets/Mpro_ASAP')

start = time.time()
dock6_dir   = "DOCK6_xtals/dock6_apo-xtals"
algdock_dir = "AlGDock_OBC2_full"
rep_dock_in = 'DOCK6_xtals/3-models/apo-xtals'


print "parsing dock6 scores ..."
#
ligand_dock_dirs = glob.glob(dock6_dir + '/Mpro.active.*/*')
gr = []
for d in ligand_dock_dirs:
    gr.append(d.split('/')[-2])

gr = list(set(gr))
group = gr
codes = [os.path.basename(d) for d in ligand_dock_dirs]

print (ligand_dock_dirs)
snapshots_FNs = glob.glob(os.path.join(rep_dock_in, '*.pdb'))
snapshots = [os.path.basename(receptor).split('.')[0] for receptor in snapshots_FNs]
for code in codes:
    for g in group:
        if code[-3] == g[-3]:
            sel_gr = g
    out_file = open(os.path.join(dock6_dir, sel_gr, code, "dock6.score" ), "w")
    for snapshot in snapshots:
        score_file = os.path.join(dock6_dir, sel_gr, code, snapshot + ".nc")
        print (score_file)
        if os.path.isfile(score_file):
            score = netCDF4.Dataset( score_file, 'r' ).variables["Grid Score"][0] #Count from the docking not from minimized!
            out_file.write("%-8s %20.10f\n" %(snapshot, score))
        else:
            out_file.write("%-8s %20s\n" %(snapshot, 'inf'))
    #
    out_file.close()
print "parsing dock6 scores done!"

def extract_scores_from_f_RL( f_RL_file_name ):
    """
    return a dict of scores
    """
    F = gzip.open(f_RL_file_name)
    (f_L, stats_RL, f_RL, B) = pickle.load(F)
    F.close()
    scores = {}
    scores["grid_MBAR"] = f_RL["grid_MBAR"][-1][-1]
    for FF in B.keys():
        scores[FF] = B[FF][-1]
    return scores

f_RL_files = glob.glob('{0}/CD/*.{1}__/{2}/*-0/f_RL.pkl.gz'.format(algdock_dir, code[0],code))
#
FFs = extract_scores_from_f_RL(f_RL_files[0]).keys()
print FFs
#
print "parsing AlGDock scores ..."
if not os.path.isdir(algdock_dir):
    os.system( "mkdir " + algdock_dir)

for code in codes:
    for g in group:
        if code[-3] == g[-3]:
            sel_gr = g
    print (sel_gr, code)
    if not os.path.isdir( os.path.join( algdock_dir, 'CD', sel_gr, code ) ):
        os.system( "mkdir " + os.path.join( algdock_dir, 'CD', sel_gr, code) )
    #
    out_files = {}
    for FF in FFs:
        out_files[FF] = open( os.path.join(algdock_dir, 'CD', sel_gr, code, FF+".score" ), "w" )
    #
    snapshots_FNs = glob.glob('{0}/CD/{1}/{2}/*-0'.format(algdock_dir, sel_gr, code))
    snapshots = [os.path.basename(d).split('-')[0] for d in snapshots_FNs]
    for snapshot in snapshots:
        f_RL_file = os.path.join(algdock_dir, "CD", sel_gr, code, snapshot + "-0", "f_RL.pkl.gz" )
        if os.path.isfile( f_RL_file ):
            try:
                scores = extract_scores_from_f_RL( f_RL_file )
                for FF in FFs:
                    out_files[FF].write( "%-8s %20.10f\n" %( snapshot, scores[FF] ) )
            except EOFError:
                print 'EOFError in %s' %f_RL_file
                for FF in FFs:
                    out_files[FF].write( "%-8s %20s\n" %( snapshot, 'inf' ) )
        else:
            for FF in FFs:
                out_files[FF].write( "%-8s %20s\n" %( snapshot, 'inf' ) )
    #
    for FF in FFs:
        out_files[FF].close()
#
print "parsing AlGDock scores done!"

end = time.time()

print "Done after {0} mininutes".format((end - start)/60)

