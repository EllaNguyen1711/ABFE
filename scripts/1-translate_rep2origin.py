import MDAnalysis as mda
import os 
import glob 
from MDAnalysis.analysis import align

#Remember that all pdb files/receptor snapshots without H should be found at tnguyen@ella:/home/tnguyen/FAH_MSM_5/dimer_MSM/10-Snapshots_receptors 

def translate(FN, T):
    top = mda.Universe(FN)
    top.atoms.translate(T)
    top.atoms.write(FN)

#How to get T? Manually define the box that covers all the binding site (should be big enough), choose the DUA coordinate as the original point. The T = -coordiate(DUA)
'''
T = [-40, -58, -10]
FNs = glob.glob('receptor/3-models/pdb_wH/*.pdb')
for FN in FNs:
    translate(FN, T)
print ('Done')

'''
#Aligning the selected snapshots' bindingsites to xtals
FNs = glob.glob('receptor/3-models/pdb_wH/*.pdb')
for FN in FNs:
    mobile = mda.Universe(FN)
    ref = mda.Universe('xtals_aligned/models/ref_top/Mpro-P0186_0A_bound.pdb')
    align.alignto(mobile, ref, select='segid A and (resid 38:42 or resid 110:120 or resid 140:148 or resid 162:166 and not name H*)', tol_mass=1000)
    mobile.atoms.write(FN)

print ('Done')
