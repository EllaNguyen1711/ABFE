import os 
import numpy as np
import glob 
import inspect

'''
Preparing docking, and amber files for alchemicalgrids.py
'''

cur_dir = os.path.dirname(os.getcwd())
dirs = {}
if os.path.isdir('../submit') == False:
	os.mkdir('../submit')

path = '/anvil/projects/x-mcb150144/ellanguyen/Targets/Installers/AlGDock-0.0.1/Pipeline'
os.chdir('../receptor/3-models')
wor_dir = os.getcwd()
print (wor_dir)
in_FNs = glob.glob('pdb_wH/*.pdb')
assign_H = 'N'
print (in_FNs)
for FN in in_FNs:
	name = os.path.basename(FN).split('.')[0]
	print (name)
	slurm_script = '''#!/bin/bash
#!/bin/bash
# FILENAME: submit_algdock

#SBATCH -A mcb150144
#SBATCH -J Receptor_preparation 
#SBATCH --mem=5G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH -t 03:00:00
#SBATCH -p shared
#SBATCH -o {0}/submit/3-prep_{1}_for_dock.log

module load anaconda/2021.05-py38
source activate gmx
date
free -h
cd {2}
python {3}/prep_receptor_for_dock.py {4} --assign_H {5} 
'''.format(cur_dir, name, wor_dir, path, FN, assign_H)
	print(slurm_script)
	F = open(f'{cur_dir}/submit/3-prep_{name}_for_dock.job', 'w')
	F.write(slurm_script)
	F.close()
	os.system(f'sbatch {cur_dir}/submit/3-prep_{name}_for_dock.job')
