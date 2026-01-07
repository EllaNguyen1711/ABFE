import os
import glob
import optparse
import chimera
import time

start = time.time()

# -------------------------
# Argument Parsing
# -------------------------
parser = optparse.OptionParser()
parser.add_option('--in_dir', default='ligand/3D', help='Input directory with PDB files')
parser.add_option('--addH', action='store_true', default = False, help='Add hydrogens to ligand')
parser.add_option('--key', type = str, default = False, help='Selected key for ligands names, the first letter in the code of 3 letters')
parser.add_option('--out_dir', default='ligand/dock_in', help='Output directory for MOL2 files')
parser.add_option('--net_charge', type='int', default=0, help='Net charge')
(options, args) = parser.parse_args()

# -------------------------
# Code Generation
# -------------------------
if options.key is not None:
    key = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789'
    key_num = key.index(options.key.upper())  # Safer: make sure uppercase
    START_INDEX = int(key_num) * 36 * 36  # Skip 'AAA' to 'CZZ'
else:
    START_INDEX = 0  # or raise error if you require a key

def code(val):
    return key[(val // (36 * 36)) % 36] + key[(val // 36) % 36] + key[val % 36]

# -------------------------
# Helper: Get second line
# -------------------------
def get_second_line(filepath):
    with open(filepath, 'r') as f:
        lines = f.readlines()
        if len(lines) >= 2:
            return lines[1].strip()
        else:
            raise ValueError("File has less than 2 lines: %s" % filepath)

# -------------------------
# Prepare Directories
# -------------------------
in_dir = os.path.abspath(options.in_dir)
out_dir = os.path.abspath(options.out_dir)

if not os.path.isdir(out_dir):
    os.makedirs(out_dir)

FNs = sorted(glob.glob(os.path.join(in_dir, '*.pdb')))

mol2_files = glob.glob(os.path.join(out_dir, '*', '*.mol2'))
existing_pdbs = [get_second_line(mol) for mol in mol2_files]

# -------------------------
# Process Ligands
# -------------------------
for i, FN in enumerate(FNs):
    pdb_name = os.path.basename(FN)
    if pdb_name not in existing_pdbs:
        code_i = code(i + START_INDEX)
        subfolder = os.path.join(out_dir, 'Mpro.active.{0}__'.format(code_i[0]))
        if not os.path.isdir(subfolder):
            os.makedirs(subfolder)

        out_FN = os.path.abspath(os.path.join(subfolder, '{0}.mol2'.format(code_i)))
        ligand = chimera.openModels.open(os.path.abspath(FN))

        print('Processing {0} >> {1}'.format(os.path.abspath(FN), out_FN))

        if options.addH:
            chimera.runCommand("addh")

        try:
            chimera.runCommand("addcharge nonstd #0 %s method am1" % options.net_charge)
        except:
            print('ANTECHAMBER failed, using Gasteiger charges')
            ligand[0].name = ligand[0].name + '-Gasteiger'
            chimera.runCommand("addcharge nonstd #0 %s method gas" % options.net_charge)

        chimera.runCommand("write format mol2 0 {0}".format(out_FN))
        chimera.runCommand("close session")

end = time.time()
print('Cost {:.1f} minutes'.format((end - start) / 60.0))
print('Done')

