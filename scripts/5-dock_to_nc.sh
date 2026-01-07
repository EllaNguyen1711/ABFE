module load anaconda/2021.05-py38
source activate algdock

working_dir=$(dirname "$(pwd)")
target_dir="$working_dir/DOCK6_xtals/dock6_apo-xtals"

python /anvil/projects/x-mcb150144/ellanguyen/Targets/Pipeline/run_dock6_to_nc.py --path_to_inFNs "$target_dir"
