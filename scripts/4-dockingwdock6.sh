#!/bin/bash

parent_dir=$(pwd)
working_dir=$(dirname "$(pwd)")
target_dir="DOCK6_xtals/dock6_apo-xtals"
ligand_dir="$working_dir/ligand/dock_in"
receptor_dir="$working_dir/DOCK6_xtals/dock_in"

module load anaconda/2021.05-py38
conda activate modeller

if [ ! -d "$working_dir/$target_dir" ]; then
    # If not, create it
    mkdir "$working_dir/$target_dir"
    echo "Created $target_dir directory in $working_dir"
fi

module load anaconda/2021.05-py38
conda activate vina
cd "$working_dir/$target_dir"
python3 /anvil/projects/x-mcb150144/ellanguyen/Targets/Pipeline/run_anchor_and_grow.py --xtal_pose 'N' --ligand "$ligand_dir" --receptor "$receptor_dir"

