cd ../receptor
AlGDock_in="../receptor/AlGDock_in"  # Replace with your desired directory path

if [ ! -d "$AlGDock_in" ]; then
	mkdir "$AlGDock_in"
	cd "$AlGDock_in"
else
	cd "$AlGDock_in" || exit
fi
module load anaconda/2021.05-py38
conda activate modeller
python /anvil/projects/x-mcb150144/ellanguyen/Targets/Pipeline/run_alchemicalGrids.py
