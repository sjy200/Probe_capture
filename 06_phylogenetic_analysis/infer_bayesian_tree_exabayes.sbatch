#! /bin/bash
#SBATCH -p blade
#SBATCH --ntasks=27
#SBATCH --mem=10G

# Infer the concatenated DNA tree using the study alignment, partitions and control file.
module load mpich/

binname=exabayes

if [ $# != 1 ]; then
    echo -e  "Usage: Please enter path to $binname"
    echo "Example: sbatch infer_bayesian_tree_exabayes.sbatch ../$binname"
    exit
fi

bin=$1

if [ ! -x $bin ]; then
    echo -e  "Error: $bin is not an executable file."
    exit
fi


# this is a pretty memory intensive dataset. Let's trade as much runtime for memory as possible:
cmd="mpirun -np 27  $bin -f FcC_supermatrix.phy -q FcC_supermatrix_partition_re.txt -c config.nex -n myRun -s 123"
echo -e   "\n\ncommandline:\n$cmd\n\n"
eval "$cmd"
