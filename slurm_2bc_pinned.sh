#!/bin/bash
#SBATCH -p pdebug
#SBATCH -J gsXXX
#SBATCH -o out_%A.out
#SBATCH --time=00-01:00:00   #format days-hh:mm:ss
#SBATCH -N 3
#SBATCH --exclusive

# Lead worker + masters get 1 core each; workers get WTHREADS cores each.
# The number of MPI ranks is worked out below, so don't set --ntasks above.
RUN=${RUN:-./run_pynfam5.py}
NMASTERS=${NMASTERS:-1}          # nr_parallel_calcs, or 1 if that is None (up to 150 nuclei). Always 1 for 2BC-only runs (calc_tbc=True)
export WTHREADS=${WTHREADS:-16}  # OpenMP threads per worker (~27 for 2BC, 4 for mostly FAM)
export NCORE=112                 # physical cores per node (dane)
export NADMIN=$(( NMASTERS + 1 ))

export OMP_STACKSIZE=256m
export OMP_DYNAMIC=false
export OMP_PROC_BIND=true
export OMP_WAIT_POLICY=active
ulimit -s unlimited

# Rank order matters: admin ranks first, all on the first node, then the workers.
nodes=($(scontrol show hostnames "$SLURM_JOB_NODELIST"))
export SLURM_HOSTFILE=$PWD/.hosts_$SLURM_JOB_ID
for i in "${!nodes[@]}"; do
    n=$(( NCORE / WTHREADS ))
    if (( i == 0 )); then
        for (( j=0; j<NADMIN; j++ )); do echo "${nodes[0]}"; done
        n=$(( (NCORE - NADMIN) / WTHREADS ))
    fi
    for (( j=0; j<n; j++ )); do echo "${nodes[i]}"; done
done > "$SLURM_HOSTFILE"
ntasks=$(wc -l < "$SLURM_HOSTFILE")
echo "ranks: $ntasks = $NADMIN admin (1 core) + $(( ntasks - NADMIN )) workers ($WTHREADS cores)"

srun -n "$ntasks" --distribution=arbitrary --mpibind=off --cpu-bind=none --overcommit \
     ./bind_ranks.sh "$RUN"
status=$?
rm -f "$SLURM_HOSTFILE"
exit $status
