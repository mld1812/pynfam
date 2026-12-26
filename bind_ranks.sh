#!/bin/bash
# Pin each MPI rank by its role. Ranks 0..NADMIN-1 (lead worker + masters) get
# 1 core each; every other rank (worker) gets WTHREADS cores, filled from the top.
ncore=${NCORE:-112}
lid=$SLURM_LOCALID
if (( SLURM_PROCID < NADMIN )); then
    export OMP_NUM_THREADS=1
    cpus=$lid
else
    (( SLURM_NODEID == 0 )) && lid=$(( lid - NADMIN ))
    hi=$(( ncore - 1 - lid*WTHREADS )); lo=$(( hi - WTHREADS + 1 ))
    floor=0; (( SLURM_NODEID == 0 )) && floor=$NADMIN
    if (( lo < floor )); then echo "bind_ranks: rank $SLURM_PROCID does not fit" >&2; exit 1; fi
    export OMP_NUM_THREADS=$WTHREADS
    cpus=$lo-$hi
fi
exec taskset -c "$cpus" "$@"
