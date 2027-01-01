# Source this for Julia with the GPU packages (JuliaELM's gpu/ folder). They are 3 GB, too much for
# the shared software folder, so they are on scratch, which is purged. To make them again, on a login node:
#   umask 077; mkdir -p $GPU_ENV; $JULIAELM_JULIA --project=$GPU_ENV -e 'using Pkg;
#     Pkg.develop([PackageSpec(path=ARGS[1]), PackageSpec(path=joinpath(ARGS[1], "gpu"))]); Pkg.add(["CUDA","KernelAbstractions","Adapt","StaticArrays"])' <JuliaELM folder>
. "$(dirname "${BASH_SOURCE[0]}")/env.sh"
export JULIA_DEPOT_PATH=$PSCRATCH/juelm/gpu-depot:$JULIA_DEPOT_PATH
export GPU_ENV=$PSCRATCH/juelm/gpu-env-juliaelm
unset LD_LIBRARY_PATH   # else CUDA.jl loads the CUDA libraries of the loaded modules
