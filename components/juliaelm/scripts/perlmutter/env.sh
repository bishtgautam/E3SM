# Source this to use JuliaELM's Julia on Perlmutter (login, pm-cpu and pm-gpu nodes).
# Julia is the version of JuliaELM's Manifest.toml, from the official tarball. The depot is
# on /global/common/software, which compute nodes read fast but cannot write: install and
# precompile on a login node (the case's build does it).
export JULIAELM_SOFTWARE=${JULIAELM_SOFTWARE:-/global/common/software/m5263/gbisht/juelm}
export JULIAELM_JULIA=${JULIAELM_SOFTWARE}/julia-1.12.6/bin/julia
export JULIA_DEPOT_PATH=${JULIAELM_SOFTWARE}/depot
export JULIA_SSL_CA_ROOTS_PATH=/etc/ssl/ca-bundle.pem
# The julia modules add NERSC's preferences to the load path. JuliaELM does not use them.
unset JULIA_LOAD_PATH
export JULIAELM_SRC=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../external_models/juliaELM" && pwd)
jl() { "${JULIAELM_JULIA}" --startup-file=no --project="${JULIAELM_SRC}" "$@"; }
