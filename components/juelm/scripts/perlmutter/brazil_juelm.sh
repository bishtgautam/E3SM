#!/bin/bash
# JuELM on the 1x1_brazil grid (I1850JUELM), one rank, on Perlmutter. Creates and builds a
# case; f09_juelm.sh runs the same executable on the global f09 grid.
#
# Usage: PROJECT_JUELM=<account> brazil_juelm.sh <pm-cpu|pm-gpu>
#   Then: cd <case>; ./case.submit
# Settings from the environment: STOP_N [5 days], TAG [], CASE_DIR [$PSCRATCH/juelm/cases],
#   CPL_HIST [], set to 1 for coupler history every step, NOBUILD [], set to 1 to stop
#   after case.setup
set -e
umask 077     # JuELM is private

MACH=$1
PROJECT_JUELM=${PROJECT_JUELM:?set PROJECT_JUELM to the NERSC account to charge}
case ${MACH} in
  pm-cpu) COMPILER=gnu ;;
  pm-gpu) COMPILER=gnu ;;   # only Julia uses the GPUs, through the CUDA libraries of CUDA.jl
  *) sed -n '2,10p' "$0"; exit 1 ;;
esac

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${HERE}/../../../.." && pwd)
. "${HERE}/env.sh"
CASE_DIR=${CASE_DIR:-${PSCRATCH}/juelm/cases}
GIT_HASH=$(git -C "${ROOT}" rev-parse --short HEAD)
CASE=${CASE_DIR}/brazil.I1850JUELM.${MACH}.${COMPILER}.${GIT_HASH}${TAG:+.${TAG}}
mkdir -p "${CASE_DIR}"

"${ROOT}/cime/scripts/create_newcase" --case "${CASE}" --res 1x1_brazil --mach "${MACH}" \
  --compiler "${COMPILER}" --compset I1850JUELM --driver mct --project "${PROJECT_JUELM}"
cd "${CASE}"
./xmlchange NTASKS=1,NTHRDS=1
./xmlchange EXEROOT="${CASE}/bld",RUNDIR="${CASE}/run"
./xmlchange JUELM_JULIA="${JUELM_JULIA}",JUELM_DEPOT="${JULIA_DEPOT_PATH}"
./xmlchange DATM_CLMNCEP_YR_END=1948
./xmlchange STOP_OPTION=ndays,STOP_N="${STOP_N:-5}",REST_OPTION=never,DOUT_S=FALSE
./xmlchange JOB_QUEUE=debug,JOB_WALLCLOCK_TIME=00:10:00
if [ -n "${CPL_HIST}" ]; then ./xmlchange HIST_OPTION=nsteps,HIST_N=1; fi
./case.setup
if [ -z "${NOBUILD}" ]; then ./case.build; fi
echo "case: ${CASE}"
