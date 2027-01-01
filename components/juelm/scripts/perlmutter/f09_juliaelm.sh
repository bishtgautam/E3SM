#!/bin/bash
# JuliaELM on the global f09 grid (I1850JULIAELM), from a cold start on 1 January. Creates a case
# that runs the e3sm.exe of a brazil_juliaelm.sh case. After jELM's f09_jelm.sh.
#
# Usage: PROJECT_JULIAELM=<account> BUILD_CASE=<brazil case> f09_juliaelm.sh <pm-cpu|pm-gpu>
#   Then: cd <case>; ./case.submit
# Settings from the environment: KIND [stock], or natural, urban, lake, glacier, mixed: kELM's
#   f09 inputs with only that kind of land, STOP_N [5 days], NODES [1], NTASKS [128 per node],
#   DAILY [], set to 1 for daily means (monthly otherwise), CPL_HIST [], set to N for
#   coupler history every N days, REST [never], such as ndays: restart files every
#   REST_N [1], QUEUE [debug], WALLCLOCK [00:30:00], TAG [], CASE_DIR [$PSCRATCH/juelm/cases]
# pm-gpu: the land steps on GPUS [4 per node] GPUs, one rank each, the rest on 64 ranks per node; Julia and
#   packages of env_gpu.sh
#
# Inputs of KIND=stock: the stock f09 surface file, and the kELM paper's domain, which is the
# stock one without the cells that have wetland (20944 land cells). ELM's runs of every kind
# are in global_f09 of the e3sm-elmxx checkout.
set -e
umask 077     # JuliaELM is private

MACH=$1
case ${MACH} in
  pm-cpu) NTASKS=${NTASKS:-$((${NODES:-1} * 128))} ;;
  pm-gpu) NTASKS=${NTASKS:-$((${NODES:-1} * 64))}; GPUS=${GPUS:-$((${NODES:-1} * 4))} ;;
  *) sed -n '2,17p' "$0"; exit 1 ;;
esac
PROJECT_JULIAELM=${PROJECT_JULIAELM:?set PROJECT_JULIAELM to the NERSC account to charge}
BUILD_CASE=${BUILD_CASE:?set BUILD_CASE to a built brazil_juliaelm.sh case}
NODES=${NODES:-1}

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${HERE}/../../../.." && pwd)
if [ "${MACH}" = pm-gpu ]; then . "${HERE}/env_gpu.sh"; else . "${HERE}/env.sh"; fi
CASE_DIR=${CASE_DIR:-${PSCRATCH}/juelm/cases}
DOMAIN_PATH=/global/cfs/cdirs/m5263/gbisht/e3sm-elmxx/cime/scripts/global_f09/inputs
KIND=${KIND:-stock}
DOMAIN=domain.lnd.f09_${KIND}.nc
case ${KIND} in
  stock) FSURDAT=/global/cfs/cdirs/e3sm/inputdata/lnd/clm2/surfdata_map/surfdata_0.9x1.25_simyr1850_c180306.nc ;;
  natural|urban|lake|glacier|mixed) FSURDAT=${DOMAIN_PATH}/surfdata_f09_${KIND}.nc ;;
  *) echo "ERROR: unknown KIND ${KIND}" >&2; exit 1 ;;
esac
GIT_HASH=$(git -C "${ROOT}" rev-parse --short HEAD)
CASE=${CASE_DIR}/f09_${KIND}.I1850JULIAELM.${MACH}.gnu.n${NTASKS}${GPUS:+g${GPUS}}.${GIT_HASH}${TAG:+.${TAG}}
EXEROOT=$(cd "${BUILD_CASE}" && ./xmlquery --value EXEROOT)
[ -x "${EXEROOT}/e3sm.exe" ] || { echo "ERROR: no e3sm.exe in ${EXEROOT}" >&2; exit 1; }

"${ROOT}/cime/scripts/create_newcase" --case "${CASE}" --res f09_f09 --mach "${MACH}" \
  --compiler gnu --compset I1850JULIAELM --driver mct --project "${PROJECT_JULIAELM}"
cd "${CASE}"
./xmlchange NTASKS=${NTASKS},NTHRDS=1,ROOTPE=0
if [ -n "${GPUS}" ]; then
  # Land ranks spread over each node, so that every GPU has one
  ./xmlchange NTASKS_LND=${GPUS},PSTRID_LND=$((GPUS > 1 ? NTASKS / GPUS : 1)),MAX_MPITASKS_PER_NODE=64
  sed -i 's/ -G 0</ --gpus-per-node=4</' env_batch.xml
  # The login's gpu module asks MPI for GPU buffers, which e3sm.exe (built for CPUs) does not use.
  sed -i 's|\(<env name="MPICH_COLL_SYNC">.*\)|\1\n      <env name="MPICH_GPU_SUPPORT_ENABLED">0</env>|' env_mach_specific.xml
fi
./xmlchange RUNDIR="${CASE}/run"
./xmlchange LND_DOMAIN_PATH=${DOMAIN_PATH},ATM_DOMAIN_PATH=${DOMAIN_PATH}
./xmlchange LND_DOMAIN_FILE=${DOMAIN},ATM_DOMAIN_FILE=${DOMAIN}
./xmlchange JULIAELM_JULIA="${JULIAELM_JULIA}",JULIAELM_DEPOT="${JULIA_DEPOT_PATH}"
./xmlchange STOP_OPTION=ndays,STOP_N="${STOP_N:-5}",REST_OPTION=${REST:-never},REST_N=${REST_N:-1},DOUT_S=FALSE
./xmlchange JOB_QUEUE="${QUEUE:-debug}",JOB_WALLCLOCK_TIME="${WALLCLOCK:-00:30:00}"
if [ -n "${CPL_HIST}" ]; then ./xmlchange HIST_OPTION=ndays,HIST_N="${CPL_HIST}"; fi
{
  echo "fsurdat = '${FSURDAT}'"
  if [ -n "${GPUS}" ]; then echo "use_gpu = .true."; echo "juliaelm_path = '${GPU_ENV}'"; fi
  if [ -n "${DAILY}" ]; then echo "hist_nhtfrq = -24"; echo "hist_mfilt = 30"; fi
} >> user_nl_juliaelm
./case.setup
./xmlchange EXEROOT="${EXEROOT}",BUILD_COMPLETE=TRUE
echo "case: ${CASE}"
