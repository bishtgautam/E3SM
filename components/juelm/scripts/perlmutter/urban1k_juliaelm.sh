#!/bin/bash
# JuliaELM on the Urban1k domain (837,703 cells), to set beside the ELM and kELM timings of
# e3sm-elmxx/cime/scripts/global_urban1k/v2/urban1k_v2_case.sh and jELM's of
# e3sm-jelm/cime/scripts/global_urban1k/v2: same domain, surface dataset, ERA5 2011-2020,
# 10 days, restarts off, whole nodes, no threads. As ELM and kELM, it accumulates monthly means, which
# 10 days never write; NOHIST=1 drops them, as in the jELM runs. The ELM and kELM runs set
# use_modified_infil, which jELM lacks; MODIFIED_INFIL=1 sets it here. ALL_TYPES=1 keeps
# a patch for each of the 17 plant types per cell, as ELM and kELM do, instead of the one present (same answers).
# Creates a case that runs the e3sm.exe of a brazil_juliaelm.sh case.
#
# Usage: PROJECT_JULIAELM=<account> BUILD_CASE=<brazil case> urban1k_juliaelm.sh <pm-cpu|pm-gpu>
#   Then: cd <case>; ./case.submit
# Settings from the environment: NODES [8], STOP_N [10 days], QUEUE [debug],
#   WALLCLOCK [00:30:00], TAG [], CASE_DIR [$PSCRATCH/juelm/cases], FSURDAT [ELM's file on CFS],
#   NOHIST [], MODIFIED_INFIL [], ALL_TYPES []
# pm-gpu: the land steps on GPUS [4 per node] GPUs, one rank each, the rest on 64 ranks per node; Julia and
#   packages of env_gpu.sh
# That surface file has 0% sand and 0% clay in 844 cells; ELM, kELM, jELM and JuliaELM take 1% of each there.
set -e
umask 077     # JuliaELM is private

MACH=$1
PROJECT_JULIAELM=${PROJECT_JULIAELM:?set PROJECT_JULIAELM to the NERSC account to charge}
BUILD_CASE=${BUILD_CASE:?set BUILD_CASE to a built brazil_juliaelm.sh case}
NODES=${NODES:-8}
STOP_N=${STOP_N:-10}
case ${MACH} in
  pm-cpu) PER_NODE=128 ;;
  pm-gpu) PER_NODE=64; GPUS=${GPUS:-$((NODES * 4))} ;;
  *) sed -n '2,18p' "$0"; exit 1 ;;
esac
RANKS=$((NODES * PER_NODE))

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${HERE}/../../../.." && pwd)
if [ "${MACH}" = pm-gpu ]; then . "${HERE}/env_gpu.sh"; else . "${HERE}/env.sh"; fi
CASE_DIR=${CASE_DIR:-${PSCRATCH}/juelm/cases}
DATA=/global/cfs/projectdirs/m5263/gbisht/urban1k_process_donghui
DOMAIN=domain_Urban_1km_urban_v2.nc
FSURDAT=${FSURDAT:-${DATA}/surfdata_urban1k_urban_v2_2020_c260304.nc}
GIT_HASH=$(git -C "${ROOT}" rev-parse --short HEAD)
CASE=${CASE_DIR}/urban1k.juliaelm.${MACH}.${GIT_HASH}.nodes${NODES}.r${RANKS}${GPUS:+g${GPUS}}.${STOP_N}days${TAG:+.${TAG}}
EXEROOT=$(cd "${BUILD_CASE}" && ./xmlquery --value EXEROOT)
[ -x "${EXEROOT}/e3sm.exe" ] || { echo "ERROR: no e3sm.exe in ${EXEROOT}" >&2; exit 1; }
[ ! -e "${CASE}" ] || { echo "ERROR: ${CASE} exists" >&2; exit 1; }
mkdir -p "${CASE_DIR}"

"${ROOT}/cime/scripts/create_newcase" --case "${CASE}" --res ELM_USRDAT --compset IJULIAELM \
  --mach "${MACH}" --compiler gnu --driver mct --project "${PROJECT_JULIAELM}"
cd "${CASE}"
./xmlchange RUNDIR="${CASE}/run",DOUT_S=FALSE
./xmlchange DATM_MODE=ELMERA5
./xmlchange DATM_CLMNCEP_YR_START=2011,DATM_CLMNCEP_YR_END=2020,DATM_CLMNCEP_YR_ALIGN=1
./xmlchange LND_DOMAIN_FILE="${DOMAIN}",ATM_DOMAIN_FILE="${DOMAIN}"
./xmlchange LND_DOMAIN_PATH="${DATA}",ATM_DOMAIN_PATH="${DATA}"
./xmlchange PIO_NETCDF_FORMAT=64bit_offset,LND_PIO_NETCDF_FORMAT=64bit_data
./xmlchange PIO_BUFFER_SIZE_LIMIT=67108864
./xmlchange STOP_OPTION=ndays,STOP_N="${STOP_N}",REST_OPTION=never
./xmlchange HIST_OPTION=never,AVGHIST_OPTION=never
./xmlchange NTASKS="${RANKS}",NTHRDS=1,ROOTPE=0,MAX_MPITASKS_PER_NODE=${PER_NODE}
if [ -n "${GPUS}" ]; then
  # As f09_juliaelm.sh: a land rank for every GPU, and no GPU buffers in MPI
  ./xmlchange NTASKS_LND=${GPUS},PSTRID_LND=$((RANKS / GPUS))
  sed -i 's/ -G 0</ --gpus-per-node=4</' env_batch.xml
  sed -i 's|\(<env name="MPICH_COLL_SYNC">.*\)|\1\n      <env name="MPICH_GPU_SUPPORT_ENABLED">0</env>|' env_mach_specific.xml
fi
./xmlchange JULIAELM_JULIA="${JULIAELM_JULIA}",JULIAELM_DEPOT="${JULIA_DEPOT_PATH}"
./xmlchange JOB_QUEUE="${QUEUE:-debug}",JOB_WALLCLOCK_TIME="${WALLCLOCK:-00:30:00}"
{
  echo "fsurdat = '${FSURDAT}'"
  if [ -n "${GPUS}" ]; then echo "use_gpu = .true."; echo "juliaelm_path = '${GPU_ENV}'"; fi
  echo "hist_nsteps = 0"
  echo "hist_monthly = .false."
  if [ -n "${NOHIST}" ]; then echo "hist_empty_htapes = .true."; fi
  if [ -n "${MODIFIED_INFIL}" ]; then echo "use_modified_infil = .true."; fi
  if [ -n "${ALL_TYPES}" ]; then echo "use_all_plant_types = .true."; fi
} >> user_nl_juliaelm
./case.setup
./xmlchange EXEROOT="${EXEROOT}",BUILD_COMPLETE=TRUE
./preview_namelists > /dev/null
echo "case: ${CASE}"
