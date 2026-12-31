#!/bin/bash
# JuELM on the Urban1k domain (837,703 cells), to set beside the ELM and kELM timings of
# e3sm-elmxx/cime/scripts/global_urban1k/v2/urban1k_v2_case.sh and jELM's of
# e3sm-jelm/cime/scripts/global_urban1k/v2: same domain, surface dataset, ERA5 2011-2020,
# 10 days, restarts off, whole nodes, no threads. As ELM and kELM, it accumulates monthly means, which
# 10 days never write; NOHIST=1 drops them, as in the jELM runs. As jELM, JuELM has no
# use_modified_infil, which the ELM and kELM runs set.
# Creates a case that runs the e3sm.exe of a brazil_juelm.sh case.
#
# Usage: PROJECT_JUELM=<account> BUILD_CASE=<brazil case> urban1k_juelm.sh pm-cpu
#   Then: cd <case>; ./case.submit
# Settings from the environment: NODES [8], STOP_N [10 days], QUEUE [debug],
#   WALLCLOCK [00:30:00], TAG [], CASE_DIR [$PSCRATCH/juelm/cases], FSURDAT [ELM's file on CFS],
#   NOHIST []
# That surface file has 0% sand and 0% clay in 844 cells. ELM's formulas then divide 0 by 0; ELM,
# kELM and jELM carry on, JuELM stops. Give JuELM a copy corrected with fix_zero_texture.py.
set -e
umask 077     # JuELM is private

MACH=$1
[ "${MACH}" = pm-cpu ] || { sed -n '2,16p' "$0"; exit 1; }
PROJECT_JUELM=${PROJECT_JUELM:?set PROJECT_JUELM to the NERSC account to charge}
BUILD_CASE=${BUILD_CASE:?set BUILD_CASE to a built brazil_juelm.sh case}
NODES=${NODES:-8}
STOP_N=${STOP_N:-10}
RANKS=$((NODES * 128))

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${HERE}/../../../.." && pwd)
. "${HERE}/env.sh"
CASE_DIR=${CASE_DIR:-${PSCRATCH}/juelm/cases}
DATA=/global/cfs/projectdirs/m5263/gbisht/urban1k_process_donghui
DOMAIN=domain_Urban_1km_urban_v2.nc
FSURDAT=${FSURDAT:-${DATA}/surfdata_urban1k_urban_v2_2020_c260304.nc}
GIT_HASH=$(git -C "${ROOT}" rev-parse --short HEAD)
CASE=${CASE_DIR}/urban1k.juelm.${MACH}.${GIT_HASH}.nodes${NODES}.r${RANKS}.${STOP_N}days${TAG:+.${TAG}}
EXEROOT=$(cd "${BUILD_CASE}" && ./xmlquery --value EXEROOT)
[ -x "${EXEROOT}/e3sm.exe" ] || { echo "ERROR: no e3sm.exe in ${EXEROOT}" >&2; exit 1; }
[ ! -e "${CASE}" ] || { echo "ERROR: ${CASE} exists" >&2; exit 1; }
mkdir -p "${CASE_DIR}"

"${ROOT}/cime/scripts/create_newcase" --case "${CASE}" --res ELM_USRDAT --compset IJUELM \
  --mach "${MACH}" --compiler gnu --driver mct --project "${PROJECT_JUELM}"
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
./xmlchange NTASKS="${RANKS}",NTHRDS=1,ROOTPE=0,MAX_MPITASKS_PER_NODE=128
./xmlchange JUELM_JULIA="${JUELM_JULIA}",JUELM_DEPOT="${JULIA_DEPOT_PATH}"
./xmlchange JOB_QUEUE="${QUEUE:-debug}",JOB_WALLCLOCK_TIME="${WALLCLOCK:-00:30:00}"
{
  echo "fsurdat = '${FSURDAT}'"
  echo "hist_nsteps = 0"
  echo "hist_monthly = .false."
  if [ -n "${NOHIST}" ]; then echo "hist_empty_htapes = .true."; fi
} >> user_nl_juelm
./case.setup
./xmlchange EXEROOT="${EXEROOT}",BUILD_COMPLETE=TRUE
./preview_namelists > /dev/null
echo "case: ${CASE}"
