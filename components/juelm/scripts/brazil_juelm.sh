#!/bin/bash
# JuELM (the Julia port of ELM) in E3SM at 1x1_brazil: makes, builds and runs the case.
# Satellite phenology, cold start, 5 days of 1948 forcing by default.
#
#   ./brazil_juelm.sh                                   # 5 days
#   STOP_OPTION=nmonths STOP_N=1 ./brazil_juelm.sh      # 1 month
#   CPL_HIST=1 ./brazil_juelm.sh                        # coupler history every step
#   CASE_SUFFIX=test ./brazil_juelm.sh                  # another case name
#   FSURDAT=/path/surfdata.nc CASE_SUFFIX=urban100 ./brazil_juelm.sh   # another surface file
#
# This checkout (e3sm-elmxx) has no components/juelm, so the case is built from the
# e3sm-juelm clone, and case, build and output go to the Lacie drive. Julia, its package
# depot and JuELM itself are set up by juELM-scratch/env.sh.
set -eo pipefail

RES=1x1_brazil
COMPSET=I1850JUELM
MACH=PNNL-L07D666226
COMPILER=gnu11

# juelm only provides an MCT coupling layer, and E3SM defaults to moab.
DRIVER=mct

JUELM_SCRATCH=/Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch
[ -f "${JUELM_SCRATCH}/env.sh" ] || { echo "No ${JUELM_SCRATCH}/env.sh. Is the Lacie drive mounted?"; exit 1; }
. "${JUELM_SCRATCH}/env.sh"      # JUELM_JULIA, JULIA_DEPOT_PATH, PATH without Homebrew LLVM, SDKROOT

SRC_DIR=${SRC_DIR:-${E3SM_JUELM}}
CASE_DIR=${CASE_DIR:-${JUELM_SCRATCH}/cases}
STOP_OPTION=${STOP_OPTION:-ndays}
STOP_N=${STOP_N:-5}

[ -d "${SRC_DIR}/components/juelm" ] || { echo "No components/juelm in ${SRC_DIR}"; exit 1; }

cd "${SRC_DIR}"
GIT_HASH=`git log -n 1 --format=%h`
CASE_NAME=${RES}.${COMPSET}.${MACH}.${COMPILER}.${GIT_HASH}.`date "+%Y-%m-%d"`${CASE_SUFFIX:+.${CASE_SUFFIX}}
CASE=${CASE_DIR}/${CASE_NAME}
[ ! -e "${CASE}" ] || { echo "The case already exists: ${CASE}"; exit 1; }

cd "${SRC_DIR}/cime/scripts"

./create_newcase -case "${CASE}" \
-res ${RES} -mach ${MACH} -compiler ${COMPILER} -compset ${COMPSET} --driver ${DRIVER}

cd "${CASE}"

./xmlchange DATM_CLMNCEP_YR_END=1948
./xmlchange PIO_TYPENAME=netcdf
./xmlchange MPILIB=openmpi
./xmlchange RUNDIR=${PWD}/run
./xmlchange EXEROOT=${PWD}/bld
./xmlchange PIO_VERSION=2
./xmlchange JUELM_JULIA=${JUELM_JULIA}
./xmlchange JUELM_DEPOT=${JULIA_DEPOT_PATH}
./xmlchange STOP_OPTION=${STOP_OPTION},STOP_N=${STOP_N}
if [ -n "${CPL_HIST}" ]; then
  ./xmlchange HIST_OPTION=nsteps,HIST_N=1
fi

if [ -n "${FSURDAT}" ]; then
  echo "fsurdat = '${FSURDAT}'" >> user_nl_juelm
fi

# 1x1_brazil has a single grid cell, so it can only run on one MPI rank.
./xmlchange NTASKS=1

./case.setup

mkdir -p run/timing/checkpoints

./case.build
cd run
mpirun --mca btl self,sm -np 1 ../bld/e3sm.exe > e3sm.log 2>&1 || true
if grep -q "SUCCESSFUL TERMINATION" cpl.log.*; then
  echo "Run finished. Output (*.juelm.h1.*.nc) is in ${CASE}/run"
else
  echo "Run failed. See ${CASE}/run/e3sm.log and lnd.log.*"
  exit 1
fi
