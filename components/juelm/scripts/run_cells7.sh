#!/bin/bash
# JuELM in E3SM on seven cells (jELM's bgcscout7 domain and surface data): the same
# executable on 1, 3 and 7 ranks for 2 days, and on 3 ranks as 1 day + 1 day from the
# restart files. Coupler history every step; compare with tools/compare_cpl.jl.
#
#   ./run_cells7.sh <e3sm.exe built for juelm>        output in coupled/cells7_{np1,np3,np7,rst}
#   CELLS=mixed ./run_cells7.sh <e3sm.exe>            jELM's seven f19 cells with glacier, lake and
#                                                     urban land; output in coupled/mixed_{np1,np3,np7,rst}
#
# The executable does not depend on the grid, so the 7-cell case is only set up (for its
# namelists), not built.
set -eo pipefail
EXE=${1:?usage: run_cells7.sh <e3sm.exe>}
. /Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch/env.sh
IN=$JUELM_SCRATCH/../jELM-scratch/inputs
INPUTDATA=${INPUTDATA:-$HOME/projects/e3sm/cesm-inputdata}
CASE=$JUELM_SCRATCH/cases/cells7.I1850JUELM
OUT=$JUELM_SCRATCH/coupled
CELLS=${CELLS:-cells7}

if [ ! -d "$CASE" ]; then
  cd $E3SM_JUELM/cime/scripts
  ./create_newcase -case $CASE -res ELM_USRDAT -mach PNNL-L07D666226 -compiler gnu11 \
    -compset I1850JUELM --driver mct
  cd $CASE
  ./xmlchange DATM_CLMNCEP_YR_END=1948,PIO_TYPENAME=netcdf,MPILIB=openmpi,PIO_VERSION=2
  ./xmlchange LND_DOMAIN_PATH=$IN,ATM_DOMAIN_PATH=$IN
  ./xmlchange LND_DOMAIN_FILE=domain_bgcscout7.nc,ATM_DOMAIN_FILE=domain_bgcscout7.nc
  ./xmlchange RUNDIR=$CASE/run,EXEROOT=$CASE/bld,NTASKS=3
  ./xmlchange JUELM_JULIA=$JUELM_JULIA,JUELM_DEPOT=$JULIA_DEPOT_PATH
  ./xmlchange STOP_OPTION=ndays,STOP_N=2,REST_OPTION=ndays,REST_N=1,HIST_OPTION=nsteps,HIST_N=1
  echo "fsurdat = '$IN/surfdata_bgcscout7.nc'" >> user_nl_juelm
  echo "hist_nsteps = 1" >> user_nl_juelm
  ./case.setup
  ./preview_namelists
fi

run() {  # run <dir> <ranks>
  ( cd "$1" && mkdir -p timing/checkpoints &&
    mpirun -np $2 --mca btl self,sm --oversubscribe --bind-to none "$EXE" > e3sm.manual.log 2>&1
    grep -qh "SUCCESSFUL TERMINATION" cpl.log.* && echo "OK $1 ($2 ranks)" || { echo "RUN FAILED $1"; exit 1; } )
}
fresh() {  # fresh <dir> <ranks>: a copy of the case's namelists with that many ranks
  rm -rf "$1"; mkdir -p "$1"
  cp $CASE/run/*_in $CASE/run/*.nml $CASE/run/datm.streams.txt.* "$1"/
  if [ "$CELLS" = mixed ]; then
    sed -i '' "s|$IN/domain_bgcscout7.nc|$IN/domain.lnd.f19.seven_mixed_cells.nc|g" "$1/lnd_in" "$1/datm_in"
    sed -i '' "s|$IN/surfdata_bgcscout7.nc|$INPUTDATA/lnd/clm2/surfdata_map/surfdata_1.9x2.5_simyr1850_c180306.nc|" "$1/lnd_in"
    grep -q seven_mixed_cells "$1/lnd_in" || { echo "domain not replaced in $1"; exit 1; }
  fi
  sed -i '' -E "s/^( *[a-z]+_ntasks *= *).*/\1$2/" "$1/drv_in"
  sed -i '' -E "s|^( *diro *= *).*|\1'.'|" "$1"/*_modelio.nml
}

mkdir -p $OUT
for n in 1 3 7; do fresh $OUT/${CELLS}_np$n $n; done
run $OUT/${CELLS}_np1 1 & run $OUT/${CELLS}_np3 3 & run $OUT/${CELLS}_np7 7 & wait

# Restart: 1 day, then continue 1 day from the restart files.
R=$OUT/${CELLS}_rst
fresh $R 3
sed -i '' -E "s/^( *stop_n *= *).*/\11/" $R/drv_in
run $R 3
sed -i '' -E "s/^( *start_type *= *).*/\1'continue'/" $R/drv_in
run $R 3
echo DONE
