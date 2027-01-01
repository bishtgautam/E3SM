#!/bin/bash
# JuliaELM in E3SM on seven cells (jELM's bgcscout7 domain and surface data): the same
# executable on 1, 3 and 7 ranks for 2 days, and on 3 ranks as 1 day + 1 day from the
# restart files (the second day also on 7 ranks, in <name>_rst7). Coupler history every step; compare with tools/compare_cpl.jl.
#
#   ./run_cells7.sh <e3sm.exe built for juliaelm>        output in coupled/cells7_{np1,np3,np7,rst}
#   CELLS=mixed ./run_cells7.sh <e3sm.exe>            jELM's seven f19 cells with glacier, lake and
#                                                     urban land; output in coupled/mixed_{np1,np3,np7,rst}
#   CELLS=top4|topgla4|ft4|ft7                        the TOP (use_top_solar_rad) and fineTOP
#                                                     (use_finetop_rad) grids of jELM's coupler references
# Environment: JULIAELM_PATH=<JuliaELM checkout> runs another copy of the library (juliaelm_path);
# TAG=<suffix> writes coupled/<CELLS>_<TAG>_{np1,...}; RANKS="1 3" picks the rank counts;
# JULIAELM_CHECK_INPUTS=1 has JuliaELM check the arrays the Fortran reader hands it against the files.
# JULIAELM_NML='hist_nhtfrq = -5, hist_mfilt = 100' adds namelist settings to juliaelm_inparm.
#
# The executable does not depend on the grid, so the 7-cell case is only set up (for its
# namelists), not built.
set -eo pipefail
EXE=${1:?usage: run_cells7.sh <e3sm.exe>}
. /Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch/env.sh
IN=$JULIAELM_SCRATCH/../jELM-scratch/inputs
INPUTDATA=${INPUTDATA:-$HOME/projects/e3sm/cesm-inputdata}
CASE=$JULIAELM_SCRATCH/cases/cells7.I1850JULIAELM
OUT=$JULIAELM_SCRATCH/coupled
CELLS=${CELLS:-cells7}
NAME=$CELLS${TAG:+_$TAG}
RANKS=${RANKS:-1 3 7}
CR=$JULIAELM_SCRATCH/../jELM-scratch/coupler_reference
case $CELLS in   # domain, surface file and option of the TOP/fineTOP grids, from their ELM runs
  top4)    REF=top4_top;    OPT=use_top_solar_rad ;;
  topgla4) REF=topgla4_top; OPT=use_top_solar_rad ;;
  ft4)     REF=ft4_finetop; OPT=use_finetop_rad ;;
  ft7)     REF=ft7_finetop; OPT=use_finetop_rad ;;
  *)       REF= ;;
esac
if [ -n "$REF" ]; then
  DOMAIN=$(sed -n "s/^ *fatmlndfrc *= *'\(.*\)'/\1/p" $CR/$REF/lnd_in)
  SURF=$(sed -n "s/^ *fsurdat *= *'\(.*\)'/\1/p" $CR/$REF/lnd_in)
fi

if [ ! -d "$CASE" ]; then
  cd $E3SM_JULIAELM/cime/scripts
  ./create_newcase -case $CASE -res ELM_USRDAT -mach PNNL-L07D666226 -compiler gnu11 \
    -compset I1850JULIAELM --driver mct
  cd $CASE
  ./xmlchange DATM_CLMNCEP_YR_END=1948,PIO_TYPENAME=netcdf,MPILIB=openmpi,PIO_VERSION=2
  ./xmlchange LND_DOMAIN_PATH=$IN,ATM_DOMAIN_PATH=$IN
  ./xmlchange LND_DOMAIN_FILE=domain_bgcscout7.nc,ATM_DOMAIN_FILE=domain_bgcscout7.nc
  ./xmlchange RUNDIR=$CASE/run,EXEROOT=$CASE/bld,NTASKS=3
  ./xmlchange JULIAELM_JULIA=$JULIAELM_JULIA,JULIAELM_DEPOT=$JULIA_DEPOT_PATH
  ./xmlchange STOP_OPTION=ndays,STOP_N=2,REST_OPTION=ndays,REST_N=1,HIST_OPTION=nsteps,HIST_N=1
  echo "fsurdat = '$IN/surfdata_bgcscout7.nc'" >> user_nl_juliaelm
  echo "hist_nsteps = 1" >> user_nl_juliaelm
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
  elif [ -n "$REF" ]; then
    sed -i '' "s|$IN/domain_bgcscout7.nc|$DOMAIN|g" "$1/lnd_in" "$1/datm_in"
    sed -i '' "s|$IN/surfdata_bgcscout7.nc|$SURF|" "$1/lnd_in"
    sed -i '' "s|^&juliaelm_inparm|\&juliaelm_inparm\n $OPT = .true.|" "$1/lnd_in"
    grep -q "$OPT" "$1/lnd_in" && grep -q "$DOMAIN" "$1/datm_in" || { echo "grid not replaced in $1"; exit 1; }
  fi
  [ -n "$JULIAELM_PATH" ] && sed -i '' -E "s|^( *juliaelm_path *= *).*|\1'$JULIAELM_PATH'|" "$1/lnd_in"
  if [ -n "$JULIAELM_NML" ]; then
    sed -i '' "s|^&juliaelm_inparm|\&juliaelm_inparm\n $JULIAELM_NML|" "$1/lnd_in"
  fi
  sed -i '' -E "s/^( *[a-z]+_ntasks *= *).*/\1$2/" "$1/drv_in"
  sed -i '' -E "s|^( *diro *= *).*|\1'.'|" "$1"/*_modelio.nml
}

mkdir -p $OUT
for n in $RANKS; do fresh $OUT/${NAME}_np$n $n; done
for n in $RANKS; do run $OUT/${NAME}_np$n $n & done; wait

# Restart: 1 day, then continue 1 day from the restart files.
R=$OUT/${NAME}_rst
fresh $R 3
sed -i '' -E "s/^( *stop_n *= *).*/\11/" $R/drv_in
run $R 3
# and the same restart files read on 7 ranks
rm -rf ${R}7; /bin/cp -Rf $R ${R}7
sed -i '' -E "s/^( *[a-z]+_ntasks *= *).*/\17/" ${R}7/drv_in
for d in $R ${R}7; do sed -i '' -E "s/^( *start_type *= *).*/\1'continue'/" $d/drv_in; done
run $R 3 & run ${R}7 7 & wait
echo DONE
