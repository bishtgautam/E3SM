#!/bin/bash
# JuliaELM in E3SM at jELM's wrussia cell (f19 surface data, one natural-vegetation cell):
# 5 days with coupler history every step, for comparison with ELM's
# jELM-scratch/coupler_reference/wrussia_f19 (tools/compare_cpl.jl).
#
#   ./run_wrussia.sh <e3sm.exe built for juliaelm>        output in coupled/wrussia_f19
#
# The executable does not depend on the grid, so the case is only set up (for its
# namelists), not built.
set -eo pipefail
EXE=${1:?usage: run_wrussia.sh <e3sm.exe>}
. /Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch/env.sh
IN=$JULIAELM_SCRATCH/../jELM-scratch/inputs
CASE=$JULIAELM_SCRATCH/cases/wrussia_f19.I1850JULIAELM
OUT=$JULIAELM_SCRATCH/coupled/wrussia_f19

if [ ! -d "$CASE" ]; then
  cd $E3SM_JULIAELM/cime/scripts
  ./create_newcase -case $CASE -res ELM_USRDAT -mach PNNL-L07D666226 -compiler gnu11 \
    -compset I1850JULIAELM --driver mct
  cd $CASE
  ./xmlchange DATM_CLMNCEP_YR_END=1948,PIO_TYPENAME=netcdf,MPILIB=openmpi,PIO_VERSION=2
  ./xmlchange LND_DOMAIN_PATH=$IN,ATM_DOMAIN_PATH=$IN
  ./xmlchange LND_DOMAIN_FILE=domain.lnd.f19.wrussia_natveg.nc,ATM_DOMAIN_FILE=domain.lnd.f19.wrussia_natveg.nc
  ./xmlchange RUNDIR=$CASE/run,EXEROOT=$CASE/bld,NTASKS=1
  ./xmlchange JULIAELM_JULIA=$JULIAELM_JULIA,JULIAELM_DEPOT=$JULIA_DEPOT_PATH
  ./xmlchange STOP_OPTION=ndays,STOP_N=5,HIST_OPTION=nsteps,HIST_N=1
  echo "fsurdat = '$HOME/projects/e3sm/cesm-inputdata/lnd/clm2/surfdata_map/surfdata_1.9x2.5_simyr1850_c180306.nc'" >> user_nl_juliaelm
  ./case.setup
  ./preview_namelists
fi

rm -rf "$OUT"; mkdir -p "$OUT/timing/checkpoints"
cp $CASE/run/*_in $CASE/run/*.nml $CASE/run/datm.streams.txt.* "$OUT"/
sed -i '' -E "s|^( *diro *= *).*|\1'.'|" "$OUT"/*_modelio.nml
cd "$OUT"
mpirun -np 1 --mca btl self,sm "$EXE" > e3sm.manual.log 2>&1 || true
grep -qh "SUCCESSFUL TERMINATION" cpl.log.* && echo "OK $OUT" || { echo "RUN FAILED $OUT"; exit 1; }
