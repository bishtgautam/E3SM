#!/bin/bash
# JuliaELM in E3SM started from an ELM restart (finidat), beside ELM's own startup from the same
# file (juELM-scratch/finidat_ref/<site>: 2 days from elm.r.0001-02-01, coupler history each
# step), for tools/compare_cpl.jl. Also on 3 ranks for the cells of mixed grids.
#
#   ./run_finidat.sh <e3sm.exe built for juliaelm> [site ...]      output in finidat/<site>[_np<n>]
# Sites: 1x1_brazil brazil_urban100 pamir_gla20 nhcell_mixed, and mixed (jELM's seven f19
# cells from ELM's restart of 0001-01-02) (default: all). RANKS="1 3 7" for mixed.
set -eo pipefail
EXE=${1:?usage: run_finidat.sh <e3sm.exe> [site ...]}
shift
. /Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch/env.sh
SITES=${*:-1x1_brazil brazil_urban100 pamir_gla20 nhcell_mixed mixed}
RANKS=${RANKS:-1}
CASE=$JULIAELM_SCRATCH/cases/1x1_brazil.I1850JUELM.PNNL-L07D666226.gnu11.9f2e342b67.2026-12-29.j4
REF=$JULIAELM_SCRATCH/finidat_ref
OUT=$JULIAELM_SCRATCH/finidat

value() {  # value <file> <key>: a quoted namelist value
  sed -n -E "s/^ *$2 *= *['\"](.*)['\"].*/\1/p" "$1" | head -1
}

ref_value() {  # ref_value <site> <key>: a number of the reference run's drv_in
  sed -n -E "s/^ *$2 *= *([0-9]+).*/\1/p" $REF/$1/drv_in | head -1
}

run_site() {
  local site=$1 np=$2 d=$OUT/$1_np$2
  local domain surface finidat base_domain base_surface
  domain=$(value $REF/$site/lnd_in fatmlndfrc)
  surface=$(value $REF/$site/lnd_in fsurdat)
  finidat=$(value $REF/$site/lnd_in finidat)
  base_domain=$(value $CASE/run/lnd_in fatmlndfrc)
  base_surface=$(value $CASE/run/lnd_in fsurdat)
  rm -rf "$d"; mkdir -p "$d/timing/checkpoints"
  cp $CASE/run/*_in $CASE/run/*.nml $CASE/run/datm.streams.txt.* $CASE/run/seq_maps.rc "$d"/
  # That case is from before the rename: its namelist is JuELM's, with the path of that package
  sed -i '' -E "s/^( *&?)juelm_/\1juliaelm_/; s#^( *juliaelm_path *= *).*/JuELM['\"].*#\1'$JULIAELM_SRC'#" "$d/lnd_in"
  sed -i '' "s|$base_domain|$domain|g" "$d/lnd_in" "$d/datm_in"
  sed -i '' "s|$base_surface|$surface|" "$d/lnd_in"
  sed -i '' -E "s|^( *finidat *= *).*|\1'$finidat'|" "$d/lnd_in"
  grep -q "$finidat" "$d/lnd_in" || { echo "no finidat line in lnd_in for $site"; return 1; }
  sed -i '' -E -e "s/^( *stop_option *= *).*/\1'ndays'/" -e "s/^( *stop_n *= *).*/\1$(ref_value $site stop_n)/" \
      -e "s/^( *start_ymd *= *).*/\1$(ref_value $site start_ymd)/" \
      -e "s/^( *restart_option *= *).*/\1'never'/" -e "s/^( *history_option *= *).*/\1'nsteps'/" \
      -e "s/^( *history_n *= *).*/\11/" -e "s/^( *start_type *= *).*/\1'startup'/" \
      -e "s/^( *[a-z]+_ntasks *= *).*/\1$np/" "$d/drv_in"
  sed -i '' -E "s|^( *diro *= *).*|\1'.'|" "$d"/*_modelio.nml
  ( cd "$d" && mpirun -np $np --mca btl self,sm --oversubscribe --bind-to none "$EXE" > e3sm.manual.log 2>&1
    grep -qh "SUCCESSFUL TERMINATION" cpl.log.* ) && echo "OK $site np$np" || echo "RUN FAILED $site np$np"
}

mkdir -p $OUT
for site in $SITES; do for np in $RANKS; do run_site $site $np & done; done
wait
echo DONE
