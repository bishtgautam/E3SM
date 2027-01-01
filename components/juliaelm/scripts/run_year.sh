#!/bin/bash
# JuliaELM in E3SM for a year at the sites of jELM's ELM/kELM year comparison, with ELM's
# hourly h0 tape of 57 fields (as jELM-scratch/year/<site>.ELMs), for
# tools/compare_year.py. Cold start on 0001-01-01, one rank, no restart.
#
#   ./run_year.sh <e3sm.exe built for juliaelm> [site ...]      output in year/<site>.JuliaELM
# Sites: 1x1_brazil wrussia_f19 brazil_lake100 brazil_urban100 pamir_lake20 pamir_gla20
# pamir_gla100 nhcell_mixed (default: all). DAYS=<n> runs n days instead of 365.
# Domain and surface data are those of the site's ELM year run (jELM-scratch/year/<site>.ELMs:
# 1x1 cut-outs for the f19 cells).
set -eo pipefail
EXE=${1:?usage: run_year.sh <e3sm.exe> [site ...]}
shift
. /Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch/env.sh
SITES=${*:-1x1_brazil wrussia_f19 brazil_lake100 brazil_urban100 pamir_lake20 pamir_gla20 pamir_gla100 nhcell_mixed}
DAYS=${DAYS:-365}
CASE=$JULIAELM_SCRATCH/cases/1x1_brazil.I1850JUELM.PNNL-L07D666226.gnu11.9f2e342b67.2026-12-29.j4
ELMS=$JULIAELM_SCRATCH/../jELM-scratch/year
OUT=$JULIAELM_SCRATCH/year
FIELDS="'TG','TSA','Q2M','TV','FSA','FSR','FIRA','FIRE','FSH','EFLX_LH_TOT','FGR','TAUX','TAUY','FCTR','FCEV','FGEV','FSH_V','FSH_G','BTRAN','QVEGE','QINTR','H2OCAN','H2OSNO','SNOW_DEPTH','FSNO','QSNOMELT','QSNWCPICE','QRGWL','QRUNOFF','QOVER','QDRAI','QDRAI_PERCH','QINFL','QH2OSFC','QCHARGE','H2OSFC','ZWT','WA','TSOI','SOILLIQ','SOILICE','H2OSOI','TSOI_ICE','SOILLIQ_ICE','SOILICE_ICE','QICE_MELT','TLAKE','LAKEICEFRAC','LAKEICETHICK','TBUILD','URBAN_AC','URBAN_HEAT','HEAT_FROM_AC','WASTEHEAT','TG_U','RAIN','SNOW'"

value() {  # value <file> <key>: a quoted namelist value
  sed -n -E "s/^ *$2 *= *['\"](.*)['\"].*/\1/p" "$1" | head -1
}

run_site() {
  local site=$1 d=$OUT/$1.JuliaELM
  local domain surface base_domain base_surface
  domain=$(value $ELMS/$site.ELMs/lnd_in fatmlndfrc)
  surface=$(value $ELMS/$site.ELMs/lnd_in fsurdat)
  base_domain=$(value $CASE/run/lnd_in fatmlndfrc)
  base_surface=$(value $CASE/run/lnd_in fsurdat)
  [ -n "$domain" ] && [ -n "$surface" ] || { echo "no domain or surface for $site"; return 1; }
  rm -rf "$d"; mkdir -p "$d/timing/checkpoints"
  cp $CASE/run/*_in $CASE/run/*.nml $CASE/run/datm.streams.txt.* $CASE/run/seq_maps.rc "$d"/
  # That case is from before the rename: its namelist is JuELM's, with the path of that package
  sed -i '' -E "s/^( *&?)juelm_/\1juliaelm_/; s#^( *juliaelm_path *= *).*/JuELM['\"].*#\1'$JULIAELM_SRC'#" "$d/lnd_in"
  sed -i '' "s|$base_domain|$domain|g" "$d/lnd_in" "$d/datm_in"
  sed -i '' "s|$base_surface|$surface|" "$d/lnd_in"
  grep -q "$domain" "$d/datm_in" && grep -q "$surface" "$d/lnd_in" || { echo "grid not replaced for $site"; return 1; }
  sed -i '' -E -e "s/^( *hist_empty_htapes *= *).*/\1.true./" -e "s/^( *hist_fincl1 *= *).*/\1$FIELDS/" \
      -e "s/^( *hist_nhtfrq *= *).*/\1-1/" -e "s/^( *hist_mfilt *= *).*/\110000/" \
      -e "s/^( *hist_nsteps *= *).*/\10/" "$d/lnd_in"
  sed -i '' -E -e "s/^( *stop_option *= *).*/\1'ndays'/" -e "s/^( *stop_n *= *).*/\1$DAYS/" \
      -e "s/^( *restart_option *= *).*/\1'never'/" -e "s/^( *hist_option *= *).*/\1'never'/" \
      -e "s/^( *start_type *= *).*/\1'startup'/" -e "s/^( *[a-z]+_ntasks *= *).*/\11/" "$d/drv_in"
  sed -i '' -E "s|^( *diro *= *).*|\1'.'|" "$d"/*_modelio.nml
  ( cd "$d" && mpirun -np 1 --mca btl self,sm --oversubscribe --bind-to none "$EXE" > e3sm.manual.log 2>&1
    grep -qh "SUCCESSFUL TERMINATION" cpl.log.* ) && echo "OK $site" || echo "RUN FAILED $site"
}

mkdir -p $OUT
for site in $SITES; do run_site $site & done
wait
echo DONE
