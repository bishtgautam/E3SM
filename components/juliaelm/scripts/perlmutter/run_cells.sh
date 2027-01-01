#!/bin/bash
# ELM and JuliaELM side by side on a few cells cut out of the f09 grid (cut_cells.py), with a
# record of every step, to find where they part. Inside an allocation (salloc or sbatch):
#
#   run_cells.sh <name>:<model>[:<member>] ...     all at the same time, RANKS [4] ranks each
#     <name>    of cut_cells.py's files in $CELLS/inputs, <kind>[_<anything>] with
#               kind natural, urban or lake
#     <model>   elm, juliaelm or kelm (its build KELM_HASH [b0b471b026])
#     <member>  p1, p2, ...: the surface file with roundoff added (cut_cells.py --perturb)
# Environment: DRY=1 only writes the run directories, DAYS [31], CELLS [$PSCRATCH/juelm/cells], TAG [] added to the run's name,
#   ELM_EXE, JULIAELM_EXE (no default: bld/e3sm.exe of a brazil_juliaelm.sh case), ELM_NML and JULIAELM_NML: extra namelist lines, NHTFRQ [1], 0 for monthly
# Each run is in $CELLS/runs/<name>.<model>[.<member>][.<TAG>]. Its namelists are those of an
# f09 run of the same model, with the domain, surface file, ranks and length replaced.
umask 077
HERE=$(cd "$(dirname "$0")" && pwd)
. "${HERE}/env.sh"
CELLS=${CELLS:-${PSCRATCH}/juelm/cells}
E3=${PSCRATCH}/e3sm_scratch/pm-cpu
ELM_EXE=${ELM_EXE:-${E3}/build.elm.pm-cpu.gnu.f6b5ab3cdd/bld/e3sm.exe}
JULIAELM_CASES=${JULIAELM_CASES:-${PSCRATCH}/juelm/cases}
KELM_HASH=${KELM_HASH:-b0b471b026}
RANKS=${RANKS:-4}
DAYS=${DAYS:-31}
NHTFRQ=${NHTFRQ:-1}
. "$(\ls -d "${JULIAELM_CASES}"/f09_natural.I1850JU*ELM.*.g1 | head -1)/.env_mach_specific.sh" > /dev/null 2>&1

one() {
  local name model member kind ref run surf nml
  IFS=: read -r name model member <<< "$1"
  kind=${name%%_*}
  if [ "${model}" = elm ]; then
    ref=${E3}/f09_${kind}.elm.pm-cpu.f6b5ab3cdd/run; exe=${ELM_EXE}; nml=${ELM_NML}
  elif [ "${model}" = kelm ]; then
    ref=${E3}/f09_stock.kelm.pm-cpu.${KELM_HASH}.stock1y/run; exe=${E3}/build.kelm.pm-cpu.gnu.${KELM_HASH}/bld/e3sm.exe; nml=
  else
    ref=$(\ls -d "${JULIAELM_CASES}"/f09_"${kind}".I1850JU*ELM.*.g1 | head -1)/run; exe=${JULIAELM_EXE:?set JULIAELM_EXE}; nml=${JULIAELM_NML}
  fi
  run=${CELLS}/runs/${name}.${model}${member:+.${member}}${TAG:+.${TAG}}
  surf=${CELLS}/inputs/surfdata.${name}${member:+.${member}}.nc
  rm -rf "${run}"; mkdir -p "${run}/timing/checkpoints"
  cp "${ref}"/*_in "${ref}"/*.nml "${ref}"/datm.streams.txt.* "${ref}"/seq_maps.rc "${run}"/
  cd "${run}" || return 1
  sed -i -E "s#^( *(fatmlndfrc|domainfile) *= *).*#\1'${CELLS}/inputs/domain.${name}.nc'#" lnd_in datm_in
  sed -i -E "s|^( *fsurdat *= *).*|\1'${surf}'|; /^ *hist_(nhtfrq|mfilt) *=/d" lnd_in
  sed -i -E "s/^( *[a-z]+_ntasks *= *).*/\1${RANKS}/; s/^( *stop_n *= *).*/\1${DAYS}/; s/^( *stop_option *= *).*/\1'ndays'/; s/^( *case_name *= *).*/\1'cells'/; s/^( *force_stop_at *= *).*/\1'none'/" drv_in
  sed -i -E "s/^( *pio_numiotasks *= *).*/\1-99/; s/^( *pio_stride *= *).*/\1${RANKS}/; s|^( *dir[io] *= *).*|\1'${run}'|; s|^( *logfile *= *)[\"']([a-z]+)\.log.*|\1'\2.log'|" ./*_modelio.nml
  ! grep -q "$(dirname "${ref}")" ./*_in ./*.nml || { echo "FAILED ${run}: still names ${ref}"; return 1; }
  # The f09 cases from before the rename have JuELM's namelist, and the path of that package
  sed -i -E "s/^( *&?)juelm_/\1juliaelm_/; s#^( *juliaelm_path *= *).*/JuELM['\"].*#\1'${JULIAELM_SRC}'#" lnd_in
  local group=elm_inparm prec=" hist_ndens = 1"
  [ "${model}" = elm ] || { group=${model}_inparm; prec=; }
  { echo "&${group}"; [ "${NHTFRQ}" = 0 ] || { echo " hist_nhtfrq = ${NHTFRQ}"; echo " hist_mfilt = 100000"; }; [ -n "${prec}" ] && echo "${prec}"
    [ -n "${nml}" ] && echo "${nml}"; sed "0,/^&${group}/d" lnd_in; } > lnd_in.new && mv lnd_in.new lnd_in
  [ -n "${DRY}" ] && return
  srun --exact -n "${RANKS}" -c 2 --cpu-bind=cores ${MEM---mem-per-cpu=1900} "${exe}" > e3sm.log 2>&1
  grep -qsh "SUCCESSFUL TERMINATION" cpl.log* && echo "OK ${run}" || echo "FAILED ${run}"
}
for r in "$@"; do one "$r" & done
wait
