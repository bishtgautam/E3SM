# JuliaELM (E3SM component `juliaelm`)

JuliaELM is a third alternate LND component (`COMP_LND=juliaelm`), a Julia port of ELM
satellite phenology. The Julia package is the submodule `external_models/juliaELM`
(`git@github.com:bishtgautam/JuELM.git`, private); this directory holds only what
belongs to E3SM. It mirrors `components/jelm` of branch `bishtgautam/lnd/jelm`.

Naming: `juliaelm` in lowercase (component, files, namelist, compsets), `JuliaELM`
capitalized (package, prose), `juliaELM` for the submodule's folder. It was called JuELM until
2027-01-01. Still under the old name: this directory (`components/juelm`, to be renamed
later), the E3SM branch, the GitHub repository (the owner renames it to `juliaELM`, then
`.gitmodules` follows), and folders, cases and runs made before, such as `$PSCRATCH/juelm`.
Cases made before do not build or run with this code: make new ones. Restart files still can be read.

## Where things are — read this first

| Kind | Lives at | Rule |
|---|---|---|
| Always-on context | this file, and `external_models/juliaELM/CLAUDE.md` | Facts that stay true. Never status or plans. |
| The plan | `plans/active/` | Exactly one file. |
| Where we are now | `plans/STATUS.md` | Rewritten in place, under ~200 lines: what is ported, validated, broken, next. |
| Retired plans | `plans/archive/` | Dated on retirement, read-only. |

Start a session with `plans/STATUS.md`, then the plan. A session's story goes in the
commit message, never in STATUS.

## Laptop setup

Everything is on the Lacie drive, `juELM-scratch` = 
`/Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch`:

- `e3sm-juelm/`: this E3SM clone (branch `bishtgautam/lnd/juelm`, from `a899004464`).
  The JuliaELM submodule in it is the only working copy of the Julia code.
- `env.sh`: source it first. Julia 1.12.6 (`julia/julia-1.12.6`, a copy, so
  `~/.julia` is not used), `JULIA_DEPOT_PATH=julia-depot`, the PATH without Homebrew
  LLVM, SDKROOT, and `jl` (`julia --project=$JULIAELM_SRC`).
- `cases/`: cases with `bld/` and `run/` inside.
- `scripts/`, `logs/`, `plans/` (drafts before this directory existed).
- Reference data from ELM at `a899004464` is in `../jELM-scratch` (see its README):
  baselines, `windows/*.elmdiag.bin`, `coupler_reference/`.

Scripts (versioned in `scripts/`; working copies in `juELM-scratch/scripts/` and, for
`brazil_juliaelm.sh`, the laptop checkout `e3sm-elmxx/cime/scripts/`): `brazil_juliaelm.sh` (case at
1x1_brazil), `run_cells7.sh <exe>` (7 cells on 1/3/7 ranks + restart), `clone_e3sm_juliaelm.sh`.

## Perlmutter setup

`scripts/perlmutter/` (the laptop scripts above do not work there):

- `env.sh`: source it for `JULIAELM_JULIA`, the depot and `jl`. Julia 1.12.6 (official tarball)
  and the depot are in `/global/common/software/m5263/gbisht/juelm`, readable only by the
  owner. Compute nodes cannot write there, so packages are installed and precompiled on a
  login node (by `buildlib_cmake`, or `jl -e 'using Pkg; Pkg.instantiate()'`). NERSC's
  `julia` modules are not used.
- `brazil_juliaelm.sh pm-cpu`: makes and builds the 1x1_brazil case. Its `e3sm.exe` serves every grid.
- `f09_juliaelm.sh <pm-cpu|pm-gpu>`: a global f09 case with that executable. `KIND=natural|urban|lake|glacier|mixed|stock`
  picks kELM's f09 inputs (`e3sm-elmxx/cime/scripts/global_f09/inputs`), for which ELM and kELM
  runs of a year exist.
- `urban1k_juliaelm.sh <pm-cpu|pm-gpu>`: the Urban1k domain on 8 nodes, set up as the ELM, kELM and jELM timing runs.
- `cut_cells.py`, `run_cells.sh`, `compare_cells.py`: cut a few cells out of f09, run ELM and JuliaELM (and
  copies with roundoff added to the inputs) with a record of every step, and find where they part.
- ELM with the three `use_*_fix` options at JuliaELM's base version: branch `claude/project-thread-i5gzqq`. Set
  them in both models or in neither (`ELM_NML`, `JULIAELM_NML` of `run_cells.sh`).
- `compare_spread.py`: differences from ELM next to what ELM differs from itself after a 1e-13 change.
- `compare_f09.py <ELM run> <JuliaELM run> [<kELM run>]`: monthly h0, differences from ELM side by side.
- `compare_f09_year.py <ELM run> juliaelm=<run> kelm=<run> jelm=<run> --pass juliaelm`: a whole year, with the pass test.
- `env_gpu.sh`: Julia with the GPU packages. JuliaELM `gpu/bench.jl both <cpl.hi folder> <lnd_in>` compares and times
  the vegetated column on a GPU and the CPU.
- Cases go to `$PSCRATCH/juelm/cases` (purged). Accounts: m5451 (pm-cpu), gen0010_g (pm-gpu).

## Running a case — gotchas

1. `--driver mct` is required (`buildnml` asserts it); this repo defaults to moab.
2. Set `JULIAELM_JULIA` to the real julia binary and `JULIAELM_DEPOT` to the depot
   (`brazil_juliaelm.sh` does both from `env.sh`). `buildlib_cmake` asks that julia
   for its headers and libjulia, writes `Buildconf/juliaelmconf/juliaelm_julia.cmake`, and
   installs and precompiles JuliaELM's packages into the depot so that ranks do not
   compile at run time.
3. `./case.submit` fails on this laptop (hwloc); run
   `mpirun --mca btl self,sm -np N ../bld/e3sm.exe` in `run/`, after
   `mkdir -p run/timing/checkpoints`.
4. `1x1_brazil` runs on exactly 1 rank.
5. Julia's errors and backtraces go to `e3sm.log` (stderr), not `lnd.log`.

## How the pieces fit

| File | Role |
|---|---|
| `src/cpl/lnd_comp_mct.F90` | MCT layer: gsMap (size `ni*nj`, segments of land cells), domain, clock; one step per coupling interval; step 0 and 1 in the first call of a cold start |
| `src/main/juliaelmMod.F90` | namelist `juliaelm_inparm`, domain read (PIO), decomposition (cells dealt out one by one), gathers for restart and history, `rpointer.lnd` |
| `external_models/juliaELM/include/juliaelm_mod.F90` | Fortran bindings of the C API (compiled into the component) |
| `external_models/juliaELM/csrc/juliaelm_embed.c` | starts libjulia, loads JuliaELM, holds FP traps around calls |
| `cime_config/buildlib_cmake` | Filepath (adds `csrc/` and `include/` of the submodule), Julia paths, precompile |
| `components/cmake/build_model.cmake` | for `juliaelm`: include and link libjulia, rpath to its folder |

The coupler's x2l and l2x field lists go to Julia as they are; JuliaELM picks fields
by name. Julia never calls MPI.

## Coupler constraints (from kELM; do not "fix")

- gsMap `gsize` is `ni*nj`, not the number of land cells.
- Cell IDs are indices into the `ni*nj` grid; `area` passes through in radians^2;
  `aream` stays `-9999`; `mask` and `frac` come from the domain file.

## Registration outside this directory

- `cime_config/config_files.xml`: `COMP_ROOT_DIR_LND`, `COMPSETS_SPEC_FILE`, `PES_SPEC_FILE`
- `cime_config/config_archive.xml`: the `juliaelm` spec
- `cime_config/allactive/config_compsets.xml`: the `LND = [...]` help line
- `driver-{mct,moab}/cime_config/config_component_e3sm.xml`: `_DATM.*_(JULIA)?ELM`
  (`_JULIAELM` does not match `_ELM`)
- `components/cmake/build_model.cmake`, `.gitmodules`

## Not supported

Multi-instance, the moab driver, `RUN_TYPE=hybrid`, BGC, crops, wetland.
