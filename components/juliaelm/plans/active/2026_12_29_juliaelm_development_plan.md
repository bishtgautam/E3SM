# JuliaELM development plan (2026-12-29; decisions D1-D8 in ../STATUS.md)

JuliaELM: a Julia port of ELM satellite-phenology (SP) physics, coupled to E3SM as a third
alternate LND component beside kELM (C++/Kokkos) and jELM (Python/JAX).

The tracker is `../STATUS.md` (kELM's convention: one active plan, one status file rewritten
in place, durable facts in `components/juliaelm/CLAUDE.md`, a session's story in the commit
message).

---

## 1. Scope

- **Physics = kelm-v1.0 SP** (`e3sm-kelm-v1.0`, 5c5010cf03): natural vegetation on soil
  columns, urban, lake, glacier; SP phenology, SNICAR, photosynthesis, soil heat and water,
  snow, cold start and `finidat`, restart, history.
  kelm-v1.0 also has dust, TOP and fineTOP; they come last in local development (J9, decision D4).
- **Platforms, in order (D5):** all development and CPU testing on the laptop (J0–J10), then
  Perlmutter CPU (J11), then Perlmutter GPU (J12).
- **Not in scope for v1:** BGC, crops, transient land use, moab driver, multi-instance,
  wetland (kELM rejects it too).
- **Source of truth:** ELM Fortran at `a899004464`. jELM (`bishtgautam/jELM` @ 06cb4e4) is the
  main structural template, since a functional array port is closer to Julia than to C++.
  kELM is the template for the C API, Fortran bindings, restart variable list and step order.
- **Port order:** vegetated, then urban, lake, glacier (as requested).

## 2. Name

Decided (D1): **`juliaelm`** in lowercase, **`JuliaELM`** when capitalized (`juelm` and `JuELM` until 2027-01-01).
- Lowercase: the component (`COMP_LND=juliaelm`, `components/juliaelm`), the namelist group
  `juliaelm_inparm`, file names (`juliaelmMod.F90`, `juliaelm.h`, `juliaelm_mod.F90`), case variables
  (`JULIAELM_JULIA` is upper case as CIME requires), compsets `I1850JULIAELM` and `IJULIAELM`.
- Capitalized: the Julia package `JuliaELM` (repo `JuliaELM`, `using JuliaELM`), and prose.
- Julia's registry guidelines discourage a "Ju" prefix; that matters only if the package is
  ever registered publicly.

## 3. Locations

| What | Where |
|---|---|
| E3SM branch | `bishtgautam/lnd/juliaelm` at `a899004464` (**created**, ref only, not checked out) |
| E3SM checkout for JuliaELM | `juELM-scratch/e3sm-juelm` (D2), a separate clone on the Lacie drive, as jELM did (`e3sm-jelm` is 1.7 GB). The kelm-crops tree stays untouched. |
| Julia library repo | GitHub `git@github.com:bishtgautam/JuliaELM.git` (private, exists, empty). Working clone `juELM-scratch/JuELM` during J0–J1; from J1.2 on it is also the submodule `components/juliaelm/external_models/juliaELM` of `e3sm-juelm`. The `.gitmodules` URL stays SSH, as for kELM; Perlmutter needs an SSH key or token for the private repo. |
| Cases, EXEROOT, RUNDIR | `/Volumes/Lacie_GB/PNNL/for_data_transfer/e3sm/elmpy/juELM-scratch/cases/<case>/{bld,run}` |
| Julia depot | `JULIA_DEPOT_PATH=juELM-scratch/julia-depot` (D8). `~/.julia` is already 7.9 GB on a 98%-full disk. |
| Reference data (reused) | `jELM-scratch/cases/*.a899004464.baseline` (h1 half-hourly, h0, restarts), `jELM-scratch/windows/*/*.elmdiag.bin` (2-day kernel records), `jELM-scratch/coupler_reference/`, `jELM-scratch/inputs/` |
| Laptop toolchain | Machine `PNNL-L07D666226`, compiler `gnu11`, Open MPI, PIO2, AppleClang (drop Homebrew LLVM from PATH, set SDKROOT), `--driver mct`, Julia 1.12.6 (juliaup) |

No new ELM instrumentation is needed for SP: the jELM baselines and records cover every land
unit in the scope, with documented quirks (`jELM .../docs/potential-elm-bugs.md`, and the
"Things to know when comparing" in `jELM-scratch/README.md`).

## 4. Architecture

```
E3SM (Fortran)                                  JuliaELM (submodule)
components/juliaelm/                               include/juliaelm.h        C API (kELM-style)
  cime_config/  buildnml, buildlib_cmake,       include/juliaelm_mod.F90  Fortran bindings (iso_c_binding)
                config_component.xml,           csrc/juliaelm_embed.c     starts libjulia, gets entry points
                config_compsets.xml, ...        src/JuliaELM.jl           the package
  src/cpl/lnd_comp_mct.F90   MCT, gsMap,          src/api.jl           @cfunction entry points
                              import/export       src/{biogeophys,biogeochem,main,data_types,io}/
  src/main/juliaelmMod.F90      namelist, domain,  driver/run_site.jl     Julia standalone driver
                              decomposition,    driver/driver_f.F90    Fortran standalone driver (tests the wrappers)
                              PIO restart/history test/                unit + replay tests vs elmdiag.bin
                    |
                    +-- use juliaelm_mod --> juliaelm_embed.c --> libjulia --> JuliaELM
```

Design decisions, each with a recommendation (D-numbers are the open questions in STATUS):

- **D6 Embedding.** Start with libjulia embedding: `jl_init` once per rank, `using JuliaELM`, then
  fetch a table of `@cfunction` pointers so that every later call is a direct C call with no
  `jl_call` boxing. Arrays go across without copies (`unsafe_wrap` over Fortran memory, Float64,
  column-major). The same `juliaelm.h` can later be backed by a PackageCompiler/`juliac` shared
  library (J10/J11) without changing the Fortran side. A custom sysimage removes most of the JIT
  time to the first step.
- **D7 Fortran/Julia split.** Revised 2026-12-30 (owner): **as kELM**. Fortran owns the namelist,
  domain, decomposition, MCT, and *all* file I/O through PIO: the surface dataset, plant
  parameters, SNICAR tables and finidat read for the cells of each rank, and the restart and
  history files written across ranks. The library receives and returns per-rank arrays only and
  never opens a file in a coupled run, as the kELM library never does. Julia never calls MPI.
  The NCDatasets readers stay for the standalone Julia driver and the tests (and check the
  Fortran path), moved into a package extension so e3sm.exe does not load NetCDF/HDF5 jlls.
  (Until J9b–J9d: the thin-Fortran jELM pattern, Julia reading per rank with NCDatasets and
  writing restart/history on rank 1.)
- **Runtime guards** in `juliaelm_embed.c`, as in `jelm_python.c`:
  - hold and restore floating-point exceptions around each call, since debug E3SM builds trap FPEs;
  - set `JULIA_NUM_THREADS=1` by default;
  - make every call from the main thread;
  - catch Julia exceptions, print the backtrace, and return a nonzero code so Fortran calls `shr_sys_abort`.
- **CIME.** New case variable `JULIAELM_JULIA`, the path to the `julia` binary, like `JELM_PYTHON`.
  - `buildlib_cmake` asks that `julia` for its include directory, `libjulia` and the package
    environment, then writes `juliaelm_julia.cmake`.
  - `build_model.cmake` adds the includes, the link and an rpath for `juliaelm`.
  - Namelist `juliaelm_path` points at another checkout of the library without a rebuild, as `jelm_path` does.
- **Registration outside the component** (from the kELM/jELM diffs):
  - `cime_config/config_files.xml`: `COMP_ROOT_DIR_LND`, `COMPSETS_SPEC_FILE`, `PES_SPEC_FILE`
  - `cime_config/config_archive.xml`
  - the `LND = [...]` line in `cime_config/allactive/config_compsets.xml`
  - the four `_DATM.*_ELM` regexes in both `config_component_e3sm.xml` files. `_JULIAELM` does not
    match `_ELM`; use `_(JU)?ELM`.
  - the `.gitmodules` entry.
- **Julia code style.**
  - Kernels are plain functions over one column or patch and take explicit, typed arguments.
  - State is a struct of arrays laid out like the Fortran memory.
  - Steps allocate nothing: preallocated scratch, `@inbounds` only after validation.
  - Names follow kELM rule R6: every function names its ELM origin (`# ELM: SoilTemperatureMod :: Phasechange_beta`).
  - Results do not depend on the rank count (jELM computes cells in fixed-size blocks).
- **D5 CPU first, GPU last.** Write and test kernels on the laptop CPU, as per-column functions
  with no global state and no allocation. Wrapping them in KernelAbstractions.jl for Perlmutter
  GPU (J12) is then mechanical. Nothing GPU-specific goes in before J12.

## 5. Phases

Each step ends with a commit (in the library and/or E3SM) and a STATUS update. Exit criteria
are what make a step "done".

### J0 Setup
1. Clone `e3sm-juelm` on Lacie, check out `bishtgautam/lnd/juliaelm`, and update the submodules
   (reuse objects from the existing clones with `--reference` to save space).
2. Move the Julia depot to Lacie. Pin Julia 1.12.x in `Project.toml` `[compat]` and commit the Manifest.
3. Create the `JuliaELM` skeleton:
   - Project.toml with NCDatasets as the only dependency for now (plus Test);
   - CI-free local test runner;
   - README;
   - a CLAUDE.md for the library.
4. Add `juELM-scratch/README.md` and a `scripts/` folder (the jELM-scratch layout).

Exit: an empty package loads (`julia --project -e 'using JuliaELM'`), and the clone builds an
ELM `I1850ELM` 1x1_brazil case on Lacie (a toolchain sanity check).

### J1 Embedding spike, and a do-nothing coupled component (de-risk before any physics)
1. Add `juliaelm.h`, `juliaelm_embed.c` and `juliaelm_mod.F90` with `juliaelm_init/run/final` that only
   echo array sums. Build a standalone Fortran+MPI test program. Measure on 1 and 4 ranks:
   - start-up and first-call latency;
   - FPE trapping on and off;
   - Julia's signal handling under Open MPI (`--handle-signals`).
2. Add the `components/juliaelm` skeleton, copied from jELM:
   - `cime_config/*`, `lnd_comp_mct.F90`, `juliaelmMod.F90`, `juliaelm_cpl_indices.F90`;
   - export zero or constant fluxes;
   - compsets `I1850JULIAELM` and `IJULIAELM`;
   - the registration edits listed in section 4.
3. Add `cime/scripts/brazil_juliaelm.sh`, modelled on `brazil_jelm.sh`, with case, build and run on Lacie.

Exit: a 1x1_brazil I1850JULIAELM case builds and runs 5 days to `SUCCESSFUL TERMINATION`, on 1
rank, and a multi-cell grid on 4 ranks. Latency numbers recorded.

### J2 Infrastructure in Julia (standalone first)
- Constants, `elm_varpar`, parameter file, surface data, subgrid hierarchy
  (gridcell/landunit/column/patch with ELM's ordering and weights), vertical grid, soil
  properties (pedotransfer), orbit/solar zenith angle, time manager.
- Cold-start initial state; `finidat` read of an ELM restart file.
- DATM reader for the CLMNCEP Qian forcing (as `jelm/io/datm.py`), so the standalone driver runs
  without E3SM.
- `elmdiag.bin` reader (format: `jelm/io/elmdiag.py`, `kelm` `DiagReaderC`) and a replay test
  harness: load inputs at a record boundary, call the kernel, compare the outputs.
- History writer for the standalone driver (h1-like NetCDF, ELM field names).

Exit: initial state at 1x1_brazil and wrussia matches ELM's step-0 values to round-off.

### J3 Vegetated land unit (soil columns, natural PFTs)
Kernels go in ELM driver order. Each is validated by replay against the four windows
(`brazil_wet`, `brazil_dry`, `wrussia_winter`, `wrussia_melt`):

| Step | ELM modules |
|---|---|
| J3a | SatellitePhenology, SurfaceAlbedo (two-stream), SNICAR (+ snow aging), SurfaceRadiation, CanopySunShadeFractions |
| J3b | atm2lnd downscaling, CanopyHydrology, CanopyTemperature, FrictionVelocity, BareGroundFluxes, CanopyFluxes + Photosynthesis + SoilMoistStress, SoilFluxes |
| J3c | SoilTemperature (incl. phase change, ground heat flux) |
| J3d | SoilHydrology, SoilWaterMovement, RootWaterUpdate, HydrologyDrainage |
| J3e | SnowHydrology (layer combine/divide, compaction), BalanceCheck |
| J3f | full step in the Julia standalone driver; lnd2atm cell means |

Exit: every replayed kernel output within 1e-12 relative (or documented round-off).
- Standalone runs of 12 months at Brazil and 4 at wrussia, against the baseline h1: half-hourly
  values agree to round-off at first.
- Later drift is judged against ELM's own spread (the jELM criterion: within 1e-6, or within
  3x the rms of ELM against perturbed ELM).

### J4 Couple the vegetated land unit into E3SM
- `juliaelmMod.F90`: namelist, decomposition, finidat.
- MCT import/export with ELM's `lnd_import`/`lnd_export` signs and units.
- PIO restart (flat per-cell arrays from Julia, as jELM does).
- History through Julia or PIO (decide in J4; jELM writes it from Fortran).
- `juliaelm_path`.

Exit:
- 1x1_brazil and wrussia 5 days against `coupler_reference` (every l2x field, every step);
- 3+2 days with a restart identical to 5 days straight;
- 7 cells (`make_cells_domain.py`) identical on 1, 3 and 7 ranks;
- one month at Brazil against the ELM baseline.

### J5 Urban
UrbanAlbedo, UrbanRadiation, UrbanFluxes, the urban branches of SoilTemperature (building
temperature, heating and air conditioning) and the hydrology of roofs and roads.
Validation:
- windows `brazil_urban_warm` and `brazil_urban_ac`;
- case `brazil_urban100` (12 months);
- the urban part of `nhcell_mixed`.

Exit: as J3 and J4, including restart and rank tests with urban.

### J6 Lake
LakeFluxes, LakeTemperature, LakeHydrology, and lake albedo/radiation.
Validation:
- windows `brazil_lake_open`, `pamir_lake_frozen`, `pamir_lake_melt` and `pamir_lake_open`;
- cases `brazil_lake100` and `pamir_lake20`.

### J7 Glacier
Glacier columns (istice): snow capped at 1000 mm, ice melt.
Validation:
- windows `pamir_gla20_*` and `pamir_gla100_*`;
- cases `pamir_gla20` and `pamir_gla100`.
- Use the change in `SOILICE`, not `QICE_MELT` (README note).
- Remember kELM's glacier finidat fix (`9ee9ece4ae`: `ftdd`/`ftid`/`ftii` and the albedos).

### J8 Mixed cells
- `nhcell_mixed`, and `CELLS=mixed` on 1, 3 and 7 ranks.
- J4 leftovers: `finidat` start; one month at Brazil through E3SM against the ELM baseline.
- History parity and the year comparison moved to J9d (owner, 2026-12-30); finidat start to J9c.

### J9 Dust, TOP and fineTOP (last physics, D4)
- Dust emission (`DUST`) and its export, then TOP (`use_top_solar_rad`) and fineTOP
  (`use_finetop_rad`); never both at once, as in ELM.
- Validation: dust record groups in the land-unit windows; windows `top4_*`, `topgla4_*`,
  `ft7_finetop_*` and `ft4_finetop_*`; cases `top4_top`/`top4_pp`, `topgla4_top`,
  `ft7_finetop`/`ft7_pp` and `ft4_finetop`, with the porting notes in `jELM-scratch/README.md`.

### J9b Parallel input through PIO, as kELM (added 2026-12-30)
D7 revised: the Fortran wrappers read the input files, the library only receives arrays.
1. Fortran reads fsurdat with PIO darray reads for the cells each rank owns, after kELM's
   `kelmSurfdataMod.F90` (both grid conventions, `gridcell` or `lsmlon`×`lsmlat`), including the
   urban, lake, TOP and fineTOP fields (`HORIZON_ANGLE_DEG` with its sector dimension). No rank
   reads a global array (today every rank reads all of PCT_URBAN/PCT_LAKE/PCT_GLACIER).
2. The C API takes the per-rank arrays: one flat Float64 buffer per variable with its shape
   (cell, then layer/PFT/sector/...), by name, before `juliaelm_init`.
3. Julia builds `CellSurface`, urban and lake properties from arrays in memory. The NCDatasets
   readers become a source of the same arrays for the standalone driver and the tests.
4. The same for the plant parameter file and the SNICAR tables (read once, broadcast), as
   kELM's `kelmPftconMod`/`kelmSnicarMod`.
- Validation: the windows and coupled tests unchanged; the coupled runs (Brazil, the seven f19
  cells on 1, 3 and 7 ranks, nhcell_mixed, top4/ft4) bit for bit against the Julia-read runs;
  a check that the library opens no file in a coupled run.

### J9c Restart and finidat through PIO, as kELM (added 2026-12-30)
- Fortran writes and reads the restart with PIO across ranks, after kELM's `kelmRestMod.F90`;
  the library hands out and takes back its state as named per-rank arrays.
- finidat start through the same path (kELM `kelmFinidatMod.F90`; the J4 leftover).
- Validation: 1 day + restart + 1 day bit for bit with 2 days, on 1, 3 and 7 ranks, and
  restarts written on 3 ranks read on 7.

### J9d History output through PIO (was J9b; added 2026-12-30)
Done after J9, so the year comparison covers dust too.
- A cell-mean history tape like ELM's and kELM v1.0's h0: per-field averaging over patches,
  columns and landunits with ELM's rules (p2c, c2l with the urban `urbanf`/`urbans` scales,
  l2g; fields with no value over a landunit skipped or zero, as in kELM's
  `History.cpp` SetUrbanRule/SetLakeRule/SetGlacierRule). The library computes the cell
  means for its cells; Fortran accumulates and writes with PIO, after kELM's `kelmHistMod.F90`.
- Namelist control as kELM's: `hist_fincl` (field list), `hist_empty_htapes`, `hist_nhtfrq`
  (0 monthly, -N hourly, N steps), `hist_mfilt`; averages by default, instantaneous where ELM
  writes them. The present per-patch/per-landunit h1 tape stays as a debugging tape.
- Fields: at least kELM's year list (`jELM-scratch/scripts/run_year.sh`: TG ... SNOW, 57 fields).
- Validation: hourly and monthly tapes against ELM's h0 at the eight single cells and
  nhcell_mixed; written on 1, 3 and 7 ranks identical; restart in mid-month gives the same
  monthly mean.
- The three-way comparison ELM / kELM-v1.0 / JuliaELM over a year at the eight cells
  (`jELM-scratch/compare/elm_kelm_jelm_year.md` method, `compare_three.py`).

Exit: JuliaELM covers kelm-v1.0 SP on the laptop, with kELM's I/O design and its history output.

### J10 Laptop performance
- Sysimage or a compiled library.
- Allocation-free steps (`@allocated` tests).
- Type stability (JET.jl, or `@code_warntype` checks in the tests).
- Timers per phase, with ELM's names.
- Compare the time per step with ELM, kELM and jELM at Brazil and on a multi-cell grid.

### J11 Perlmutter CPU
- Julia module or juliaup in `$HOME`; depot on `/global/common/software` (shared read-only) or
  `$SCRATCH`; precompile or build a sysimage once, not on every rank.
- Cray MPICH, gnu. Check Julia's signal handling under Cray MPICH first.
- Repeat the J4, J8, J9 and J9b–J9d checks; PIO with several I/O tasks.
- Scaling runs, borrowing `components/kelm/scripts/scaling_cases.sh`.

### J12 Perlmutter GPU
- KernelAbstractions.jl over the per-column kernels, CUDA.jl backend on A100.
- Arrays stay on the GPU across a step; only coupler fields and history cross to the host.
- Results against the CPU run (as kELM's `compare_cpu_gpu_restarts.py` does), then scaling.

## 6. Validation assets to reuse (no new ELM runs needed for SP)

| Need | Asset |
|---|---|
| Kernel-level replay | `jELM-scratch/windows/<name>/<name>.elmdiag.bin` (68–70 record groups, 2 days each) |
| Standalone long runs | `jELM-scratch/cases/*.I1850ELM.a899004464.baseline/run/*.elm.h1.*` |
| Coupled l2x every step | `jELM-scratch/coupler_reference/<site>` (`run_coupler_reference.sh`) |
| ELM's own spread | `run_elm_perturbed.sh`, `bgc_self_spread.py`-style comparison |
| Compare scripts | `compare_landunits.py`, `compare_jelm.py`, `compare_cells.py`. Port to Julia or reuse with the jELM venv (they only read NetCDF). |
| Known ELM quirks to reproduce | `docs/potential-elm-bugs.md` in jELM; README "Things to know when comparing" |

## 7. Risks

| Risk | Mitigation |
|---|---|
| JIT latency at start-up on every rank (seconds to minutes) | Sysimage in J10; measured in J1 |
| Julia signal handlers vs MPI and Fortran runtimes (SIGSEGV is used for GC safepoints) | J1 spike on Open MPI; on Perlmutter check Cray MPICH first in J11 |
| FPE traps in debug builds | Hold and restore around every call (jELM does this) |
| Julia version drift (1.13 is out) | Pin 1.12.x plus the Manifest; move deliberately |
| Laptop disk | Everything (depot, clone, cases) on Lacie; check that it is mounted, as the kELM scripts do |
| Type instability or allocations hide in "working" code | Allocation and type tests from J3 on, not deferred to J10 |
| Two ELM ports to keep in sync with ELM bugs | Same quirk list as jELM; record new ones in `docs/potential-elm-bugs.md` |
