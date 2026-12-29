# kELM

kELM is a second, alternate LND component (`COMP_LND=kelm`), intended to become a
Kokkos/C++ port of Fortran ELM. It was added by mirroring how RDycore was added as
an alternate ROF, minus PETSc.

## Where things are — read this first

Three kinds of document, three homes, one rule each. **Do not create a fourth
kind.**

| Kind | Lives at | Rule |
|---|---|---|
| **Always-on context** | `components/kelm/CLAUDE.md` (this file) | Facts that stay true across sessions: layout, invariants, build gotchas. **Never** holds status or plans. |
| **The plan** | `plans/active/` | **Exactly one file.** If there are two, one is wrong -- fix that before doing anything else. Long-lived; edited deliberately. |
| **Where we are now** | `plans/STATUS.md` | **One file, rewritten in place** each session. Never dated, never appended to. **Keep it under ~200 lines.** It carries a physics ledger and an outstanding-bug list, not narrative. |
| **Retired plans** | `plans/archive/` | Dated on retirement. Read-only thereafter. |

**Start any session by reading `plans/STATUS.md`, then the single file in
`plans/active/`.** STATUS says where the cursor is; the plan says where we are
going; this file says what is always true.

Why the split: a plan and a status snapshot have different lifecycles. The plan
changes rarely and on purpose; status changes every session. Keeping them as
peers in one directory -- which is how this started -- makes it impossible to tell
which is authoritative. If a finding is durable (a build gotcha, an invariant) it
belongs **here**; if it changes what we will do, it belongs in the **plan**; if it
is just where we stopped, it belongs in **STATUS.md**.

Do not add dated handoff files. That is what STATUS.md replaced.

**And do not let STATUS.md grow into one.** It reached 2063 lines once, 56% of
it a single section of accreted session narrative, and had to be retired to
`plans/archive/2026_08_16_status_stages_1_4.md`. The rule that prevents a
repeat: **a session's story goes in the commit message** -- searchable, attached
to the change, and never needing to be pruned. STATUS.md answers only four
questions: what is ported, what is validated, what is broken, what is next.

**Current state is NOT recorded here** -- it changes every session and this file
does not. See `plans/STATUS.md`, which carries the physics ledger (what is
ported, what is validated, with what evidence) and the outstanding-bug list.

## Running a case

Two helper scripts (untracked, in the `cime` submodule, alongside the pre-existing
`brazil.sh`):

```bash
cd cime/scripts
./brazil_kelm.sh    # I1850KELM @ 1x1_brazil,  NTASKS=1
./f19_f19_kelm.sh   # I1850KELM @ f19_f19,     NTASKS=4
```

Then `./case.build`, and run. Three gotchas, all of which will bite:

1. **Pick the driver on purpose.** Without `--driver`, this repo builds a case with
   `COMP_INTERFACE=moab` (from `driver-moab/cime_config/config_component.xml`), for
   ELM too. kELM runs with both drivers and gives the same answers; `--driver moab`
   needs `MOAB_ROOT` in the machine's configuration. The two drivers need separate
   builds. See "The two drivers".
2. **`./case.submit` fails on this laptop** with an hwloc error -- the machine's
   `mpirun` args include `--bind-to hwthread`, which macOS does not support. Run
   the exe directly instead:
   ```bash
   cd run && mkdir -p timing/checkpoints
   mpirun -np 4 ../bld/e3sm.exe > e3sm.manual.log 2>&1
   ```
   `run/timing/checkpoints` must exist or the run aborts.
3. **`1x1_brazil` must run on exactly 1 rank.** It is a single grid cell; DATM
   aborts (`shr_tInterp_getCosz: lon lat cosz sizes disagree`) on ranks that get
   zero points, and `kelm_init` aborts if `npes > numg`.

Check `run/lnd.log.*` for the kELM banner and per-rank cell counts, and
`run/cpl.log.*` for `lnd model present = T` and `--- checking atm/land domains ---`.

## Source layout

| File | Role |
|---|---|
| `src/cpl/lnd_comp_mct.F90` | Coupling layer for both drivers: `lnd_{init,run,final}_mct`, gsMap, domain; MOAB code under `HAVE_MOAB` |
| `src/cpl/kelmLndExportMod.F90` | l2x export: ELM's `lnd_export` signs/units over the library's `lnd2atm` cell means (`Lnd2Atm.cpp`) |
| `src/main/kelmMod.F90`    | Decomposition + namelist + `kelm_{init,run,final}` |
| `src/main/kelmIO.F90`     | PIO read of the land domain file |
| `src/main/kelmSpmdMod.F90`| `mpicom_lnd`, `iam`, `npes`, `masterproc`, `LNDID` |

`kelmMod.F90` deliberately mirrors `components/rdycore/src/main/rdycoreMod.F90`
(same public names: `num_cells_owned`, `num_cells_global`, `natural_id_cells_owned`)
but has no PETSc.

There is no `kelm_cpl_indices.F90` yet -- add it (from
`components/elm/src/cpl/elm_cpl_indices.F90`) in the same change that first reads
field values out of `x2l_l`.

## Naming — standing rules for kELM C++ (owner-approved 2026-10-04)

Goal: an ELM developer finds the kELM counterpart of any ELM subroutine by
grepping its ELM name. Details and the full rename inventory: development
plan, Part 5.

- **R1 Files** are named after the ELM module they port, minus `Mod`
  (`SoilMoistStressMod` → `SoilMoistStressImpl.h` / `…Data.h`).
- **Directories** mirror ELM's `src/`: `src/{biogeophys,biogeochem,data_types,main,utils}`
  in the submodule, each module's header and source together; `include/` holds
  only the public API (`kELM.h`, `kELMMacros.h`, `kelm_mod.F90`, `finclude/`).
  The include root is `src/`: `#include "biogeophys/SoilTemperatureImpl.h"`.
  Containers live in `data_types/`, the C API and history/restart in `main/`.
- **R2 Kernel functions** carry the ELM subroutine name, plus at most one element
  suffix: `Column`, `Patch`, `Landunit`.
- **R3** Rename only where kELM uses *different words* from ELM. Pure style
  variants stay (`PhaseChangeBeta` for `Phasechange_beta`, `SnicarAdRt` for
  `SNICAR_AD_RT`) and are covered by R6.
- **R4 Data structs** for one kernel: ELM subroutine name + `Data`.
- **R5 Field names are not changed to ELM's spelling, and kELM does not add
  underscores.** kELM's camelCase names are its convention. **Snow and soil are
  separate arrays, the snow index reversed relative to ELM's** (`SnowIndexing.h`),
  and the urban per-surface members stay — one kernel serves all five surfaces.
- **R6** Every ported function's header names its ELM origin by subroutine, not
  line number: `// ELM: SoilTemperatureMod :: Phasechange_beta`. Every field
  declaration names its ELM variable: `// ELM: col_ws%h2osoi_liq`,
  `// ELM: SoilFluxes local egsmax`. Check an `inst%member` against ELM's type
  definitions before writing it: 68 earlier references named owners that do not exist.
- **R6a BGC C/N/P (owner-approved 2026-12-17).** A member ELM has once per
  element lives once, in an element base struct (`VegElementState`,
  `ColElementFlux`, ... ; N/P-only members in `*NutrientState/Flux`), under
  ELM's name with the element letter removed (`leafc`/`leafn`/`leafp` ->
  `leaf`). Its `// ELM:` comment lists every ELM name it stands for:
  `// ELM: veg_cs%leafc, veg_ns%leafn, veg_ps%leafp`. ELM's irregular pairs
  (`potential_immob_vr` / `potential_immob_p_vr`) are listed the same way,
  never guessed. Element-only members keep ELM's names. Plain structs and
  plain functions: no inheritance, no templates; a shared kernel takes the
  base struct, which is the same type for C, N and P. **Crop-only members
  (owner, 2026-12-20) follow the same rule in their own container**:
  `CropPatchData` holds `CropCarbonState { CropElementState base; }`,
  `CropNitrogenFlux { base; CropNutrientFlux nutrient; ... }`, ... (`grain` for
  `grainc`/`grainn`/`grainp`). Natural patches never carry them.
- **R7** kELM-only constructs say so: `// kELM-only: block inside
  HydrologyNoDrainage, no ELM subroutine`.
- Validation test names and namelist kernel tokens keep their current names
  (tests match instrumented ELM's diagnostic labels; tokens are user-facing).

## One step is one library call (since 2026-11-11)

The physics order of a step lives in the library, `kELMRunStep`
(`external_models/kelm/src/main/kELMDriver.cpp`): root stress, photosynthesis
forcing, the canopy/flux block, ground heat flux, the soil/hydrology block,
then phenology and SurfaceAlbedo on doalb steps. `kelm_run` keeps what is the
host's (forcing push, restart read, first-step lazy builds, one-time pushes,
history, reports) and fills `kELMStepInputs`. A kernel added to the step goes
into `kELMDriver.cpp`, not the Fortran.

- Kernel switches go over once (`kelm_kernels_push` -> `kELMSetActiveKernels`);
  the grouping rules (lake as a set, urbanrad+urbanflux, both need soiltemp)
  are the library's.
- KELM_DIAG snapshots, KELM_WBAL marks and the ELM-named phase timers
  (`l:begwbal` .. `l:urbsurfalb`) come back through `kelm_step_hook`, a C
  callback registered only when one of them is on. A new trace point is a
  new `KELM_STAGE_*` in `kELM.h` plus a case in the hook.
- Diagnostics recomputed every step for the export only (`u10_elm`, `fv`)
  live in `FrictionVelocityDiagData` (`biogeophys/`), outside the containers
  the restart registry generator scans, so they are not restarted.

## Coupler constraints -- do not "fix" these

Read out of `driver-mct/main/seq_domain_mct.F90`; each one aborts the run if broken.

- **gsMap `gsize` is `nlon_g*nlat_g`, not `num_cells_global`.** The segments cover
  only active land cells (`mask == 1`, ELM's `numg`), but the global size must match
  the atm grid or `seq_domain_mct.F90:211` aborts on `gatmsize /= glndsize`. This is
  exactly what ELM does in `lnd_setgsmap_mct`.
- `natural_id_cells_owned` holds global **grid** IDs (indices into the `ni*nj` arrays),
  not land-cell ordinals, so it indexes the domain arrays directly.
- **`area` passes through unconverted.** The domain file stores radians^2, which is
  what the coupler wants. (ELM multiplies by `re**2` on read and divides by `re*re`
  on export -- a round trip.)
- **`aream` is left at `-9999`.** The atm-lnd mapper fills it in.
- `mask` and `frac` come straight from the domain file, which is what satisfies
  `seq_domain_check_fracmask` (it aborts on `frac /= 0` where `mask == 0`).
- **`lnd_domain` is a MOAB-only `seq_infodata_PutData` argument.** It exists in
  `driver-moab/shr/seq_infodata_mod.F90` but not in driver-mct's, so the call that
  passes it sits under `HAVE_MOAB`.

## The two drivers (MOAB since 2026-12-26)

driver-mct and driver-moab call the same `lnd_{init,run,final}_mct`. The build defines
`HAVE_MOAB` when `COMP_INTERFACE=moab`; all MOAB code is under it, in
`src/cpl/lnd_comp_mct.F90` only. Durable facts:

- **kELM registers its owned land cells as a MOAB point cloud** (app `LNDMB`, id
  `mlnid`), as ELM does. `GLOBAL_ID` is the global grid ID, the gsMap's. The coupler
  reads its own land mesh from the `lnd_domain` file (`fatmlndfrc`), drops the
  `mask == 0` cells, and matches by that ID.
- **Fields travel in MOAB tags, not in `x2l_l`/`l2x_l`.** Those vectors are still built,
  for the field indices and the BGC streams' grid, but carry no data under MOAB. Read
  or write coupler fields through the arrays `kelm_import` and `kelm_lnd_export` take.
- **Tags are (cell, field); kELM's arrays are (field, cell).** `moab_import` and
  `moab_export` transpose.
- **Area goes over in radians^2, unconverted**, and `aream` is only defined: the coupler
  fills it.
- **Checked 2026-12-26, land-only (DATM), bit for bit against MCT**, h0 and restarts:
  SP, transient land use and BGC on ne4pg2 (5 days, 4 ranks; BGC on 30 cells), and
  transient crops on 10 cells (8 days across January 1). SP on 1, 2 and 4 ranks and
  crops on 1 and 2 agree, and restarts are exact. Not run: EAM/EAMxx, MOSART, GPU.

## Namelist

The file is **`lnd_in`** (namelist files are named after the component *class*, so
kELM uses the same name as ELM), group `kelm_inparm`, holding `do_kelm` and
`fatmlndfrc`. It is produced by the perl `bld/build-namelist` (adapted from
`components/rdycore/bld/build-namelist`), driven by `cime_config/buildnml`.
`fatmlndfrc` is set from `LND_DOMAIN_PATH`/`LND_DOMAIN_FILE` -- change those with
`./xmlchange`, not by overriding the namelist, or the domain will stop matching the
one the coupler checks against.

## Registration lives outside this directory

Adding or renaming compsets also touches, in the repo root:

- `cime_config/config_files.xml` -- `COMP_ROOT_DIR_LND`, `COMPSETS_SPEC_FILE`,
  `PES_SPEC_FILE` entries for `kelm`
- `cime_config/config_archive.xml` -- the `kelm`/`lnd` spec
- `cime_config/allactive/config_compsets.xml` -- the `LND = [...]` help line

Note the regex `_ELM` also matches `_KELM`, so KELM inherits ELM's defaults in
`driver-mct/cime_config/config_component_e3sm.xml` and ELM's grid aliases in
`cime_config/config_grids.xml`. That is currently desirable, but it means
`ELM_USRDAT` grids appear eligible while `ELM_USRDAT_NAME` is undefined for kelm
cases -- use a standard grid.

## Not supported yet

Multi-instance (`NINST_LND > 1` is asserted against in `buildnml`),
`RUN_TYPE=hybrid` (it cold-starts kELM: `finidat` reads ELM files,
not kELM restarts). Lake state restarts (`LAKECOL`, since
Stage 6.5); urban state restarts (`URBLUN`, since Stage 6.7; every urban
surface record is indexed by landunit); glacier state restarts (`GLCCOL`).

Wetland will never be supported (owner, 2026-11-22): init aborts on it, and
on `PCT_CROP` > 0 without `kelm_use_crop`. Glacier MEC, the firn model and CISM coupling are not supported.
ELM's default-h0 `QSNOMELT_LYR` (levsno) is not written for any surface.
In BGC mode: dynamic roots, FATES, ECA, the century cascade,
`spinup_state = 2`, C isotopes.
`Sl_u10withgusts` and `Flrl_Tqsur`/`Flrl_Tqsub` are exported as 0.

## The urban surface

One container, `urban`, indexed by packed urban landunit k. Each of ELM's
five urban columns (roof, sunlit wall, shaded wall, impervious road,
pervious road) and its patch is a record: `urban.roof`, ... (plan B,
`external_models/kelm/docs/data_structures.md` §4).
- Roof and roads hold `rad`, `thermal`, `snowsoil`, `energy` and `water`.
- Walls hold `rad`, `thermal` and `energy`: no snow, no water.
- Road soil is `urban.imperviousRoadSoil` / `perviousRoadSoil`.

Seeded by name from `kelmUrbanMod` (`surf_set_*` splits a 5k+s array
into `urban:<surface>.<member>.<field>` through `surf_path`, generated from
the C++ layout). Stepped from `src/main/kELMUrban.cpp` by the
`urbanrad,urbanflux` tokens. Durable facts:
- Natural and urban share no container: the urban path uses urban types
  only. Column kernels run once per surface; `MakeUrbanSurfaceRef(e, s)`
  (`main/UrbanSurface.h`) feeds the urban builders (`Build*ViewUrban`),
  generated from the natural builders through the record field
  classification (column = patch = landunit). A field added to a natural
  builder needs its urban counterpart.
  Members a surface lacks come from zero/spval stand-ins in `urbanAux`,
  never restarted. Per-call scratch (`fact_out`, ...) is shared by the
  surfaces, so a surface's solve must collapse before the next one runs.
- On urban columns `frac_sno` (Bonan, set after LakeHydrology) and
  `frac_sno_eff` (= 1) differ; ELM's SoilTemperature, compaction and divide
  read `frac_sno_eff` through associate aliases. Check the associate block.
- The cell statics (`cell`) are pushed at the first run step, after urban
  init; urban copies them lazily (`UrbanCopyCellStatics`).
- Forcing, derived air density/zenith angle and statics are pushed once per
  cell into `cell` (registry names `cell:*`); `kELMAllocateCells` follows
  `kELMCreate`. Natural gathers its per-column copies from it.
- `KELM_DIAG` writes a per-step urban trace (`kelm_urbin/urbflx/urbout`),
  still packed 5k+s: entry c is ELM column c+1, patch 17+c on a one-cell
  domain (natural first, lake last). Wall entries of snow/water fields are
  spval (the wall record has none). `tools/urban_step_compare.py` pairs it
  with ELM's labels for an identical-IC probe.
- **finidat seeds urban** (`kelm_urban_apply_finidat`, after the natural
  push), on any rank count. It sets both the split
  (`_soi`/`_sno`, snow reversed) and the combined ELM-ordered arrays; the
  `_p1` geometry is rebuilt from the snow every step and `t_building` is
  diagnosed, so neither is seeded. Lake is seeded by `kelm_lake_apply_finidat`.
- **finidat seeds glacier** (`kelm_glacier_apply_finidat`, after urban), on any
  rank count: snow (reversed), ice layers (split arrays), `t_grnd`, albedos,
  transmissions (0 in a restart written at night) and the SNICAR absorption factors. `_p1` geometry and `h2osoi_vol` are
  rebuilt each step. The glc_gla20 probe from ELM's 03-01 restart gives
  glacier h0 fields identical to ELM.

## The lake surface

Lake is its own surface, a peer of natural and urban: `lakeCol`
(`src/data_types/LakeColumnData.h`), driven from
`src/main/kelmLakeMod.F90`. Durable facts:

- **Seeded and read by NAME** through the restart registry
  (`kELMRestartFieldFind` + `kELMRestartFieldGet/Set`, e.g.
  `"lakecol:t_lake"`), not per-field setters. The registry crosses a flat
  ROW-major buffer; `kelmLakeMod`'s helpers transpose Fortran arrays.
- **ELM's combined snow+ground index space**, not naturalCol's reversed
  snow index: slot j <-> ELM layer j-4; `zi` slot i <-> ELM `zi(i-5)`.
  LakeTemperature reads `zi` ONE SLOT EARLIER than LakeHydrology, so it gets
  `zi_lt`, refreshed from `zi` each step. Never hand it `zi` directly.
- **No lake patch container.** ELM puts one patch, of weight 1, on each
  lake column, so its patch-level fields (fluxes, albedo, `sabg_lyr`,
  `fvdiag`, ...) are `lakeCol` members, indexed by lake column (registry
  `lakecol:`; restart kind 8, once `LAKEPATCH`, is kept unused). The lake
  kernels still take a patch->column map; the builders pass
  `lakeCol.col_topounit`, the identity. ELM names ending in `_patch`
  (`forc_hgt_{u,t,q}_patch`, `qflx_snow_grnd_patch`) are kept on purpose.
- **Forcing comes from the cell** (`cell`, `CellData`), by the lake
  column's `col_gridcell`, as for every surface; no surface reads another's
  container.
- **History is the natural+lake landunit mean**, per field by `LakeRule`
  (`HistData.h`), each rule read off ELM's own h0 over a 100% lake cell
  (`brazil_lake100`), not guessed. The h0 guard is natural + lake weight = 1.
- **ELM's lake column keeps `frac_sno` = 0 under snow** (lake code never
  sets it), so its lake ground albedo is the snow-free one, and SNICAR enters
  only through the per-layer factors, weighted `(1-albsod)*flx/(1-albsnd)`
  (ELM's "subgridflag == 0 .or. is_lake" branch) -- not the natural path's
  `(1-albsnd)` weighting. `SnowAge_grain` on lake reads `frac_sno_eff` (1).
- **Lake snow carries aerosol, and it dominates its albedo** (0.2 by March
  on the glc lake twin): deposition, meltwater scavenging, combine/divide,
  dead-slot zeroing all run in `LakeHydrologyImpl.h`. Optional on
  `LakeHydrologyData` (the replay structs carry none).
- **Lake negative controls need >= 1e-6 K.** Convective mixing averages a
  1e-12 K perturbation of `t_lake` below a 300 K ULP; it vanishes.

## The glacier surface

ELM's plain `istice` landunit (no glacier MEC, no firn model, no CISM) is
its own surface, `glacier` (`src/data_types/GlacierColumnData.h`): one
column and its bare-ice patch per glacier landunit, merged like lake's,
driven from `src/main/kelmGlacierMod.F90` and stepped by
`external_models/kelm/src/main/kELMGlacier.cpp`. Durable facts:

- **Natural's layouts**: reversed snow slots, `thermal`/`snowsoil` on
  `NLEVGRND` ice layers, the combined and `_p1` views. Field names match
  the natural containers', so the templated kernels
  (`BareGroundFluxesPatch`, `SurfaceRadiationPatch`,
  `CanopyTemperatureColumnGlacier`) take it as column and patch.
- **Glacier branches in shared kernels are keyed on `lun_itype == ISTICE`**
  (column type 3), never on "not soil": a column whose type is not yet
  seeded (0) must stay natural.
- **Each glacier stage runs when the natural kernel at the same ELM driver
  position is active** (`kELMDriver.cpp`), only if the driver allocated the
  surface. `kELMStepInputs` is unchanged.
- **No soil hydrology** (ELM keeps it out of `filter_hydrologyc`); its
  runoff is `qflx_qrgwl`, the water-balance residual. ELM's spval soil
  properties and absent aquifer/plant water come from `glacierAux`
  stand-ins, never restarted.
- **A glacier cold-starts at `h2osno_max` (1000 mm) and sits on the cap
  for months.** Capping (`do_capsnow = h2osno > 1000`, decided in
  `BeginColWaterBalanceColumn`) routes precipitation to `qflx_snwcp_*`
  and `AerosolMassesCappingColumn` thins the top layer's aerosol. The pack
  hovers ~1e-3 mm above the cap: a sublimation difference of that size
  switches the capping regime, so glacier divergence grows fast once any
  appears.
- **`frac_iceold` is set at the top of the glacier step** (ELM
  `elm_drv_init`); the non-soil melt compaction reads it.
- **`albice` is a `kelm_inparm` namelist variable, default 0.60,0.40** --
  ELM's lnd_in default, not its code's 0.80,0.55.
- **History**: `GlacierRule` per field (`HistData.h`), read off ELM's h0
  over a 100% glacier cell; QICE/QICE_FRZ/QICE_MELT are glacier-only.
  TSOI_ICE/SOILLIQ_ICE/SOILICE_ICE are the glacier column's levgrnd
  profile (`glc2d`, the glacier analogue of `lake2d`), spval without glacier.
- **KELM_DIAG** writes `kelm_glcin`/`kelm_glcout` (packed glacier order,
  kELM snow slots). Pair `kelm_glcin` with ELM's `canhydro_in` only between
  two startups: an ELM startup runs a duplicate first pass a kELM continue
  run does not, so a startup-vs-continue probe diverges at step 2 by
  construction.
- Twins: `cime/scripts/glc_gla.sh` / `glc_gla_kelm.sh` (`gla20`, `gla100`),
  surfdata from `tools/make_glacier_surfdata.py`. Restart kind `glccol`.

## Dust (DUSTMod, since 2026-12-02)

`biogeochem/DUSTData.h`, `DUSTImpl.h`, `DUST.cpp`. One step entry,
`kELMComputeDust` (kernel token `dust`, `KELM_K_DUST`), runs after LakeFluxes
and before LakeTemperature, where `elm_driver` calls DustEmission and
DustDryDep.

- **Two 10-m winds.** `fvdiag.u10_elm` is FrictionVelocity's u10, which goes
  to the coupler as `Sl_u10`. `fvdiag.u10` is ELM's `u10_patch`, the wind the
  dust model uses. It comes from the momentum stability term `fm`, averaged
  across the stability iterations: the first iteration sets it, and each later
  one averages. `ComputeU10Dust` in `FrictionVelocity.h` computes it, and
  BareGroundFluxes and CanopyFluxes store it, for natural patches only. Do not
  merge the two winds: they differ at every step.
- **Scheme.** `dust_emis_scheme` (1 Zender, 2 Kok et al. 2014) is the
  driver's (`shr_dust_nl` in `drv_in`, `./xmlchange dust_emis_scheme=2`), read
  from `shr_dust_mod` in `kelmKokkosStateMod` and pushed with
  `kELMSetDustEmisScheme`. `InitDustVars` runs on the host per scheme.
- **Clay statics** `gwc_thr` and `mss_frc_cly_vld` come from `col_pct_clay(c,1)`,
  after the 1% fix for zero sand and clay. ELM applies that fix to `clay3d` in
  place before SoilStateType uses it, so raw `pct_clay` would be wrong on
  those cells.
- **Surfaces.** Emission is computed on natural patches only; every other
  surface's emission is the 0 ELM writes. Dry deposition runs on all surfaces:
  natural, glacier, lake, and urban per landunit (ELM's urban `fv`/`ram1` are
  landunit values).
- **Not restarted.** Dust state lives outside `data_types/` (ELM restarts
  nothing for dust), so the restart registry never sees it.
- **Output.** The export is `Fall_flxdst1..4 = -FLXDST`. These are the last
  four fields of the lnd2atm table, and `kelm_rest_read_lnd2atm` reads a
  narrower `rst:lnd2atm` from older restarts. History: `DSTFLXT` (default h0;
  0 over lake, urban and glacier), plus `DPVLTRB1..4` and `LND_FRC_DUST_MBL`
  (inactive by default). ELM writes `U10_DUST`/`FV`/`RAM1` only under `use_cn`,
  so kELM does not register them.
- **Validation.** `test_dust_val` replays `dust_in`/`dust_out` (in-repo
  `tests/data/dust_ref_*.bin`). The bgflux and canflx replays grade `u10`.
  Pamir soils are never wetter than `gwc_thr`, so a `gwc_thr` perturbation goes
  unnoticed there; the negative control perturbs clay instead.

## Biogeochemistry (BGC: CNP, RD, CTC, CH4; since 2026-12-16)

On with `kelm_use_bgc` (compset `I1850KELMCNPRDCTCBC`; `KELM_BLDNML_OPTS
"-bgc_spinup on|off"` sets `spinup_state` 1 = AD, 0 = normal). SP stays the
default and must stay bit-identical. Durable facts:

- **One configuration.** ELM's `I1850CNPRDCTCBC`: `nu_com='RD'`, CTC cascade (8
  pools, 9 transitions), `use_vertsoilc`, `use_lch4` offline, no N or P
  supplementation, no dynamic roots or FATES. Crop, transient land use and plant
  hydraulics are switches of their own (sections below). Anything else aborts at
  init or has no code.
- **Containers.** `BgcPatchData` and `BgcColumnData` (`data_types/`), built from
  per-element base structs (R6a), indexed exactly as natural patches and
  columns. Allocated by `kELMAllocateBgc` only in BGC mode. BGC drivers
  (`biogeochem/EcosystemDyn.cpp`) take containers and filters as arguments, so
  crop surfaces can reuse them.
- **Biophysics reads BGC's canopy.** LAI, SAI and heights come from
  `CanopyStateToBiophysics`, not SatellitePhenology; photosynthesis takes the
  `use_cn` branch. SP keeps its prescribed values.
- **`CNZero` clears the fluxes every step** from a generated list
  (`CNZero.inc`, CTest `BgcCNZeroSync`). A new flux member goes on it, or into
  the kept list.
- **Generated files**, never edited by hand: `CNZero.inc`, `BgcHistory.inc`
  (`tools/gen_bgc_history.py`), `RestartRegistry.inc`, `kelmBgcFinidatMap.inc`
  (`tools/gen_bgc_finidat_map.py`) and ELM's recorder `ElmBgcDiagMod.F90`
  (`tools/gen_elm_bgc_diag.py`).
- **Surface data must hold the soil P pools** (`LABILE_P`, `SECONDARY_P`,
  `OCCLUDED_P`, `APATITE_P`) and `SOIL_ORDER`: ELM's AD exit aborts without
  them. The stock brazil file has none (use the `_cnp` copy); f09's has them.
- **Starts.** Cold start (ELM's InitCold), an ELM restart as `finidat`, or kELM's
  own restart, on any rank count. Changing `spinup_state` converts the pools on
  a finidat or a branch; a continue run aborts. Leave AD after model year 40:
  before year 20 it aborts, and in years 20-39 SOM is over-inflated.
- **Compare startup with startup.** A start from a file restarts the running
  means (60-day precipitation and others), in ELM too, so a kELM startup differs
  from a continuous ELM run by up to 0.8% in the first month.
- **Export.** `Fall_fco2_lnd` = -NEE in kgCO2/m2/s, where the coupler carries
  the field. CH4 is never sent: init aborts if `Fall_methane` is configured.
- **History over lake, urban and glacier follows ELM per field**
  (`tools/bgc_h0_rules.txt`, read off ELM's h0 over 256 f09 cells): most fields
  count them as 0, others leave them out. Brazil is all natural and cannot show
  an error here. Patch profiles (`*_PROF`) are weighted onto the column.
- **ELM's BGC compsets define `MODAL_AER`, SP's do not** (snow BC/OC, grain
  radius). In kELM it is the run-time switch `kelm_modal_aer`, with the same
  defaults. Compare like with like: against an ELM twin built without the flag
  (`./xmlchange ELM_CONFIG_OPTS="-phys elm"`), set `kelm_modal_aer = .false.`.
- **Validation.** `test_bgc_val` replays ELM's recorded boundaries
  `bgc_s0..s13`; coupled comparisons need both models started the same way.

## Prognostic crop (since 2026-12-22)

On with `kelm_use_crop` (compset `I2000KELMCNPCROP`), which needs `kelm_use_bgc`;
`irrigate` needs `kelm_use_crop`. Off, SP and BGC stay bit-identical. Durable facts:

- **A second soil surface with natural's types.** `cropCol`, `cropPatch` and the
  crop BGC containers; one column and one patch per CFT (15..50) in every cell,
  weight 0 included. `SwapSoilSurface` exchanges the natural and crop members, and
  each soil stage runs on natural, then on crop. Host seeding does the same with
  `kelm_kokkos_select_soil_surface(state, 1)`, and must select 0 again.
  **Code that names `naturalCol` outside a stage misses crop**: the restart
  rebuild of `h2osoi_vol` did, and crop dust ran one step on zero soil water.
- **Crop-only state** (`grain`, phenology, fertilizer) is in `CropPatchData` and
  `CropColumnData`. Natural patches never carry it.
- **A crop landunit has many columns.** A landunit mean is taken over all of
  them, never over a column's own patch (dust's `tlai_lu`,
  `kELMSetCropLandunits`). Natural code does not show this: a natural
  landunit is its one column.
- **Inactive CFT columns hold ELM's fill value** in a finidat (`scalaravg`, ...).
  A check over crop columns must skip those of zero weight.
- **`kelm_crop_skip_zero_weight`** (kELM-only, default off) drops zero-weight
  CFTs. The layout then differs from ELM's, so an ELM finidat is refused: cold
  start, or kELM's own restart.
- **History off the crop landunit follows ELM's cold start**
  (`RegisterCropOnlyFields`, `HistFieldDef::off_crop`): 0 or missing, per field.
  With crop on, ELM also counts 14 BGC fields (`SR`, `NEP`, `NBP`, `F_NIT_vr`, ...)
  as 0 over lake, urban and glacier, where they are missing without crop. Crop
  fields are registered on every rank, crop cell or not: the write is collective.
- **AD spinup** works as for BGC: 40 model years, then `spinup_state = 0` on a
  finidat. kELM can also leave AD on a branch; ELM aborts there.
- **ELM quirks kept:** irrigated soybean does not fix N; nothing plants in the
  first year of a cold start; `CONC_O2_SAT` is unstable in ELM's own scheme.
- **Not exercised:** poplar and willow (fill values in the paramfile), crop fire,
  GPU.
- **Test on many unlike cells.** smallville is one cell of 100 % crop: rank
  layout and the rules off crop need `tools/make_crop_cells.py` (10 cells, both
  hemispheres, one with lake, urban and glacier).

## Transient crop areas (since 2026-12-26)

On with `kelm_use_crop` and a `flanduse_timeseries` (compset `I20TRGSWKELMCNPCROP`).
Results: `plans/2026-12-26-transient-crop-plan.md`. Durable facts:

- **Areas change on January 1, in the first step**, not interpolated; natural PFT
  shares still move every step. The host (`kelmDynCropMod`) reads the year and applies
  ELM's landunit rule: natural vegetation takes what crop leaves, urban, lake and
  glacier keep theirs. The library (`dyn_subgrid/dynCropDriver.cpp`) moves the weights,
  water, heat, C, N and P. `dyncrop:wt_nat`/`wt_crop` hold the weights in force; any
  other copy (history, BGC, active flags) must be refreshed in `ApplyWeights`.
- **Every crop column is stepped, area or not**; `DynCropKeepInactive` then gives the
  columns without area their state back, as ELM never steps them. The list is built
  from the restart registry: a new STATE field on `cropcol`/`croppatch`/`cropbgccol`
  is covered by itself, a SCRATCH one that lives across steps is not (`totcolch4`).
- **Checks over crop columns skip those without area** (balance, CH4), as ELM's filters.
- **A crop column's first area starts from the cell's natural column** (soil water,
  ice, temperature, aquifer), not its snow, C, N or P.
- **ELM quirks kept:** `EFLX_DYNBAL` lacks the aquifer's latent heat, because nothing
  in ELM sets `col_pp%hydrologically_active`; standing surface water is in the heat but
  not in the water; `WOOD_HARVESTC/N/P` include the crop harvest. A new crop column
  gets natural's temperature in every snow slot, and ELM's empty slots hold 0 K: old
  snow with more layers than natural's then starts with a layer at 0 K.
- **One known difference from ELM:** a column newly active in the CH4 code resets
  `tempavg_agnpp/bgnpp` on every patch of the process in ELM, so ELM's result depends
  on the decomposition; kELM resets by surface. No effect in runs that start January 1.
- **Not with** `use_single_pft` or `kelm_crop_skip_zero_weight`.
- **Test grid:** `tools/make_crop_cells.py` and `tools/make_crop_lulc_cells.py`, 10
  cells, eight days across January 1. smallville's one cell hides layout errors.
- **DATM takes a forcing grid under 6.35 degrees of latitude for radians**
  (`shr_map_checkRad`) and aborts: cut forcing to a taller window than that.

## Plant hydraulics (since 2026-12-27)

`kelm_use_hydrstress` (default off), ELM's `use_hydrstress`. SP, BGC (compsets
`I1850KELMCNPRDCTCBCPHS`, `I20TRKELMCNPRDCTCBCPHS`) and prognostic crops
(`I20TRGSWKELMCNPPHSCROP`); it aborts without `kelm_do_photosynthesis`. Results:
`plans/2026-12-27-plant-hydraulics-plan.md`. Durable facts:

- **Needs a parameter file with `krmax`, `kmax`, `psi50`, `ck`**: SP,
  `clm_params_c180301_phs.nc` (the default `clm_params_c180301.nc` has none);
  BGC, the default `clm_params_c211124.nc` has them.
- **ELM twin**: set `create_crop_landunit = .false.`, which PHS turns on in ELM.
  Build the ELM twin of a BGC case from a BGC compset: ELM's `MODAL_AER` is a
  compile flag that SP compsets lack, and without it snow grain size and soot
  differ from kELM's from the first step.
- **ELM may stop from a finidat without `vegwp`, `SMP`, `HK`** (ELM BGC did):
  add them first (-2.5e4, -1000, 0), run a few days, use the restart it writes.
- **State**: `vegwp` per patch (sunlit leaf, shaded leaf, xylem, root) and, per
  column, the `smp_l` and `hk_l` of the last soil water solve, which the next
  canopy solve reads. Allocated only when on, so the restart file is unchanged
  when off. `kELMSetUseHydrStress` must come before the finidat and restart
  reads and `kelm_hist_init`.
- **Cold start**: soil water 0.70 of porosity, not 0.15 (as in ELM). Do not
  compare a PHS run with a PHS-off run as if they started alike.
- **`btran` is an output here**, not an input: root stress leaves it 0 and the
  hydraulics solve sets it. `btran2` is as ever.
- **It acts on prognostic crops too**, as in ELM, with grass parameters: the
  parameter file has no crop values. ELM has no PHS compset with crops: append
  `-hydrstress` to `ELM_BLDNML_OPTS` of a crop case.
- **Irrigation then ignores stress** (ELM, kept): the demand is computed while
  `btran` is still 0, so a leafed irrigated crop with any soil water deficit is
  watered every day. Soybean's 1.25 factor only changes the `BTRAN` reported.
- **Test crops with N and P fertilizer** (`FERTNITRO_CFT`, `FERTPHOSP_CFT` in the
  land use file): smallville has no P, so its crops stay under a leaf area of 0.1.
- **ELM quirks kept**: `VEGWP` history averages over all landunits, so lake,
  urban and glacier enter as the cold-start constant -2.5e4 mm; potentials reach
  -2e7 mm where the soil is frozen; soybean conductance scaling.
- **The replay does not catch** a change to the `bsun`/`bsha` < 0.01 cut or to
  `TOLDX` (tried by mutation): check those two by reading.
- **ELM finidat**: `vegwp`, `SMP`, `HK` are read when present, else -2.5e4 mm,
  -1000 mm and 0. The water table and canopy-layer fields of a finidat are
  restored only with BGC, with or without PHS, so an SP run from an ELM finidat
  has near-zero drainage and no sunlit leaf area until its first albedo step.

## The subgrid history tape (h1, since 2026-12-22)

`kelm_hist_fincl2 = 'GPP,TLAI,...'` writes `<case>.kelm.h1.*.nc`, ELM's tape 2
with `hist_dov2xy = .false.`: every field per patch or per column, with ELM's
`land1d_`/`cols1d_`/`pfts1d_` metadata, in any mode (SP included). Durable facts:

- **One quoted, comma-separated string**, not ELM's list of strings. Frequency and
  file length are h0's.
- Library side `HistorySubgrid.cpp`; its accumulators are restarted (`hist1:*`),
  so a restart inside the interval keeps the file exact.
- Compare with ELM's h1 by `tools/compare_h1.py`, which pairs entries by cell,
  landunit and type, not by position.
- **Differs from ELM on purpose:** per patch, `FSH` is ELM's `FSH_NODYNLNDUSE`;
  `TBUILD`, `RAIN` and `SNOW` are per column; multi-level fields hold soil
  columns only (but `*_ICE` and the lake profiles); lake `INT_SNOW` is missing.

## Restarts

kELM writes ALL persistent state (`src/main/kelmRestMod.F90`): every field of
the C++ restart registry (`kELMRestartField*`, generated from the state-container
headers by `external_models/kelm/tools/gen_restart_registry.py`), the active
history accumulators, and the Fortran-side `nstep` and history interval. Written
when the coupler's restart alarm rings, dated with the step's END time
(`<case>.kelm.r.YYYY-MM-DD-SSSSS.nc`), plus `rpointer.lnd`. Read on
`CONTINUE_RUN=TRUE` (from `rpointer.lnd`) or a branch (`kelm_nrevsn`).

- **The read happens at the top of the first `kelm_run`**, after forcing the
  first-step lazy inits and BEFORE the forcing push and root stress. Moving it
  later breaks bit-for-bit: forcing views are restart fields, and `btran` would
  come from the cold start.
- **A continue run takes no duplicate nstep-0 pass** and its clock starts at the
  coupler's current time, as ELM's does.
- **Layout-independent, as ELM's are:** a restart written on N ranks reads on
  M. Each registry field carries an entity KIND (`natcol`, `natpatch`, `cell`,
  `urblun`, ...; emitted by the generator from the view's first allocation
  extent -- an unclassified extent fails generation), the file's leading dim is
  that kind over the whole domain, and an entity's position is (global cell
  ordinal, occurrence within the cell), per-cell counts from an allreduce.
  Packed urban order is (density class, cell), so this is a real reorder.
  `TOPO` fields (`col_gridcell`, `patch_column`, `filter_*`, ...) hold
  rank-local indices: rebuilt at init, never written or read. The
  `KindMatchesLeadingExtent` CTest and a per-field extent check at write/read
  guard the classification.
- **Reading is strict:** every allocated registry field must be on the file with
  the same shape, or the run aborts. A new view must be added to the registry
  (re-run the generator; the `RestartRegistrySync` CTest fails otherwise) and
  then old restart files no longer read.
- **Closure test (passes bit-for-bit, 2026-10-04):** run A 45 days from cold
  start with `REST_OPTION=ndays REST_N=15`; set A's day-45 restart and Jan h0
  aside; point `rpointer.lnd`, `rpointer.drv` AND `rpointer.atm` at the day-15
  date; `CONTINUE_RUN=TRUE STOP_N=30`; compare with
  `ncdump -p 17,17 | tail -n +2` (drop `date_written`/`time_written`). A mid-month
  restart must reproduce that month's h0 exactly. Negative control: perturb a
  PROGNOSTIC field (soil T) in the restart by 1e-12 -- not `t_grnd`, which
  CanopyTemperature recomputes at the start of every step.
- **Layout test (passes, 2026-10-04):** a 4-cell grid at four coordinates
  (so cells differ; `tools/make_4cell_rsttest.py` builds it from the 2x1
  files: urban region 0,3,3,3, zero urban weight -- h0 needs natural weight
  1), the 2x1 case with the domain/fsurdat swapped, `REST_N=5`, 10 d,
  on 1 and on 2 ranks: h0 and both restarts identical across layouts; a 2-rank
  continue from the 1-rank day-5 restart, and vice versa, reproduce the day-10
  restart and the Jan h0. The driver rejects another case's `cpl.r` on a
  continue, so each run keeps its own `cpl.r`/`datm.rs1` and only
  `rpointer.lnd` points at the other layout's file. A grid of identical cells
  cannot catch a permutation -- every reorder compares equal.
- **Urban layout test (passes, 2026-10-10):** `urb4_np1`/`urb4_np2`, clones
  of the nhcell kELM case on a 4-cell f19 domain
  (`tools/make_nhcell4_urbtest.py`: four real cells, regions 6 and 18, TBD
  active on two, 0-27% lake, snow) -- 12 urban landunits, 6 per rank. Same
  procedure as above (10 d, `REST_N=5`); the negative control must perturb
  an ACTIVE landunit (a 0-weight one moves the restart but not h0).
- **Lake closure + layout test on f09 (passes, 2026-11-20, after the
  lakePatch merge):** `global_f09` mixed case (4643 lake columns) on pm-gpu,
  1 month, `REST_N=15` ndays, `RANKS=1` and `RANKS=2`. Jan h0 identical on 1,
  2 and 4 ranks; a continue from the day-16 restart (own layout, and the
  1-rank case from the 2-rank `kelm.r`) reproduces the Jan h0 and the day-31
  restart. Negative control: `lakecol:t_lake` + 1e-6 K in the day-16 restart
  changes 50 of 167 h0 fields. Compare restarts with `cprnc -m` (no time dim).
- **Crop closure and layout tests (pass, 2026-12-22):** restarts across planting,
  irrigation, harvest and Jan 1, each in the middle of a month, reproduce the
  restart, h0 and h1 bit for bit.
- **A SCRATCH field is not on the file.** If a kernel reads one before writing it,
  the first step after a restart is wrong and only an h0 that spans the restart
  shows it. `KELM_RESTART_POISON=1` on the continue run finds these: NaN may
  remain only in values nothing ever writes (bedrock layers, `dwt_*`).
- **`natcol:sub_surf_abs_SW` is not reproducible in restarts** (open, found
  2026-11-20): `SurfaceRadiation` runs per natural patch and every patch writes
  the column value, a write race on GPU (ELM's serial loop keeps the last
  patch). Diagnostic only, nothing reads it, so h0 is unaffected, but it is the
  one field that differs between restarts of identical runs. Exclude it when
  comparing restarts until it is fixed.
- **A branch starts history fresh**, as ELM's does (`hist_restart_ncd` zeroes
  `ntimes` on `nsrBranch`): the `hist:*` accumulators and the interval
  start/count are not read, so the first h0 holds only the branch's own steps
  and `kelm_hist_fincl` may change. `buildnml` sets `kelm_nrevsn` to
  `$RUNDIR/$RUN_REFCASE.kelm.r.$RUN_REFDATE-$RUN_REFTOD.nc` unless
  `user_nl_kelm` sets it. **Branch test (passes, 2026-10-04):** A = 45 d
  startup, `REST_N=15`; B = clone with `RUN_TYPE=branch RUN_REFCASE=A
  RUN_REFDATE=0001-01-16 GET_REFCASE=FALSE STOP_N=30`, A's 01-16 `cpl.r`,
  `datm.rs1` and `kelm.r` copied into B's run dir and `rpointer.drv`/`.atm`
  written by hand. B's day-45 restart and Feb h0 equal A's; B's Jan h0 has
  768 samples (Jan 16–31). **`create_clone --keepexe` keeps the source's
  `RUNDIR`** -- `./xmlchange RUNDIR=$PWD/run` before `preview_namelists`, or
  the clone overwrites the source's namelists.
- `ncdump -v` cannot select the registry's `natcol:...` names (the colon); dump
  the whole file.


## Validating a Fortran-side port against ELM

kELM's Fortran-side ports (`SurfaceAlbedo`, the ground heat flux, `btran`) are
validated by **replaying ELM's own inputs through the port**, not by comparing
two runs. The two models' states differ and are allowed to; a replay removes
that entirely.

**The shape that makes it possible** — copy it for any new port:

| File | Holds | Depends on |
|---|---|---|
| `kelm<X>KernelMod.F90` | the physics | **its arguments only** — no kELM object, no subgrid maps, no setters, no `shr_sys_abort` |
| `kelm<X>Mod.F90` | gather, call, push | everything else |

The kernel then links into a standalone `gfortran` program, so the test drives
**the same source the coupled run calls** rather than a copy of it. Two worked
examples, and they differ in where the reference comes from:

| Port | Reference | Tools |
|---|---|---|
| `SurfaceAlbedo` | an ELM **restart** — the fields are model state | `surface_albedo_replay.F90`, `validate_surface_albedo.py` |
| ground heat flux | ELM's **diagnostic binary** — `hs_soil` and friends are intermediates, computed and consumed inside one call to SoilTemperature, so no restart ever holds them | `ground_heat_flux_replay.F90`, `validate_ground_heat_flux.py` |

Prefer the diagnostic binary where it exists: it gives one sample per timestep
rather than one per restart, and it needs no twin re-run. See `plans/STATUS.md`
§J.2 for the commands.

**Constants must come from the same file the model reads.** The checker that
hardcoded the textbook `5.67e-8` for Stefan-Boltzmann instead of E3SM's
`5.670374419e-8` reported a 0.02 W/m² disagreement on `hs_soil` — small enough
to shrug at, large enough to hide a real one. Parse `SHR_CONST_*` out of
`share/util/shr_const_mod.F90`.

**A validation is only as good as what the twin exercises.** Measure the
coverage and say what was NOT tested: on the brazil twins `snl` is 0 at every
step, so any snow branch is exercised only at its no-snow values, and
`hs_top_snow` is identically `hs_soil`.

**Never compare a temperature relatively.** A soil temperature is ~274 K, so a
relative tolerance of 1e-7 permits 2.7e-5 K of error — while the deep layers
of a 5-day run sit ~1e-6 K above their initial condition. Those layers can be
*entirely* wrong and every relative check still passes; that is exactly how the
`nlevbed` solve truncation survived. Assert on **absolute** error in kelvin,
and report it **per layer**: the shape of a disagreement identifies its cause,
where the maximum alone does not. A layer whose disagreement equals its
movement is a layer the port never updated.

### Kokkos kernels are validated by the CTest suite, not by a replay driver

Where the physics is already C++ there is nothing to extract, and a data-driven
test usually exists in `tests/validation/`. Build and run it — do not build a
third harness:

```bash
E=~/projects/e3sm/elmpy/e3sm/cime/scripts E2=components/kelm/external_models/kelm
cmake -B <build> -S $E2 -DCMAKE_BUILD_TYPE=Release \
  -DKokkos_ENABLE_OPENMP=OFF -DKokkos_ENABLE_SERIAL=ON \
  -DKELM_DIAG_BINARY_PATH=$E/2x1_brazil.I1850ELM.*/run/elm_diagnostics.bin \
  -DKELM_LAKE_DIAG_BINARY_PATH=$E/brazil_with_lakes.*/run/elm_diagnostics.bin
cmake --build <build> -j 8 && ctest --test-dir <build>
```

- **`-DKokkos_ENABLE_OPENMP=OFF` is required on this machine.** Kokkos defaults
  to the OpenMP backend and Apple clang has no OpenMP, so configure fails in
  `kokkos_tpls.cmake`. This matches what EKAT does inside the E3SM build.
- Both diag paths must be set or the data-driven tests **skip and report
  `Passed`** (see the note further down).
- **The suite is currently RED: three pre-existing failures** at submodule
  commit `9b0422a` (2026-10-10) — `test_groundheat_val`,
  `test_hydrodrain_val`, `test_integration`. Baseline before blaming your
  change: `git stash`, rebuild, re-run.

Two things bite every time:

- **The ELM twins' only restart is at night.** Day 6 00Z is 20:00 local at
  60°W, so every albedo field in it is zero. Re-run the twin with
  `STOP_OPTION=nsteps STOP_N=272 REST_OPTION=nsteps REST_N=8` for 34 restarts
  across the diurnal cycle, then restore `ndays`/5. Back up
  `elm_diagnostics.bin` first if that case feeds the C++ validation tests.
- **`ncdump` writes an unwritten element as a bare `_`.** A regex that scans
  for numbers does not skip it, it **shifts every value after it** — and an ELM
  restart is full of them (`H2OSOI_LIQ` is `(column, levtot)`, and a snow-free
  column never writes its five snow slots). Split the CDL value list on commas
  and map `_` to NaN.

## Standing traps — check these against any new work

Every one of these was found the expensive way, more than once in some cases.

**Bit-level parity with ELM is a CPU-only target, and four things decide it**
(found 2026-12-21, smallville crop probe):
- **FMA.** Clang contracts `a + b*c` into one FMA even at `-O0`; ELM's gfortran
  at `-O0` does not. kELM builds with `-ffp-contract=off` (`KELM_FP_CONTRACT_OFF`,
  default ON).
- **Operation order.** gfortran evaluates `t**4` as `(t*t)*(t*t)` and `t**3` as
  `(t*t)*t`: use `ElmPow4`/`ElmPow3` (`utils/FortranPow.h`), never
  `a*t*t*t*t` or `Kokkos::pow(t, 4.0)`. Keep ELM's parentheses
  (`csol*(1-watsat)*dz + (ice*cpice + liq*cpliq)`) and factor order. Sum snow
  layers top-down, as ELM loops: kELM's snow index is reversed.
- **LAPACK.** ELM solves soil temperature with the platform's `dgbsv`
  (Accelerate here; MKL or LibSci elsewhere), which no portable solver
  reproduces. `KELM_VALIDATE_WITH_LAPACK=1` (export before `case.build
  --clean-all`; CPU only) makes kELM call the same `dgbsv`.
- **What remains is round-off amplification, not a bug, when kELM vs kELM differs
  as much.** At the freezing point a 1-ULP `t_grnd` flips SoilFluxes'
  frost/dew branch. Measure the envelope by running kELM twice with only the
  solver changed before chasing a residual.

**A zero is a legal number.** An unseeded view reads zero and produces
plausible garbage several kernels downstream — `z0mr`, `displar`, `dleaf`,
`qflx_top_soil`, `qflx_snow_melt`, and PAR in a validation test that then
silently solved the night problem. Ask of every parameter a kernel divides by
whether anything sets it.

**A single-rank, single-cell run hides a whole class of defect.** Two were
found the first time kELM ran on >1 cell or >1 rank (2026-10-04): four
namelist variables (`kelm_do_albedo`, `kelm_do_photosynthesis`,
`kelm_stomata_closed`, `kelm_co2_ppmv`) were never `mpi_bcast`, so every
rank but 0 ran with albedo and photosynthesis off; and there was ONE topounit
per rank, so every cell got the rank's first cell's precipitation in its water
balance. Every new namelist member needs a broadcast line, and any per-rank
scalar is a per-cell array in disguise. Check new work on the 4-cell, 2-rank
grid ("Restarts"): 1 vs 2 ranks must be bit-identical.

**`minval`/`maxval` skip NaN.** Every range report carries a non-finite count
for this reason.

**A constant a port writes for itself is a constant it can silently disagree
about.** Three times: Stefan-Boltzmann (`5.670374419e-8`, not `5.67e-8`), the
gas constant (`AVOGAD*BOLTZ = 8314.467591`, not `8314.4598`), and `fwet`'s
exponent — where ELM's own literal `0.666666666666_r8` is *truncated* and
writing the more accurate `2.0/3.0` broke the comparison. Derive constants from
the same file the model reads, and match ELM's literals even when they are
worse.

**Relative tolerance is wrong for offset or near-zero quantities.** A soil
temperature is ~274 K, so 1e-7 relative permits 2.7e-5 K while the deep-layer
signal is ~1e-6 K. `errsoi` spans O(1) to 1e-10 within one timestep; `h2ocan`
comes out at 5e-18 against an exact 0. Assert absolutely, in the quantity's own
units, and report the measured worst so the bound stays honest.

**Some expressions are ill-conditioned and no tolerance will fix them.**
`int_snow` divides by `0.5*(cos(rpi*x)+1)` with `cos -> -1`; measured, that
denominator is 2.06e-7 and amplifies argument error by 4.85e+06. One ULP
between Fortran's `**` and `Kokkos::pow` becomes 5e-10. Write the arithmetic
down next to the loosened bound.

**`snl == 0` does not mean "no snow".** A pack too thin for a layer is carried
as `h2osno` on a layerless column and handled by a separate thin-snow branch.
Splitting those from genuinely bare columns is what made the cold SoilTemperature
bug legible.

**ELM never clears inactive layers.** It recomputes `tk`, `fn` and friends only
for `j >= snl+1`; slots above hold whatever they had when that layer last
existed — 0.86 W/m² of "flux" at a step with no snow layers. Start every
layer comparison at `NLEVSNO + snl` or you are grading ELM's bookkeeping.

**The layer below is not the slot below.** kELM inserts a standing-surface-water
node between snow and soil where ELM has none. Five separate places took `j+1`
to mean "the next layer"; `SoilTempCon::below()` now exists so they share one
rule. Suspect it anywhere snow meets soil.

**`ncdump` prints an unwritten element as a bare `_`.** A number-scanning regex
does not skip it, it SHIFTS every value after it — soil layer 1 reads as layer
6 with a plausible number. Split on the comma and map `_` to NaN.

**A diagnostic binary can be stale in a way that looks like working.** Count
its labels: a current one has ~1006. `1x1_glc`'s has 956 and predates the
Photosynthesis instrumentation; `1x1_brazil`'s once had 18.

**`cmake -B` with a relative `-S .` silently reconfigures nothing** if the
shell's directory is not what you assume. Check `CMakeCache.txt` actually
changed before believing a result — a whole "suite is green against the snow
case" run turned out to be the wrong binary.

**`case.build` needs `export SDKROOT=$(xcrun --show-sdk-path)` on this laptop.**
Without it the PIO configure fails with `ld: library 'System' not found` —
before any kELM code is compiled, so it looks unrelated to your change.

**`case.build` must compile with Apple clang, not Homebrew's.** `mpic++` calls
whichever `clang++` is first on `PATH`. With `/opt/homebrew/opt/llvm/bin` first,
Kokkos's `Kokkos::LIBDL` target puts `-isystem <SDK>/usr/include` on kELM's C++
line and clang 22 fails in `<cstdio>` ("didn't find libc++'s <stdio.h>"). Drop
Homebrew's llvm from `PATH` for the build; `which clang++` must be `/usr/bin`.

**The coupler's `cpl.hl2x` files are float32** (`seq_io_mod` writes `PIO_REAL`),
so `l2x` can be checked against kELM's own h0 only to float32 rounding, and
`ncdump` prints floats to 7 digits unless given `-p 9,17`. On nhcell's full f19
grid they are ~90 MB a day: a 2-month run fills ~5 GB.

**A new source file needs `./case.build --clean-all`**; `--clean lnd` is not
enough and fails on a missing `.mod`. So does any `env_build` change.

**Running `e3sm.exe` directly does not regenerate namelists.** After
`./xmlchange STOP_N/STOP_OPTION/CONTINUE_RUN/REST_*`, run
`./preview_namelists` -- otherwise `drv_in` keeps the old values and the
"continue" silently runs from the cold start (happened 2026-10-04: a
two-month diagnostics run became a full year).

**A data-driven test can skip because its binary STARTS late.** The lake
replays read topology at "step 1"; a binary recorded from a restart has no
step 1, the suite skipped, and gtest counted it passed. Read topology from
`reader.timesteps().front()`, and assert the step you validate has records.
Fixed-step replays (steps 10/50/100/200) also never reach a seasonal branch:
sweep a year (`KELM_LAKE_SWEEP=all`) before calling a kernel validated.

**`cime` can silently leave its branch.** Found detached at upstream master with
`uses_kokkos()`'s kelm case absent. Parent `git status` shows `? cime` instead
of ` M cime`; confirm with `grep -n kelm cime/CIME/build.py`.

## Build gotchas — durable, hard-won

### kELM's C++ under E3SM

- **Kokkos comes from EKAT, not kELM's submodule.** kELM's `CMakeLists.txt`
  detects an existing `Kokkos::kokkos` target and skips its bundled copy
  (`KELM_STANDALONE` guard). Both are the same `E3SM-Project/kokkos` fork at
  4.5.1, two commits apart, so either satisfies kELM identically. `USE_KOKKOS`
  is switched on for kelm cases by `uses_kokkos()` in `cime/CIME/build.py`.
- **Keep the `externals/kokkos` submodule.** It is what makes the standalone
  build and the CTest suite work (googletest is vendored at
  `externals/kokkos/tpls/gtest`), and it costs nothing when unused.
- **Never use `CMAKE_SOURCE_DIR` inside kELM's CMake.** Under E3SM's
  `add_subdirectory` it resolves to *E3SM's* root. Use `PROJECT_SOURCE_DIR` /
  `PROJECT_BINARY_DIR`, which are correct in both standalone and nested builds
  because kELM calls `project()`.
- **Do not add kELM's Fortran bindings to `Filepath`.** They are compiled into
  `libkelm_fortran.a`; listing them as well double-compiles them and produces
  duplicate `.mod` files.

### macOS + Homebrew GCC: the `_Static_assert` trap

macOS SDK 26's `mach/port.h` defines
`xnu_static_assert_struct_size(...)` as `_Static_assert(...)`, and
`mach/message.h` invokes it at file scope. **`_Static_assert` is C11**: clang
accepts it in C++ as an extension, GCC's C++ frontend does not. Any C++
translation unit reaching a mach header fails to parse -- here that is
googletest's `gtest-all.cc` (it includes `mach/mach_init.h` for timing), which
alone made the entire test suite unbuildable.

Fixed in kELM's `if(APPLE)` block with
`add_compile_definitions($<$<COMPILE_LANGUAGE:CXX>:_Static_assert=static_assert>)`,
guarded on `CMAKE_CXX_COMPILER_ID STREQUAL "GNU"`. C is deliberately untouched --
`_Static_assert` is standard there.

Forcing an older SDK is **not** a workaround: `-isysroot` to MacOSX14/15 moves the
failure into GCC's own fixed headers, since Homebrew GCC 14.3.0 was built against
the newer SDK. `urbanxx/build_gcc.sh` does not solve this either -- its `mpicxx`
resolves to the same `g++-14`, and its own `gtest-all.cc.o` was never built.

### Running kELM's test suite — always set the diag paths

With `KELM_DIAG_BINARY_PATH` unset, the 17 data-driven validation tests **skip at
runtime and report `Passed`**, so the suite looks green when nothing was
validated. Always configure both paths:

```bash
E=~/projects/e3sm/elmpy/e3sm/cime/scripts
cmake -B <build> -S . \
  -DKELM_DIAG_BINARY_PATH=$E/2x1_brazil.I1850ELM.PNNL-L07D666226.gnu11/run/elm_diagnostics.bin \
  -DKELM_LAKE_DIAG_BINARY_PATH=$E/brazil_with_lakes.1x1_brazil.I1850ELM.PNNL-L07D666226.gnu11/run/elm_diagnostics.bin
```

Configure log should say "Validation tests enabled: <path>", not "enabled with
empty path". Test count goes 28 -> 30 once the paths are set.
