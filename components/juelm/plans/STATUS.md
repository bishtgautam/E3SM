# STATUS — JuELM
> The cursor: where the work stands. Rewritten in place each session, never appended to,
> kept under ~200 lines. Plan: `active/2026_12_29_juelm_development_plan.md`.
> Durable facts: `../CLAUDE.md` and `../external_models/JuELM/CLAUDE.md`.

## Current stage: **J11: Perlmutter CPU works at f09; next the GPU port (J12) in stages: allocation-free steps, then the soil column on one GPU (owner, 2026-12-31)**

Branches: E3SM `bishtgautam/lnd/juelm` (from `a899004464`, the fork point of kELM, kelm-v1.0 and
jELM) in the clone `juELM-scratch/e3sm-juelm`, pushed to `laptop` and to
the owner's fork `bishtgautam` on GitHub (2026-12-31); JuELM `main` on `bishtgautam/JuELM` (private) at
`2ea5499`; the submodule is at `a8241c2` of JuELM branch `elm-fixes`: GPU stage 1 (steps with fixed-size arrays, answers
bit for bit), the urban start light bug, and the options below.

## Decisions

| ID | Question | Decision |
|---|---|---|
| D1 | Name | ✅ `juelm` in lowercase (component, compset `I1850JUELM`, namelist `juelm_inparm`), `JuELM` when capitalized (package, prose) |
| D2 | Where the E3SM checkout lives | ✅ separate clone, `juELM-scratch/e3sm-juelm` on Lacie |
| D3 | GitHub repo for the library | ✅ `git@github.com:bishtgautam/JuELM.git` (private, created by the owner 2026-12-29); submodule `components/juelm/external_models/JuELM` |
| D4 | Dust, TOP and fineTOP | ✅ at the end of local development (J9), after mixed cells |
| D5 | Order of platforms | ✅ CPU and everything else locally first (J0–J10); then Perlmutter CPU (J11); then Perlmutter GPU (J12) |
| D6 | Embedding | ✅ (in use) libjulia + `@cfunction` table; sysimage or compiled library in J10 |
| D7 | Fortran/Julia split | ✅ revised 2026-12-30 (owner): **as kELM** — Fortran does all file I/O with PIO (input per rank, restart, history), the library gets and returns arrays only (J9b–J9d). Before: thin Fortran, Julia reading per rank |
| D8 | Julia depot | ✅ on Lacie: `JULIA_DEPOT_PATH=juELM-scratch/julia-depot` |

## Tracker

Legend: ⬜ not started · 🟨 in progress · ✅ done · ⛔ blocked

| Step | What | State | Evidence / notes |
|---|---|---|---|
| J0.1 | E3SM clone on Lacie, branch checked out, submodules | ✅ | `juELM-scratch/e3sm-juelm`, 1.7 GB; submodules cime, ekat, mct, scorpio(_classic), and ELM's fates, mpp, sbetr (ELM's configure needs their sources) |
| J0.2 | Julia depot on Lacie, Julia 1.12 pinned | ✅ | Julia 1.12.6 copied to `juELM-scratch/julia/`; depot `julia-depot/`; `env.sh`; `[compat] julia = "1.12"` + Manifest |
| J0.3 | `JuELM` skeleton loads | ✅ | JuELM `7994f81`; `Pkg.test` 15/15 |
| J0.4 | ELM I1850ELM 1x1_brazil builds from the clone | ✅ | 5 days, cpl history every step: 72 land fields × 240 steps identical to `jELM-scratch/coupler_reference/1x1_brazil` (`tools/compare_cpl.jl`) |
| J1.1 | C API, embedding shim and Fortran module; standalone Fortran+MPI test (1 and 4 ranks) | ✅ | ctest on 1, 2, 4 ranks with `-ffpe-trap`: same checksum, restart bit for bit. Start Julia + load JuELM 1.2 s, init 0.3 s, first step ~0.1 s, later steps 6-7 ms (placeholder) |
| J1.2 | `components/juelm` skeleton and registration | ✅ | compsets `I1850JUELM`, `IJUELM`; build 152 s |
| J1.3 | `brazil_juelm.sh`; 5-day coupled run with dummy fluxes | ✅ | 1x1_brazil 5 days OK. 7 cells (`scripts/run_cells7.sh`): 1, 3, 7 ranks identical (72 fields × 96 steps), and 1 day + 1 day from restart identical to 2 days |
| J2 | Infrastructure: params, surface, subgrid, init, DATM reader, elmdiag replay harness, standalone driver | ✅ | JuELM `796c1f4`, `Pkg.test` 153/153. Against records of brazil_wet and wrussia_winter: soil properties, layers, micro_sigma, h2osfc_thresh, root fractions within 1e-14; DATM Qian forcing (orbit, bilinear map, linear/nearest/coszen interpolation, CLMNCEP derivations) within 1e-14 (solar 1e-10 W/m2) over all 96 steps; site parameters and the finidat state equal ELM's step-0 inputs bit for bit (exit criterion). Standalone driver and history writer done in J3f (`driver/run_site.jl`, `write_history`) |
| J3a | Albedo, SNICAR, radiation, SP phenology | ✅ | JuELM `2a920af`..`c7206a0`: TwoStream within 1e-11 (with snow on the canopy), SurfaceRadiation and CanopySunShadeFractions 1e-10, SNICAR-AD albedo and absorption 3e-14 (kELM's 1x1_glc probe record), grain ageing, SP phenology exact from the first albedo step |
| J3b | Canopy and ground fluxes, photosynthesis | ✅ | JuELM `55d3a1e`..`HEAD`: CanopyHydrology/FracWet/FracH2OSfc 1e-12; QSat, CanopyTemperature 1e-12; FrictionVelocity, BareGroundFluxes 1e-10; Photosynthesis (ELM's hybrid/brent step by step) rs 1e-9, psn 1e-12; root moisture stress 1e-13; CanopyFluxes t_veg 4e-16, iteration counts identical; SoilFluxes 1e-10. atm2lnd downscaling is the identity at one topounit (`import_forcing` in J4); several topounits come with TOP in J9 |
| J3c | Soil temperature | ✅ | JuELM `7c5405d`, `990c600`: ground heat flux, Johansen/Jordan thermal properties, tridiagonal solve with standing water, pond freezing, phase change. Layer temperatures within 4e-13 K, liquid/ice 1e-12 mm on brazil_wet, wrussia_winter, wrussia_melt; conservation on made-up columns (ponds, thin snow). ELM's `1.0e-3*h2osfc` is a single-precision literal (kept; jELM differs here) |
| J3d | Soil hydrology, drainage | ✅ | JuELM `8574ac1`: SurfaceRunoff/Infiltration, Zeng-Decker soil water with aquifer node, WaterTable, perched drainage, base flow, root uptake, dew, endwb. Most outputs bit for bit, the rest within 5e-12; water conservation on made-up soils |
| J3e | Snow hydrology, balance check | ✅ | JuELM `990c600`, `55708b3`: SnowWater/aerosol fluxes, SnowCompaction, CombineSnowLayers, DivideSnowLayers bit for bit or 6e-14 on wrussia_winter and wrussia_melt (one merge at step 72); conservation tests for merge/split. Column water balance (BalanceCheck terms) closes to 1.5e-12 mm every step |
| J3f | Full step standalone: Brazil 12 months, wrussia 4 months against baselines | ✅ | JuELM `55708b3`, `2f02688`, `4c3a0b5`, `Pkg.test` 1198/1198. `column_step!` (ELM driver order, jELM `column.py` as template) from ELM's finidat against records at every step: brazil_wet 6e-12 free over 97 steps; wrussia_winter/melt 2e-11 with the soil resynchronized each step, 1e-2 free. Cold-start standalone (`driver/run_site.jl`, 2.5 ms/step) against the a899004464 h1 baselines (`tools/compare_h1.jl`): Brazil 365 days, all 47 fields within 1.4e-10 of their largest value; wrussia 120 days, day 1 within 5e-13, after that the same size as JuELM's own spread under 1e-12 changes of the initial soil temperature (rms ratio 0.9–2.6, test allows 3x). The cause is ELM's phase change in a layer held below freezing with water left to freeze (imelt=2), which amplifies roundoff about 1.5x per step |
| J4 | Vegetated land in E3SM: coupler_reference, restart, 1/3/7-rank identity | ✅ | JuELM `5277e0e`, `53f1b1d`, `Pkg.test` 1237/1237. `coupled.jl` runs `column_step!` per cell (lnd_import, lnd2atm/lnd_export, runoff temperatures; next step's light kept per cell and rebuilt on restart). Julia fake coupler with ELM's own x2l: every l2x within 2e-13 over 2 days, 24+restart+24 = 48 steps bit for bit. E3SM (`brazil_juelm.sh`, build 265 s): 1x1_brazil 5 days, all 33 l2x fields × 240 steps within 2.2e-12 relative of `coupler_reference`; wrussia_f19 (`run_wrussia.sh`) within 3e-12 for 2 days, then the freezing-layer roundoff growth as standalone (1e-2 relative by day 3). cells7 (`run_cells7.sh`): 1, 3, 7 ranks identical and 1 day + restart + 1 day identical to 2 days (72 fields × 96 steps). Left for J8: one month at Brazil against the ELM baseline through E3SM (standalone 12 months already passes); `finidat` start; history via h0 means |
| J5 | Urban | ✅ | JuELM `9c136ea`, `e90765e`, `edb9580`, `Pkg.test` 1343/1343. Kernels (`urban_radiation.jl`, `urban_fluxes.jl`) against urbanalb/urbanrad/urbanflux records of brazil_urban_ac/warm and nhcell_winter/summer: 1e-12 or better. `urban_step!` (roof, 2 walls, 2 roads, canyon air, building temperature, AC; `snowpack.jl` shared with later landunits): all-urban Brazil, cold start, 365 days against the h1 baseline, 24 fields within 1.1e-11 of their largest value. Coupled (`export.jl`: ELM's p2g/c2g with urbanf/urbans scales and spval skips): l2x within 7.3e-13 of ELM's `coupler_reference/brazil_urban100` over 240 steps. E3SM case `brazil_urban100.I1850JUELM.j5` (fsurdat override via `FSURDAT=` in `brazil_juelm.sh`): 12 months; daily urban history matches ELM's h1 to 6.3e-13; continuing from the month-6 restart (`coupled/brazil_urban100_rst`) is bit for bit (184 records, all fields). Not yet covered: urban columns with snow in a full run (Brazil has none); comes with nhcell_mixed in J8 |
| J6 | Lake | ✅ | JuELM `25ad862`, `3730b6e`. Kernels (`lake_fluxes.jl`, `lake_temperature.jl`, `lake_hydrology.jl`) against lakeflux/laketemp/lakehydro records of brazil_lake_open, pamir_lake_frozen/melt/open: exact or 1e-12 (hydrology: 97 snow steps). `lake_step!` (`main/lake.jl`: lake albedo and radiation with ELM's sabg_lyr rules) from a cold start against the h1 baselines: brazil_lake100 31 days within 1.2e-10, pamir_lake20 243 days (freezing, snow, melt) within 6.6e-11 of each field's largest value. Coupled: l2x within 1e-9 of `coupler_reference` (brazil_lake100 240 steps; pamir_lake20 32 steps, after which the vegetated soil's J3f roundoff growth shows), restart 24+24 bit for bit. E3SM `brazil_lake100.I1850JUELM.j6`: one month of LAKE_* history within 1.2e-10 of ELM's h1 (`tools/compare_lake_h1.jl`); 15 days continued from the day-16 restart (`coupled/brazil_lake100_rst`) bit for bit (720 records, `tools/compare_restart.jl`) |
| J7 | Glacier | ✅ | JuELM `3730b6e`, `Pkg.test` 1615/1615. `glacier_step!` (`main/glacier.jl`, jELM `glacier.py` as template; soilbeta 1 as in ELM, so frost forms) from a cold start against the h1 baselines: pamir_gla100 and pamir_gla20, 243 days, every field within 1.1e-10 of its largest value. Coupled: l2x within 1e-9 (pamir_gla100 240 steps, pamir_gla20 32 steps), restart bit for bit. E3SM `pamir_gla100.I1850JUELM.j7` (Pamir domain `1x1_glc/domain_1x1_glc_c260301.nc`): one month of GLACIER_* history within 3e-13 of ELM's h1 (`tools/compare_glacier_h1.jl`; QRGWL 4e-15 mm/s absolute, ELM's largest is 3e-15) |
| J8 | Mixed cells (and J4 leftovers) | 🟡 | **Mixed cells ✅**: JuELM `4d62084`. nhcell_mixed (f19 cell 10483: vegetation 92.7%, lake 7%, urban MD+HD, snow) against `coupler_reference/nhcell_mixed`: l2x within 1e-9 over 150 steps (from ~155 the frozen soil's J3f roundoff growth: a 1e-12 K change of JuELM's own initial soil moves l2x by 1.3e-7 by step 240), restart bit for bit. `CELLS=mixed scripts/run_cells7.sh <exe>` (jELM's seven f19 cells: glacier+lake, glacier+lake+urban+vegetation, lake+urban, ...): 1, 3 and 7 ranks identical, 1 day + restart + 1 day identical to 2 days (33 l2x fields × 96 steps); against ELM's `jELM-scratch/coupled/mixed_elm` day 1 within 1.5e-9 relative (dust excepted, D4; Flrl_rofgwl 3e-15 absolute). Runs in `coupled/mixed_{np1,np3,np7,rst}`. **Left**: one month at Brazil through E3SM (finidat start done in J9c). History parity and the year comparison moved to J9b |
| J9 | Dust, TOP, fineTOP | ✅ | Dust ✅ JuELM `a53b281`, `Pkg.test` 1677/1677: DUSTMod scheme 1 (`biogeochem/dust.jl`, jELM `dust.py` as template). `test_dust.jl` replays nine windows patch by patch within 1e-12; coupled Fall_flxdst1-4 now compared (pamir_gla20 within 2e-13 for 32 steps). TOP ✅ JuELM `d0613d6`, `Pkg.test` 2157/2157: `biogeophys/top.jl` (jELM `terrain.py` relief_factors and `on_relief`), on soil, lake and glacier light; option `use_top_solar_rad` (namelist and juelmMod.F90). Records of top4_* and topgla4_* within 1e-9; coupled top4 and topgla4, all eight cells within 1e-9 for 72 steps (without TOP 1e-2 or more), restart exact. fineTOP ✅ JuELM `b9a8e0d`, `Pkg.test` 2575/2575: `biogeophys/finetop.jl` (jELM `terrain.py`): incidence on the slope, light and longwave on the slope with the surroundings, albedo and longwave seen from above; slope in SNICAR, two-stream, emissivity and longwave; urban stays level; option `use_finetop_rad`. Records of ft4_* and ft7_* within 1e-9; coupled ft4 and ft7, all eleven cells within 1e-9 for 72 steps (without fineTOP 1e-2 or more), restart exact. Test harness adds up next_sw_calday as E3SM does (azimuth at negative longitudes) |
| J9b | Parallel input through PIO (fsurdat, params, SNICAR), library takes arrays (D7 revised) | ✅ | JuELM `4a7f1f5`, `Pkg.test` 2575/2575. `juelmInputMod.F90` reads each input with PIO (fsurdat: each rank its own cells, kELM's decomposition; the small files whole) and hands the arrays over (`juelm_put_input`, C API 2); `juelmDecompMod.F90` holds the decompositions. The library opens no input file in E3SM. Kinds of land are or-ed over ranks before `build`. Check: `JUELM_CHECK_INPUTS=1` has JuELM compare the host's arrays with the files (equal on every rank). mixed (1, 3, 7 ranks), ft7 and topgla4 (1, 3 ranks): bit for bit with the runs in which Julia read the files (72 fields × 96 steps) |
| J9c | Restart and finidat through PIO | ✅ | **Restart** (JuELM `4a7f1f5`): `juelmRestMod.F90` writes and reads it with PIO, each rank its cells (`juelm_pack`/`juelm_unpack`). 1 day + restart + 1 day bit for bit with 2 days for mixed, ft7, topgla4; written on 3 ranks and read on 7 (`run_cells7.sh` `<name>_rst7`). **finidat** (JuELM `2ea5499`, `Pkg.test` 2991/2991): `juelmInputMod.F90` `juelm_read_finidat` reads an ELM restart (every rank whole variables, keeps its cells' landunits, columns and patches, as kELM `kelmFinidatMod`) and hands it over; `main/finidat.jl` sets natural, urban, lake and glacier state (ELM's col_ws_restart bounds) and keeps the file's leaves, light and albedos until ELM's first albedo step (step 2), as ELM does. Check against ELM's own startups from the same file (`juELM-scratch/finidat_ref`, `scripts/run_finidat.sh`, `tools/compare_cpl.jl`), coupler fields: 1x1_brazil, brazil_urban100 2 days within 2e-13 (also `test_finidat.jl`); nhcell_mixed 2 days within 3e-9; pamir_gla20 within 8e-7 (frozen soil, J3f); jELM's seven mixed cells from ELM's restart of 0001-01-02, 1 day, within 1.4e-6 (Fall_sen; the rest within 1e-12), and 1, 3, 7 ranks identical. Flrl_rofgwl differs only at 1e-16 absolute. Not yet: finidat with TOP or fineTOP (refused) |
| J9d | History output through PIO (cell-mean tapes as kELM v1.0), three-way year comparison | ✅ | JuELM `6f458f6`, `Pkg.test` 2921/2921. Library: `main/history.jl` builds the h0 tape (57 fields of ELM's h0, kELM History.cpp rules: landunit-weighted cell means, urban scales, NaN where no landunit has a value; `hist_fincl1`, `hist_empty_htapes`), sums inside the restart (`h0_sum`, `h0_count`); `juelm_pack("h0")` returns the interval means. `juelmHistMod.F90` writes h0 (`hist_nhtfrq`, `hist_mfilt`, ELM's file names, time/time_bounds, lon/lat/area/landfrac/landmask, fill 1e36) and h1 (patch values, was Julia's `add_history`) with PIO. h0 and h1 bit for bit on 1, 3, 7 ranks and across restarts (mixed, `JUELM_NML='hist_nhtfrq = -5, hist_mfilt = 4'`); Fortran h1 = Julia h1. Offline h0 against ELM's hourly h0, 48 h (`tools/compare_h0.jl`, `test_history.jl`): nhcell_mixed, brazil_urban100, brazil_lake100, 1x1_brazil, pamir_gla100 within 1e-10. Year (`scripts/run_year.sh`, `tools/compare_year.jl 365`): 1x1_brazil, brazil_lake100, brazil_urban100, pamir_gla100 every field within 2e-7 of ELMs (as ELMd-ELMs); wrussia_f19, pamir_lake20, pamir_gla20, nhcell_mixed: frozen-soil fields differ up to 5e-2, the same as ELMd-ELMs and kELM-ELMd. The year found a bug: `water_at_table` took the temperature of the wrong bedrock layer (QCHARGE of the wrong sign at pamir from hour 2080); fixed, QCHARGE now as ELMd-ELMs |
| J10 | Laptop performance | ➖ | Dropped (owner, 2026-12-31) |
| J11 | Perlmutter CPU | ✅ | Scripts in `scripts/perlmutter/`; Julia 1.12.6, Cray MPICH, gnu; no library clashes (NetCDF_jll beside cray-netcdf). JuELM `2ea5499`: `Pkg.test` 260/260 (reference data is on the laptop, those tests skip). 1x1_brazil 5 days completes. f09 stock (20944 cells) 5 days: 64 and 128 ranks bit for bit (h0, h1, restart, coupler history); day 3 + restart + 2 days bit for bit in coupler history on 64 ranks. One month at f09 against ELM's h0 (`compare_f09.py`), kELM's difference beside it: natural, urban, lake, mixed closer to ELM than kELM in nearly all fields (natural: largest relative rms 1.2e-2, QH2OSFC); glacier within 4e-8, single precision of the files. Run time, mixed, 1 node, 31 days: 386 s, of which the land step is 154-180 s per rank and most of the rest is ranks waiting for the slowest at every step (garbage collection suspected). **Year at f09** (E3SM `499559aa69`, JuELM `e318176`, `compare_f09_year.py`): all of natural, urban, lake, glacier, mixed and stock: 57 of 57 h0 fields no further from ELM than kELM (stock: than the larger of kELM `7fac349f36` and jELM `65f34259ea`), or below 1e-7 relative. Reference ELM is one without the r8 constants fix (`b0b471b026` for stock), as JuELM; the two ELMs differ from each other as much as JuELM from ELM. kELM of natural, urban, lake (Nov 8) and mixed (Nov 12) is older. The year found that h0 QRGWL and QRUNOFF left out qflx_snwcp_liq of soil and urban columns (fixed, JuELM `e318176`; the coupler had it). Stock year on 1 node: 691 s (5146 s before the allocations were removed); kELM 608 s, ELM 960 s (more history fields), jELM 2056 s. **Urban 1k** (837,703 cells, 10 days, 8 nodes, 1024 ranks, `urban1k_juelm.sh`, E3SM `f8c1ff50bb`, JuELM `e318176`), mean land run time of 3 runs: with monthly means accumulating kELM 44.7 s (156 fields), ELM 93.5 s (198 fields), JuELM 41.5 s with kELM's 156 fields (`46e883e`, E3SM case at `31b448e645`; `e318176` with 57 fields: 44.8 s, `a8241c2`: 43.8 s, 1 run); without history JuELM 36.0 s (2 runs of `46e883e`), jELM 84.3 s. Of JuELM's, the first day has about 13 s more than a later day. The surface file has 844 cells without sand and clay (0/0 in ELM's formulas), on which JuELM stops: the runs used a copy with loam there (`fix_zero_texture.py`) |
| J11a | kELM's 156 default h0 fields | ✅ | JuELM `46e883e`, branch `h0-kelm-fields` (from `a8241c2`). Coupler fields, h1, restart and the earlier 57 fields bit for bit; `Pkg.test` 260/260 on Perlmutter (reference data tests skip). January at f09 against ELM: glacier within 1.1e-5, lake within 2.4e-5 but FSNO_EFF (ELM keeps 1e-21 mm of snow, a roundoff flag), urban within 1e-2 but QSNWCPICE (0.24), natural within 2.5e-2 (H2OSNO_TOP); balance errors (ERR*) are roundoff in both. ELM's h0 has the leaves of the next step, lake SNOWDP from before LakeHydrology, and 4000 mm of unused aquifer in glacier TWS |
| J11b | Differences from ELM explained | ✅ | ELM's soil freezing step amplifies roundoff: ELM differs from itself after a 1e-13 change of its inputs as much as from JuELM. Options in both models, off by default (owner, 2026-12-31): `use_soil_freezing_fix`, `use_lake_snow_sublimation_fix`, `use_frost_dew_roundoff_fix`; ELM side on `bishtgautam/lnd/soil-freezing-and-lake-snow-options` (from E3SM master) and, for JuELM's base, on `claude/project-thread-i5gzqq`. All on: 44 of 52 f09 cells within 1e-7 at every step of January |
| J12 | Perlmutter GPU | 🟨 | Stages (owner, 2026-12-31): 1 no allocations in a step, CPU answers unchanged ✅; 2 vegetated column on one GPU, timed ✅, **then the owner decides**; 3 urban, lake, glacier, several GPUs. Stage 2 (JuELM `a8241c2`, `gpu/`; outside E3SM, without history and coupler fields): nine kernels call the same column functions as the CPU. 15349 f09 cells, 30 days: GPU differs from CPU as much as the CPU from itself after a 1e-13 change. Time per step: 1 A100 8.3 ms, 1 CPU node (128 cores) 6.1 ms; 4 times the cells: GPU 24.0 ms, CPU 24 ms if it scales linearly (not run). Half of the GPU time is `patch_exchange` (canopy and photosynthesis), a quarter `end_column` (water, snow). Structs stored field by field gained only 5 to 8% |

## Physics ledger (filled from J3 on)

| Module | Ported | Replay validated | Coupled validated |
|---|---|---|---|
| SatellitePhenology, SurfaceAlbedo, SNICAR, SurfaceRadiation | J3a | ✅ 1e-10 | |
| CanopyHydrology, CanopyTemperature, FrictionVelocity, BareGround/CanopyFluxes, Photosynthesis, SoilFluxes | J3b | ✅ 1e-10 | |
| SoilTemperature | J3c | ✅ 4e-13 | |
| SoilHydrology, SoilWaterMovement, Drainage | J3d | ✅ 5e-12 | |
| SnowHydrology, BalanceCheck | J3e | ✅ 6e-14 | |
| Whole column step, standalone year | J3f | ✅ 1.4e-10 (Brazil h1) | ✅ J4: l2x 2e-12 (Brazil 5 days) |
| lnd_import, lnd2atm/lnd_export (one soil column per cell), runoff temperatures | J4 | ✅ 2e-13 (ELM's x2l, Julia) | ✅ J4: l2x 2e-12 (Brazil), 3e-12 for 2 days (wrussia) |
| UrbanAlbedo, UrbanRadiation, UrbanFluxes | J5 | ✅ 1e-12 (4 windows) | |
| Urban landunit step (urban SoilTemperature/Hydrology, building heat, AC) | J5 | ✅ 1.1e-11 (Brazil urban h1, 365 days) | ✅ J5: E3SM h1 6.3e-13 (12 months), restart exact |
| lnd2atm over several landunits (urbanf/urbans) | J5 | ✅ l2x 7.3e-13 (brazil_urban100, 5 days) | ✅ J5 |
| LakeFluxes, LakeTemperature, LakeHydrology, lake albedo/radiation | J6 | ✅ 1e-12 (4 windows) | |
| Lake landunit step | J6 | ✅ 1.2e-10 (Brazil 31 d, Pamir 243 d h1) | ✅ J6: l2x 1e-9, E3SM h1 1.2e-10 (1 month), restart exact |
| Glacier landunit step (albedo, fluxes, ice temperature, snow) | J7 | ✅ 1.1e-10 (Pamir gla100/gla20 h1, 243 d) | ✅ J7: l2x 1e-9, E3SM h1 3e-13 (1 month), restart exact |

## Placeholder physics

Only for hosts without `fsurdat` (the Fortran binding test `driver/juelm_driver_f.F90`):
one temperature per cell relaxing to `Sa_tbot`. E3SM cases run the real column since J4.

## Outstanding bugs

None.

## Notes for next steps

- NCDatasets brings HDF5_jll/NetCDF_jll and MPI jlls into e3sm.exe. Fine on the laptop (macOS
  two-level namespaces); check for clashes with Cray's netCDF/HDF5/MPICH on Perlmutter (J11),
  else point NetCDF_jll at the system library through Preferences.
- The case name of `brazil_juelm.sh` uses the clone's HEAD hash.
- A finidat start keeps the file's leaves, light and albedos until ELM's first albedo step (step 2):
  ELM computes none before, and its steps 0 and 1 use those of the restart (records of
  windows/*: elai, albd, fabd equal the file's). Only the daylength factor is the step's own.
  J4 leftover: one month at Brazil through E3SM.
- Coupler histories on lat-lon grids hold every grid cell (masked ones missing): the coupled test
  harness picks the land cell (`land_cell`).
- A cell's landunits must add up to 100% of natural vegetation + urban + lake + glacier
  (checked in `init`). Wetland and crop shares are refused.
- Dust (Fall_flxdst*) is 0 in JuELM and nonzero in ELM on Pamir cells; the coupled tests skip
  it until J9 (D4).
- ELM details kept: lake U10 is u10_calm; lake albedo is 1 at night in l2x; eflx_grnd_lake
  counts the heat of a removed snow layer twice; glacier ZWT = 25 + zi[NLEVSOI+1] − 20.
- `case.submit` fails on the laptop (mpirun `--bind-to hwthread`): run `e3sm.exe` from RUNDIR,
  `mpirun --mca btl self,sm -np 1 <exe>`, after `mkdir -p timing/checkpoints`. After
  `create_clone --keepexe`, set `RUNDIR` again (the clone keeps the source case's) before
  `preview_namelists`.
- The soil landunit of brazil_urban100 has share 0: it still steps (as in ELM) but adds nothing.
- `Flrl_rofgwl` now carries snow-capping runoff (qflx_qrgwl = qflx_snwcp_liq), no longer zero.
- To rerun J5–J7's E3SM checks: clone a juelm case with `create_clone --keepexe`, add fsurdat to
  `user_nl_juelm` (and the Pamir domain for pamir_*); compare with `tools/compare_lake_h1.jl` /
  `compare_glacier_h1.jl <ELM run dir> <juelm h1>` (the urban one was the scratch script
  `/tmp/ju/cmp_urb_e3sm.jl`, not kept).
- `compare_cpl.jl` reported 0 differences on lat-lon grids before JuELM `53f1b1d` (cells
  without data became NaN). J0.4 and J1.3 used 1x1_brazil and the 7-cell list grid, which
  have no such cells, so their results stand; recheck any other f19 comparison made before.
- Outputs of J3f/J4: standalone histories in `juELM-scratch/standalone/`; E3SM runs in
  `juELM-scratch/cases/1x1_brazil.I1850JUELM.*.9f2e342b67.2026-12-29.j4/run` and
  `juELM-scratch/coupled/{wrussia_f19,cells7_np1,cells7_np3,cells7_np7,cells7_rst}`.
- To rerun J4: `scripts/brazil_juelm.sh` (builds), then `scripts/run_wrussia.sh <e3sm.exe>`
  and `scripts/run_cells7.sh <e3sm.exe>`; compare with `tools/compare_cpl.jl <ref> <run> l2x_`.
- Steps allocate (46 GB over two 4-month runs); make them allocation-free in J10.
