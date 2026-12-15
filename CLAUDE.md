# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What ExoCAM is (and isn't)

ExoCAM is **a patch/overlay for NCAR CESM 1.2.1**, not a standalone model. The repo contains SourceMods (Fortran files that override CESM source), namelist templates, machine config files, initial-condition file references, and post-processing tools. It does not build on its own — files here are copied into a checked-out CESM 1.2.1 tree, and runtime radiative transfer is supplied by a sister repo, [ExoRT](https://github.com/storyofthewolf/ExoRT).

There is no build system, test suite, lint config, or CI in this repo. "Running the code" means: install CESM 1.2.1 separately, install ExoRT separately, copy files from here into both, then use CESM's `create_newcase` / `cesm_setup` / `$CASE.build` / `$CASE.run` workflow on a supported HPC machine. Full procedure is in `cesm1.2.1/instructions/general_instructions.txt`.

## Repository layout

- `cesm1.2.1/configs/<config>/` — one directory per supported model configuration. Each contains a `SourceMods/` tree (copied into `$CASEROOT/SourceMods/`) and a `namelist_files/` directory (copied into `$CASEROOT/`). Configs: `cam_aqua_fv`, `cam_aqua_se`, `cam_land_fv`, `cam_mixed_fv`, `circumbinary`, `carma` (add-on), plus `experimental/` and `extras/` (gitignored, not for general use).
- `cesm1.2.1/ccsm_utils_files/` — machine/compset/grid XML and batch templates that get copied into `cesm1_2_1/scripts/ccsm_utils/Machines/` and `Case.template/`. Supported machines: `hyak`, `discover`, `summit`, `computecanada`, plus contributor-maintained `ioa`/`ioa_2` (Edouard Barrier, gfortran; `mkbatch.ioa`). Machine changes must be additive: put flags in a `MACH="..."` compiler block, never in the generic `COMPILER="intel"`/`"gnu"` blocks every machine inherits (e.g. the generic intel `-mcmodel=medium` is needed on Discover).
- `cesm1.2.1/initial_files/` — paths to NetCDF initial condition / topography / ozone / gravity-wave files referenced from `user_nl_*` namelists. Per-config subdirectories mirror the configs above.
- `cesm1.2.1/instructions/` — authoritative how-to docs. Read these before changing build/run procedure: `general_instructions.txt`, `supported_planet_mods.txt`, `adding_oxygen_ozone.txt`, `computecanada_instructions.txt`.
- `tools/py_progs/`, `tools/idl_progs/` — post-processing utilities; users add these directories to `PYTHONPATH` / `IDL_PATH`. `tools/spectral_albedos/` holds spectral surface albedo files for `broadband_albedo_calculator.py`.
- `tools/externals` — pointers to companion GitHub repos (`trend`, `analysis`, docker image, inverse-CO2 tools).

## The central file: `exoplanet_mod.F90`

`cesm1.2.1/configs/<config>/SourceMods/src.share/exoplanet_mod.F90` is the **single source of truth for planet/atmosphere/run parameters**. Almost all "what kind of planet/star/atmosphere" choices live here as `parameter` constants and are baked in at compile time — they override CESM namelist GHG settings when `do_exo_atmconst = .true.` (the default). Editing this file requires rebuilding the case.

On `refactor` (2.0) the FV configs share one copy, `cesm1.2.1/SourceMods/src.share/exoplanet_mod.F90`, holding the `cam_aqua_fv` values. Each FV config's `configs/<config>/exoplanet_values` lists the values where it differs (`name = value`, one per line, with the reason). `install_sourcemods.sh` writes them into the case's copy, and casemgr `v2` builds its newcase template by running that same installer. Change a default in the shared file; change a config's value in its `exoplanet_values`. A value set there must be a constant declared once (the installer refuses a derived parameter such as `exo_n2bar`). `cam_mixed_fv`'s `exo_convect_plim = 4000 Pa` is **required** by its ozone (see "Adding O₂/O₃"), not a free choice.

Key parameter groups (see file comments for full docs):
- Run options: `do_exo_synchronous`, `do_exo_rt`, `do_exo_atmconst`, `do_carma_exort`, `do_exo_gw`, `exo_convect_plim`, `do_am_fixes`, `do_am_fix_lbl` (AM flags: FV configs only, see below)
- Radiation: `exo_rad_step`, `do_exo_rt_clearsky`, `do_exo_rt_spectral`, `do_exo_rt_optimize_bands`, `Tmax`
- Planet: `exo_planet_radius`, `exo_surface_gravity`, `exo_ndays`, `exo_porb`, `exo_sday`, `exo_eccen`, `exo_obliq`, `exo_mvelp`
- Stellar: `exo_scon`, `exo_solar_file` (must match RT spectral resolution)
- Atmosphere: `exo_n2bar`, `exo_co2bar`, `exo_ch4bar`, `exo_h2bar`, `exo_o2bar`, `exo_c2h6bar`, `exo_nh3bar`, `exo_cobar`. Derived `vmr`/`mmr`/`exo_mwdair`/`exo_cpdair` are computed from these — **do not edit the derived block**. Note: NH₃ and CO default to `0.0` and contribute to `exo_cpdair` via `cpnh3 = 2.175e3` and `cpco = 1.040e3` J/kg/K.
- CO₂ condensation (`refactor` only, FV configs; merged 2026-12-06, design in `EXOCAM2_PLAN.md` Phase 3b): `do_exo_condense_co2` (default `.false.`, bit-for-bit off) turns on CO₂ ice in the air and CO₂ frost on land and sea ice, with the frost properties `exo_co2latsub`, `exo_co2_alvis/alnir`, `exo_co2_emis`, `exo_co2ice_ti`, `exo_co2ice_thick`, and the CO₂ ice-cloud microphysics `exo_co2_ncloud` (nuclei per kg of air, default 1e4 since 2026-12-15, a conservative baseline; 1e5 = Forget et al. 2013, the warm end; fewer nuclei give larger, faster-falling particles and less warming) and `exo_co2_supersat` (saturation ratio to nucleate, 1.35). The frost physics is one shared routine, `src.share/shr_condense_mod.F90`; CO₂ moves through the coupler as rates, and atm.log prints an `exo_condense CO2 budget` line every step. A condensing case wants ExoRT built with `-DEXORT_CO2CLD` (radiatively active CO₂ clouds). Unit tests: `cesm1.2.1/tests/shr_condense/run.sh`, `cesm1.2.1/tests/shr_orb_exo_day/run.sh`.
- Surface (`cam_aqua_fv` only): `t_int` — internal temperature (K); adds σT_int⁴ to the slab ocean in `src.docn/docn_comp_mod.F90`. Default `0.0` (term is exactly zero). 30 K ≈ 46 mW/m².

Critical consistency rules enforced only by convention (the model will not check):
- `exo_pstd` (sum of partial pressures × 10⁵) must match the total pressure of the `ncdata` initial condition file in `user_nl_cam`.
- `exo_solar_file` must match the spectral binning of the linked ExoRT package (e.g. `n68equiv` solar file with `src.cam.n68equiv`).
- For synchronous rotators set `exo_sday = 86400 * exo_ndays`; for asynchronous set `exo_sday = 86400 * exo_ndays / (1 + exo_ndays/exo_porb)`. Verify by inspecting output `FDS` (incident stellar flux) for the expected diurnal cycle.

## Configuration vs. ExoRT pairing

`do_exo_rt = .true.` requires a matching ExoRT package, linked via the CESM build:

```
xmlchange CAM_CONFIG_OPTS="-nlev 40 -phys cam4 -usr_src $EXORT_PATH/ExoRT/3dmodels/src.cam.n<spectra>"
```

**On `refactor` (2.0) the FV configs are set up for ExoRT 2.0's `src.cam.exort`** (84 bands, `exo_solar_file` = `data/stellar/*_n84.nc`, `do_exo_clouds`/`do_exo_haze` in `exoplanet_mod.F90`); ExoRT's data root stays in its own `src.cam.exort/sys_rootdir.F90`. The list below is the 1.x pairing.

Common spectra: `n68equiv` (default, recommended since 2020), `n84equiv` (extends shortward for F-dwarfs), `n28archean` (high-CO₂ Archean), `n42h2o` (H₂O/N₂/H₂ only). Match `exo_solar_file`, the ozone file, and (for `circumbinary`) the in-tree RT to the chosen package. Per-config quickstart in each `cesm1.2.1/configs/<config>/README`.

For "MG" (CAM5 Morrison-Gettelman) clouds instead of default "RK" (CAM4 Rasch-Kristjansson), append `-chem none -microphys mg1` to `CAM_CONFIG_OPTS` **and** uncomment the MG block (`eddy_scheme`, `macrop_scheme`, `shallow_scheme`, `uwshcu_rpen`) in `user_nl_cam`. The two go together.

## SourceMods layering

Each config's `SourceMods/` mirrors CESM component subdirs and only the listed components are present:
- `src.cam` — atmosphere (always present)
- `src.share` — shared, **always contains `exoplanet_mod.F90`**, plus `shr_orb_mod.F90`, `shr_const_mod.F90`
- `src.cice`, `src.docn` — sea ice + slab ocean (aqua/mixed configs)
- `src.clm` — land model (land/mixed configs)
- `src.drv` — coupler (`ccsm_comp_mod.F90`, `seq_flux_mct.F90`)

**On the `refactor` branch (ExoCAM 2.0, Phase 1), the FV configs share one tree.** `cesm1.2.1/SourceMods/` holds every file that is identical across the FV configs using its component (59 source files, `exoplanet_mod.F90` included). Since Phase 1 steps 5–6 no FV config has SourceMods of its own: it is its `COMPONENTS` file (which `src.*` directories it installs), its `exoplanet_values`, its `namelist_files/` overlay (see "Namelist file conventions") and its README. The installer still accepts a `configs/<config>/SourceMods/` overlay layer. `cesm1.2.1/install_sourcemods.sh <config> $CASEROOT/SourceMods` assembles a case. It refuses a file present in both layers, so each file has exactly one home. Edit a shared file once, in `cesm1.2.1/SourceMods/`. `cam_aqua_se` and `circumbinary` are untouched and keep full per-config SourceMods.

On `main` (1.x) there is no shared copy: apply a change to `exoplanet_mod.F90` or other shared SourceMods **to every config that contains the file**, as commit `019c2d3` and the 2026-04-29 NH₃/CO additions did.

### Angular momentum conservation (FV configs, PR #14)

Merged 2026-10-04 (`cb8792f`, Edouard Barrier): a CAM4 FV backport of the CAM6 AM correction + fixer (Toniazzo et al. 2020; Barrier & Madhusudhan 2025a). Touches `src.cam/cd_core.F90`, `dyn_comp.F90`, `dynamics_vars.F90`, and adds `sw_core.F90`, `te_map.F90`, `benergy.F90`, `par_vecsum.F90` (now a module, `par_vecsum_mod`) to SourceMods.
- `do_am_fixes` gates both the transport correction (`cd_core`/`sw_core`/`te_map`) and the residual fixer (`dyn_comp`). `do_am_fix_lbl` picks the fixer mode: global with pressure taper, or level-by-level with no taper (as in CAM6). It has no effect unless `do_am_fixes = .true.`. Both default `.false.`. The plan is to keep the flags rather than delete them, since the fixer trades a little energy conservation for AM conservation.
- `sw_core`'s half of the correction is skipped where the transport order isn't 4 (top ~km/8 levels); this is expected.
- **Not bit-for-bit with v1.0.0 even with the flags off:** 4th-order divergence damping `tau4` in `cd_core.F90` was lowered from `0.01` to `0.005/dt` for all runs (deliberately kept; see Christie 2024 on top-of-atmosphere AM loss).
- Propagated to `cam_land_fv` and `cam_mixed_fv` on 2026-11-20: the seven `src.cam` files are identical across the three FV configs, and each `exoplanet_mod.F90` carries both flags. `cam_aqua_se` (spectral-element dycore) does not apply. `t_int` was not propagated (it is a slab-ocean `src.docn` change, and `cam_land_fv` has no ocean).

All three FV configs also carry dycore robustness patches `fill_module.F90` and `mapz_module.F90` (`3dd3678`; `fill_module` reached `cam_mixed_fv` later, in `c6dfcb6`). `te_map.F90` uses `mapz_module`, so the patched copy is picked up.

Adding a new gas absorber to the ExoRT 3-D interface requires parallel edits in this repo: `mwXXX` in `src.cam/physconst.F90`, and `exo_xxxbar`/`exo_xxxmmr`/`cpXXX`/`exo_cpdair` in `src.share/exoplanet_mod.F90`, applied to every config. See `ExoRT/CLAUDE.md` §"Connecting a New Gas to the 3-D Interface" for the full checklist.

## Namelist file conventions

Each `cesm1.2.1/configs/<config>/namelist_files/` holds `user_nl_cam`, `user_nl_cpl`, plus `user_nl_cice` / `user_nl_docn` / `user_docn.streams.txt.som` for ocean configs. Paths inside (`ncdata`, `bnd_topo`, `gw_drag_file`, `prescribed_ozone_datapath`) are written for Discover (`/discover/nobackup/etwolf/...`) — **users must edit these to point at their local ExoCAM checkout** before running. Same applies to `exo_solar_file` in `exoplanet_mod.F90` and `exort_rootdir` in ExoRT's `sys_rootdir.F90`.

**On `refactor` (2.0) the FV configs share their namelists.** The settings common to all FV configs live once in `cesm1.2.1/namelist_files/`: dynamics, physics options, `gw_drag_file`, output (`fincl1`, plus a commented 84-band spectral block), `orb_mode`, the CICE albedos, `user_nl_rtm`. Each config's `namelist_files/` keeps only its own lines:
- surface inputs: `ncdata`, `bnd_topo`, the CICE grid, the docn domain and `user_docn.streams.txt.som`, `finidat`/`fsurdat`;
- the ozone block;
- `orb_iyear`: −1 for exoplanet cases (the orbit comes from `exo_eccen`/`exo_obliq`/`exo_mvelp`), or 2000 for mixed's modern Earth, which **ignores** those three parameters;
- mixed's `cldfrc_rhminl = 0.88`, an ad hoc tuning of about 1 K kept until new Earth baselines are made.

`cesm1.2.1/install_namelists.sh <config> $CASEROOT` writes each `user_nl_*` as the shared file followed by the config's lines. Run it after `install_sourcemods.sh`. It refuses a variable set twice (across or within the layers), a config file for a component the config doesn't use, and ozone (a non-zeroVMR `prescribed_ozone_file`) when the case's `exo_convect_plim` is below 4000 Pa. Edit a shared setting once, in `cesm1.2.1/namelist_files/`.

## Adding O₂/O₃

See `cesm1.2.1/instructions/adding_oxygen_ozone.txt`. Two-step: set `exo_o2bar` in `exoplanet_mod.F90`; for O₃ set `prescribed_ozone_datapath`/`prescribed_ozone_file`/`prescribed_ozone_cycle_yr` in `user_nl_cam` (must point to a NetCDF with O₃ as `(lat,lon,lev,time)` and the cycle year must exist in the file or the run fails immediately). With non-zero ozone, raise `exo_convect_plim` from the ExoCAM default 5 Pa toward CESM's original 4000 Pa or the convection scheme will crash.

## Working in this repo

- This is research code maintained primarily by one author. Configurations drift; not all combinations are tested. Cross-config compatibility is not guaranteed.
- Prefer editing existing config files over adding new configs. If a change touches several configs, apply it everywhere consistently.
- Do not commit machine-specific paths back to upstream namelists — but the file convention is to keep Discover paths there as templates. Don't "fix" them away.
- `experimental/` and `extras/` are gitignored intentionally; don't restore them.
- Companion repo ExoRT must be checked out separately for any actual model run.
- **ExoCAM 2.0 plan:** `EXOCAM2_PLAN.md`, agreed 2026-11-21. It covers the single FV-only SourceMods set, `user_nl_exo` replacing `exoplanet_mod.F90`, and ExoRT 2.0, released together. circumbinary and `cam_aqua_se` are dropped from 2.0. Until 2.0, the per-config layout above remains in force.
