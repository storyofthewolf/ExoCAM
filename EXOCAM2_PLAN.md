# ExoCAM 2.0 — plan

**Status:** agreed 2026-11-21. Phase 0 baselines recorded for aqua and mixed; Phase 1 steps 1–4 done and BFB for aqua and mixed (2026-11-22); steps 5–6 (one `exoplanet_mod.F90`, shared namelists) added 2026-11-23; steps 5 and 6 done 2026-12-02, verified locally and on Discover (`preview_namelists`: only `fincl1` changes). Land baseline (Ben1 hybrid) recorded and BFB (2026-11-23). Phase 2 deferred past 2.0 (2026-11-23): `exoplanet_mod.F90` stays compile-time; 2a reverted. CO₂ condensation and a cleaner CARMA moved into 2.0 (2026-12-02); CO₂ condensation (Phase 3b) built on branch `co2-condense` and merged into `refactor` on 2026-12-06, with ExoRT's matching orbit-day change; land and sea ice conserve CO₂ to round-off. This is the working plan; edit it as decisions land.

**Run records** (trials, Discover paths, results; exocam-operations `dev/`): Phases 0–1 `dev/exocam2`; Phase 3 `dev/exort-v2`; Phase 3b `dev/co2-condense`; the dry `cam_land_fv` start found in Phase 0 `dev/dry-start` (a 2.x item).

## Decisions

- **ExoCAM 2.0 is an infrastructure release.** The model keeps its current
  shape (an overlay on CESM 1.2.1), but:
  - one SourceMods set replaces the per-config copies;
  - ~~`user_nl_exo` replaces hand-edited `exoplanet_mod.F90`~~ (deferred past 2.0,
    2026-11-23: see Phase 2);
  - ExoRT 2.0 (`src.cam.exort`) is hooked up;
  - regression baselines guard every step.
- **2.0 ships as one presentable package** (author, 2026-11-23): ExoCAM
  `refactor`, ExoRT `refactor` and casemgr `v2` are released together, and a
  new user must be able to install and run them from the docs, as with the
  original ExoCAM. Working code alone is not enough. Phase 4 holds the items.
- **No compatibility across versions** (author, 2026-12-02). There are two
  pairs: v1 is ExoCAM 1.x with ExoRT 1.x, and v2 is ExoCAM 2.0 with ExoRT 2.0.
  Neither mixes with the other, and 2.0 need not run 1.x cases. Until the
  release, v2 lives on the `refactor` branches: the worktrees
  `~/Research/models/ExoCAM-refactor` and `ExoRT-refactor` here, the clones
  `/gpfsm/dnb33/etwolf/models/ExoCAM-refactor` and `ExoRT-refactor` on
  Discover, and casemgr `v2` (local worktree `repos/exocam-casemgr-v2`).
- **Released together with ExoRT 2.0.** Until that day, ExoCAM 1.x with
  ExoRT 1.x (`v1.1.0`, `n68equiv`) stays the public pair, and ExoRT `main`
  stays v1.
- ~~**The proposal physics lands afterwards, as 2.x releases**~~ Revised
  2026-12-02 (author): **2.0 waits for working CO₂ condensation and a cleaner
  CARMA**, because both are central to 2.0's science case. There is no hurry
  to release. Work them on the single tree, CO₂ condensation first. The
  exovolcano CARMA changes are set aside for now. The colleague's convection PR
  still lands as a 2.x release; then the test/benchmark suite grows, then an
  agent harness.
- **Out of 2.0:**
  - `circumbinary`: frozen at tag `circumbinary_jgrplanets_frozen`;
  - `cam_aqua_se`: 2.0 is FV only;
  - the unified-repo redesign: later, a 3.0 question.

## Where things stand (2026-11-21)

- **ExoCAM `main`** is `v1.0.0` plus 14 commits: the AM conservation fixes
  (PR #14), the dycore robustness patches and the `mod_ncdata` tooling.
  `tau4` changed, so it is not bit-for-bit with 1.0 even with the AM flags
  off.
- **The three FV configs share most of their SourceMods.**

  | Files (59 paths in total) | Status |
  |---|---|
  | 51 | identical wherever present (37 in all three, 14 in two) |
  | `exoplanet_mod.F90` | one version per config: the planet definition |
  | `convect_shallow.F90` | 3 versions |
  | `zm_conv_intr.F90` | 2 versions (mixed differs) |
  | `docn_comp_mod.F90` | aqua vs mixed |
  | `clm_varcon`, `clm_driver`, `Biogeophysics1Mod`, `BareGroundFluxesMod` | land vs mixed |

  The two convection files are the ones the convection PR touches.
- **`exoplanet_mod.F90` values are compile-time Fortran `parameter`s.** They
  feed seven `shr_const_mod` parameters: `SCON`, `MWDAIR`, `CPDAIR`, `PSTD`,
  `SDAY`, `REARTH` and `G`. Through those they also feed the derived
  `OMEGA`, `RDAIR`, `ZVIR` and `RHODAIR`. Twelve SourceMods files import
  `exoplanet_mod` directly.
- **ExoRT 2.0 has run in ExoCAM** (sandbox `sbx_exort_v2_n1`, 2026-11-21), at
  ~1.9× the original throughput. What a v2 case needs is in ExoRT
  `REFACTOR_PLAN.md` §0.
- **A 2024 precursor exists:** `/gpfsm/dnb33/etwolf/models/ExoCAM2` on
  Discover (not a git repo), a hand-rolled first try at the same idea. It has a
  single `SourceMods/` tree; `config_exocam.py <case> --newcase -config aqua
  -rad n68equiv`, which reads machine paths from a 5-line `sys.in` and runs
  create_newcase/clone, the XML changes and the copies (the seed of casemgr);
  `config_ccsm_utils.py`, a stub to install the machine files into a CESM tree;
  and `diff_exocam.py` (now casemgr `diff.py`). Two of its notes are still open
  here: shared namelists as well as shared SourceMods, and copying the ExoRT
  bundle into each case's SourceMods so ExoRT drift cannot break old cases
  (`-usr_src` takes a comma-separated list, so subdirectories can stay apart).
- **nsplit:** the configs ship `nsplit = 32`. Measured on pt04 (126 ranks):
  - 41.7 sim yr/day at 32, 49.0 at 16, 53.7 at 8; 4 crashed.
  - It is a per-campaign science choice, so the default stays at 32.
  - Detail: `~/Research/models/DYCORE_NEXT_PHASE.md`.

---

## Phase 0 — Baselines, before anything moves

Implement the Tier 0–2 parts of `REGRESSION_HARNESS_DESIGN.md` (as a
casemgr `regress.py`) far enough to:
1. **Build one master case per FV config** (aqua, land, mixed) from current
   `main` with `n68equiv`, and record the ExoCAM, ExoRT and CESM SHAs,
   compiler, machine and the rendered `exoplanet_mod.F90`.
2. **Run each for a short fixed period and archive the restart set.** About
   5 days is enough for bit-for-bit checks; a 30-day pt04 run takes ~5 min on
   the debug queue. Also record the timing file.
3. **The comparison:** an `hpc-nc diff` of the restarts (`cam.r`, plus
   `cice.r`/`docn.r`/`clm.r` as present). It reports which fields differ and
   by how much.

Every later phase must reproduce these baselines bit for bit, except Phase 3,
which changes the answer on purpose.

**Status (2026-11-21):** matrix drafted as casemgr
`exp_matrices/reg0_baselines.yaml` (cases `reg0_{aqua,land,mixed}_fv`;
nlev 40/40/51; 126 tasks; 5 days, restart at day 5). The baselines use
existing casemgr verbs (`build.py make --send-it`); `regress.py` wraps the
same steps later. Two things found while drafting:
- casemgr does not inherit template gases, so the matrix states the shipped
  composition (400 ppm CO₂, 1.7 ppm CH₄; mixed also O₂ 0.2095 bar and
  `exo_convect_plim` 4000 Pa).
- casemgr renders `exo_n2bar` as a rounded literal (`0.9995983_r8`), not the
  template's expression (`1.0 - exo_co2bar - ...`), which can differ in the
  last bit. The baseline is therefore defined by the **rendered** file, and
  the Phase 2a generator must render `exo_n2bar` the same way casemgr does
  (or both switch to the expression before the baselines are recorded).

**Done 2026-11-21:** `main` tagged `v1.1.0` at `1f81c30` (paired with ExoRT
`v1.1.0`), so public users get the AM and robustness fixes now rather than at
2.0. The baselines are recorded against this tag.

## Phase 1 — One SourceMods set (bit-for-bit per config)

**Target layout (proposal):**
```
cesm1.2.1/
  SourceMods/              # the single set: src.cam src.share src.drv src.cice src.docn src.clm
  configs/aqua/            # namelist_files/ + README only
  configs/land/
  configs/mixed/
  addons/carma/            # or folded in behind a switch (decide)
```

**Steps:**
1. **Move the 51 identical files into the shared tree.** One commit; every
   config's file list must be unchanged.
   **Done 2026-11-22:** shared tree at `cesm1.2.1/SourceMods/` (config
   directory names kept, so casemgr's `config_type` values still apply);
   `configs/<cfg>/COMPONENTS` plus `cesm1.2.1/install_sourcemods.sh`
   assemble a case. All three assemble byte-identical to `v1.1.0`, so this
   step is BFB by construction.
2. **Reconcile the 7 differing files one at a time.** Diff each and classify:
   - **drift** (one config missed an update): take the right version;
   - **a genuine config difference** (land vs ocean surface): a runtime
     branch on something the model already knows (the compset's active
     components, a surface-type flag), never a CPP switch.

   Each reconciliation must pass all three baselines.

   **Diff results (2026-11-21, `d2c8720`):**

   | File | Configs | Real difference | Class |
   |---|---|---|---|
   | `zm_conv_intr.F90` | aqua=land / mixed | trailing whitespace only | cosmetic |
   | `convect_shallow.F90` | aqua / land=mixed\* | one space before `)` (\*land and mixed also differ only in trailing whitespace) | cosmetic |
   | `clm_driver.F90` | land / mixed | spacing inside a comment | cosmetic |
   | `docn_comp_mod.F90` | aqua / mixed | aqua has `+ shr_const_stebol*t_int**4`; mixed lacks `t_int` | drift: propagate to mixed (adds exactly `+0.0` at `t_int = 0`; BFB under `-fp-model source`, confirm against the baseline) |
   | `clm_varcon.F90` | land / mixed | `watmin` = 1e-15 (land) vs 1e-10 (mixed) | science choice: per-config parameter |
   | `Biogeophysics1Mod.F90` | land / mixed | ground emissivity 1.0 (land) vs stock 0.96/0.97 (mixed) | science choice: per-config parameter |
   | `BareGroundFluxesMod.F90` | land / mixed | `q_ref2m` = grid-box `forc_q` (land) vs stock formula (mixed) | science choice: per-config parameter |

   `exoplanet_mod.F90`: the three parameter sets differ only in `t_int`
   (aqua only, drift), `exo_o2bar` (mixed 0.2095) and `exo_convect_plim`
   (mixed 4000 Pa); every other value is identical.

   **Decided 2026-11-21, the three CLM files:** keep both behaviours as
   parameters in `exoplanet_mod.F90`, set per config (for example
   `exo_clm_watmin`, `exo_ground_emis`, `do_exo_q2m_gridbox`). This is not a
   CPP switch, and it keeps each config BFB. They become `user_nl_exo` entries
   when the runtime namelist is built (Phase 2, deferred).
3. **Check that SourceMods for an inactive component is harmless.** Does
   `src.clm` copied into an aqua case compile into anything? Check it against
   the compsets; if not, have casemgr copy per component.
   **Answer (2026-11-22): harmless.** Each component's build reads only
   `SourceMods/src.<its model>`: a stub reads `src.slnd`/`src.sice`/`src.socn`
   (`models/*/s*/bld/*.buildexe.csh`), so `src.clm` in an aqua case (SLND) or
   `src.cice`/`src.docn` in a land case (SICE, SOCN) is never compiled. The
   `COMPONENTS` lists are kept anyway, so a case's SourceMods file list stays
   exactly what 1.x installed (handy for casemgr `diff.py`); they could be
   dropped later.
4. **Update casemgr and `general_instructions.txt`** for the new layout.
   **Done 2026-11-22:** `general_instructions.txt`, the config READMEs and
   `cesm1.2.1/README` (`98b666f`); casemgr `c378430` runs
   `install_sourcemods.sh` when the config has `COMPONENTS`, otherwise the old
   `cp -r`, so `main` is unaffected.
5. **One shared `exoplanet_mod.F90`** (added 2026-11-23, author). The three
   copies differ only in values:

   | Parameter | aqua | land | mixed |
   |---|---|---|---|
   | `exo_o2bar` | 0.0 | 0.0 | 0.2095 |
   | `exo_convect_plim` | 5 Pa | 5 Pa | 4000 Pa |
   | `exo_lnd_watmin` | 1e-10 | 1e-15 | 1e-10 |
   | `exo_lnd_emis_soil` / `_snow` | 0.96 / 0.97 | 1.0 / 1.0 | 0.96 / 0.97 |
   | `do_exo_lnd_q2m_gridbox` | .false. | .true. | .false. |

   The land values are read only by CLM, so aqua never sees them. Move one
   file to `SourceMods/src.share/`, with the aqua values as defaults. Whether
   mixed should simply take land's CLM values is a science choice for the
   author; it is not part of this step, since it changes mixed's answer.

   **Done 2026-12-02.** Each config's differences live in ExoCAM, not in the
   casemgr registry: `configs/<cfg>/exoplanet_values` holds `name = value`
   lines, each with its reason, and `install_sourcemods.sh` writes them into
   the case's copy. It checks every name first: declared exactly once, a
   constant and not a derived expression, set once. aqua's file is empty, land
   sets the four CLM values, and mixed sets `exo_o2bar` and `exo_convect_plim`.
   The file records `exo_convect_plim = 4000 Pa` as **required by mixed's
   ozone**, not as a preference. casemgr `v2` gets its newcase template by
   running the same installer (`config_exoplanet_template`), and matrix values
   still win over it. casemgr already refuses ozone with
   `exo_convect_plim < 4000 Pa` (`OZONE_CONVECT_PLIM_FLOOR`); step 6 adds the
   same check to the ExoCAM installer for manual setups.
   **BFB, shown without a run:** for every config the installed SourceMods
   tree is identical to the old one, file for file, and each
   `exoplanet_mod.F90` is byte-identical to the old per-config copy. casemgr
   `v2` generates byte-identical build scripts from the old and the new tree
   for aqua, land, mixed, and mixed with a matrix `exo_convect_plim`. The
   compiled source is therefore unchanged, and so are the answers.
6. **Shared namelists** (added 2026-11-23, author; the 2024 precursor's other
   half). Today each config ships its own `user_nl_*` files. They differ for
   real reasons and from drift:
   - **real, per surface:** `ncdata`, `bnd_topo`, `finidat`, the sea-ice
     grid/IC files, and the ozone files (mixed has Earth ozone) in `user_nl_cam`;
     `orb_iyear` in `user_nl_cpl` (mixed 2000, the others -1);
   - **drift, to classify one by one as in step 2:** `eddy_scheme`'s position,
     `cldfrc_rhminl = 0.88` in mixed only, small `fincl1` differences, and
     commented-out spectral-output blocks for the old n68/n28 band counts (update
     to n84 or drop);
   - **a defect:** land's `user_nl_cam` has `prescribed_ozone_datapath =
     /discover/...'` with no opening quote. casemgr overwrites the line, so its
     cases are unaffected, but a manual land setup cannot parse it.

   Target: `cesm1.2.1/namelist_files/` holds the common files; each config
   keeps a short overlay of its surface inputs only. The installer combines
   them and refuses a key set in both layers, as `install_sourcemods.sh` does for
   files (CESM 1.2.1's build-namelist may reject a duplicate key anyway). casemgr
   uses the installer in place of its `cp namelist_files/*`.
   **BFB:** each config's generated `atm_in`, `drv_in`, `docn_in`, `ice_in`,
   `lnd_in` must match its reg0 case's (ignoring comments, order and the
   case-name strings), and the reg0 restarts must match bit for bit.

   **Done 2026-12-02.** Author's calls:
   - `cldfrc_rhminl = 0.88` stays in mixed (an ad hoc tuning of about 1 K)
     until new Earth baselines are made;
   - `SOLS`, `SOLL`, `SOLSD`, `SOLLD` join every `fincl1` (ExoRT 2.0 registers
     them for every config);
   - the n68/n28 spectral blocks become one commented 84-band block (the eight
     `F*_toa_int01..84` families, as the n68 block had).

   **`orb_iyear`** stays in each overlay, so the shared `user_nl_cpl` sets
   only `orb_mode`. Aqua and land use −1: the orbit comes from
   `exo_eccen`/`exo_obliq`/`exo_mvelp`. Mixed uses 2000, Earth's orbit for that
   year (Berger), which **ignores** those three parameters, as its overlay
   comment says. casemgr `v2` warns when a matrix sets one of them on a case
   whose `user_nl_cpl` has `orb_iyear >= 0` (author, 2026-12-02: a warning,
   keeping CESM's native Earth-orbit calculator).

   Layout:
   - `cesm1.2.1/namelist_files/` holds `user_nl_cam`, `_cpl`, `_cice`,
     `_docn`, `_clm` and `_rtm`;
   - each config's `namelist_files/` keeps its surface inputs (`ncdata`,
     `bnd_topo`, CICE grid, docn domain, the streams file, `finidat`,
     `fsurdat`), the ozone block, `orb_iyear` and, for mixed,
     `cldfrc_rhminl`;
   - land's ozone quote is fixed.

   `install_namelists.sh` writes each `user_nl_*` as the shared file followed
   by the config's lines (a shared file only for a component in
   `COMPONENTS`). It refuses a variable set twice (case-insensitive, across
   or within the layers), a config file for an unused component, an unknown
   `user_nl_*`, and ozone with `exo_convect_plim < 4000 Pa` in the case's
   installed `exoplanet_mod.F90`. casemgr `v2` runs it after
   `install_sourcemods.sh`, and falls back to `cp` for a 1.x tree.
   `diff.py` compares a case's namelists against the installer's output.

   **Verified locally:**
   - every variable in every installed `user_nl_*` is identical to the old
     per-config file, apart from the four new `fincl1` fields (aqua, mixed)
     and land's ozone-path quote;
   - the streams files are byte-identical;
   - casemgr's STEP 2–3, run for real against the old and the new tree (aqua,
     land, mixed, and mixed with a matrix `exo_convect_plim`), leave
     identical SourceMods and identical namelist settings, apart from the
     `fincl1` fields; casemgr overwrites land's ozone path anyway.

   **Discover check, 2026-12-02 (exocam-operations `dev/exocam2` row 5):**
   six sandbox cases were made with `build.py make --no-build`, three from
   `refactor` at `8a9408d` (before steps 5–6) and three at `7ca30a2`, then
   `preview_namelists` ran in each. After normalizing root paths and case
   names, every `CaseDocs` file is identical except `atm_in`'s `fincl1` (+4
   SOL fields in aqua and mixed) and the log-file timestamps. `drv_in`,
   `ice_in`, `docn_in`, `lnd_in`, `rof_in` and the streams file are
   identical, and so are the cases' SourceMods. Only history output changes,
   so no restart run was made.

   With steps 5 and 6 done, a config is its `COMPONENTS` line, its `exoplanet_values`, its namelist
   overlay and its README.

**Phase 1 status (2026-11-22):** steps 1–4 committed on `refactor`
(`98b666f` shared tree, `b71d48e` whitespace merges, `88be16f` docn/`t_int`,
`bcfc3ce` CLM parameters). Every FV config's own SourceMods is now just
`exoplanet_mod.F90`, and the three differ only in values.

**BFB result (2026-11-22, casemgr `exp_matrices/sbx_reg0r_phase1.yaml`,
built from a Discover clone of `refactor` at `d08510d`):** aqua and mixed
restarts (`cam.r`, `cam.rs`, `cice.r`, `docn.r`, `cpl.r`, and `clm2.r` for
mixed) are **identical in every data variable** to `reg0`; only the case-name
attributes differ. Land cannot be checked: `reg0_land_fv` crashes on stock
`v1.1.0` (below), and the refactor build crashes identically, with the same
`nstep, te` values to all digits for steps 0–3, the same 97 fill messages,
and the same line.

**Open: `cam_land_fv` crashes on stock v1.1.0.** SIGSEGV on 2 of 126 ranks at
the first radiation step (nstep 3), ExoRT `aerad_driver` at the call to
`rad_precalc` (`exo_radiation_mod.F90:652`), bad address
`0xfffffffc06e05698`, a hugely negative offset, as from a NaN converted to an
array index. Logs in `exocam-baselines/reg0/reg0_land_fv_FAILED/`. Needs a
debug build (`DEBUG=TRUE`) of the land case before land has a baseline.
**Land baseline (2026-11-23):** `reg0_land_hyb`, a 5-day hybrid from the spun-up
`ben1_L51_p6.1` restart (year 156) with Ben1's planet and the shipped land SourceMods;
archived in `exocam-baselines/reg0/reg0_land_hyb/`. The refactor build
(`sbx_reg0r_land_hyb`, `400aa22`: Phase 1 + 2a) is **identical in every data variable**
(`cam.r`, `cam.rs`, `clm2.r`, `cpl.r`). Phases 1 and 2a are now BFB for all three FV configs.
casemgr `9bbdbee` drops `finidat` from `user_nl_clm` for land/mixed hybrids (CLM takes the
refcase restart), as the exovolc_* hybrids have it.

**Fresh-start crash, cause found 2026-11-23:** a dry IC with Q = 1e-12 instead of exactly 0
starts and runs 5 days clean (exocam-operations `dev/dry-start`, trial 9). Fix not chosen.

**Shelved 2026-11-22 by the author.** Findings so far: the shipped
`landplanet_dry.clm2.r.nc` is byte-identical to the TRAPPIST-1e Ben1 restart
`ben1_L51_p6.1.clm2.r.0003-01-01` (commit `29b77bf`); a start from the L51 dry
IC with soil colour 5 crashes the same way at nstep 6. A `DEBUG=TRUE` trial
(`sbx_landdbg_debug`, job 59376732) was submitted and left unread.

Since step 5 (2026-12-02, `b68d005`), `exoplanet_mod.F90` is one shared file,
`cesm1.2.1/SourceMods/src.share/exoplanet_mod.F90`. Each FV config's
differences are in `configs/<config>/exoplanet_values`, which
`install_sourcemods.sh` writes in. Phase 2 (a runtime `user_nl_exo`) is
deferred past 2.0.

## Phase 2 — the planet definition: deferred out of 2.0

**Decision (author, 2026-11-23): `exoplanet_mod.F90` stays as it is, compile-time
`parameter`s, one file per FV config, for ExoCAM 2.0.** Revisit after 2.0.
Since Phase 1 step 5 (2026-12-02) the FV configs share one file, with each
config's differences in its `exoplanet_values`; the decision itself (compile-time
`parameter`s) is unchanged.

**Why.** Two designs were tried or drafted on 2026-11-22 and rejected:
- *2a, `user_nl_exo` generating Fortran* (implemented in `960a18a`, bitwise-verified,
  reverted). A "namelist" that is really compile-time input is unlike every other
  `user_nl_*` file, needs a regenerate step that is easy to forget, and has to be
  kept in lock-step with casemgr's own rendering.
- *2b, a two-tier split* (run options at runtime, planet constants compiled). One
  file holding two kinds of setting with different rules is bad organisation, and it
  optimises the wrong thing.

casemgr is changed in tandem with whatever replaces `exoplanet_mod.F90`, so the
design is settled first and casemgr rebuilt once.

**Target design for the revisit: a true runtime `user_nl_exo`.** One independent
namelist that behaves like the others: read at model start, no rebuild to change a
value, every setting runtime (planet constants included). That means turning
`exoplanet_mod`'s parameters, and everything computed from them at compile time,
into module variables set once at initialisation.

**Audit (2026-11-23): what would have to change.** Every compile-time context
(`parameter` declaration or declaration initialiser, which Fortran requires to be
constant) that reaches a settable `exoplanet_mod` value, followed across modules
through `use`, in the 599 Fortran files a `cam_mixed_fv` case compiles (atm, lnd,
ice, docn, driver, csm_share; source lists from `reg0_mixed_fv`'s build; the aqua
and land configs compile subsets):

| Where | File | Compile-time uses |
|---|---|---|
| ExoCAM SourceMods (already owned) | `exoplanet_mod.F90` | `exo_n2bar`, `exo_pstd`, the vmr/mmr/`exo_mwdair`/`exo_cpdair` block (21) |
| | `shr_const_mod.F90` | `SCON MWDAIR CPDAIR PSTD SDAY REARTH G` + derived `OMEGA DLAPSE RDAIR ZVIR RHODAIR CPVIR` (13) |
| | `physconst.F90` | `scon cpair pstd` parameters (3); `gravit sday mwdry rearth rga ra omega rair epsilo zvir cpvir rhodair cappa cpd_on_cpv` initialisers (14) |
| | `hycoef.F90` | `ps0 psr` = `SHR_CONST_PSTD` (2) |
| | `seq_flux_mct.F90` | `albdif albdir` = `exo_albdif/dir`, twice (4) |
| | `shr_orb_mod.F90` | `dayspy ve` = `exo_porb exo_ve` (2) |
| | `ice_constants.F90` | `cp_air gravit omega radius zvir` (5) |
| | `clm_varcon.F90` | `grav rair roverg zvir cpair re` initialisers (6) |
| **Stock CESM, new SourceMods copies** | `csm_share/shr/shr_flux_mod.F90` | `g cpdair cpvir zvir` (4) |
| | `atm/.../chemistry/mozart/mo_neu_wetdep.F90` | `rearth gravit` (2) |
| | `atm/.../physics/cam/clubb_intr.F90` | `grav` (1) |
| | `atm/.../physics/cam/co2_cycle.F90` | `c_cp = (/cpair,…/)` (1) |
| | `ice/cice/src/source/ice_atmo.F90` | `cpvir` (1) |
| | `ice/cice/src/source/ice_mechred.F90` | `cp` (uses `gravit`) (1) |
| ExoRT n68equiv | — | none: ExoRT reads `exoplanet_mod` values at run time only |

So the compile-time surface is small: 8 files ExoCAM already overrides, plus 6 stock
files to copy into the shared tree (several are compiled but not used by these
configs, e.g. `clubb_intr`, `mo_neu_wetdep`, and still have to build). CAM itself
already holds `gravit`, `rearth`, `omega`, `rair`, `cappa` … as initialised
variables, not parameters.

**Not covered by the audit, to settle in the design:**
- **Initialisation order.** Components copy constants into their own saved
  variables during their init (FV dycore, CLM, CICE, the orbit). `user_nl_exo` has
  to be read and every derived value set before any component initialises: in the
  driver's init (`ccsm_comp_mod.F90`, already overridden), on the root task and
  broadcast. One executable (`cesm.exe`), so module variables are shared.
- **Write protection.** Declare the runtime values `protected` (Fortran 2003) so
  only the reader can set them.
- **Other constant contexts** the scan did not parse: `data` statements, `case`
  selectors, CPP macros. A compile of the converted tree is the real test.
- **BFB.** Values identical → results should be, but a compile-time constant
  folded by the compiler and the same value computed at run time can differ in the
  last bit (e.g. `x/g` versus `x*(1/g)`). Verify against `reg0` on all three
  configs.
- **The rundir copy and the log**, as drafted before: how `user_nl_exo` reaches
  the run directory (casemgr or the case scripts), print every resolved value in
  `atm.log`, and the checks the model has never made (`exo_pstd` vs the `ncdata`
  surface pressure; the solar file grid vs the ExoRT bundle; `exo_sday` vs the
  synchronous-rotation formula).
- **Template defects** found on the way, to fix in that work: the shipped
  `exo_n2bar` expression omits H₂, NH₃ and CO, and `exo_pstd` omits NH₃ and CO
  (wrong whenever either is non-zero).

## Phase 3 — ExoRT 2.0 hook-up (changes the answer on purpose)

1. **ExoCAM side.** `do_exo_clouds`/`do_exo_haze` go into `exoplanet_mod.F90`
   as compile-time parameters, and the ExoRT data root stays in ExoRT's compiled
   `sys_rootdir.F90`, as in `sbx_exort_v2_n1` (both move to the runtime
   `user_nl_exo` when Phase 2 is revisited). The `exo_solar_file` defaults move to
   the n84 grid (`data/stellar/*_n84.nc`).
   **Done 2026-11-23:** the gates (`do_exo_clouds = .true.`,
   `do_exo_haze = do_carma_exort`) and the n84 default
   `data/stellar/G2V_SUN_n84.nc` in all three FV configs. Checked locally with
   ExoRT's CAM compile gate built against ExoCAM's *real* `exoplanet_mod.F90` (each
   config) and shared `shr_const_mod.F90` instead of its stubs: the mainline
   (no-macro) bundle compiles for aqua, land and mixed, and the pre-change file fails
   on exactly the two missing gates. BFB for n68equiv cases (the flags are unused
   there; casemgr sets `exo_solar_file` per case).

   **Data root, decided 2026-11-23 (author):** ExoRT owns it, in its
   `src.cam.exort/sys_rootdir.F90`, as the 1.x instructions already say. ExoCAM
   does not carry it (an `exo_exort_root` in `exoplanet_mod.F90` was proposed and
   declined: ExoRT must stay a model that runs on its own). `exo_solar_file` stays a
   full path in `exoplanet_mod.F90`. casemgr will therefore need the ExoRT checkout's
   `sys_rootdir.F90` to name that checkout, not a per-case edit. Note: ExoRT
   `REFACTOR_PLAN.md` §3.11 still says CAM should take the root from `user_nl_exo`;
   that line conflicts with this decision.
   **Docs, 2026-11-23:** `general_instructions.txt` STEPs 4–5 and the three FV
   config READMEs now name `src.cam.exort`, the `sys_rootdir.F90` edit, the n84
   stellar file and `NTHRDS_ATM = 1`, so the manual path matches the configs.
2. **casemgr.**
   - an `exort` package with the n84 stem;
   - solar files from `data/stellar/`;
   - an ExoRT `refactor` checkout alongside `main`'s.

   **Done 2026-11-23 on casemgr branch `v2`** (`139e1f1`; `main` stays the
   production 1.x tool until 2.0, author's call). Registry `package_roots.exort`
   names `models/ExoCAM-refactor` and `models/ExoRT-refactor` (fresh Discover
   clones of `refactor`, made the same day); an `exort` case resolves to them and
   counts as production, a 1.x case resolves as before (its newcase script is
   byte-identical to `main`'s). An `exort` newcase gets the n84 sun from
   `data/stellar/`, `NTHRDS_ATM = 1`, and a guard that refuses an ExoRT checkout
   whose `sys_rootdir.F90` names any data root but itself; `generate` also refuses
   a 1.x `exoplanet_mod.F90` (no `do_exo_clouds`/`do_exo_haze`). `a7dfd5f`
   reverts casemgr's dead Phase 2a path (`deb5be0`). The `n84equiv` and `exort`
   n84 grids are identical, so `_n84` star products serve both.
   The Discover clone's `sys_rootdir.F90` names itself (hand edit, uncommitted,
   2026-11-23). **Discover, 2026-12-02:** a sandbox checkout of casemgr `v2`,
   `/discover/nobackup/etwolf/sandbox/exocam2/casemgr-v2` (at `8ccdbee`), ran
   the Phase 1 step 6 `preview_namelists` check. The production casemgr
   checkout on Discover stays on `main`.
3. **Validation (ExoRT `REFACTOR_PLAN.md` §1.1):**
   - ~~the clear-sky n68 vs exort comparison~~: dropped 2026-11-23, the RT was
     validated on ExoRT `refactor` (its `CHANGES.md`, `REGRESSION_STATUS.md`);
   - the optional physics (`-DEXORT_CO2CLD`, `-DEXORT_CARMA`,
     `-DEXORT_SRF_EMISS`) in a real case. `-DEXORT_CO2CLD` waits for the CO₂
     condensation work (Phase 3b), and `-DEXORT_CARMA` for the cleaner CARMA;
     both are now in 2.0 (2026-12-02);
   - the OpenMP checks.
   - Optional: a 3-D climate comparison of one published configuration for
     the release notes.
4. **Re-record the masters on ExoRT 2.0.** The answer changes by design, so
   these become the 2.x baselines.
5. **The ExoRT build switches stay as they are for 2.0.** They are replaced
   by runtime flags during the 2.x physics work (below), not before.

## Phase 3b — CO₂ condensation (in 2.0, design agreed 2026-12-02)

CO₂ condensation is part of 2.0's science case (Decisions) and exists **only in
v2**. It was developed on branch `co2-condense`, cut from `refactor` and merged
back into it (2026-12-06, then each fix). The branch was retired on 2026-12-07,
once it matched `refactor`: work continues on `refactor` (ExoRT likewise). At the
release, `refactor` (with CO₂ condensation in it) goes to `main`.

**Merged into `refactor` 2026-12-06** (ExoCAM and ExoRT together: ExoRT's
radiation calls ExoCAM's `get_curr_orbit_day`). At the merge:
- passed: flag off bit-for-bit with `refactor` in aqua, land and mixed; CO₂
  conserved to about 1e-13 relative over five Mars years on land and one on
  sea ice (seasonal frost on ice at 1 bar; at 2 bar the slab ocean under the
  ice keeps the surface above the frost point);
- also passed after the merge, on `refactor` (2026-12-06): the mixed config
  with the flag on (modern Earth, nothing condenses: budget flat, every hook
  live), and the open-ocean return, forced by halving the ice under a
  northern frost season (snow on open water returned to the gas, total flat
  to 1e-15 relative);
- frost albedo and emissivity on sea ice, merged 2026-12-07 (below);
- the one-off CO₂ gain of about 4e-9 relative in the first steps of a
  moist warm start, fixed and merged 2026-12-07 (below);
- CO₂ ice cloud nuclei: `ncloud_co2` in `exo_condense_mod.F90` raised from
  1e4 to 1e5 per kg of air, the baseline of Forget et al. (2013), merged
  2026-12-08 from trial branch `co2-ccn` (`dev/co2-condense`). Particles are
  about half the radius, fall more slowly and are optically thicker per gram.
  On 2-bar Mars this gives a warmer climate than Forget's at the same nuclei
  (a known difference);
- CO₂ ice cloud nuclei default lowered back to 1e4 per kg of air, now the
  `exoplanet_mod.F90` parameter `exo_co2_ncloud` (owner, 2026-12-15): a
  conservative baseline for exoplanets, whose clouds about repay the warming
  lost by condensing (early Mars 0.5–4 bar within ~1 K of no condensation
  after 20 Mars years; 2 bar 228.0 K, ~5 K above Forget's 1e4 run). 1e5
  reproduces Forget's baseline set-up and remains a parameter choice;
- known limits: on sea ice the frost has no heat capacity and no insulation
  (land has both);
- casemgr `v2` builds a condensing `src.cam.exort` case with
  `-cppdefs -DEXORT_CO2CLD` unless the matrix says `co2_cloud_rt: false`
  (CAM's configure takes one CPP macro this way, so a second one cannot be
  added alongside);
- open, not CO₂: present-day Mars (about 7 mbar) fails at step 1 with
  condensation off, in the dycore at a pole column (as `dev/dry-start`).

**Starting point.** The 1.x experimental config
`configs/experimental/co2condense` on branch `co2_claude_diag` (based on `main`
at `5b64faa`, 2026-05-01). It is a land-planet (Mars) build of 74 SourceMods
files: 16 identical to 1.x `cam_land_fv`, 27 new, 30 changed (18 with CO₂ edits,
12 with Mars or stale-fork edits only). Its `DEVELOPER_NOTES.md` and
`Opus4.7_Bug_Report.md` record fixes A1–A4 and B1–B4 for the atmospheric mass
budget and the Olympus Mons runaway. None of them has been run: whether
`CO2_COL_TOT` stays flat is still unknown. The branch is the reference for what
the code did, not a base to fix; 1.x gets no CO₂ condensation. Mars cases were
set up by hand, with no casemgr support.

**Two mass leaks found by reading (2026-12-02), not in the July list:**
1. **CLM creates CO₂.** In `exo_clm_condense.F90`'s condensation branches
   (ground below the frost point), the energy balance can give a negative
   mass change. Frost goes negative, line 342 resets it to zero, but
   `co2_mass_change` is not corrected, so the atmosphere gains gas from frost
   that never existed. The sublimation branch caps this correctly (line 309);
   the condensation branches do not.
2. **Tracers are not rescaled when the air mass changes.**
   `exo_condense_mod.F90` scales `pdel` by `(1 − cond_accum)`, and
   `dp_coupling` removes surface frost mass from the bottom layers, without
   dividing the other mixing ratios by the mass factor (as `physics_dme_adjust`
   and `dryairm` do). Airborne ice, and any water, loses `q × Δp/p` each step:
   second order, always the same sign.

Reading `CO2_COL_TOT`: its surface term is the land model's previous step, so
snowfall in transit is missing. That gives step-to-step wiggle, not drift.

**Design: CO₂ frost is handled the way CESM handles water snow.** The atmosphere
sends snowfall through the coupler; the coupler divides it among the surfaces by
area fraction; each surface keeps its own pack and returns sublimation; the
coupler's budget diagnostics check conservation. One shared routine does the
frost physics for every surface, so CLM, docn, cice and any later surface
don't each re-implement it.

| Piece | Lives in | Why |
|---|---|---|
| Frost physics: frost-point curve; the frost update from an energy residual, existing frost and incoming snowfall; mass to the atmosphere; latent heat; whether the surface is held at the frost point | `src.share/shr_condense_mod.F90` (grown from the fork's frost-point-only module) | Compiled into every component. Conservation is enforced here, once: frost never goes negative, and mass, latent heat and the frost change always agree. Leak 1 cannot recur in any surface. Physics only, no state. |
| Frost reservoir and its restart | each surface model | Frost is surface state. Only the surface knows its energy terms (soil heat flux, slab heat content, ice temperature). |
| CO₂ snowfall in, mass change out | coupler fields, as **rates** (kg/m²/s) | The coupler then divides and merges them conservatively by fraction. Today's `co2srf_snow` is in kg/m² and is right only while the coupling step equals the atmosphere step; ocean and ice usually couple less often. |
| Applying the merged mass change to the atmosphere | CAM `dp_coupling` (with the leak 2 rescaling) | Unlike water, CO₂ frost changes the bulk atmosphere's mass, not a tracer. |
| Checking conservation | a CO₂ row in the coupler's budget table (`seq_diag_mct.F90`) | It sees every component, so gas, airborne ice, each surface's frost and the in-transit fields are checked together. |

A reservoir held by the atmosphere was rejected: in mixed cases one atmosphere
column covers land, ocean and ice, so CAM would have to track frost per surface
type and redo each surface's energy balance.

**Where the existing modules go:**
- `src.cam/exo_condense_mod.F90` stays in the shared `src.cam`, nearly whole. It
  holds atmospheric physics only: the `CLDICE_CO2` tracer, condensation in the
  air (Forget 1998 and LMDG), particle size, fall speed and sedimentation, the
  `pdel` update, and the `CO2_COL_*` diagnostics. It changes in four ways: the
  leak 2 rescaling; snowfall sent as a rate; `CO2_COL_SRF` taken from the merged
  frost returned by the coupler; and gating by `do_exo_condense_co2`, so it is
  dormant in other configs.
- `src.clm/exo_clm_condense.F90` is split. The frost update (lines 258–344:
  add snowfall, condense or sublimate against the frost point, energy to mass,
  the cap, latent heat, the frost-point clamp) moves to `shr_condense_mod`. A
  thin CLM adapter stays, under the same name: it gathers CLM's terms (`sabg`,
  `eflx_sh_tot`, `forc_lwrad`, top-layer conductivity and thickness via
  `SoilThermProp`), calls the shared routine, writes back `t_grnd`,
  `t_soisno`/`t_lake`, `co2dp` and `eflx_lh_co2`, and weights PFTs into the
  column (fixing C2). docn and cice later get adapters of the same shape.
- The fork's Mars land-surface changes (albedo, soil properties, cold start)
  are not frost and stay in CLM.

**Steps (land first; other surfaces after land conserves mass):**
1. Port the fork's land path onto the shared tree, behind
   `do_exo_condense_co2`, with the frost logic going straight into
   `shr_condense_mod` (land is its first caller). Sort the 12 changed files
   with no CO₂ edits into Mars-specific or stale-fork drift first. Fix both
   leaks in the port.
2. Coupler fields as rates; the CO₂ row in the coupler budget table.
3. With the flag off: BFB against the Phase 1 baselines (aqua, land, mixed).
4. A short Mars case, set up by hand in the Discover sandbox: read the budget
   table. Then the Olympus Mons check (fork open item 2) and C3 (the
   unconditional `t_grnd = tcond` clamp).
5. Then docn and cice adapters, for aqua and mixed. **Written 2026-12-05**
   (owner's choices; compile-checked, not yet built; see below).
**Frost surface properties, written 2026-12-03 (group (a); compile-checked,
not yet run).** In `exo_clm_condense`: cover fraction f = d/(d + 10·`zlnd`)
(d the frost depth; CLM 4.0's old snow-cover form, half cover at 10 cm,
`zlnd` CLM's bare-soil roughness, not the Mars dataset's); over f the ground
takes the frost albedo (`exo_co2_alvis/alnir`; layer absorption factors
rescaled by the absorbed-fraction ratio so CLM's solar check holds) and
emissivity (`exo_co2_emis`); the frost's heat capacity joins the top layer
(in `SoilThermProp` and in the adapter's enthalpy buffer alike); deeper than
`exo_co2ice_thick` the top layer conducts like CO₂ ice (k = TI²/(ρc)). Hooks:
`SurfaceAlbedoMod`, `Biogeophysics1Mod`, and a stock copy of
`SoilTemperatureMod` (two calls in `SoilThermProp`). History `FCO2`. Not
ported, by the scope decision: soil thermal inertia from the dataset, the
north/south cap albedos, the dataset roughness.

6. CO₂ ice cloud radiative effect (owner, 2026-12-03): part of basic
   validation, details for a later session. All tests so far ran ExoRT
   without `-DEXORT_CO2CLD` (clouds radiatively inert). Pair a condensing
   case with and without it and check the clouds do approximately the right
   thing (sign and size of the SW and LW forcing) against Forget et al.
   (2013), whose method ours nearly duplicates. Kitzmann (2016/2017) is a
   caveat, not a target: its result depends on multi-stream, multiple-
   scattering RT, which ExoRT and the Forget model (two-stream) are not.
   casemgr `v2` passes `-cppdefs -DEXORT_CO2CLD` for such a case (done; on
   by default with `do_exo_condense_co2`, off with `co2_cloud_rt: false`).

**Sea ice and open ocean (step 5), written 2026-12-05 (owner's choices).**
CO₂ frost never lies on open water (owner: too warm), but it can on sea ice
over a cold planet.
- **Open ocean: the ocean pays.** CO₂ snow that reaches open water sublimates
  at once. The coupler computes this with the other atmosphere–ocean fluxes
  (`seq_flux_atmocn_mct`): `Faox_co2dep = −Faxa_co2snow` returns the gas,
  merged into `Faxx_co2dep` by the open-ocean fraction, and
  `Faox_co2lh = −L·snow` goes to the ocean as `Foxx_co2lh`, one separate term
  in docn's slab-ocean budget. The warm air over open water already
  sublimates most falling CO₂ ice, so this mostly catches ice edges.
  `aoflux_grid = exch` is refused with the flag on.
- **Sea ice: one reservoir per cell.** `src.cice/exo_cice_condense.F90` (an
  adapter around `shr_condense_co2_frost`, like CLM's) holds the frost in kg
  per m² of cell, the same per unit ice area on every thickness category.
  - Ice-area changes (growth, melt, the ITD) need no bookkeeping: the frost
    spreads over new ice and gathers onto what remains.
  - Exports `Faii_co2dep` and `Si_co2frost` are per unit ice area (divided by
    `ailohi`), so the coupler's ice-fraction merge returns the cell's own
    values.
  - The update runs once per ice step, after `step_therm2` and before
    `coupling_prep`, on the ice area the coupler will see. CICE takes one step
    per coupling interval.
  - Each category's top layer (snow deeper than `hs_min`, else the top ice
    layer) is the enthalpy buffer, as on land:
    - its heat capacity, with the brine term, sets the residual;
    - the layer's enthalpy gains L·dmass exactly;
    - its new temperature becomes the category's `Tsfc`.
  - Stock copy `ice_restart.F90` carries `co2frost`; a restart without it
    starts bare. Hooks are in `ice_comp_mct` (import, step, export).
  - Needs `heat_capacity` and netCDF restarts (refused otherwise).
  - Limit: frost on a cell whose ice vanishes entirely in one step cannot be
    exported (ice fraction 0). It is held until ice returns and logged; it
    needs ice below the CO₂ frost point to melt away in one step.
  - The frost's heat capacity and its albedo and emissivity are not applied on
    ice yet: mass first, as on land.
- **Checks.** A stub-driven run of the CICE update closes mass and energy to
  1.8e-16 and 4.2e-16 relative through deposition, snowfall and a forced warm
  spell. After a warm spell the shared reservoir keeps moving frost onto the
  warm categories, so the last of it decays geometrically (to 1e-45 kg/m²)
  rather than ending at exactly zero.
- **Test case** (owner): a Mars-orbit aquaplanet at 2 bar (`cam_aqua_fv` with
  the Mars land case's planet values, a shallow slab, from an aqua IC rescaled
  to 2 bar). Then flag-off BFB again for aqua, land and mixed, and the land
  Mars case unchanged with the flag on.
- **Coupling cadence:** a surface that exchanges CO₂ (land, ice) must couple
  as often as the atmosphere, since CAM applies each import once per its own
  interval. The open-ocean return is computed by the coupler at every
  atmosphere coupling, whatever the ocean's cadence.

**Frost surface properties on sea ice, written 2026-12-06 (owner's choices;
tested and merged into `refactor` 2026-12-07, below).** As on land, over the frost-covered
fraction c the ice takes the frost albedo (`exo_co2_alvis/alnir`) and
emissivity (`exo_co2_emis`). c = d/(d + 10·z0) is now one shared function,
`shr_condense_frost_cover` (land calls it with `zlnd`, bit for bit; sea ice
with CICE's `iceruf`, half cover at 5 mm, which is CICE's own `snowpatch`).
The frost is one value per cell, so c is the same on every category.
- Albedo: stock copies of `ice_shortwave.F90` (`compute_albedos`,
  `absorbed_solar`, `init_shortwave`) and `ice_step_mod.F90`
  (`step_radiation_iblk`) take c as an optional argument. The frost lies over
  the ice-and-snow result: albedo and absorbed SW blend linearly in c (so
  CICE's absorbed SW matches the exported albedos), and no SW penetrates
  under frost, as under snow.
- Emissivity: a stock copy of `CICE_RunMod.F90` (`cpl_share`,
  `step_therm1_iblk`) passes a blended emissivity down `thermo_vertical` →
  `temperature_changes` → `surface_fluxes`. `merge_fluxes` already adds the
  reflected (1 − ε)·LW↓ with CICE's own ε (1.0 in ExoCAM), so
  `surface_fluxes` adds the rest, (ε − e)·LW↓, to the upward flux: upward
  e·σT⁴ + (1 − e)·LW↓, net e·(LW↓ − σT⁴), as CLM does. ExoRT (without
  `-DEXORT_SRF_EMISS`) takes that upward flux as given, so energy closes.
- Not on ice: the frost's heat capacity (the adapter holds frost at the frost
  point, and CICE's solver has no frost layer to carry it), and insulation
  (owner, 2026-12-06: deferred; thick frost on thin ice only).
- With no frost every changed expression is the stock one, so flag-off and
  frost-free runs stay bit for bit.
- Tested 2026-12-07 (`dev/co2-condense`): mixed with the flag on, aqua with
  it off, and Mars land with frost are each bit for bit with the runs before
  the change. The 1-bar Mars-orbit ice aquaplanet (one Mars year) conserves
  CO₂ as before (8e-14 relative), and frosted ice sits at the frost point.
  Its southern frost peak is 8% higher than without the properties, against
  an expected decrease. Early in the season the frost sublimes 10% faster
  (the emissivity's direct effect), but snowfall later outweighs it. With
  one run each, and their weather diverging once frost forms, the 8% is not
  yet separated from noise.

**CO₂ ice after deep convective transport, fixed 2026-12-07.** A moist warm
start gained about 2.3e-4 kg/m² of CO₂ (4e-9 relative), almost all at step 1.
Probes of each column's CO₂ through one step put all of it in ZM deep
convection (`dev/co2-condense`). `CLDICE_CO2` is transported by `convtran`
(`is_convtran1`). Its flux form conserves each column, but its limiters assume
a Courant number below 1. The warm-start mass fluxes exceed that, so a
mid-level layer is left negative, and qneg3 resets it to zero after
`physics_update`, which creates CO₂ (114 clipped points, nearly all at step 1).
- `exo_condense_fill_convtran` (`exo_condense_mod`), called after `convtran1`
  in `zm_conv_tend`, works on the transport tendency. A layer that would go
  negative ends at zero, and the same mass is taken from the column's other
  CO₂ ice in proportion. A column that stays non-negative is untouched, and
  so is every run with the flag off.
- Tested 2026-12-07: the moist Mars-orbit aquaplanet (30 days) now has no
  step-1 jump and no CO₂ ice clips, and its total stays within 2.6e-15
  relative of step 0 (before: +4.3e-9). The dry Mars land case has no deep
  convection, and every budget line is unchanged.

**Step 1 sort (2026-12-02).** The 12 changed files with no CO₂ edits, against
1.x `cam_land_fv` at `5b64faa`:

| File | Verdict |
|---|---|
| `cd_core`, `dyn_comp` | comment-only (commented `D1E5` lines): drop |
| `dryairm` | `use` name case only: drop |
| `convect_shallow`, `zm_conv_intr` | stale: hard-coded 5 Pa, before `exo_convect_plim` existed: drop |
| `physconst` | stale: lacks O₂/C₂H₆; its CO₂ hits are only log lines: drop |
| `CanopyFluxesMod`, `UrbanMod` | stale `0.61` where 1.x has `zvir` (drop), plus Mars: the extra `temp11m` argument for the fork's `FrictionVelocityMod`, which feeds a 1-m reference temperature `t_ref1m` in `BareGroundFluxesMod` (a Mars lander-height diagnostic) |
| `stepon` | CO₂ plumbing: passes `cam_in` to `p_d_coupling` (port); the rest is a debug print |
| `time_manager`, `clm_time_manager`, `zenith`, `seq_flux_mct` | orbit: a `frac_year` from `exo_porb` driving `shr_orb_decl` (general, not Mars: see the correction below) |

The orbit files go with the fork's `shr_orb_mod`, which replaces CESM's
series solution with an exact Kepler solve for the solar longitude
(`shr_orb_findLs`), driven by Mars constants hard-coded in `shr_const_mod`
(`SHR_CONST_SECDAYD = 88800`, `TPERI`, `LONVE`, `CDVE`), and lowers
`SHR_ORB_ECCEN_MAX` back to 0.1. The exact Kepler solve is orbit work (Open
decisions: simplify the orbital settings), not CO₂ condensation. For Mars
(e = 0.093) CESM's series is accurate to about 10⁻³ rad in true anomaly.

**Correction (2026-12-03): the `frac_year` path is not superseded; it fixes a
general orbit bug.** `refactor` (and 1.x) set `dayspy = exo_porb` in
`shr_orb_decl`, but pass it the day of the 365-day model calendar
(`get_curr_calday`), which resets every model year. Seasons therefore advance
at 2π/`exo_porb` per day for 365 days and then jump back. Any planet with
seasons (nonzero obliquity or eccentricity) and `exo_porb` ≠ 365 days is
affected after its first calendar year: for Mars (687 days) the season snaps
back at about Ls 190°. Synchronous or seasonless cases are unaffected. The
fork's fix (orbit day from elapsed time modulo `exo_porb`, in
`time_manager`, `clm_time_manager`, `zenith`, `seq_flux_mct`) is general,
not Mars tuning; it belongs with the orbital-settings work, and a full Mars
year (the seasonal pressure cycle) needs it. Runs shorter than 365 days are
unaffected.

**Orbit year-length fix (implemented 2026-12-03, `co2-condense` and ExoRT
`co2-condense`).** One shared function, `shr_orb_exo_day(yr, calday)` in
`src.share/shr_orb_mod.F90`, turns a model date into the orbit day that
`shr_orb_decl` takes: days counted from 0Z 1 January of year 1, wrapped by
`exo_porb`. It returns `calday` exactly when `exo_porb` = 365 (so Earth-year
cases are bit-for-bit), and in model year 1 (so runs shorter than 365 days
are too). The fork fixed CAM and CLM only, and did not wrap the fraction of a
day for a non-integer `exo_porb`; here every caller of `shr_orb_decl` uses it:

| Component | Where | Year passed |
|---|---|---|
| CAM radiation | ExoRT `exo_radiation_cam_intr` (zenith and `eccf`) via `get_curr_orbit_day()` in `time_manager` | current |
| CLM | `lnd_comp_mct` (`declin`, `declinp1`); `clm_initializeMod` (start-up albedos, new stock copy) via `get_curr_orbit_day()` in `clm_time_manager` | current; `nextsw_cday` past 31 December gets the next year |
| CICE | `ice_orbital` | `nyr - 1`, next year past 31 December |
| Coupler ocean albedo | `seq_flux_mct` | the coupler's current year (see below) |

Limits and side fixes:
- The coupler's `nextsw_cday` on the one albedo step that crosses 31 December
  is converted with the old year (orbit day a calendar year early, for one
  step; no effect when `exo_porb` = 365). `seq_flux_ocnalb_mct` has no current
  day to detect the wrap.
- `ccsm_comp_mod` passed `seq_flux_ocnalb_mct` an unset `year` on its
  initialization call (it is set there only for `orb_mode = variable_year`);
  it is now read from the clock first.
- The coupler keeps its existing one-day shift (`calday = nextsw_cday - 1`
  before `shr_orb_decl`), which is unrelated to the year length.
- The 365-day (no-leap) calendar is assumed, as everywhere in ExoCAM.
- ExoRT's change needs this ExoCAM (it calls `get_curr_orbit_day`), so the two
  `co2-condense` branches merge together. An older ExoCAM fails to compile
  against it rather than running wrong.
- Unit test: `cesm1.2.1/tests/shr_orb_exo_day/run.sh` (`exo_porb` = 365, 687,
  10.5, 1000: exactness, range, continuity across 1 January, one wrap per
  orbit).
- Installed counts now aqua 52, land 65, mixed 71 files (`SoilTemperatureMod`
  for the frost properties, then `clm_initializeMod` here): a clean build.

**Mars topography longitude (2026-12-03).** `initial_files/mars/atm/
mars_topo_modern_4x5.nc` (on `co2_claude_diag`) has its data 180° off in
longitude: Olympus Mons at 45°E under a 0–355° coordinate. The present-day
ICs match it only after a 36-cell roll (corr(ln PS, PHIS) −0.59 unrolled,
−0.985 rolled); CAM reads `bnd_topo` by index, so a present-day case with the
original file starts with every mountain half a planet from where its
pressures expect it. The rolled copy is `mars_topo_modern_4x5_lonfix.nc` (hub
`dev/co2-condense/data/inputs/`). `mars_topo_tpw_4x5.nc` also correlates best
rolled (−0.71 at 38 cells vs −0.38), but the paleo restarts were spun up with
it as is, so they agree with themselves.

The fork's `shr_const_mod` also carries three groups that are not in 1.x:
CO₂ ice and frost properties (`exo_densityco2fr`, `exo_co2latsub`, the CO₂
snow albedos and emissivity, `exo_cpco2ice`, ...), needed by CO₂ condensation
on any planet; Mars soil properties (`exo_soil*`, `exo_thinfac`); and Mars air
properties (`SHR_CONST_DVISC`, `SHR_CONST_CBL`, `exo_tkair`).

Port rule that follows: start from the `refactor` version of each file and
apply only the fork's CO₂ hunks, never the fork's file whole; it predates 1.x
fixes.

**Scope decided (author, 2026-12-02): only CO₂ condensation comes along.** The
port carries the condensation physics, the CO₂ ice and frost properties (as
`exoplanet_mod` parameters) and the coupling plumbing, nothing Mars-specific.
ExoCAM's aim is generality, not Mars: Mars characteristics (orbit solver, soil,
air properties, the 1-m diagnostic) should become definable later through the
ordinary configuration (`exoplanet_mod.F90`, namelists). The Mars test case is
a `cam_land_fv` case with Mars values, not a config of its own. Fork-era Mars
initial conditions and restarts are in
`/gpfsm/dnb07/projects/p54/users/etwolf/exocam-archive`: cases named `nocond`
ran without condensation, the others with it.

Inputs found (2026-12-02): the archive holds `modern_mars` (record only) and the
paleo-Mars `mars_*barCO2_dry_tpw[_nocond]` set; e.g. `mars_2barCO2_dry_tpw_nocond`
and `mars_2barCO2_dry_tpw` each have a year-31 restart set (`cam.i`, `cam.r`,
`clm2.r`, `cpl.r`). Their `case.yaml` gives the Mars values (`cam_land_fv`,
L40, `exo_ndays = 1.02778`, `exo_sday = 88642.663`, `exo_porb = 687`,
`exo_surface_gravity = 3.711`, `exo_planet_radius = 3389920`, obliquity 25°;
2 bar CO₂, `exo_scon = 441.1`). Of the fork's input files,
`initial_files/mars/atm/` on Discover keeps only
`paleo_mars_10.0bar_dry.cam.i` and `present_day_mars.cam.i.L30`. The full
set is **in git on `co2_claude_diag`**, `cesm1.2.1/initial_files/mars/{atm,lnd}/`
(43 files, about 600 MB): the CLM surface datasets (incl.
`surfdata_4x5_mars_noglacier_sc21_r0.01_ti250.nc`), the topographies (incl.
`mars_topo_tpw_4x5.nc`), the paleo dry ICs 0.1–8 bar and CLM restarts. The
fork's namelists name `/gpfsm/dnb53` and `/discover/nobackup` copies that no
longer exist; take the files from that branch.

**Port inventory (2026-12-02).** The 27 fork-new files were diffed against
stock CESM 1.2.1. What the port touches, by component:
- **share:** `shr_condense_mod` (grows into the frost module), `shr_const_mod`
  and `exoplanet_mod` (the CO₂ ice and frost properties only).
- **cam:** `exo_condense_mod` (new), `physpkg`, `dp_coupling`, `stepon`
  (passes `cam_in`), `atm_comp_mct`, `camsrfexch`, `cam_cpl_indices`,
  `cam_diagnostics` (53 diff lines vs stock), `physics_types` (21), `inidat`
  (6), `chem_surfvals` (5), `cam_comp` (2), `pkg_cld_sediment` (2).
  `comsrf` and `restart_physics` are identical to stock: not ported.
- **clm:** `exo_clm_condense` (becomes the adapter), `clm_driver`,
  `clm_atmlnd`, `clm_cpl_indices`, `lnd_comp_mct` (70), `clmtype` (11),
  `clmtypeInitMod`, `histFldsMod` (31), `BiogeophysRestMod` (31),
  `BalanceCheckMod` (69), `filterMod` (23), `SoilTemperatureMod` (199), the
  CO₂ hunks of `BareGroundFluxesMod`, `Biogeophysics1Mod`/`2Mod`,
  `BiogeophysicsLakeMod`, `SurfaceAlbedoMod`, `initSurfAlbMod`,
  `iniTimeConst`, `mkarbinitMod`, `clm_varcon`; `QSatMod` (44) to check.
  `clm_varctl` is identical to stock. `FrictionVelocityMod` is Mars
  (`t_ref1m`): not ported.
- **drv:** `seq_flds_mod` (field registration). `seq_flux_mct` is orbit: not
  ported.

**`clmtypeInitMod` warning.** The fork's copy differs from stock by 2,575 lines
because it initializes every CLM variable to zero instead of NaN ("Why the F
would you initialize them NaN?"); only 43 lines are CO₂. Stock CLM uses NaN so
that a variable used before it is set fails loudly. Zeroing hides such bugs;
the 1.x `cam_land_fv` crash (Phase 1, "a NaN converted to an array index")
may be one of them. Port only the CO₂ initializations, keep stock NaN.

**Port, written 2026-12-02 (steps 1 and part of 2; compile-checked locally,
not yet built on Discover).** What the code does, and where it departs from
the inventory above:
- **Atmosphere** (`src.cam/exo_condense_mod.F90`): the fork's physics with
  A4 and B1–B4 kept. Every change of air mass goes through one routine,
  `exo_condense_mass_change`, which keeps each constituent's mass (wet ones by
  `pdel`, dry ones by `pdeldry`), updates the dry-pressure fields, and rescales
  `QINI`/`CLDLIQINI`/`CLDICEINI` so `physics_dme_adjust` measures the real
  water change (leak 2). Snowfall leaves as a rate, `cam_out%co2snow`.
- **Surface exchange moved into physics.** The fork applied the land's mass
  change in `dp_coupling` (both MPI branches, A3). That sits inside the window
  the global energy fixer measures (TEOUT at the end of `tphysac` to TEINP at
  the next `tphysbc`), so the fixer would read the gas's energy as dynamics
  error and put it back as heat. `exo_condense_srf_tend` now applies the merged
  deposition rate in `tphysac` before TEOUT, through the same mass routine.
  Consequence: `dp_coupling`, `stepon` and `cam_comp` are not ported.
- **Not needed after all:** `inidat` (stock starts a constituent missing from
  the IC at zero), `chem_surfvals` (stale), `physics_types` (inf→0 kludges),
  `cam_diagnostics` (the history fields live in `exo_condense_mod`), and the
  fork's `co2_lhflx` coupler field (CAM only wrote it to history; the latent
  heat now stays in the surface's energy balance).
- **Coupler:** three fields, registered only with `do_exo_condense_co2`, so
  other cases keep stock field lists, restarts and history: `Faxa_co2snow`
  (atm → surfaces), `Fall_co2dep` → `Faxx_co2dep` and `Sl_co2frost` →
  `Sx_co2frost` (surfaces → atm). The coupler matches fields by suffix and
  weights `F??x_`/`Sx_` by surface fraction, so ice and ocean later add
  `Faii_`/`Si_` versions with no merge code. **`seq_flds_mod` must be in
  `src.share`:** CESM builds `drv/shr` into csm_share from
  `SourceMods/src.share`; the fork's `src.drv` copy was never compiled.
- **Land** (`src.clm/exo_clm_condense.F90`): the reservoir, its history and its
  coupler fields live in the module itself, not in `clmtype`, so neither
  `clmtype` nor `clmtypeInitMod` (nor `clm_atmlnd`) is copied. Hooks:
  `iniTimeConst` (allocate, history), `clm_driver` (after the soil temperature
  solve), `restFileMod` (restart; a restart without `CO2FROST` starts bare),
  `lnd_comp_mct` and `clm_cpl_indices` (coupling). The frost is an enthalpy
  buffer on the top soil/snow layer: after CLM's temperature solve,
  E = cv1·(tcond − T1) goes to `shr_condense_co2_frost` as the residual and
  the layer ends at T1 = tcond − (E − L·dmass)/cv1. Mass and energy both close;
  no separate flux estimate, so the fork's pft overwrite (C2) is gone. Frost
  point from the CO₂ partial pressure. Lakes and urban columns get no frost.
- **Shared tree additions:** stock copies `camsrfexch`, `cam_cpl_indices`,
  `pkg_cld_sediment` (`getflx` made public), `seq_flds_mod`, `lnd_comp_mct`,
  `clm_cpl_indices`, `restFileMod`, each with only the lines above. Installed
  counts: aqua 52, land 63, mixed 69 files. New files mean a clean build.
- **Local checks:** `exo_condense_mod` and `exo_clm_condense` compile with
  gfortran `-Wall` against stub modules (scratch, not committed); the frost
  routine's test passes.

**Budget check, instead of a coupler-table row (2026-12-02).** The coupler's
budget arrays (`budg_dataG`, `budg_ns`) are written to `cpl.r`, so adding a CO₂
row would change `cpl.r`'s variables even with the flag off. The check is in
CAM instead, and is stricter: `exo_condense_budget` (called after the
`tphysbc` chunk loop) writes the global means of gas, airborne ice, surface
frost and snowfall in transit, their total, and the total's drift since the
first step, to `atm.log` every step. The total should stay constant to
round-off. `CO2_COL_XFR` (snowfall in transit) joins `CO2_COL_TOT` on the
history file. A flux table in the coupler can come later, as its own module.

**Still to do in steps 1–2:**
- the Discover build: flag off BFB against Phase 1 (aqua, land, mixed); flag
  on, a Mars `cam_land_fv` case from the `mars_2barCO2_dry_tpw_nocond` year-31
  restart.

**Decided (author, 2026-12-02): validate mass conservation first, then add
the frost surface properties (a) to core v2.** Anything that is core physics
and generalizes comes in; anything that nudges the model toward Mars stays
out, explicitly including soil thermal inertia read from the surface dataset
and the empirical north/south polar-cap albedos. Group (b) is excluded.
Ported so far: the frost mass and enthalpy path only. Not ported, two groups:
(a) frost surface properties, generic to CO₂ frost on any planet: frost cover
fraction `frac_co2`, frost albedo (`exo_co2_alvis/alnir`) and emissivity
(`exo_co2_emis`), insulation of the soil below deep frost
(`exo_co2ice_thick`, `exo_co2ice_ti`); (b) Mars land physics: the
free-convection ice sublimation in `BareGroundFluxesMod`, roughness and soil
thermal inertia read from the surface dataset, the changed snow fraction,
`t_ref1m`, the north/south cap albedos. (a) matters for climate but not for the
mass budget; (b) is Mars-specific by the scope decision.

## Phase 4 — Release (same day for both repos)

1. **Docs.** Rewrite `README.md`, `instructions/general_instructions.txt`,
   the config READMEs, `CLAUDE.md` and `AGENTS.md` for the single tree. Add a compatibility table to both READMEs (ExoCAM 1.x ↔
   ExoRT 1.x; 2.0 ↔ 2.0).
2. **ExoRT.** Branch `v1` from `v1.1.0` first, so ExoCAM 1.x users keep a
   working target. On `refactor` the frozen `src.cam.n68equiv` reads
   `data/kdist/n68h2o/...`, which no longer exists. Then merge `refactor` →
   `main` and tag `v2.0.0`.
3. **ExoCAM.** Tag `v2.0.0`.
4. **casemgr.** `v2` and `main` stay separate until the release (author,
   2026-11-23: `main` carries ongoing 1.x work). At the release: merge `v2` →
   `main`, delete `package_roots.exort`, tag `v2.0.0` with the other two. 1.x
   fixes made on `main` meanwhile are merged into `v2` as they land.
5. **The package: what a new user gets** (decision above). Known gaps:
   - **One front door.** A getting-started page that goes from three clones
     plus CESM 1.2.1 to a built, running case, with the compatibility table.
     Today the procedure is split across `general_instructions.txt`, three
     config READMEs, ExoRT's README and casemgr's README.
   - **casemgr's registry is the author's.** `config_registry.yaml` carries
     Discover paths and the author's IC tables in the repo. Ship a template
     (`config_registry.example.yaml`) and keep the live one out of git, as
     `sys.in` did in the precursor.
   - **Machine files.** Installing `ccsm_utils_files` into the CESM tree is
     still a manual copy (the precursor's `config_ccsm_utils.py` was a stub).
   - **Install-time edits.** ExoRT's `sys_rootdir.F90` and the Discover paths
     in the namelist templates: state them in the front door, in one place.
   - **A worked example** that a new user runs first: one aquaplanet matrix,
     shipped with casemgr (the `sbx_v2smoke` matrix is the model for it).

---

## After 2.0: the proposal work, as 2.x releases

| Release | Content | Notes |
|---|---|---|
| 2.1 | Convection PR (colleague) | Rebased onto the single tree. Ask the colleague to wait for Phase 1 rather than land it across the current versions of `convect_shallow`/`zm_conv_intr`. |
| ~~2.2~~ 2.0 | CO₂ condensation fully working | Moved into 2.0 (2026-12-02). ExoRT `-DEXORT_CO2CLD` becomes a runtime flag in `user_nl_exo` (`do_exo_condense_co2`) when Phase 2 is revisited. |
| ~~2.3~~ 2.0 | Cleaner CARMA | Moved into 2.0 (2026-12-02). ExoRT `-DEXORT_CARMA` becomes its own build directive. `SRF_EMISS` becomes standard in `camsrfexch`. |
| ongoing | Regression tiers 2–3 and benchmarks | A throughput benchmark per config (sim yr/day, timing file), using the November method. |
| later | Agent harness | Needs the stable layout and a pass/fail suite underneath it; casemgr is most of it already. |

## Open decisions

- **Simplify the orbital settings (future work, author 2026-12-02).**
  The orbit is set in two places that interact: `orb_iyear` in
  `user_nl_cpl` (≥ 0 means Earth's orbit for that year), and
  `exo_eccen`/`exo_obliq`/`exo_mvelp`, plus `exo_ndays`/`exo_sday`/`exo_porb`,
  in `exoplanet_mod.F90`. This confuses users. Aim for one place to state the
  orbit, with Earth's year-N orbit as one option within it, not a switch that
  silently overrides the exoplanet parameters. Not part of 2.0; casemgr's
  warning covers the trap until then.
- ~~Tag ExoCAM `v1.1.0` now, or go straight to 2.0?~~ Tagged 2026-11-21.
- CARMA: an add-on directory, or part of the single tree behind a switch?
- The runtime `user_nl_exo` (Phase 2, deferred past 2.0): design, then casemgr in tandem.
- When the convection PR lands, relative to Phase 1.
- **The front door for a new user:** casemgr's matrix workflow (generate →
  make → submit), or a thin single-case command on top of it, like the
  precursor's `config_exocam.py`?
- ~~Backwards compatibility after 2.0~~ Settled 2026-12-02: none; v1 and v2
  are separate pairs (Decisions).
- **How v1 and v2 coexist on GitHub** (author, 2026-12-02): two repos per
  model, or the same repos with v1 frozen? Recommendation: keep the repos
  (their history, citations, issues and DOIs stay put). At the release, branch
  `v1` from `main` at the last 1.x commit, tag it, and merge `refactor` into
  `main`. 1.x fixes go to `v1` only, for as long as the 1.x production runs
  need them. ExoRT already plans a `v1` branch; casemgr `main`/`v2` follow the
  same pattern. Still open: whether a case should snapshot its ExoRT bundle
  (precursor note above).
