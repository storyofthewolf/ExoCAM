module exo_condense_mod
!===========================================================================================
! CO2 condensation in the atmosphere, and the atmosphere's side of CO2 surface frost.
! Author:  storyofthewolf (eric.wolf@colorado.edu), November 2020
! ExoCAM 2.0 port: EXOCAM2_PLAN.md Phase 3b (2026-12-02)
!
! Active only with do_exo_condense_co2 (exoplanet_mod.F90). Assumes CO2 is the bulk gas:
! condensation removes mass from the column while the mixing ratios of the
! constant gases stay as set in exoplanet_mod.
!
! CO2 cloud condensation follows Forget, Hourdin & Talagrand (1998), "CO2 Snow
! Fall on Mars: Simulation with a General Circulation Model", Icarus 131, 302-316.
!
! Mass bookkeeping. CO2 moves between four reservoirs: gas (the air mass, pdel),
! airborne ice (the CLDICE_CO2 tracer), surface frost (each surface model's
! own, via shr_condense_mod), and in transit through the coupler.
!   exo_condense_tend      (tphysbc) gas <-> ice in the air; ice falls; what
!                          reaches the ground leaves as snowfall (cam_out%co2snow)
!   exo_condense_srf_tend  (tphysac) gas <-> surface frost: the merged deposition
!                          from the surface models (cam_in%co2dep_mass)
! Through the coupler the exchange is counted in mass per coupling interval, so
! that each kilogram crosses once however many steps a model takes in an
! interval (CAM and CLM both take two in the first interval of a startup or
! hybrid run). Snowfall accumulates in cam_out%co2snow_mass over the steps of an
! interval and is sent as mass / interval; an imported deposition becomes
! cam_in%co2dep_mass (rate x interval) and is applied by the first tphysac
! after the import only (exo_condense_import, exo_condense_dep_applied, called
! from atm_comp_mct). The surface models do the same on their side.
! Both change the air mass only through exo_condense_mass_change, which keeps
! every tracer's mass, the dry-pressure fields and the water reference used by
! physics_dme_adjust (QINI) consistent with the new pdel. Both run inside
! physics, so the global energy fixer (which measures the dynamics' energy
! change) never sees the mass leave or return.
!===========================================================================================

use shr_kind_mod,  only: r8=>shr_kind_r8
use shr_const_mod, only: SHR_CONST_G, SHR_CONST_CPDAIR, SHR_CONST_CO2LATSUB, &
                         SHR_CONST_PI, SHR_CONST_DENSITYCO2ICE, SHR_CONST_RGAS, SHR_CONST_AVOGAD
use ppgrid,        only: pcols, pver, pverp
use constituents,  only: pcnst, cnst_get_ind, cnst_type
use exoplanet_mod, only: do_exo_condense_co2, exo_co2vmr, exo_co2mmr
use physics_types, only: physics_state, physics_ptend, physics_ptend_init, set_state_pdry
use cam_history,   only: outfld
use physconst,     only: rair
use spmd_utils,    only: masterproc
use cam_logfile,   only: iulog
use abortutils,    only: endrun

implicit none
private
save

public exo_condense_register
public exo_condense_init
public exo_condense_tend       ! tphysbc: condensation, sublimation, sedimentation in the air
public exo_condense_srf_tend   ! tphysac: gas exchanged with surface frost
public exo_condense_diag_calc  ! tphysbc, before radiation: ice path (for ExoRT) and the CO2 budget
public exo_condense_budget     ! phys_run1, after tphysbc: global CO2 total to atm.log each step
public exo_condense_check      ! around both steps: stop, with the column, on a non-finite state
public exo_condense_import     ! atm_comp_mct, after each import: start a coupling interval's exchange
public exo_condense_dep_applied ! atm_comp_mct, after cam_run2: the imported deposition is used
public exo_condense_rcpl_dt    ! 1 / coupling interval (1/s), for the snowfall export


! Global variables
integer :: ixcldice_co2 = -1
integer :: rei_co2_idx = 0
integer :: cicewp_co2_idx = 0


!!--------------------------------------------------------------------------------
!! Module options
!!

!! CO2 cloud condensation
integer,  parameter :: nsubsteps_co2cld = 20      ! number of substeps for CO2 cloud computation
real(r8), parameter :: co2_supersat = 1.35_r8     ! CO2 supersaturation threshold for nucleation

!!-----  CO2 cloud radii options  -----  select one only
! fixed value for CO2 ice cloud radii
logical,  parameter :: co2_reff_fixed = .false.
real(r8), parameter :: rei_co2_fixed = 50.0_r8         ! microns
! fixed number of CCN everywhere (the LMD method, Forget et al. 2013)
logical,  parameter :: co2_reff_fixedccn = .true.
real(r8), parameter :: ncloud_co2 = 1.0e4_r8           ! cloud number concentration per kg of air
! scale height dependent variation in CO2 cloud radii (the DRAMATIC method, Kuroda et al. 2013)
logical,  parameter :: co2_reff_scaleheight = .false.
real(r8), parameter :: r0 = 50.e-6_r8                  ! [m]
real(r8), parameter :: h0 = 20.0e3_r8                  ! [m]
! scale height dependent variation in CCN
logical,  parameter :: co2_reff_scaleheightccn = .false.
real(r8), parameter :: h0cn = 20.0e3_r8                ! [m]

!! cloud condensation schemes (eventually remove one)
logical, parameter :: do_forget1998 = .true.
logical, parameter :: do_lmdg = .false.

!! surface exchange: a layer keeps at least this fraction of its mass
real(r8), parameter :: srf_min_layer_frac = 0.01_r8

!! global CO2 budget line in atm.log every step (exo_condense_budget)
logical,  parameter :: co2_budget_print = .true.
real(r8) :: co2_total0 = -1.0_r8          ! global mean total at the first step (kg/m2)
real(r8) :: exo_condense_rcpl_dt = 0.0_r8 ! 1 / atmosphere coupling interval (1/s); 0 before the first import
integer, parameter :: ncolflds = 5        ! gas, ice, frost, in transit, total
real(r8), parameter :: rad2deg = 180._r8/SHR_CONST_PI

!! DEBUG (branch co2-startup-probe, not for merge): the CO2 column total at
!! points through tphysbc and tphysac, for the first probe_nsteps steps. The
!! changes between probes, as global means and as the largest single column,
!! go to the log after each step's tphysbc (exo_condense_probe_report).
integer, parameter, public :: nprobe = 11
integer, parameter :: probe_nsteps = 60
real(r8), parameter :: probe_col_thresh = 1.e-6_r8   ! kg/m2: report a column change above this
character(len=9), parameter :: probe_name(nprobe) = (/ &
     'bc_start ', 'bc_wetgas', 'deep     ', 'shallow  ', 'strat    ', 'deep2    ', 'condense ', &
     'ac_start ', 'ac_srf   ', 'pre_dme  ', 'post_dme ' /)
character(len=9), parameter :: interval_name(nprobe) = (/ &
     'wet-dry  ', 'deep     ', 'shallow  ', 'strat    ', 'deep2    ', 'condense ', 'bc_rest  ', &
     'ac_to_srf', 'srf_dme  ', 'dme      ', 'dyn_cpl  ' /)
real(r8), allocatable :: probe_col(:,:,:)      ! (pcols, begchunk:endchunk, nprobe), kg/m2
real(r8), allocatable :: probe_prev7(:,:)      ! probe 7 (after condensation) of the step before
logical :: probe_have_prev = .false.
public exo_condense_probe
public exo_condense_probe_report


!=======================================================================
contains
!=======================================================================


!=======================================================================
subroutine exo_condense_register
!----------------------------------------------------------------------
! Register the CO2 ice constituent and the fields ExoRT reads.
!
  use constituents,   only: cnst_add
  use physconst,      only: mwdry, cpair
  use physics_buffer, only: pbuf_add_field, dtype_r8

  ! ExoRT's -DEXORT_CO2CLD path reads these; registered whether or not CO2
  ! condenses, as in the 1.x configuration.
  call pbuf_add_field('REI_CO2',    'physpkg', dtype_r8, (/pcols,pver/), rei_co2_idx)
  call pbuf_add_field('CICEWP_CO2', 'physpkg', dtype_r8, (/pcols,pver/), cicewp_co2_idx)

  if (.not. do_exo_condense_co2) return

  call cnst_add('CLDICE_CO2', mwdry, cpair, 0._r8, ixcldice_co2, &
                 longname='Grid box averaged CO2 ice cloud', is_convtran1=.true.)

end subroutine exo_condense_register


!=======================================================================
subroutine exo_condense_init
!----------------------------------------------------------------------
! Check the options and add the history fields.
!
  use cam_history, only: addfld, phys_decomp

  integer :: option_count

  if (.not. do_exo_condense_co2) return

  option_count = 0
  if (co2_reff_fixed) then
    if (masterproc) write(iulog,*) "exo_condense: fixed CO2 cloud radii ", rei_co2_fixed, " [microns]"
    option_count = option_count + 1
  endif
  if (co2_reff_fixedccn) then
    if (masterproc) write(iulog,*) "exo_condense: fixed CO2 particle number ", ncloud_co2, " [per kg air]"
    option_count = option_count + 1
  endif
  if (co2_reff_scaleheight) then
    if (masterproc) write(iulog,*) "exo_condense: CO2 radii vary with scale height ", r0, " [m] ", h0, " [m]"
    option_count = option_count + 1
  endif
  if (co2_reff_scaleheightccn) then
    if (masterproc) write(iulog,*) "exo_condense: CO2 particle number varies with scale height"
    option_count = option_count + 1
  endif
  if (option_count .ne. 1) then
    call endrun('exo_condense_init: select exactly one CO2 ice radius option')
  endif
  if (masterproc .and. exo_co2vmr < 0.95_r8) then
    write(iulog,*) 'exo_condense: WARNING exo_co2vmr = ', exo_co2vmr, &
         '. Condensation removes air mass as if it were all CO2; the CO2 budget', &
         ' (CO2_COL_*) holds only for a CO2-dominated atmosphere.'
  endif

  call probe_alloc()

  ! CO2 ice clouds
  call addfld('CLDICE_CO2',     'kg/kg',   pver, 'A', 'CO2 ice cloud condensate', phys_decomp)
  call addfld('CLDICE_CO2_COL', 'g/m2',    pver, 'A', 'CO2 ice cloud condensate path per layer', phys_decomp)
  call addfld('CLDICE_CO2_RHO', 'kg/m3',   pver, 'A', 'CO2 ice cloud condensate density', phys_decomp)
  call addfld('CLDICE_CO2_TEND',      'kg/kg/s', pver, 'A', 'CO2 ice cloud tendency, cond -heat -pot', phys_decomp)
  call addfld('CLDICE_CO2_COND_TEND', 'kg/kg/s', pver, 'A', 'CO2 ice cloud condensation tendency', phys_decomp)
  call addfld('CLDICE_CO2_HEAT_TEND', 'kg/kg/s', pver, 'A', 'CO2 ice cloud tendency, heating falling ice', phys_decomp)
  call addfld('CLDICE_CO2_POT_TEND',  'kg/kg/s', pver, 'A', 'CO2 ice cloud tendency, potential energy of falling ice', phys_decomp)
  call addfld('CLDICE_CO2_SED_TEND',  'kg/kg/s', pver, 'A', 'CO2 ice cloud sedimentation tendency', phys_decomp)
  call addfld('CLDICE_CO2_TEMP_TEND', 'K/s',     pver, 'A', 'CO2 ice cloud temperature tendency', phys_decomp)
  call addfld('CLDICE_CO2_PVEL',  'Pa/s', pverp, 'A', 'CO2 ice fall speed, pressure units', phys_decomp)
  call addfld('CLDICE_CO2_VFALL', 'm/s',  pver,  'A', 'CO2 ice fall speed', phys_decomp)
  call addfld('REI_CO2',      'micron',  pver, 'A', 'CO2 ice effective particle radius', phys_decomp)
  call addfld('TGCLDIWP_CO2', 'gram/m2', 1,    'A', 'Total grid-box CO2 ice cloud path', phys_decomp)

  ! CO2 exchanged with the surface
  call addfld('CO2_SNOWFALL_RATE', 'kg/m2/s', 1, 'A', 'CO2 snowfall rate to the surface', phys_decomp)
  call addfld('CO2DEP',   'kg/m2/s', 1, 'A', 'CO2 deposited on the surface as frost (+) or sublimated (-)', phys_decomp)
  call addfld('CO2FROST', 'kg/m2',   1, 'A', 'CO2 surface frost, grid-box mean', phys_decomp)

  ! CO2 budget. The global mean of CO2_COL_TOT is conserved: gas, airborne
  ! ice, surface frost, and the snowfall of this coupling interval not yet
  ! on the surface (CO2_COL_XFR, cam_out%co2snow_mass). Deposition is already
  ! in both gas and frost when these are written (it is applied in tphysac,
  ! before tphysbc).
  call addfld('CO2_COL_GAS', 'kg/m2', 1, 'A', 'CO2 column mass in gas (dry air mass x exo_co2mmr)', phys_decomp)
  call addfld('CO2_COL_ICE', 'kg/m2', 1, 'A', 'CO2 column mass in airborne ice (CLDICE_CO2)',       phys_decomp)
  call addfld('CO2_COL_SRF', 'kg/m2', 1, 'A', 'CO2 surface frost (from the surface models)',        phys_decomp)
  call addfld('CO2_COL_XFR', 'kg/m2', 1, 'A', 'CO2 snowfall of this coupling interval, not yet on the surface', phys_decomp)
  call addfld('CO2_COL_TOT', 'kg/m2', 1, 'A', 'CO2 column total: gas + ice + frost + in transit',   phys_decomp)

end subroutine exo_condense_init


!=======================================================================
subroutine exo_condense_diag_calc(state, pbuf, cam_in, cam_out)
!-----------------------------------------------------------------------
! CO2 ice path (CICEWP_CO2, read by ExoRT) and the CO2 budget diagnostics.
! Call after exo_condense_tend and before radiation.
!
  use physics_buffer, only: physics_buffer_desc, pbuf_get_field
  use camsrfexch,     only: cam_in_t, cam_out_t

  type(physics_state), intent(in)    :: state
  type(physics_buffer_desc), pointer :: pbuf(:)
  type(cam_in_t),      intent(in)    :: cam_in
  type(cam_out_t),     intent(in)    :: cam_out

  real(r8), pointer :: cicewp_co2(:,:)    ! in-cloud CO2 ice path (g/m2)
  real(r8) :: tgicewp_co2(pcols)          ! vertically integrated CO2 ice path (g/m2)
  real(r8) :: col(pcols,ncolflds)         ! the budget terms, [kg/m2]
  integer  :: i, k, ncol, lchnk

  if (.not. do_exo_condense_co2) return

  lchnk = state%lchnk
  ncol  = state%ncol

  call pbuf_get_field(pbuf, cicewp_co2_idx, cicewp_co2)

  tgicewp_co2(:ncol) = 0._r8
  do k = 1, pver
    do i = 1, ncol
      cicewp_co2(i,k) = state%q(i,k,ixcldice_co2)*state%pdel(i,k)/SHR_CONST_G*1000.0_r8   ! [g/m2]
      tgicewp_co2(i)  = tgicewp_co2(i) + cicewp_co2(i,k)
    enddo
  enddo
  call co2_columns(state, cam_in, cam_out, col)

  call outfld('TGCLDIWP_CO2',   tgicewp_co2,      pcols, lchnk)
  call outfld('CLDICE_CO2_COL', cicewp_co2,       pcols, lchnk)
  call outfld('CO2_COL_GAS',    col(:,1),         pcols, lchnk)
  call outfld('CO2_COL_ICE',    col(:,2),         pcols, lchnk)
  call outfld('CO2_COL_SRF',    col(:,3),         pcols, lchnk)
  call outfld('CO2_COL_XFR',    col(:,4),         pcols, lchnk)
  call outfld('CO2_COL_TOT',    col(:,5),         pcols, lchnk)
  call outfld('CO2FROST',       cam_in%co2frost,  pcols, lchnk)
  call outfld('CO2DEP',         cam_in%co2dep,    pcols, lchnk)

end subroutine exo_condense_diag_calc


!=======================================================================
subroutine exo_condense_budget(phys_state, cam_in, cam_out)
!-----------------------------------------------------------------------
! Global mean CO2 (kg/m2) in each reservoir, and the drift of the total
! since the first step, written to atm.log every step. Call after the
! tphysbc chunk loop. The total should stay constant to round-off.
!
  use ppgrid,      only: begchunk, endchunk
  use camsrfexch,  only: cam_in_t, cam_out_t
  use phys_gmean,  only: gmean
  use time_manager, only: get_nstep
  use phys_grid,   only: get_rlat_p, get_rlon_p

  type(physics_state), intent(in) :: phys_state(begchunk:endchunk)
  type(cam_in_t),      intent(in) :: cam_in(begchunk:endchunk)
  type(cam_out_t),     intent(in) :: cam_out(begchunk:endchunk)

  real(r8) :: col(pcols,begchunk:endchunk,ncolflds)
  real(r8) :: gm(ncolflds)
  integer  :: c, i

  if (.not. (do_exo_condense_co2 .and. co2_budget_print)) return

  col(:,:,:) = 0._r8
  do c = begchunk, endchunk
    call co2_columns(phys_state(c), cam_in(c), cam_out(c), col(:,c,:))
  enddo
  ! a non-finite value would make the reproducible sum fail with a bad MPI
  ! count; stop here instead, and say where
  do c = begchunk, endchunk
    do i = 1, phys_state(c)%ncol
      if (any(.not. is_finite(col(i,c,:)))) then
        write(iulog,'(a,i6,i4,2f9.3,5es14.5)') ' exo_condense_budget: non-finite CO2 column; lchnk, i, lat, lon,'// &
             ' gas, ice, frost, xfr, total = ', c, i, get_rlat_p(c,i)*rad2deg, get_rlon_p(c,i)*rad2deg, col(i,c,:)
        call endrun('exo_condense_budget: non-finite CO2 column (see atm.log)')
      endif
    enddo
  enddo
  call gmean(col, gm, ncolflds)

  if (masterproc) then
    if (co2_total0 < 0._r8) co2_total0 = gm(5)
    write(iulog,'(a,i9,5es24.16,es12.4)') ' exo_condense CO2 budget (kg/m2) nstep gas ice frost xfr total rel_drift ', &
         get_nstep(), gm(1:5), (gm(5) - co2_total0)/co2_total0
  endif

end subroutine exo_condense_budget


!=======================================================================
subroutine exo_condense_check(state, cam_in, cam_out, tag)
!-----------------------------------------------------------------------
! Stop, naming the column, if the state or the CO2 surface fields hold a
! non-finite value. Called before and after each CO2 step, so the first
! failing call says whether the bad value came in or was made there.
!
  use camsrfexch,   only: cam_in_t, cam_out_t
  use phys_grid,    only: get_rlat_p, get_rlon_p
  use time_manager, only: get_nstep

  type(physics_state), intent(in) :: state
  type(cam_in_t),      intent(in) :: cam_in
  type(cam_out_t),     intent(in) :: cam_out
  character(len=*),    intent(in) :: tag

  integer :: i, k, m, ncol, lchnk
  character(len=16) :: what

  if (.not. do_exo_condense_co2) return

  ncol  = state%ncol
  lchnk = state%lchnk
  do i = 1, ncol
    what = ''
    if (.not. is_finite(cam_in%co2dep(i)))   what = 'co2dep'
    if (.not. is_finite(cam_in%co2frost(i))) what = 'co2frost'
    if (.not. is_finite(cam_out%co2snow(i))) what = 'co2snow'
    do k = 1, pver
      if (.not. is_finite(state%t(i,k)))       what = 't'
      if (.not. is_finite(state%pdel(i,k)))    what = 'pdel'
      if (.not. is_finite(state%pdeldry(i,k))) what = 'pdeldry'
      if (state%pdel(i,k) <= 0._r8)         what = 'pdel<=0'
      do m = 1, pcnst
        if (.not. is_finite(state%q(i,k,m))) write(what,'(a,i3)') 'q m=', m
      enddo
    enddo
    if (what /= '') then
      write(iulog,'(3a,i8,a,i6,i4,2f9.3)') ' exo_condense_check ', trim(tag), ': non-finite ', &
           get_nstep(), ' '//trim(what)//' at lchnk, i, lat, lon =', lchnk, i, &
           get_rlat_p(lchnk,i)*rad2deg, get_rlon_p(lchnk,i)*rad2deg
      write(iulog,'(a,3es14.5)') '   ps, co2frost, co2dep = ', state%ps(i), cam_in%co2frost(i), cam_in%co2dep(i)
      do k = 1, pver
        write(iulog,'(a,i4,5es14.5)') '   k, t, pdel, pmid, q, cldice_co2 = ', k, state%t(i,k), &
             state%pdel(i,k), state%pmid(i,k), state%q(i,k,1), state%q(i,k,ixcldice_co2)
      enddo
      call endrun('exo_condense_check '//trim(tag)//': non-finite state (see atm.log)')
    endif
  enddo

end subroutine exo_condense_check


!=======================================================================
logical elemental function is_finite(x)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  real(r8), intent(in) :: x
  is_finite = ieee_is_finite(x)
end function is_finite


!=======================================================================
subroutine probe_alloc()
! DEBUG (co2-startup-probe)
  use ppgrid, only: begchunk, endchunk
  allocate(probe_col(pcols, begchunk:endchunk, nprobe), probe_prev7(pcols, begchunk:endchunk))
  probe_col(:,:,:) = 0._r8
  probe_prev7(:,:) = 0._r8
end subroutine probe_alloc


!=======================================================================
subroutine exo_condense_probe(state, cam_in, cam_out, ip, wetgas)
!-----------------------------------------------------------------------
! DEBUG (co2-startup-probe): store each column's CO2 total at probe ip.
! wetgas: the gas from pdel*(1-Q) instead of pdeldry (the basis the next
! step's d_p_coupling will use).
!
  use camsrfexch,   only: cam_in_t, cam_out_t
  use time_manager, only: get_nstep

  type(physics_state), intent(in) :: state
  type(cam_in_t),      intent(in) :: cam_in
  type(cam_out_t),     intent(in) :: cam_out
  integer,             intent(in) :: ip
  logical, optional,   intent(in) :: wetgas

  real(r8) :: col(pcols,ncolflds)
  integer  :: i, k, ncol, lchnk

  if (.not. do_exo_condense_co2) return
  if (get_nstep() > probe_nsteps) return
  ncol  = state%ncol
  lchnk = state%lchnk
  call co2_columns(state, cam_in, cam_out, col)
  if (present(wetgas)) then
    if (wetgas) then
      col(:ncol,1) = 0._r8
      do k = 1, pver
        do i = 1, ncol
          col(i,1) = col(i,1) + state%pdel(i,k)*(1._r8 - state%q(i,k,1))*exo_co2mmr/SHR_CONST_G
        enddo
      enddo
      col(:ncol,5) = col(:ncol,1) + col(:ncol,2) + col(:ncol,3) + col(:ncol,4)
    endif
  endif
  probe_col(:,lchnk,ip)     = 0._r8
  probe_col(:ncol,lchnk,ip) = col(:ncol,5)

end subroutine exo_condense_probe


!=======================================================================
subroutine exo_condense_probe_report(phys_state)
!-----------------------------------------------------------------------
! DEBUG (co2-startup-probe): after this step's tphysbc. Intervals 1-6 are
! this step's tphysbc; 7-10 the previous step (end of its tphysbc to the
! end of its tphysac, which has not run yet this step); 11 the dynamics and
! coupling between them (a global quantity: it moves mass between columns).
! Each interval's global mean change (kg/m2) goes to atm.log; any column
! whose change in intervals 1-10 exceeds probe_col_thresh is named, by
! every task (non-master lines go to cesm.log).
!
  use ppgrid,       only: begchunk, endchunk
  use phys_gmean,   only: gmean
  use time_manager, only: get_nstep
  use phys_grid,    only: get_rlat_p, get_rlon_p

  type(physics_state), intent(in) :: phys_state(begchunk:endchunk)

  real(r8) :: d(pcols, begchunk:endchunk, nprobe)
  real(r8) :: gd(nprobe)
  integer  :: c, i, j, nstep

  if (.not. do_exo_condense_co2) return
  nstep = get_nstep()
  if (nstep > probe_nsteps) return

  d(:,:,:) = 0._r8
  do c = begchunk, endchunk
    do i = 1, phys_state(c)%ncol
      d(i,c,1) = probe_col(i,c,2) - probe_col(i,c,1)      ! gas from pdel*(1-Q) vs pdeldry, at the start
      d(i,c,2) = probe_col(i,c,3) - probe_col(i,c,1)      ! deep convection (pdeldry basis, as all of 3-10)
      do j = 3, 6
        d(i,c,j) = probe_col(i,c,j+1) - probe_col(i,c,j)
      enddo
      if (probe_have_prev) then
        d(i,c,7)  = probe_col(i,c,8)  - probe_prev7(i,c)
        d(i,c,8)  = probe_col(i,c,9)  - probe_col(i,c,8)
        d(i,c,9)  = probe_col(i,c,10) - probe_col(i,c,9)
        d(i,c,10) = probe_col(i,c,11) - probe_col(i,c,10)
        d(i,c,11) = probe_col(i,c,1)  - probe_col(i,c,11)
      endif
    enddo
  enddo
  call gmean(d, gd, nprobe)

  if (masterproc) then
    write(iulog,'(a,i6,a)') ' exo_condense CO2 probe nstep ', nstep, ' interval, global-mean change (kg/m2):'
    do j = 1, nprobe
      if (j >= 7 .and. .not. probe_have_prev) cycle
      write(iulog,'(a,i6,1x,a,es24.15)') ' exo_condense CO2 probe ', nstep, interval_name(j), gd(j)
    enddo
  endif

  do c = begchunk, endchunk
    do i = 1, phys_state(c)%ncol
      do j = 1, 10
        if (abs(d(i,c,j)) > probe_col_thresh) then
          write(iulog,'(a,i6,1x,a,2f9.3,es14.5)') ' exo_condense CO2 probe column nstep interval lat lon change ', &
               nstep, interval_name(j), get_rlat_p(c,i)*rad2deg, get_rlon_p(c,i)*rad2deg, d(i,c,j)
        endif
      enddo
    enddo
  enddo

  do c = begchunk, endchunk
    probe_prev7(:,c) = probe_col(:,c,7)
  enddo
  probe_have_prev = .true.

end subroutine exo_condense_probe_report


!=======================================================================
subroutine co2_columns(state, cam_in, cam_out, col)
!-----------------------------------------------------------------------
! The CO2 column budget terms [kg/m2]: 1 gas, 2 airborne ice, 3 surface
! frost, 4 snowfall in transit to the surface, 5 total. The gas is the dry
! air mass times exo_co2mmr (all of it, for a pure CO2 atmosphere).
!
  use camsrfexch,   only: cam_in_t, cam_out_t

  type(physics_state), intent(in)  :: state
  type(cam_in_t),      intent(in)  :: cam_in
  type(cam_out_t),     intent(in)  :: cam_out
  real(r8),            intent(out) :: col(pcols,ncolflds)

  integer  :: i, k, ncol

  ncol  = state%ncol
  col(:,:) = 0._r8
  do k = 1, pver
    do i = 1, ncol
      col(i,1) = col(i,1) + state%pdeldry(i,k)*exo_co2mmr/SHR_CONST_G
      col(i,2) = col(i,2) + state%q(i,k,ixcldice_co2)*state%pdel(i,k)/SHR_CONST_G
    enddo
  enddo
  do i = 1, ncol
    col(i,3) = cam_in%co2frost(i)
    col(i,4) = cam_out%co2snow_mass(i)
    col(i,5) = col(i,1) + col(i,2) + col(i,3) + col(i,4)
  enddo

end subroutine co2_columns


!=======================================================================
subroutine exo_condense_tend(state, pbuf, cam_out, ptend)
!-----------------------------------------------------------------------
! Condensation, sublimation and sedimentation of CO2 in the air (tphysbc).
! Sets cam_out%co2snow, the CO2 ice reaching the ground this step (kg/m2/s),
! and adds it to cam_out%co2snow_mass, the snowfall the next export sends.
!
  use physics_buffer, only: physics_buffer_desc
  use camsrfexch,     only: cam_out_t
  use time_manager,   only: get_step_size

  type(physics_state),       intent(inout) :: state
  type(physics_buffer_desc), pointer       :: pbuf(:)
  type(cam_out_t),           intent(inout) :: cam_out
  type(physics_ptend),       intent(out)   :: ptend

  logical :: lq(pcnst)
  integer :: ncol

  lq(:) = .true.     ! every constituent: their mass is kept as the air mass changes
  call physics_ptend_init(ptend, state%psetcols, 'exo_condense_co2', ls=.true., lq=lq)

  call exo_condense_co2(state, pbuf, cam_out%co2snow, ptend)

  ncol = state%ncol
  cam_out%co2snow_mass(:ncol) = cam_out%co2snow_mass(:ncol) + cam_out%co2snow(:ncol)*get_step_size()

end subroutine exo_condense_tend


!=======================================================================
subroutine exo_condense_srf_tend(state, pbuf, cam_in, ptend)
!-----------------------------------------------------------------------
! Gas exchanged with surface frost (tphysac). cam_in%co2dep_mass is the surface
! models' deposition merged by the coupler, for the coupling interval and not
! yet applied (kg/m2; + = deposited, the gas leaves the air; - = sublimated,
! it returns; zero after the interval's first tphysac). Deposition is taken from
! the lowest layer, then the next one up if needed, each keeping at least
! srf_min_layer_frac of its mass; sublimated gas enters the lowest layer.
! The gas enters and leaves at the layer temperature.
!
  use physics_buffer, only: physics_buffer_desc
  use camsrfexch,     only: cam_in_t
  use time_manager,   only: get_step_size

  type(physics_state),       intent(inout) :: state
  type(physics_buffer_desc), pointer       :: pbuf(:)
  type(cam_in_t),            intent(in)    :: cam_in
  type(physics_ptend),       intent(out)   :: ptend

  logical  :: lq(pcnst)
  real(r8) :: pdel_new(pcols,pver)
  real(r8) :: dp, take, dtime
  integer  :: i, k, ncol

  lq(:) = .true.
  call physics_ptend_init(ptend, state%psetcols, 'exo_condense_srf', ls=.true., lq=lq)

  ncol  = state%ncol
  dtime = get_step_size()

  pdel_new(:ncol,:) = state%pdel(:ncol,:)
  do i = 1, ncol
    dp = cam_in%co2dep_mass(i) * SHR_CONST_G       ! [Pa] to remove (+) or add (-)
    if (dp < 0._r8) then
      pdel_new(i,pver) = pdel_new(i,pver) - dp
    else if (dp > 0._r8) then
      do k = pver, 1, -1
        take = min(dp, pdel_new(i,k)*(1._r8 - srf_min_layer_frac))
        pdel_new(i,k) = pdel_new(i,k) - take
        dp = dp - take
        if (dp <= 0._r8) exit
      enddo
      if (dp > 0._r8) write(iulog,*) 'exo_condense_srf_tend: WARNING deposition exceeds the column;', &
           ' not removed (Pa), lchnk, i =', dp, state%lchnk, i
    endif
  enddo

  call exo_condense_mass_change(state, pbuf, pdel_new, dtime, ptend)

end subroutine exo_condense_srf_tend


!=======================================================================
subroutine exo_condense_import(cam_in, cam_out, cpl_dt)
!-----------------------------------------------------------------------
! After each import from the coupler (atm_comp_mct): the deposition of the
! interval just imported is to be applied once, and the snowfall count for
! the next export starts from zero. cpl_dt is the atmosphere coupling
! interval (s).
!
  use ppgrid,     only: begchunk, endchunk
  use camsrfexch, only: cam_in_t, cam_out_t

  type(cam_in_t),  intent(inout) :: cam_in(begchunk:endchunk)
  type(cam_out_t), intent(inout) :: cam_out(begchunk:endchunk)
  real(r8),        intent(in)    :: cpl_dt
  integer :: c

  if (.not. do_exo_condense_co2) return
  exo_condense_rcpl_dt = 1.0_r8/cpl_dt
  do c = begchunk, endchunk
    cam_in(c)%co2dep_mass(:)   = cam_in(c)%co2dep(:)*cpl_dt
    cam_out(c)%co2snow_mass(:) = 0._r8
  enddo

end subroutine exo_condense_import


!=======================================================================
subroutine exo_condense_dep_applied(cam_in)
!-----------------------------------------------------------------------
! After cam_run2 (atm_comp_mct): tphysac has applied the imported
! deposition, so a further step in the same coupling interval adds none.
!
  use ppgrid,     only: begchunk, endchunk
  use camsrfexch, only: cam_in_t

  type(cam_in_t), intent(inout) :: cam_in(begchunk:endchunk)
  integer :: c

  if (.not. do_exo_condense_co2) return
  do c = begchunk, endchunk
    cam_in(c)%co2dep_mass(:) = 0._r8
  enddo

end subroutine exo_condense_dep_applied


!! Private subroutines !!

!=======================================================================
subroutine exo_condense_mass_change(state, pbuf, pdel_new, dtime, ptend, cld_basis)
!-----------------------------------------------------------------------
! Change the air mass to pdel_new while keeping every constituent's mass.
!
! Each layer loses (or gains) dm = pdel - pdel_new of CO2 gas, which is dry
! air. A wet-type constituent's mixing ratio scales by pdel/pdel_new and a
! dry-type one's by pdeldry/pdeldry_new, with pdeldry_new = pdeldry - dm.
! cld_basis, if present, is CLDICE_CO2 after this process, still on the old
! pdel basis (exo_condense_co2's result). QINI, CLDLIQINI and CLDICEINI
! (water at the start of tphysbc, used by physics_dme_adjust and the
! tendency diagnostics) are rescaled the same way, so the water change
! physics_dme_adjust measures is the real one.
!
! Sets ptend%q for every constituent (ptend%lq must all be true). Updates
! state%pdel and the pressure fields derived from it in place; physics_update
! then applies ptend%q and recomputes the geopotential.
!
  use physics_buffer, only: physics_buffer_desc, pbuf_get_field, pbuf_get_index

  type(physics_state),       intent(inout) :: state
  type(physics_buffer_desc), pointer       :: pbuf(:)
  real(r8),                  intent(in)    :: pdel_new(pcols,pver)
  real(r8),                  intent(in)    :: dtime
  type(physics_ptend),       intent(inout) :: ptend
  real(r8), optional,        intent(in)    :: cld_basis(pcols,pver)

  real(r8) :: fwet(pcols,pver)            ! pdel / pdel_new
  real(r8) :: fdry(pcols,pver)            ! pdeldry / pdeldry_new
  real(r8) :: pdeldry_new(pcols,pver)
  real(r8) :: qbasis
  real(r8), pointer :: qref(:,:)
  character(len=9), parameter :: water_refs(3) = (/'QINI     ', 'CLDLIQINI', 'CLDICEINI'/)
  integer  :: i, k, m, ncol, idx, ierr

  ncol = state%ncol

  do k = 1, pver
    do i = 1, ncol
      fwet(i,k)        = state%pdel(i,k) / pdel_new(i,k)
      pdeldry_new(i,k) = state%pdeldry(i,k) - (state%pdel(i,k) - pdel_new(i,k))
      fdry(i,k)        = state%pdeldry(i,k) / pdeldry_new(i,k)
    enddo
  enddo

  ! constituent masses
  do m = 1, pcnst
    do k = 1, pver
      do i = 1, ncol
        qbasis = state%q(i,k,m)
        if (present(cld_basis) .and. m == ixcldice_co2) qbasis = cld_basis(i,k)
        if (cnst_type(m) == 'dry') then
          ptend%q(i,k,m) = (qbasis*fdry(i,k) - state%q(i,k,m)) / dtime
        else
          ptend%q(i,k,m) = (qbasis*fwet(i,k) - state%q(i,k,m)) / dtime
        endif
      enddo
    enddo
  enddo

  ! water references for physics_dme_adjust and the tendency diagnostics
  do m = 1, size(water_refs)
    ierr = 0
    idx = pbuf_get_index(trim(water_refs(m)), errcode=ierr)
    if (idx > 0) then
      call pbuf_get_field(pbuf, idx, qref)
      qref(:ncol,:) = qref(:ncol,:) * fwet(:ncol,:)
    endif
  enddo

  ! pressures: the model top is fixed, the interfaces below it move
  do k = 1, pver
    do i = 1, ncol
      state%pdel(i,k)  = pdel_new(i,k)
      state%rpdel(i,k) = 1.0_r8 / pdel_new(i,k)
      state%pint(i,k+1)   = state%pint(i,k) + state%pdel(i,k)
      state%lnpint(i,k+1) = log(state%pint(i,k+1))
      state%pmid(i,k)     = 0.5_r8*(state%pint(i,k) + state%pint(i,k+1))
      state%lnpmid(i,k)   = log(state%pmid(i,k))
      state%pdeldry(i,k)  = pdeldry_new(i,k)
    enddo
  enddo
  state%ps(:ncol) = state%pint(:ncol,pverp)
  call set_state_pdry(state, pdeld_calc=.false.)

end subroutine exo_condense_mass_change


!=======================================================================
subroutine exo_condense_co2(state, pbuf, co2snow, ptend)
!-----------------------------------------------------------------------
! CO2 condensation, sublimation and sedimentation in the air.
! Snow reaching the ground is passed to the surface models (co2snow); surface
! frost itself is handled by the surface models (shr_condense_co2_frost).
!
! Notes:  Based on Forget F. Hourdin, F. & Talagrand, O. (1998)
!         Icarus 131, 302-316
!
  use shr_condense_mod, only: get_condense_temp, igCO2
  use time_manager,     only: get_step_size
  use physics_buffer,   only: physics_buffer_desc, pbuf_get_field

  type(physics_state), intent(inout)       :: state
  type(physics_buffer_desc), pointer       :: pbuf(:)
  real(r8), dimension(pcols), intent(out)  :: co2snow    ! [kg/m2/s] CO2 snowfall to the surface
  type(physics_ptend), intent(inout)       :: ptend

  integer :: ncol, lchnk
  real(r8), dimension(pcols, pver)  :: tmid_tmp   ! [K]       mid-layer temperature, temporary
  real(r8), dimension(pcols, pver)  :: cld_tmp    ! [kg/kg]   CO2 ice mixing ratio, temporary (old pdel basis)
  real(r8), pointer, dimension(:,:) :: cld_reff   ! cloud effective radius [m], [micron] on exit
  real(r8), dimension(pcols, pverp) :: cld_pvel   ! [Pa/s]    fall speed, pressure units
  real(r8), dimension(pcols, pver)  :: cld_vfall  ! [m/s]     fall speed
  real(r8), dimension(pcols, pver)  :: cld_rho    ! [kg/m3]   cloud mass density, diagnostic
  real(r8), dimension(pcols, pver)  :: tcond      ! [K]       condensation temperature
  real(r8), dimension(pcols, pver)  :: tnuc       ! [K]       nucleation temperature
  real(r8), dimension(pcols, pver)  :: sed_tend   ! [kg/kg/s] sedimentation tendency
  real(r8), dimension(pcols, pver)  :: fxcld_in   ! [kg/kg/s] sedimentation flux into a layer from above
  real(r8), dimension(pcols, pver)  :: cld_tend   ! [kg/kg/s] total cloud tendency
  real(r8), dimension(pcols, pver)  :: cond_tend  ! [kg/kg/s] condensation tendency
  real(r8), dimension(pcols, pver)  :: pot_tend   ! [kg/kg/s] potential energy release of falling ice
  real(r8), dimension(pcols, pver)  :: heat_tend  ! [kg/kg/s] energy for heating falling ice
  real(r8), dimension(pcols, pver)  :: temp_tend  ! [K/s]     temperature tendency
  real(r8), dimension(pcols, pver)  :: cond_accum ! [kg/kg]   net gas->ice conversion this step (excludes transport)
  real(r8), dimension(pcols, pver)  :: pdel_tmp   ! [Pa]      evolving layer thickness during substeps
  real(r8), dimension(pcols, pver)  :: pmid_tmp   ! [Pa]      evolving mid-layer pressure during substeps
  real(r8), dimension(pcols, pver)  :: pdel_new   ! [Pa]      layer thickness after condensation
  real(r8) :: pint_run                            ! [Pa]      running interface pressure
  real(r8), dimension(pcols) :: sf_tend           ! [kg/m2/s] ice flux out of the lowest layer
  real(r8), dimension(pcols) :: co2_snowfall      ! [kg/m2]   CO2 snow reaching the ground this step
  real(r8) :: dtime, subtime                      ! [s]
  real(r8) :: cpco2ice                            ! [J/kg/K]  specific heat of co2 ice, 349+4.8T
  integer  :: nt, k, i, kstar

  ! diagnostics averaged over substeps
  real(r8), dimension(pcols, pver)  :: sed_tend_diag, cld_tend_diag, cond_tend_diag
  real(r8), dimension(pcols, pver)  :: pot_tend_diag, heat_tend_diag, temp_tend_diag

  cld_tmp(:,:)    = 0.0_r8
  cld_pvel(:,:)   = 0.0_r8
  cld_vfall(:,:)  = 0.0_r8
  cld_rho(:,:)    = 0.0_r8
  tmid_tmp(:,:)   = 0.0_r8
  sed_tend(:,:)   = 0.0_r8
  fxcld_in(:,:)   = 0.0_r8
  cld_tend(:,:)   = 0.0_r8
  cond_accum(:,:) = 0.0_r8
  cond_tend(:,:)  = 0.0_r8
  temp_tend(:,:)  = 0.0_r8
  pot_tend(:,:)   = 0.0_r8
  heat_tend(:,:)  = 0.0_r8
  sf_tend(:)      = 0.0_r8
  co2_snowfall(:) = 0.0_r8
  co2snow(:)      = 0.0_r8
  cld_tend_diag(:,:)  = 0.0_r8
  sed_tend_diag(:,:)  = 0.0_r8
  cond_tend_diag(:,:) = 0.0_r8
  temp_tend_diag(:,:) = 0.0_r8
  pot_tend_diag(:,:)  = 0.0_r8
  heat_tend_diag(:,:) = 0.0_r8

  dtime   = get_step_size()
  subtime = dtime/nsubsteps_co2cld

  lchnk = state%lchnk
  ncol  = state%ncol

  call pbuf_get_field(pbuf, rei_co2_idx, cld_reff)

  do k = 1, pver
    do i = 1, ncol
      tmid_tmp(i,k) = state%t(i,k)
      cld_tmp(i,k)  = state%q(i,k,ixcldice_co2)
      pdel_tmp(i,k) = state%pdel(i,k)
      pmid_tmp(i,k) = state%pmid(i,k)
    enddo
  enddo

  !! ------------------------
  !! Substep loop
  !! ------------------------
  do nt = 1, nsubsteps_co2cld

    ! a layer with no cloud this substep has no tendency (the values are set
    ! only for cloudy layers, and every layer adds them to the diagnostics)
    cond_tend(:,:) = 0.0_r8
    cld_tend(:,:)  = 0.0_r8
    temp_tend(:,:) = 0.0_r8
    pot_tend(:,:)  = 0.0_r8
    heat_tend(:,:) = 0.0_r8

    ! Condensation and nucleation temperatures from the evolving mid-layer
    ! pressure: as condensation thins a column its frost point falls, which
    ! limits further condensation.
    do k = 1, pver
      do i = 1, ncol
        call get_condense_temp(igCO2, pmid_tmp(i,k)*exo_co2vmr, tcond(i,k))
        call get_condense_temp(igCO2, pmid_tmp(i,k)*exo_co2vmr/co2_supersat, tnuc(i,k))
      enddo
    enddo

    ! particle sizes, fall speeds and sedimentation (on the fixed original
    ! pressure basis, like the mixing ratios)
    call calc_co2_reff(ncol, state%zm, cld_tmp, cld_reff)
    call exo_cloud_sediment_vel(ncol, tmid_tmp, state%pmid, cld_tmp, cld_reff, cld_vfall, cld_pvel)
    call exo_cloud_sediment_tend(ncol, subtime, state%pint, state%pdel, &
                                 cld_tmp, cld_pvel, sed_tend, sf_tend, fxcld_in)

    do k = 1, pver
      do i = 1, ncol
        cld_tmp(i,k) = cld_tmp(i,k) + sed_tend(i,k) * subtime
      enddo
    enddo
    do i = 1, ncol
      co2_snowfall(i) = co2_snowfall(i) + sf_tend(i)*subtime
    enddo

    !! Forget et al. (1998)
    if (do_forget1998) then

      ! top layer: no incoming sedimentation, no potential-energy or heat correction
      k = 1
      do i = 1, ncol
        if (tmid_tmp(i,k) .lt. tnuc(i,k)) then
          cond_tend(i,k) = SHR_CONST_CPDAIR/SHR_CONST_CO2LATSUB * (tcond(i,k)-tmid_tmp(i,k)) / subtime
          cld_tend(i,k)  = cond_tend(i,k)
          temp_tend(i,k) = (tcond(i,k)-tmid_tmp(i,k)) / subtime
          cld_tmp(i,k)   = cld_tmp(i,k)  + cld_tend(i,k)  * subtime
          tmid_tmp(i,k)  = tmid_tmp(i,k) + temp_tend(i,k) * subtime
          cond_accum(i,k) = cond_accum(i,k) + cld_tend(i,k) * subtime
        endif
        if (cld_tmp(i,k) .lt. 0.0_r8) then
          ! the clamped deficit never existed as ice: do not credit the gas for it
          cond_accum(i,k) = cond_accum(i,k) - cld_tmp(i,k)
          cld_tmp(i,k) = 0.0_r8
        endif
        sed_tend_diag(i,k)  = sed_tend_diag(i,k)  + sed_tend(i,k)/nsubsteps_co2cld
        cond_tend_diag(i,k) = cond_tend_diag(i,k) + cond_tend(i,k)/nsubsteps_co2cld
        temp_tend_diag(i,k) = temp_tend_diag(i,k) + temp_tend(i,k)/nsubsteps_co2cld
      enddo

      ! layers below
      do k = 2, pver
        do i = 1, ncol
          ! nucleation occurs or cloud already exists
          if ((tmid_tmp(i,k) .lt. tnuc(i,k)) .or. (cld_tmp(i,k) .gt. 1.e-20_r8)) then
            kstar = max(1,k-1)
            cond_tend(i,k) = SHR_CONST_CPDAIR/SHR_CONST_CO2LATSUB * (tcond(i,k)-tmid_tmp(i,k)) / subtime
            ! potential energy released by ice falling in from above (incoming flux only)
            pot_tend(i,k)  = 1._r8/SHR_CONST_CO2LATSUB*(SHR_CONST_G*(state%zm(i,kstar) - state%zm(i,k))) * fxcld_in(i,k)
            ! energy to warm that ice to this layer's temperature
            cpco2ice = 349.0_r8 + 4.8_r8*tmid_tmp(i,k)
            heat_tend(i,k) = 1._r8/SHR_CONST_CO2LATSUB*(cpco2ice*(tmid_tmp(i,kstar) - tmid_tmp(i,k))) * fxcld_in(i,k)
            cld_tend(i,k)  = cond_tend(i,k) - pot_tend(i,k) - heat_tend(i,k)
            temp_tend(i,k) = (tcond(i,k)-tmid_tmp(i,k))/subtime

            ! cloud sublimes entirely
            if ((cld_tmp(i,k) .lt. -cond_tend(i,k)*subtime) .and. (cld_tmp(i,k) .gt. 0.0_r8)) then
              cld_tend(i,k) = -cld_tmp(i,k) / subtime
              temp_tend(i,k) = 1._r8/ SHR_CONST_CPDAIR * &
                    (-SHR_CONST_CO2LATSUB + &
                      SHR_CONST_G*(state%zm(i,kstar) - state%zm(i,k)) + &
                      cpco2ice*(tmid_tmp(i,kstar) - tmid_tmp(i,k)))  * cld_tmp(i,k) / subtime
            endif

            cld_tmp(i,k)  = cld_tmp(i,k)  + cld_tend(i,k)*subtime
            tmid_tmp(i,k) = tmid_tmp(i,k) + temp_tend(i,k)*subtime
            cond_accum(i,k) = cond_accum(i,k) + cld_tend(i,k)*subtime
          endif
          if (cld_tmp(i,k) .lt. 0.0_r8) then
            cond_accum(i,k) = cond_accum(i,k) - cld_tmp(i,k)
            cld_tmp(i,k) = 0.0_r8
          endif
          sed_tend_diag(i,k)  = sed_tend_diag(i,k)  + sed_tend(i,k)/nsubsteps_co2cld
          cond_tend_diag(i,k) = cond_tend_diag(i,k) + cond_tend(i,k)/nsubsteps_co2cld
          temp_tend_diag(i,k) = temp_tend_diag(i,k) + temp_tend(i,k)/nsubsteps_co2cld
          pot_tend_diag(i,k)  = pot_tend_diag(i,k)  + pot_tend(i,k)/nsubsteps_co2cld
          heat_tend_diag(i,k) = heat_tend_diag(i,k) + heat_tend(i,k)/nsubsteps_co2cld
        enddo
      enddo
    endif

    !! LMDG
    if (do_lmdg) then
      do k = 1, pver
        do i = 1, ncol
          if ((tmid_tmp(i,k) .lt. tnuc(i,k)) .or. (cld_tmp(i,k) .gt. 0.0_r8)) then
            cond_tend(i,k) = SHR_CONST_CPDAIR/SHR_CONST_CO2LATSUB * (tcond(i,k)-tmid_tmp(i,k)) / subtime
            temp_tend(i,k) = (tcond(i,k)-tmid_tmp(i,k))/subtime
            if ((cld_tmp(i,k) .lt. -cond_tend(i,k)*subtime) .and. (cld_tmp(i,k) .gt. 0.0_r8)) then
              cond_tend(i,k) = -cld_tmp(i,k)/subtime
              temp_tend(i,k) = -cld_tmp(i,k)/(SHR_CONST_CPDAIR/SHR_CONST_CO2LATSUB)/subtime
            endif
            cld_tmp(i,k)  = cld_tmp(i,k)  + cond_tend(i,k)*subtime
            tmid_tmp(i,k) = tmid_tmp(i,k) + temp_tend(i,k)*subtime
            cond_accum(i,k) = cond_accum(i,k) + cond_tend(i,k)*subtime
          endif
          if (cld_tmp(i,k) .lt. 0.0_r8) then
            cond_accum(i,k) = cond_accum(i,k) - cld_tmp(i,k)
            cld_tmp(i,k) = 0.0_r8
          endif
        enddo
      enddo
    endif

    ! Rebuild the evolving pressures from the gas condensed so far, so the
    ! next substep's tcond/tnuc see the thinned column.
    do i = 1, ncol
      pint_run = state%pint(i,1)
      do k = 1, pver
        if (cond_accum(i,k) .gt. 0.99_r8) then
          write(iulog,*) 'exo_condense_co2: WARNING cond_accum > 0.99 clamped (CO2 budget error), i,k,lchnk=', &
                         i, k, lchnk
          cond_accum(i,k) = 0.99_r8
        endif
        pdel_tmp(i,k) = state%pdel(i,k) * (1.0_r8 - cond_accum(i,k))
        pmid_tmp(i,k) = pint_run + 0.5_r8*pdel_tmp(i,k)
        pint_run = pint_run + pdel_tmp(i,k)
      enddo
    enddo

  enddo    !! end substep loop

  ! diagnostics and the temperature tendency
  do k = 1, pver
    do i = 1, ncol
      cld_rho(i,k)       = state%pmid(i,k) / (rair * tmid_tmp(i,k))*cld_tmp(i,k)
      cld_tend_diag(i,k) = (cld_tmp(i,k) - state%q(i,k,ixcldice_co2)) / dtime
      ptend%s(i,k)       = (tmid_tmp(i,k) - state%t(i,k)) * SHR_CONST_CPDAIR / dtime
    enddo
  enddo

  ! The air loses the gas that condensed (and gains what sublimed) in each
  ! layer; every constituent keeps its mass, CLDICE_CO2 at its new value.
  do k = 1, pver
    do i = 1, ncol
      pdel_new(i,k) = state%pdel(i,k) * (1.0_r8 - cond_accum(i,k))
    enddo
  enddo
  call exo_condense_mass_change(state, pbuf, pdel_new, dtime, ptend, cld_basis=cld_tmp)

  ! snowfall to the surface models, as a rate
  do i = 1, ncol
    co2snow(i) = co2_snowfall(i) / dtime
  enddo

  cld_reff(:ncol,:) = cld_reff(:ncol,:)*1.0e6_r8   ! meters to microns (pbuf, for ExoRT)
  call outfld('REI_CO2',              cld_reff,       pcols, lchnk)
  call outfld('CLDICE_CO2_RHO',       cld_rho,        pcols, lchnk)
  call outfld('CO2_SNOWFALL_RATE',    co2snow,        pcols, lchnk)
  call outfld('CLDICE_CO2_TEND',      cld_tend_diag,  pcols, lchnk)
  call outfld('CLDICE_CO2_COND_TEND', cond_tend_diag, pcols, lchnk)
  call outfld('CLDICE_CO2_POT_TEND',  pot_tend_diag,  pcols, lchnk)
  call outfld('CLDICE_CO2_HEAT_TEND', heat_tend_diag, pcols, lchnk)
  call outfld('CLDICE_CO2_SED_TEND',  sed_tend_diag,  pcols, lchnk)
  call outfld('CLDICE_CO2_TEMP_TEND', temp_tend_diag, pcols, lchnk)
  call outfld('CLDICE_CO2_PVEL',      cld_pvel,       pcols, lchnk)
  call outfld('CLDICE_CO2_VFALL',     cld_vfall,      pcols, lchnk)

end subroutine exo_condense_co2


!=======================================================================
subroutine calc_co2_reff(ncol, zm, cld_mass, reff)
!-----------------------------------------------------------------------
! Effective radii of CO2 ice particles [m]
!
  integer,  intent(in) :: ncol
  real(r8), intent(in),  dimension(pcols, pver) :: zm       ! [m] geopotential height at midpoints
  real(r8), intent(in),  dimension(pcols, pver) :: cld_mass ! [kg/kg] CO2 ice mixing ratio
  real(r8), intent(out), dimension(pcols, pver) :: reff     ! [m]

  integer :: i, k

  if (co2_reff_fixed) then
    reff(:,:) = rei_co2_fixed*1.0e-6_r8
  elseif (co2_reff_fixedccn) then
    do i = 1, ncol
      do k = 1, pver
        reff(i,k) = (3._r8 * cld_mass(i,k) /(4._r8*ncloud_co2*SHR_CONST_PI*SHR_CONST_DENSITYCO2ICE))**(1._r8/3._r8)
        reff(i,k) = min(max(reff(i,k),1.e-6_r8),1000.e-6_r8)
      enddo
    enddo
  elseif (co2_reff_scaleheight) then
    do i = 1, ncol
      do k = 1, pver
        reff(i,k) = r0*exp(-zm(i,k)/h0)
      enddo
    enddo
  elseif (co2_reff_scaleheightccn) then
    do i = 1, ncol
      do k = 1, pver
        reff(i,k) = (3._r8 * cld_mass(i,k) /(4._r8*ncloud_co2*exp(-zm(i,k)/h0cn)*SHR_CONST_PI* &
                     SHR_CONST_DENSITYCO2ICE))**(1._r8/3._r8)
        reff(i,k) = min(max(reff(i,k),1.e-6_r8),100.e-6_r8)
      enddo
    enddo
  endif

end subroutine calc_co2_reff


!=======================================================================
subroutine exo_cloud_sediment_vel(ncol, ext_tmid, ext_pmid, ext_cld, ext_reff, vfall_out, cld_pvel_out)
!-----------------------------------------------------------------------
! Stokes fall velocity with a slip correction (the LMD form)
!
  integer,  intent(in) :: ncol
  real(r8), intent(in),  dimension(pcols,pver)  :: ext_tmid      ! temperature (K)
  real(r8), intent(in),  dimension(pcols,pver)  :: ext_pmid      ! midpoint pressure (Pa)
  real(r8), intent(in),  dimension(pcols,pver)  :: ext_cld       ! CO2 ice (kg/kg)
  real(r8), intent(in),  dimension(pcols,pver)  :: ext_reff      ! effective radius [m]
  real(r8), intent(out), dimension(pcols,pver)  :: vfall_out     ! fall velocity [m/s]
  real(r8), intent(out), dimension(pcols,pverp) :: cld_pvel_out  ! fall velocity at interfaces (Pa/s)

  integer  :: i, k
  real(r8), parameter :: visc   = 1.e-5_r8     ! viscosity of CO2 (kg/m/s)
  real(r8), parameter :: molrad = 2.2e-10_r8   ! effective molecular radius (m)
  real(r8) :: vfall, a, b, rho

  vfall_out(:,:)    = 0.0_r8
  cld_pvel_out(:,:) = 0.0_r8

  b = (2._r8/9._r8) * SHR_CONST_DENSITYCO2ICE * SHR_CONST_G / visc
  a = 0.707_r8*SHR_CONST_RGAS/(4._r8*SHR_CONST_PI*molrad**2*SHR_CONST_AVOGAD)

  do k = 1, pver
    do i = 1, ncol
      if (ext_cld(i,k) > 0._r8) then
        rho   = ext_pmid(i,k) / (rair * ext_tmid(i,k))
        vfall = b*ext_reff(i,k)**2 * (1._r8 + 1.333_r8 * (a*ext_tmid(i,k)/ext_pmid(i,k))/ext_reff(i,k))
        vfall_out(i,k)      = vfall
        cld_pvel_out(i,k+1) = vfall * rho * SHR_CONST_G       ! m/s to Pa/s
      endif
    end do
  end do

end subroutine exo_cloud_sediment_vel


!=======================================================================
subroutine exo_cloud_sediment_tend(ncol, dtime, ext_pint, ext_pdel, ext_cld, &
                                   ext_cld_pvel, sed_tend, sf_tend, fxcld_in)
!-----------------------------------------------------------------------
! Sedimentation of CO2 ice, adapted from cld_sediment_tend in pkg_cld_sediment.
! All ice that falls into a layer stays as ice there (no evaporation into
! clear air); sublimation is handled by the condensation step.
!
  use pkg_cld_sediment, only: getflx

  integer,  intent(in)  :: ncol
  real(r8), intent(in)  :: dtime                                 ! step (s)
  real(r8), intent(in),  dimension(pcols,pverp) :: ext_pint      ! interface pressures (Pa)
  real(r8), intent(in),  dimension(pcols,pver)  :: ext_pdel      ! layer thickness (Pa)
  real(r8), intent(in),  dimension(pcols,pver)  :: ext_cld       ! CO2 ice (kg/kg)
  real(r8), intent(in),  dimension(pcols,pverp) :: ext_cld_pvel  ! fall velocity at interfaces (Pa/s)
  real(r8), intent(out), dimension(pcols,pver)  :: sed_tend      ! tendency [kg/kg/s]
  real(r8), intent(out), dimension(pcols)       :: sf_tend       ! flux to the ground [kg/m2/s]
  real(r8), intent(out), dimension(pcols,pver)  :: fxcld_in      ! flux into layer k from above [kg/kg/s]

  real(r8), dimension(pcols,pverp) :: fxcld   ! fluxes at the interfaces (positive down)
  real(r8), parameter :: mxsedfac = 0.99_r8
  integer :: i, k

  fxcld(:ncol,:)    = 0.0_r8
  sed_tend(:ncol,:) = 0.0_r8
  sf_tend(:ncol)    = 0.0_r8
  fxcld_in(:ncol,:) = 0.0_r8

  call getflx(ncol, ext_pint, ext_cld, ext_cld_pvel, dtime, fxcld)

  ! boundaries: nothing enters the top; upstream flux out of the bottom
  do i = 1, ncol
    fxcld(i,1)     = 0._r8
    fxcld(i,pverp) = ext_cld(i,pver) * ext_cld_pvel(i,pverp) * dtime
  end do

  ! no negative fluxes from getflx
  do k = 2, pver
    fxcld(:ncol,k) = max(0._r8, fxcld(:ncol,k))
  end do

  ! flux out of a layer limited to the ice in it (mxsedfac keeps it positive)
  do k = 1, pver
    do i = 1, ncol
      fxcld(i,k+1) = min(fxcld(i,k+1), mxsedfac * ext_cld(i,k) * ext_pdel(i,k))
    end do
  end do

  do k = 1, pver
    do i = 1, ncol
      sed_tend(i,k) = (fxcld(i,k) - fxcld(i,k+1)) / (dtime * ext_pdel(i,k))
      fxcld_in(i,k) = fxcld(i,k) / (dtime * ext_pdel(i,k))
    end do
  end do

  ! flux out the bottom, Pa -> kg/m2/s
  sf_tend(:ncol) = fxcld(:ncol,pverp) / (dtime*SHR_CONST_G)

end subroutine exo_cloud_sediment_tend

end module exo_condense_mod
