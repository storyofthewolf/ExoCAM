module exo_clm_condense
!-----------------------------------------------------------------------
! The land model's CO2 surface frost (EXOCAM2_PLAN.md Phase 3b).
!
! A thin adapter around shr_condense_co2_frost (src.share/shr_condense_mod),
! the routine every surface model calls, which decides the mass budget.
! This module owns the land's frost reservoir, its restart and history, and
! the land's three coupler fields:
!   forc_co2snow (gridcell, in)  CO2 snowfall from the atmosphere (kg/m2/s)
!   co2dep       (column, out)   CO2 deposited as frost (+) or sublimated (-) (kg/m2/s)
!   co2frost     (column, out)   CO2 frost (kg/m2)
! Active only with do_exo_condense_co2. Lakes and urban columns get no frost.
!
! Through the coupler the exchange is counted in mass per coupling interval,
! so each kilogram crosses once however many steps CLM takes in an interval
! (two in the first interval of a startup or hybrid run: nstep 0 and 1). An
! import's snowfall becomes co2snow_pend (rate x interval), laid down by the
! interval's first step only; the deposition of every step in the interval
! adds up in co2dep_acc and is exported as co2dep_acc / interval
! (exo_clm_condense_import, exo_clm_condense_gcell, exo_clm_condense_sent,
! called from lnd_comp_mct).
!
! The frost is an enthalpy buffer on the top soil (or snow) layer. After
! CLM's own temperature solve, the energy needed to bring that layer to the
! CO2 frost point, E = cv1*(tcond - T1), is the residual passed to the shared
! routine: E > 0 deposits frost, E < 0 sublimates it. The layer ends at
!   T1 = tcond - (E - L*dmass)/cv1
! which is tcond while frost remains, and above it by whatever energy was
! left once the frost ran out. Mass and energy both close exactly.
!
! Frost surface properties (EXOCAM2_PLAN.md Phase 3b, owner 2026-12-02: core
! v2, nothing Mars-specific). Cover fraction f = d/(d + 10*zlnd), d the frost
! depth (CLM 4.0's old snow-cover form; half cover at 10 cm). Over the covered
! fraction the ground takes the frost albedo (exo_co2_alvis/alnir) and
! emissivity (exo_co2_emis). The frost's heat capacity joins the top layer
! (in SoilThermProp and in the enthalpy buffer above, so energy still
! closes); deeper than exo_co2ice_thick, the top layer conducts like CO2 ice
! (k = TI**2/(rho*c), from exo_co2ice_ti, exo_densityco2fr, exo_cpco2ice).
!
! Replaces the 1.x experimental/co2condense exo_clm_co2srfice, which used
! pft fluxes, overwrote the column value per pft, and could create CO2 by
! sublimating frost that did not exist.
!-----------------------------------------------------------------------
  use shr_kind_mod,  only : r8 => shr_kind_r8
  use exoplanet_mod, only : do_exo_condense_co2, exo_co2vmr, exo_densityco2fr, exo_cpco2ice, &
                            exo_co2ice_ti, exo_co2ice_thick, exo_co2_alvis, exo_co2_alnir, exo_co2_emis

  implicit none
  private
  save

  public :: exo_clm_condense_init      ! allocate, history fields (from iniTimeConst)
  public :: exo_clm_co2frost           ! the step's frost update (from clm_driver)
  public :: exo_clm_condense_restart   ! restart define/read/write (from restFileMod)
  public :: exo_clm_condense_gcell     ! gridcell values for the coupler (from lnd_export_mct)
  public :: exo_clm_condense_import    ! after each import: the interval's snowfall (from lnd_run_mct)
  public :: exo_clm_condense_sent      ! after each export: the deposition count restarts (from lnd_run_mct)
  public :: exo_clm_frost_albedo       ! frost over the ground albedo (from SurfaceAlbedo)
  public :: exo_clm_frost_emissivity   ! frost over the ground emissivity (from Biogeophysics1)
  public :: exo_clm_frost_thk          ! deep frost conducts like CO2 ice (from SoilThermProp)
  public :: exo_clm_frost_cv           ! frost heat capacity in the top layer (from SoilThermProp)

  real(r8), public, pointer :: forc_co2snow(:) => null()   ! gridcell: CO2 snowfall (kg/m2/s)
  real(r8), public, pointer :: co2frost(:)     => null()   ! column:   CO2 frost (kg/m2)
  real(r8), public, pointer :: co2dep(:)       => null()   ! column:   CO2 deposited (+) / sublimated (-) (kg/m2/s)
  real(r8),         pointer :: co2_lhflx(:)    => null()   ! column:   latent heat released into the surface (W/m2)
  real(r8),         pointer :: frac_co2(:)     => null()   ! column:   fraction of the ground under frost
  real(r8),         pointer :: co2snow_pend(:) => null()   ! gridcell: imported snowfall not yet laid down (kg/m2)
  real(r8),         pointer :: co2dep_acc(:)   => null()   ! column:   deposition since the last export (kg/m2)
  real(r8) :: rcpl_dt = 0._r8                              ! 1 / land coupling interval (1/s); 0 before the first import

!=======================================================================
contains
!=======================================================================

  subroutine exo_clm_condense_init()
    ! Allocate the reservoir and register its history fields. Called at the
    ! end of iniTimeConst, before hist_initFlds and the restart read.
    use decompMod,  only : get_proc_bounds
    use histFileMod, only : hist_addfld1d

    integer :: begg, endg, begc, endc

    if (.not. do_exo_condense_co2) return

    call get_proc_bounds(begg, endg, begc=begc, endc=endc)
    allocate(forc_co2snow(begg:endg)); forc_co2snow(:) = 0._r8
    allocate(co2frost(begc:endc));     co2frost(:)     = 0._r8
    allocate(co2dep(begc:endc));       co2dep(:)       = 0._r8
    allocate(co2_lhflx(begc:endc));    co2_lhflx(:)    = 0._r8
    allocate(frac_co2(begc:endc));     frac_co2(:)     = 0._r8
    allocate(co2snow_pend(begg:endg)); co2snow_pend(:) = 0._r8
    allocate(co2dep_acc(begc:endc));   co2dep_acc(:)   = 0._r8

    call hist_addfld1d(fname='CO2FROST', units='kg/m^2', avgflag='A', &
         long_name='CO2 surface frost', ptr_col=co2frost)
    call hist_addfld1d(fname='CO2DEP', units='kg/m^2/s', avgflag='A', &
         long_name='CO2 deposited as frost (+) or sublimated (-)', ptr_col=co2dep)
    call hist_addfld1d(fname='CO2_LHFLX', units='W/m^2', avgflag='A', &
         long_name='latent heat of CO2 frost released into the surface', ptr_col=co2_lhflx)
    call hist_addfld1d(fname='CO2SNOW', units='kg/m^2/s', avgflag='A', &
         long_name='CO2 snowfall from the atmosphere', ptr_gcell=forc_co2snow)
    call hist_addfld1d(fname='FCO2', units='unitless', avgflag='A', &
         long_name='fraction of the ground under CO2 frost', ptr_col=frac_co2)

  end subroutine exo_clm_condense_init

  !-----------------------------------------------------------------------

  subroutine exo_clm_co2frost(num_nolakec, filter_nolakec)
    ! The step's frost update, after the soil temperature solve
    ! (Biogeophysics2) and the lake hydrology.
    use clmtype
    use clm_atmlnd,       only : clm_a2l
    use clm_varcon,       only : cpice, cpliq, istsoil, istcrop, istice, istice_mec, istwet
    use clm_time_manager, only : get_step_size
    use shr_const_mod,    only : SHR_CONST_CO2LATSUB
    use shr_condense_mod, only : get_condense_temp, shr_condense_co2_frost, igCO2

    integer, intent(in) :: num_nolakec
    integer, intent(in) :: filter_nolakec(:)

    integer  :: fc, c, g, l, j
    real(r8) :: dtime, tcond, cv1, t1, eresid, snow, frost_new, dmass, lh
    logical  :: atfp

    if (.not. do_exo_condense_co2) return

    dtime = real(get_step_size(), r8)

    do fc = 1, num_nolakec
       c = filter_nolakec(fc)
       l = col%landunit(c)
       g = col%gridcell(c)
       co2dep(c)    = 0._r8
       co2_lhflx(c) = 0._r8
       if (lun%itype(l) /= istsoil .and. lun%itype(l) /= istcrop .and. lun%itype(l) /= istwet .and. &
           lun%itype(l) /= istice  .and. lun%itype(l) /= istice_mec) cycle   ! urban: no frost

       call get_condense_temp(igCO2, clm_a2l%forc_pbot(g)*exo_co2vmr, tcond)

       ! top layer (snow if any, else soil): heat capacity as in SoilThermProp
       j  = cps%snl(c) + 1
       t1 = ces%t_soisno(c,j)
       cv1 = cws%h2osoi_ice(c,j)*cpice + cws%h2osoi_liq(c,j)*cpliq
       if (j >= 1 .and. (lun%itype(l) == istsoil .or. lun%itype(l) == istcrop)) then
          cv1 = cv1 + cps%csol(c,j)*(1._r8 - cps%watsat(c,j))*cps%dz(c,j)
       endif
       if (j == 1 .and. cws%h2osno(c) > 0._r8) cv1 = cv1 + cpice*cws%h2osno(c)
       cv1 = cv1 + exo_cpco2ice*co2frost(c)   ! as exo_clm_frost_cv adds in SoilThermProp
       if (cv1 <= 0._r8) cycle

       eresid = cv1*(tcond - t1)/dtime        ! W/m2 needed to bring the top layer to tcond
       snow   = co2snow_pend(g)               ! kg/m2: the interval's snowfall, on its first step

       call shr_condense_co2_frost(dtime, t1, tcond, eresid, co2frost(c), snow, &
                                   frost_new, dmass, lh, atfp)

       if (t1 < tcond .or. co2frost(c) + snow > 0._r8) then
          ! the frost engaged: the layer ends at tcond, or above it by the
          ! energy left once the frost ran out
          ces%t_soisno(c,j) = tcond - (eresid - lh)*dtime/cv1
          ces%t_grnd(c)     = ces%t_soisno(c,j)
       endif

       co2frost(c)   = frost_new
       co2dep(c)     = dmass/dtime
       co2dep_acc(c) = co2dep_acc(c) + dmass
       co2_lhflx(c)  = lh
       frac_co2(c)   = frost_cover(co2frost(c))
    enddo

    ! the snowfall is laid down once: later steps in the interval get none
    do fc = 1, num_nolakec
       co2snow_pend(col%gridcell(filter_nolakec(fc))) = 0._r8
    enddo

  end subroutine exo_clm_co2frost

  !-----------------------------------------------------------------------

  subroutine exo_clm_condense_import(cpl_dt)
    ! After each import (lnd_run_mct): the imported snowfall rate, over the
    ! land coupling interval cpl_dt (s), is the mass the interval lays down.
    use decompMod, only : get_proc_bounds

    real(r8), intent(in) :: cpl_dt
    integer :: begg, endg

    if (.not. do_exo_condense_co2) return
    call get_proc_bounds(begg, endg)
    rcpl_dt = 1._r8/cpl_dt
    co2snow_pend(begg:endg) = forc_co2snow(begg:endg)*cpl_dt

  end subroutine exo_clm_condense_import

  !-----------------------------------------------------------------------

  subroutine exo_clm_condense_sent()
    ! After the export at the end of lnd_run_mct: the deposition count
    ! starts again for the next interval.
    if (.not. do_exo_condense_co2) return
    co2dep_acc(:) = 0._r8
  end subroutine exo_clm_condense_sent

  !-----------------------------------------------------------------------

  subroutine exo_clm_condense_gcell(g, dep, frost)
    ! Land-area mean of the column fields in gridcell g, for the coupler:
    ! the deposition of the interval so far over the interval (kg/m2/s), and
    ! the frost now (kg/m2).
    use clmtype, only : grc, col

    integer,  intent(in)  :: g
    real(r8), intent(out) :: dep, frost
    integer :: c

    dep = 0._r8
    frost = 0._r8
    if (.not. do_exo_condense_co2) return
    do c = grc%coli(g), grc%colf(g)
       dep   = dep   + co2dep_acc(c)*rcpl_dt*col%wtgcell(c)
       frost = frost + co2frost(c)*col%wtgcell(c)
    enddo

  end subroutine exo_clm_condense_gcell

  !-----------------------------------------------------------------------

  subroutine exo_clm_condense_restart(ncid, flag)
    ! The frost reservoir in the land restart. A restart without CO2FROST
    ! (for example one from a case run without condensation) starts bare.
    use ncdio_pio
    use clmtype,    only : namec
    use spmdMod,    only : masterproc
    use clm_varctl, only : iulog

    type(file_desc_t), intent(inout) :: ncid
    character(len=*),  intent(in)    :: flag
    logical :: readvar

    if (.not. do_exo_condense_co2) return

    if (flag == 'define') then
       call ncd_defvar(ncid=ncid, varname='CO2FROST', xtype=ncd_double, &
            dim1name='column', long_name='CO2 surface frost', units='kg/m^2')
    else if (flag == 'read' .or. flag == 'write') then
       call ncd_io(varname='CO2FROST', data=co2frost, dim1name=namec, &
            ncid=ncid, flag=flag, readvar=readvar)
       if (flag == 'read' .and. .not. readvar) then
          co2frost(:) = 0._r8
          if (masterproc) write(iulog,*) 'exo_clm_condense: no CO2FROST on the restart; frost starts at zero'
       endif
       if (flag == 'read') frac_co2(:) = frost_cover(co2frost(:))
    endif

  end subroutine exo_clm_condense_restart

  !-----------------------------------------------------------------------

  real(r8) elemental function frost_cover(frost)
    ! Fraction of the ground under frost: the shared rule d/(d + 10*zlnd), d the
    ! frost depth (shr_condense_frost_cover; sea ice uses it with iceruf).
    use clm_varcon,       only : zlnd
    use shr_condense_mod, only : shr_condense_frost_cover
    real(r8), intent(in) :: frost          ! kg/m2
    frost_cover = shr_condense_frost_cover(frost, zlnd)
  end function frost_cover

  !-----------------------------------------------------------------------

  subroutine exo_clm_frost_albedo(c, ib, albgrd, albgri, ratio_d, ratio_i)
    ! Frost over the ground albedo of column c, band ib (1 visible, 2 near-IR).
    ! ratio_* = (1 - new albedo)/(1 - old albedo), for rescaling the layer
    ! absorption factors so absorbed solar still matches (CLM's check).
    integer,  intent(in)    :: c, ib
    real(r8), intent(inout) :: albgrd, albgri
    real(r8), intent(out)   :: ratio_d, ratio_i
    real(r8) :: f, af, old

    ratio_d = 1._r8
    ratio_i = 1._r8
    if (.not. do_exo_condense_co2) return
    f = frac_co2(c)
    if (f <= 0._r8) return
    af = exo_co2_alvis
    if (ib == 2) af = exo_co2_alnir
    old = albgrd
    albgrd = (1._r8 - f)*albgrd + f*af
    if (old < 1._r8) ratio_d = (1._r8 - albgrd)/(1._r8 - old)
    old = albgri
    albgri = (1._r8 - f)*albgri + f*af
    if (old < 1._r8) ratio_i = (1._r8 - albgri)/(1._r8 - old)
  end subroutine exo_clm_frost_albedo

  !-----------------------------------------------------------------------

  subroutine exo_clm_frost_emissivity(c, emg)
    ! Frost over the ground emissivity of column c.
    integer,  intent(in)    :: c
    real(r8), intent(inout) :: emg
    if (.not. do_exo_condense_co2) return
    emg = (1._r8 - frac_co2(c))*emg + frac_co2(c)*exo_co2_emis
  end subroutine exo_clm_frost_emissivity

  !-----------------------------------------------------------------------

  subroutine exo_clm_frost_thk(lbc, ubc, num_nolakec, filter_nolakec, thk)
    ! Deeper than exo_co2ice_thick, the top layer conducts like CO2 ice.
    use clmtype,    only : cps
    use clm_varpar, only : nlevsno, nlevgrnd
    integer,  intent(in)    :: lbc, ubc, num_nolakec
    integer,  intent(in)    :: filter_nolakec(:)
    real(r8), intent(inout) :: thk(lbc:ubc,-nlevsno+1:nlevgrnd)
    integer  :: fc, c
    real(r8) :: tk_frost

    if (.not. do_exo_condense_co2) return
    tk_frost = exo_co2ice_ti**2/(exo_densityco2fr*exo_cpco2ice)
    do fc = 1, num_nolakec
       c = filter_nolakec(fc)
       if (co2frost(c)/exo_densityco2fr > exo_co2ice_thick) thk(c,cps%snl(c)+1) = tk_frost
    enddo
  end subroutine exo_clm_frost_thk

  !-----------------------------------------------------------------------

  subroutine exo_clm_frost_cv(lbc, ubc, num_nolakec, filter_nolakec, cv)
    ! The frost's heat capacity joins the top layer.
    use clmtype,    only : cps
    use clm_varpar, only : nlevsno, nlevgrnd
    integer,  intent(in)    :: lbc, ubc, num_nolakec
    integer,  intent(in)    :: filter_nolakec(:)
    real(r8), intent(inout) :: cv(lbc:ubc,-nlevsno+1:nlevgrnd)
    integer :: fc, c

    if (.not. do_exo_condense_co2) return
    do fc = 1, num_nolakec
       c = filter_nolakec(fc)
       cv(c,cps%snl(c)+1) = cv(c,cps%snl(c)+1) + exo_cpco2ice*co2frost(c)
    enddo
  end subroutine exo_clm_frost_cv

end module exo_clm_condense
