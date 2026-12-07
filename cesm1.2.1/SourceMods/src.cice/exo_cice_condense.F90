module exo_cice_condense
!-----------------------------------------------------------------------
! CO2 frost on sea ice (EXOCAM2_PLAN.md Phase 3b).
!
! A thin adapter around shr_condense_co2_frost (src.share/shr_condense_mod),
! the routine every surface model calls, which decides the mass budget, as
! exo_clm_condense does for the land. This module owns the frost reservoir on
! the ice, its restart field and the ice's three coupler fields:
!   Faxa_co2snow (in)   CO2 snowfall from the atmosphere (kg/m2/s)
!   Faii_co2dep  (out)  CO2 deposited as frost (+) or sublimated (-), per unit
!                       ice area (kg/m2/s)
!   Si_co2frost  (out)  CO2 frost per unit ice area (kg/m2)
! Active only with do_exo_condense_co2.
!
! The reservoir is one value per grid cell, co2frost, held per unit CELL area:
! it is the same frost per unit ice area on every thickness category. Kept per
! cell area, it needs nothing when the ice area changes (growth, melt, the
! ITD): the frost spreads over new ice and gathers onto the ice that remains.
! The exports divide by the ice fraction the coupler merges them with (ailohi),
! so the merged values are the cell's own. Frost on a cell whose ice vanishes
! entirely cannot be exported (the coupler weights ice fields by an ice
! fraction of zero): it stays in co2frost, unseen by the atmosphere's budget,
! until ice returns, and each such event is written to the ice log. It needs a
! surface below the CO2 frost point to melt away within one step.
!
! The update runs once per ice step, after step_therm2 (so on the ice area the
! coupler will see) and before coupling_prep. CICE takes one step per coupling
! interval, so the snowfall imported is laid down once and the deposition of
! the step is the interval's.
!
! On each category the frost is an enthalpy buffer on the top layer (snow if
! deeper than hs_min, else the top ice layer), as on the land: the energy
! needed to bring that layer to the CO2 frost point, E = cv1*(tcond - T1), is
! the residual passed to the shared routine. The layer's enthalpy then gains
! the latent heat L*dmass, which is the exact energy change, and its new
! temperature becomes the category's surface temperature. cv1 is the layer's
! heat capacity at T1 (with the brine term for saline ice), so with brine the
! layer lands near, not exactly on, tcond; mass and energy are exact either
! way.
!
! Surface properties (2026-12-06), as on the land: over the frost-covered
! fraction c = shr_condense_frost_cover(frost per unit ice area, iceruf) (the
! shared rule, half cover at 10*iceruf = 5 mm, CICE's own snowpatch) the ice
! takes the frost albedo (exo_co2_alvis/alnir) and emissivity (exo_co2_emis).
! exo_cice_frost_cover and exo_cice_frost_emis fill one block's arrays; CICE's
! shortwave (ice_shortwave: compute_albedos, absorbed_solar) and surface
! longwave (ice_therm_vertical: surface_fluxes) take them as optional
! arguments from step_radiation_iblk, init_shortwave and step_therm1_iblk.
! The frost is one value per cell, so c is the same on every category.
! Not applied on ice: the frost's heat capacity (while frost lies, the adapter
! holds the surface at the frost point, so it would change only at the frost
! point's drift with surface pressure, and CICE's heat solver has no frost
! layer to carry it), and the frost's insulation (deferred: thick frost on
! thin ice only; it needs CICE's conductivities).
!-----------------------------------------------------------------------
  use ice_kinds_mod
  use exoplanet_mod, only : do_exo_condense_co2, exo_co2vmr

  implicit none
  private
  save

  public :: exo_cice_condense_alloc    ! allocate (idempotent); from the restart read and the import
  public :: exo_cice_condense_import   ! read the snowfall and surface pressure (from ice_import_mct)
  public :: exo_cice_co2frost          ! the step's frost update (from ice_run_mct)
  public :: exo_cice_condense_export   ! one cell's exports (from ice_export_mct)
  public :: exo_cice_condense_sent     ! after the export: the deposition count restarts
  public :: exo_cice_frost_cover       ! one block's frost-covered fraction (albedo)
  public :: exo_cice_frost_emis        ! one block's surface emissivity (longwave)

  real (kind=dbl_kind), public, allocatable :: co2frost(:,:,:)   ! CO2 frost per unit cell area (kg/m2), restart
  real (kind=dbl_kind), allocatable :: co2snow(:,:,:)            ! imported CO2 snowfall (kg/m2/s)
  real (kind=dbl_kind), allocatable :: pbot(:,:,:)               ! imported bottom-level pressure (Pa)
  real (kind=dbl_kind), allocatable :: co2dep_acc(:,:,:)         ! deposition since the last export, per cell area (kg/m2)
  real (kind=dbl_kind) :: dt_cpl = 0._dbl_kind                   ! the step that produced co2dep_acc (s)
  integer :: index_x2i_Faxa_co2snow = 0
  integer :: index_i2x_Faii_co2dep  = 0
  integer :: index_i2x_Si_co2frost  = 0
  integer :: n_orphan_msgs = 0

!=======================================================================
contains
!=======================================================================

  subroutine exo_cice_condense_alloc()
    use ice_blocks,      only : nx_block, ny_block
    use ice_domain_size, only : max_blocks
    use ice_constants,   only : c0
    if (.not. do_exo_condense_co2) return
    if (allocated(co2frost)) return
    allocate(co2frost  (nx_block,ny_block,max_blocks)); co2frost   = c0
    allocate(co2snow   (nx_block,ny_block,max_blocks)); co2snow    = c0
    allocate(pbot      (nx_block,ny_block,max_blocks)); pbot       = c0
    allocate(co2dep_acc(nx_block,ny_block,max_blocks)); co2dep_acc = c0
  end subroutine exo_cice_condense_alloc

  !-----------------------------------------------------------------------

  subroutine exo_cice_condense_import(x2i)
    ! After ice_import_mct's own loop, in the same cell order.
    use mct_mod,     only : mct_aVect, mct_aVect_indexRA
    use ice_blocks,  only : block, get_block
    use ice_domain,  only : nblocks, blocks_ice
    type(mct_aVect), intent(in) :: x2i
    type(block) :: this_block
    integer :: i, j, iblk, n, ipbot

    if (.not. do_exo_condense_co2) return
    call exo_cice_condense_alloc()
    if (index_x2i_Faxa_co2snow == 0) &
       index_x2i_Faxa_co2snow = mct_aVect_indexRA(x2i,'Faxa_co2snow')
    ipbot = mct_aVect_indexRA(x2i,'Sa_pbot')

    n = 0
    do iblk = 1, nblocks
       this_block = get_block(blocks_ice(iblk),iblk)
       do j = this_block%jlo, this_block%jhi
       do i = this_block%ilo, this_block%ihi
          n = n + 1
          co2snow(i,j,iblk) = max(x2i%rAttr(index_x2i_Faxa_co2snow,n), 0._dbl_kind)
          pbot(i,j,iblk)    = x2i%rAttr(ipbot,n)
       enddo
       enddo
    enddo

  end subroutine exo_cice_condense_import

  !-----------------------------------------------------------------------

  subroutine exo_cice_co2frost(dt)
    ! The step's frost update: after step_therm2, before coupling_prep.
    use ice_blocks,         only : block, get_block
    use ice_domain,         only : nblocks, blocks_ice
    use ice_domain_size,    only : ncat, nilyr, nslyr
    use ice_state,          only : aicen, vicen, vsnon, eicen, esnon, trcrn, trcr, aice, nt_Tsfc
    use ice_itd,            only : ilyr1, slyr1
    use ice_grid,           only : tmask
    use ice_constants,      only : c0, c1, c2, c4, puny, rhos, rhoi, cp_ice, cp_ocn, Lfresh, Tffresh
    use ice_therm_vertical, only : Tmlt, heat_capacity, hs_min
    use ice_fileunits,      only : nu_diag
    use ice_exit,           only : abort_ice
    use shr_const_mod,      only : SHR_CONST_CO2LATSUB
    use shr_condense_mod,   only : get_condense_temp, shr_condense_co2_frost, igCO2

    real (kind=dbl_kind), intent(in) :: dt

    type(block) :: this_block
    integer  :: i, j, iblk, n, k
    real (kind=dbl_kind) :: aeff, wsum, w, f, snow, tcond, frost_cell, dep_cell, tsum
    real (kind=dbl_kind) :: q, t1, cv1, h, eresid, frost_new, dmass, lh, tnew
    logical  :: on_snow, atfp, changed

    if (.not. do_exo_condense_co2) return
    if (.not. heat_capacity) call abort_ice('exo_cice_co2frost: CO2 frost on sea ice needs heat_capacity = .true.')
    call exo_cice_condense_alloc()
    dt_cpl = dt

    do iblk = 1, nblocks
       this_block = get_block(blocks_ice(iblk),iblk)
       do j = this_block%jlo, this_block%jhi
       do i = this_block%ilo, this_block%ihi
          if (.not. tmask(i,j,iblk)) cycle

          aeff = min(aice(i,j,iblk), c1)           ! the ice fraction the coupler sees (ailohi)
          wsum = c0
          do n = 1, ncat
             if (aicen(i,j,n,iblk) > puny) wsum = wsum + aicen(i,j,n,iblk)
          enddo
          if (aeff <= c0 .or. wsum <= c0) then
             ! no ice: snowfall here is the open ocean's; frost already here waits for ice
             if (co2frost(i,j,iblk) > c0 .and. n_orphan_msgs < 20) then
                n_orphan_msgs = n_orphan_msgs + 1
                write(nu_diag,*) 'exo_cice_co2frost: ice gone under CO2 frost, held until ice returns (kg/m2):', &
                     co2frost(i,j,iblk), ' at i,j,iblk ', i, j, iblk
             endif
             cycle
          endif

          f    = co2frost(i,j,iblk)/aeff           ! frost per unit ice area, every category
          snow = co2snow(i,j,iblk)*dt              ! snowfall per unit ice area this step
          call get_condense_temp(igCO2, pbot(i,j,iblk)*exo_co2vmr, tcond)

          frost_cell = c0
          dep_cell   = c0
          tsum       = c0
          changed    = .false.
          do n = 1, ncat
             if (aicen(i,j,n,iblk) <= puny) cycle
             w = aicen(i,j,n,iblk)/wsum*aeff       ! this category's share of the cell

             ! top layer temperature (C) and heat capacity (J/m2/K, per unit ice area)
             on_snow = vsnon(i,j,n,iblk)/aicen(i,j,n,iblk) > hs_min
             if (on_snow) then
                k   = slyr1(n)
                h   = vsnon(i,j,n,iblk)/aicen(i,j,n,iblk)/real(nslyr,dbl_kind)
                q   = esnon(i,j,k,iblk)*real(nslyr,dbl_kind)/vsnon(i,j,n,iblk)
                t1  = (Lfresh + q/rhos)/cp_ice
                cv1 = rhos*cp_ice*h
             else if (vicen(i,j,n,iblk) > puny) then
                k   = ilyr1(n)
                h   = vicen(i,j,n,iblk)/aicen(i,j,n,iblk)/real(nilyr,dbl_kind)
                q   = eicen(i,j,k,iblk)*real(nilyr,dbl_kind)/vicen(i,j,n,iblk)
                t1  = ice_temperature(q, Tmlt(1))
                cv1 = rhoi*(cp_ice - Lfresh*Tmlt(1)/max(t1*t1, puny))*h
             else
                t1  = c0                                 ! no ice volume: no layer to buffer
                cv1 = c0
             endif

             if (cv1 > c0) then
                eresid = cv1*(tcond - (t1 + Tffresh))/dt  ! W/m2 to bring the layer to tcond
                call shr_condense_co2_frost(dt, t1 + Tffresh, tcond, eresid, f, snow, &
                                            frost_new, dmass, lh, atfp)
             else
                dmass = c0                                ! no layer to buffer: the frost just lies
                frost_new = f + snow
             endif

             if (dmass /= c0) then
                ! the layer gains the latent heat; its new temperature is the surface's
                if (on_snow) then
                   esnon(i,j,k,iblk) = esnon(i,j,k,iblk) + aicen(i,j,n,iblk)*SHR_CONST_CO2LATSUB*dmass
                   q    = esnon(i,j,k,iblk)*real(nslyr,dbl_kind)/vsnon(i,j,n,iblk)
                   tnew = (Lfresh + q/rhos)/cp_ice
                else
                   eicen(i,j,k,iblk) = eicen(i,j,k,iblk) + aicen(i,j,n,iblk)*SHR_CONST_CO2LATSUB*dmass
                   q    = eicen(i,j,k,iblk)*real(nilyr,dbl_kind)/vicen(i,j,n,iblk)
                   tnew = ice_temperature(q, Tmlt(1))
                endif
                trcrn(i,j,nt_Tsfc,n,iblk) = min(tnew, c0)
                changed = .true.
             endif

             frost_cell = frost_cell + w*frost_new
             dep_cell   = dep_cell   + w*dmass
             tsum       = tsum + aicen(i,j,n,iblk)*trcrn(i,j,nt_Tsfc,n,iblk)
          enddo

          co2frost(i,j,iblk)   = frost_cell
          co2dep_acc(i,j,iblk) = co2dep_acc(i,j,iblk) + dep_cell
          if (changed) trcr(i,j,nt_Tsfc,iblk) = tsum/wsum   ! the aggregate surface temperature (area weighted)
       enddo
       enddo
    enddo

  contains

    real (kind=dbl_kind) function ice_temperature(qin, tm)
      ! Ice temperature (C) from enthalpy (J/m3), as CICE's init_vertical_profile
      real (kind=dbl_kind), intent(in) :: qin, tm
      real (kind=dbl_kind) :: aa1, bb1, cc1
      if (tm < c0) then
         aa1 = cp_ice
         bb1 = (cp_ocn - cp_ice)*tm - qin/rhoi - Lfresh
         cc1 = Lfresh*tm
         ice_temperature = (-bb1 - sqrt(bb1*bb1 - c4*aa1*cc1))/(c2*aa1)
      else
         ice_temperature = (Lfresh + qin/rhoi)/cp_ice
      endif
    end function ice_temperature

  end subroutine exo_cice_co2frost

  !-----------------------------------------------------------------------

  subroutine exo_cice_condense_export(i2x, n, i, j, iblk, ailohi)
    ! One cell's exports, per unit ice area; only where the ice exports at all
    ! (tmask and ailohi > 0).
    use mct_mod, only : mct_aVect, mct_aVect_indexRA
    type(mct_aVect),      intent(inout) :: i2x
    integer,              intent(in)    :: n, i, j, iblk
    real (kind=dbl_kind), intent(in)    :: ailohi

    if (.not. do_exo_condense_co2) return
    call exo_cice_condense_alloc()
    if (index_i2x_Faii_co2dep == 0) then
       index_i2x_Faii_co2dep = mct_aVect_indexRA(i2x,'Faii_co2dep')
       index_i2x_Si_co2frost = mct_aVect_indexRA(i2x,'Si_co2frost')
    endif
    i2x%rAttr(index_i2x_Si_co2frost,n) = co2frost(i,j,iblk)/ailohi
    if (dt_cpl > 0._dbl_kind) then
       i2x%rAttr(index_i2x_Faii_co2dep,n) = co2dep_acc(i,j,iblk)/(dt_cpl*ailohi)
    else
       i2x%rAttr(index_i2x_Faii_co2dep,n) = 0._dbl_kind
    endif
  end subroutine exo_cice_condense_export

  !-----------------------------------------------------------------------

  subroutine exo_cice_condense_sent()
    if (.not. do_exo_condense_co2) return
    if (allocated(co2dep_acc)) co2dep_acc = 0._dbl_kind
  end subroutine exo_cice_condense_sent

  !-----------------------------------------------------------------------

  subroutine exo_cice_frost_cover(iblk, fcov)
    ! Fraction of the ice under CO2 frost in block iblk (0 where no frost or
    ! no ice, and with the flag off). The same on every category.
    use ice_blocks,       only : nx_block, ny_block
    use ice_state,        only : aice
    use ice_constants,    only : c0, c1, puny, iceruf
    use shr_condense_mod, only : shr_condense_frost_cover
    integer,              intent(in)  :: iblk
    real (kind=dbl_kind), intent(out) :: fcov(nx_block,ny_block)
    integer :: i, j

    fcov(:,:) = c0
    if (.not. do_exo_condense_co2) return
    if (.not. allocated(co2frost)) return
    do j = 1, ny_block
    do i = 1, nx_block
       if (co2frost(i,j,iblk) > c0 .and. aice(i,j,iblk) > puny) &
          fcov(i,j) = shr_condense_frost_cover(co2frost(i,j,iblk)/min(aice(i,j,iblk), c1), iceruf)
    enddo
    enddo
  end subroutine exo_cice_frost_cover

  !-----------------------------------------------------------------------

  subroutine exo_cice_frost_emis(iblk, emis)
    ! Surface emissivity in block iblk: CICE's own (ice_constants emissivity),
    ! blended with exo_co2_emis over the frost-covered fraction.
    use ice_blocks,    only : nx_block, ny_block
    use ice_constants, only : c0, c1, emissivity
    use exoplanet_mod, only : exo_co2_emis
    integer,              intent(in)  :: iblk
    real (kind=dbl_kind), intent(out) :: emis(nx_block,ny_block)
    real (kind=dbl_kind) :: fcov(nx_block,ny_block)
    integer :: i, j

    emis(:,:) = emissivity
    if (.not. do_exo_condense_co2) return
    call exo_cice_frost_cover(iblk, fcov)
    do j = 1, ny_block
    do i = 1, nx_block
       if (fcov(i,j) > c0) emis(i,j) = (c1 - fcov(i,j))*emissivity + fcov(i,j)*exo_co2_emis
    enddo
    enddo
  end subroutine exo_cice_frost_emis

end module exo_cice_condense
