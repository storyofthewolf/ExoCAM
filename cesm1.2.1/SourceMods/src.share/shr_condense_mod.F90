module shr_condense_mod
!------------------------------------------------------------------------------
! Shared condensation physics, compiled into every component.
!
!   get_condense_temp       frost-point curve of a condensing gas
!   shr_condense_co2_frost  CO2 frost update for one surface point
!   shr_condense_frost_cover fraction of a surface under CO2 frost
!
! The frost update is the one place the surface CO2 mass budget is decided.
! Each surface model (CLM; later docn, cice) keeps its own frost reservoir and
! restart, supplies its own energy terms, and calls shr_condense_co2_frost.
! The routine guarantees, for every call:
!
!   frost_new = frost_old + snow + dmass        (exactly)
!   frost_new >= 0                              (never sublimates absent frost)
!   lh_flux   = SHR_CONST_CO2LATSUB * dmass / dtime
!
! dmass is the gas exchanged with the atmosphere this step (+ = deposited from
! the atmosphere, - = sublimated into it). It excludes snowfall: CO2 snow left
! the gas phase where it condensed in the atmosphere and arrives here as ice.
!
! AUTHOR: Wolf, E.T. 11/18/2020 (frost-point curve)
!         ExoCAM 2.0, 2026-12-02 (frost update; EXOCAM2_PLAN.md Phase 3b)
!------------------------------------------------------------------------------

  use shr_kind_mod,   only: r8 => shr_kind_r8
  use exoplanet_mod,  only: exo_co2latsub, exo_densityco2fr

  implicit none
  private
  save

  integer, parameter, public :: igCO2 = 1

  public :: get_condense_temp
  public :: shr_condense_co2_frost
  public :: shr_condense_frost_cover

!==============================================================================
contains
!==============================================================================

  subroutine get_condense_temp(gas_index, pressure, tcond)
    ! Frost point of a condensing gas, for clouds and for the surface.
    ! pressure is the partial pressure of that gas (Pa).

    integer,  intent(in)  :: gas_index   ! which gas condenses (igCO2)
    real(r8), intent(in)  :: pressure    ! partial pressure of the gas (Pa)
    real(r8), intent(out) :: tcond       ! condensation temperature (K)

    if (gas_index .eq. igCO2) then
       ! CO2 frost point, from the Mars book (Kieffer et al. 1992), ch. 27,
       ! p. 959 (James et al.)
       tcond = 3182.48_r8 / (23.3494_r8 - log(0.01_r8*pressure))

       ! Alternative, Fanale et al. (1982):
       !if (pressure .lt. 518000.0_r8) then   ! below the CO2 triple point
       !   tcond = (-3167.8_r8)/(log(0.01_r8*pressure) - 23.23_r8)
       !else
       !   tcond = 684.2_r8 - 92.3_r8*log(pressure) + 4.32_r8*log(pressure)**2
       !endif
    endif

    ! Add other condensing gases here as needed.

  end subroutine get_condense_temp

  !----------------------------------------------------------------------------

  subroutine shr_condense_co2_frost(dtime, tsfc, tcond, eresid, frost_old, snow, &
                                    frost_new, dmass, lh_flux, at_frost_point)
    ! CO2 frost update for one surface point over one step.
    !
    ! The caller computes eresid, the energy its surface loses per unit area
    ! with its top held at the frost point tcond: absorbed solar, the net
    ! longwave at tcond, sensible heat and conduction from below, in its own
    ! terms. Positive eresid deposits frost; negative eresid sublimates it.
    !
    ! Frost exchange happens when the surface is below the frost point, or
    ! when frost (including this step's snowfall) is present. Sublimation is
    ! capped at the frost available; whatever energy is left over warms the
    ! surface through the caller's own energy balance (at_frost_point false).
    !
    ! at_frost_point: frost remains, so the caller holds its surface at tcond.

    real(r8), intent(in)  :: dtime        ! step (s)
    real(r8), intent(in)  :: tsfc         ! surface temperature before the update (K)
    real(r8), intent(in)  :: tcond        ! CO2 frost point at the surface (K)
    real(r8), intent(in)  :: eresid       ! surface energy loss at tcond (W/m2)
    real(r8), intent(in)  :: frost_old    ! frost before this step (kg/m2), >= 0
    real(r8), intent(in)  :: snow         ! CO2 snowfall this step (kg/m2), >= 0
    real(r8), intent(out) :: frost_new    ! frost after this step (kg/m2)
    real(r8), intent(out) :: dmass        ! gas exchanged with the atmosphere (kg/m2)
    real(r8), intent(out) :: lh_flux      ! latent heat released into the surface (W/m2)
    logical,  intent(out) :: at_frost_point

    real(r8) :: avail                     ! frost available to sublimate (kg/m2)

    avail = frost_old + snow

    if (tsfc < tcond .or. avail > 0.0_r8) then
       dmass = dtime * eresid / exo_co2latsub
       if (dmass < -avail) dmass = -avail    ! cannot sublimate absent frost
       frost_new = avail + dmass             ! exactly 0 when capped
    else
       dmass     = 0.0_r8                    ! warm and bare: nothing to do
       frost_new = avail
    endif

    lh_flux        = exo_co2latsub * dmass / dtime
    at_frost_point = frost_new > 0.0_r8

  end subroutine shr_condense_co2_frost

!==============================================================================

  real(r8) elemental function shr_condense_frost_cover(frost, z0)
    ! Fraction of a surface under CO2 frost, d/(d + 10*z0): d the frost depth
    ! (frost/exo_densityco2fr), z0 the bare surface's roughness length (CLM's
    ! zlnd on soil, CICE's iceruf on sea ice). CLM 4.0's old snow-cover form;
    ! half cover at d = 10*z0. One rule for every surface.
    real(r8), intent(in) :: frost   ! frost per unit area of the surface (kg/m2)
    real(r8), intent(in) :: z0      ! roughness length of the bare surface (m)
    real(r8) :: d
    d = frost/exo_densityco2fr
    shr_condense_frost_cover = d/(d + 10._r8*z0)
  end function shr_condense_frost_cover

!==============================================================================
end module shr_condense_mod
