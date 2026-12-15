

module exoplanet_mod

!------------------------------------------------------------------------------
! Purpose:  Stores basic exoplanet parameters -- set before compiling
!           These options override any other NCAR switches/options, etc when
!           this package is placed in SourceMods
!------------------------------------------------------------------------------
! NOTES ::

  use shr_kind_mod,    only: r8 => shr_kind_r8

  implicit none
  private
  save

  !! ============== RUN OPTIONS ============== !!
  logical, public, parameter :: do_exo_atmconst = .true.        !! Read gas constituents of atmosphere from this file
                                                                !! Overrides ghg namelist options
  logical, public, parameter :: do_exo_rt = .true.              !! .true. = use correlated-k "exoplanet" RT
  	   	   	     		    		        !! .false. = use CAM4 RT, refer elsewhere for operating
                                                                !! (currently only works for true.  delete option?)
  logical, public, parameter :: do_exo_synchronous = .false.    !! Toggle to synchronous rotation mode
                                                                !! Eventually replace with better orbital computer
  logical, public, parameter :: do_carma_exort = .false.        !! Set to true only if running with the CARMA microphyiscs package
                                                                !! and linking aerosol absorption to ExoRT
  logical, public, parameter :: do_exo_clouds = .true.         !! ExoRT v2 (src.cam.exort): H2O cloud RT on.
                                                                !! .true. reproduces the pre-v2 bundles (always on)
  logical, public, parameter :: do_exo_haze = do_carma_exort   !! ExoRT v2 (src.cam.exort): haze RT iff CARMA runs
  logical, public, parameter :: do_exo_gw = .false.             !! flag to turn on gravity waves.  Note, present gw wave parameterization
                                                                !! does not work for low pressure atmospheres.
  logical, public, parameter :: do_am_fixes = .false.            !! Implements Toniazzo et al. 2020 angular momentum correction in SW transport
                                                                !! and also global angular momentum fixer. Does not include geometric corrections
  logical, public, parameter :: do_am_fix_lbl = .false.          !! Implements Toniazzo et al. 2020 angular momentum level by level correction
                                                                !! instead of spreading over all levels. Needs do_am_fixes = .true. to be active.  Note, this is a new feature and has not been tested extensively.

  real(r8), public, parameter :: exo_convect_plim = 5.0_r8     !! Sets the minimum pressure limit in the convection schemes
                                                                !! Convection will not operate at pressures lower than this
                                                                !! Without ozone, 5 Pa is good.
                                                                !! With ozone, 5 Pa is not stable, use NCAR's original value of 4.e3 (40 mb)

  !! ============== RADIATION OPTIONS  ============== !!
  integer, public, parameter :: exo_rad_step = 3                !! freq. of radiation calc in time steps (positive)
                                                                !! or hours (negative).
  logical, public, parameter :: do_exo_rt_clearsky = .false.    !! Do parallel clearsky radiative calculation for exo rt
                                                                !! Slow, use sparingly
  logical, public, parameter :: do_exo_rt_spectral = .false.    !! collect and output spectrally resolved radiative fluxes
                                                                !!
  !! Radiation  Spectral Band Optimization  !!
  !! if .false. LW and SW streams computed over fill bandpasses
  !! if .true. LW and SW bandpasses reduced to fit SED and assumed Tmax
  logical,  public, parameter :: do_exo_rt_optimize_bands = .true.
  real(r8), public, parameter :: Tmax = 400.          !! Maximum expected temperature for thermal band optimization
  real(r8), public, parameter :: swFluxLimit = 0.999  !! Fraction of stellar flux captured in bands, rescaled
  real(r8), public, parameter :: lwFluxLimit = 0.999  !! Fraction of thermal flux captured in bands, not rescaled

  !! ==============  PLANET PARAMETERS  ============== !!
  !! It is the responsibility of the USER to set geophysical, orbital, and stellar
  !! properties in alignment with their desired experiment.  There is no
  !! trapping to prohibit physical inconsistent combinations of parameters.
  !! It advised to check that your model output incident stellar flux (FDS)
  !! looks correct for your assumed dirunal, and orbital cyclings..
  !!
  !! exo_sdays is the length of the sidereal period in seconds.
  !! exo_ndays is a scaler given in units of Earth days
  !! exo_porb is the orbital period, optional input used to determine
  !! 	      the sidereal period, exo_sdays, for asynchronous rotators
  !!
  !! if (do_exo_synchronous = .true.) synchronous rotation is assumed. The
  !! zenith angle is fixed at 180 deg longitude, and the Coriolis parameter is
  !! set via, exo_sdays [sec] = 86400.0 [sec/Earth day] * exo_ndays [Earth days].
  !! There is no diurnal cycle.
  !!
  !! if (do_exo_synchronous = .false.) non-synchronous rotation occurs.  The
  !! Coriolis parameter is set via exo_sdays [sec], and the diurnal cycle
  !! (length of solar day) is then set explicitly by exo_ndays [Earth days].
  !! Note, that the length of the diurnal period does not equal to the
  !! sidereal period!  Take care in setting exo_ndays and exo_sdays!
  !!
  !! See examples below.

  !! Generic
  real(r8), public, parameter :: exo_planet_radius   = 6.37122e6_R8     !! radius ~ m
  real(r8), public, parameter :: exo_surface_gravity = 9.81_R8          !! gravity ~ m/s^2
  real(r8), public, parameter :: exo_ndays           = 1.00_R8          !! scaler to number of Earth days.
  real(r8), public, parameter :: exo_porb            = 365._R8          !! orbital period, for obliquity cycle, and optionally for exo_sday
  real(r8), public, parameter :: exo_sday            = 86164.0_r8       !! sidereal period Earth
  !real(r8), public, parameter :: exo_sday            = 86400.0_r8 * exo_ndays   !! sidereal period, for synchronous rotator
  !real(r8), public, parameter :: exo_sday            = 86400.0_r8 * exo_ndays / (1._r8 + exo_ndays/exo_porb)  !! sidereal period [sec]

  !! Examples
  !! Earth
  !real(r8), public, parameter :: exo_planet_radius   = 6.37122e6_R8     !! radius ~ m
  !real(r8), public, parameter :: exo_surface_gravity = 9.80616_R8       !! gravity ~ m/s^2
  !real(r8), public, parameter :: exo_ndays           = 1.0_R8           !! scaler to number of Earth days.
  !real(r8), public, parameter :: exo_porb            = 365.0_R8
  !real(r8), public, parameter :: exo_sday            = 86164.0_R8       !! sidereal period [sec], for Earth value = 86164.0

  !! Earth - slow asynchronous rotator
  !real(r8), public, parameter :: exo_planet_radius   = 6.37122e6_R8     !! radius ~ m
  !real(r8), public, parameter :: exo_surface_gravity = 9.80616_R8       !! gravity ~ m/s^2
  !real(r8), public, parameter :: exo_ndays           = 10.0_R8          !! scaler to number of Earth days.
  !real(r8), public, parameter :: exo_porb            = 365.0_R8         !! orbital period
  !real(r8), public, parameter :: exo_sday            = 86400.0_r8 * exo_ndays / (1._r8 + exo_ndays/exo_porb)  !! sidereal period [sec]

  !! Trappist-1e  (Gillon et al. 2017)  --  synchronous rotator
  !real(r8), public, parameter :: exo_planet_radius    = 5.84878e6_R8    !! radius ~ m
  !real(r8), public, parameter :: exo_surface_gravity  = 7.22925_R8      !! gravity ~ m/s^2
  !real(r8), public, parameter :: exo_ndays            = 6.099615_r8               !! scaler to number of Earth days.
  !real(r8), public, parameter :: exo_porb             = exo_ndays                   !! orbital period
  !real(r8), public, parameter :: exo_sday = 86400.0_r8 * exo_ndays      !! sidereal period, synchronous rotator

  !!K2-18b (Benneke et al. 2019) -- assumed tidally locked
  !real(r8), public, parameter :: exo_planet_radius = 1.66e7_R8           !! radius ~ m
  !real(r8), public, parameter :: exo_surface_gravity = 12.4_R8           !! gravity ~ m/s^2
  !real(r8), public, parameter :: exo_ndays = 32.94                       !! scaler to number of Earth days
  !real(r8), public, parameter :: exo_porb = 32.94                        !! orbital period
  !real(r8), public, parameter :: exo_sday = 86400.0_r8 * exo_ndays       !! sidereal period, synchronous rotator

  !!TOI-270d (Van Eylen et al. 2021) -- assumed tidally locked
  ! real(r8), public, parameter :: exo_planet_radius = 1.36e7_R8           !! radius ~ m
  ! real(r8), public, parameter :: exo_surface_gravity = 10.34_R8           !! gravity ~ m/s^2
  ! real(r8), public, parameter :: exo_ndays = 11.38                       !! scaler to number of Earth days
  ! real(r8), public, parameter :: exo_porb = 11.38                        !! orbital period
  ! real(r8), public, parameter :: exo_sday = 86400.0_r8 * exo_ndays       !! sidereal period, synchronous rotator

  !! ============== ORBITAL OPTIONS ============== !!
  !! if set user_nl_cpl::orb_iyear = -1
  !! if user_nl_cpl::orb_iyear=YEAR, then these values are overriden
  !! with empirical orbital calculations for that year
  real(r8), public, parameter :: exo_eccen = 0.0_r8   ! eccentricity
  real(r8), public, parameter :: exo_obliq = 0.0_r8   ! obliquity [degrees]
  real(r8), public, parameter :: exo_mvelp = 0.0_r8   ! longitude of perihelion

  !! must be set regardless of user_nl_cpl::orb_iyear
  real(r8), public, parameter :: exo_ve = 80.5_r8     ! Calday of vernal equinox, assumes Jan 1 = calday 1
                                                      ! 80.5 is value for Earth 365 day calendar.  
                            
  !! ============== STELLAR OPTIONS ============== !!
  !! Stellar flux at planet
  real(r8), public, parameter :: exo_scon = 1360.0_r8         ! Solar constant (W m-2)

  !! Stellar spectral file
  !! Make sure solar file matches spectral intervals for selected RT configuration !!
  character(len=256), public, parameter :: exo_solar_file = '/discover/nobackup/etwolf/models/ExoRT/data/stellar/G2V_SUN_n84.nc'


  !! ============== ATMOSPHERIC CONSTITUENT PARAMETERS ============== !!
  !! Activated only if (do_exo_atmconst = .true.)
  !! Initial conditions file (ncdata) must (approximately) match the total pressure !!
  real(r8), public, parameter :: exo_co2bar  = 0.0004_r8                       ! CO2 inventory (bar)
  real(r8), public, parameter :: exo_ch4bar  = 1.7e-6_r8                     ! CH4 inventory (bar)
  real(r8), public, parameter :: exo_c2h6bar = 0.0_r8                        ! C2H6 inventory (bar)
  real(r8), public, parameter :: exo_nh3bar  = 0.0_r8                        ! NH3 inventory (bar)
  real(r8), public, parameter :: exo_cobar   = 0.0_r8                        ! CO inventory (bar)
  real(r8), public, parameter :: exo_h2bar   = 0.0_r8                        ! H2 inventory (bar)
  real(r8), public, parameter :: exo_o2bar   = 0.0_r8                        ! O2 inventory (bar)
  real(r8), public, parameter :: exo_n2bar   = 1.0 - exo_co2bar - exo_ch4bar - exo_c2h6bar - exo_o2bar   ! N2 inventory (bar)
  real(r8), public, parameter :: exo_pstd    = (exo_n2bar + exo_o2bar + exo_h2bar + exo_co2bar + exo_ch4bar + exo_c2h6bar)*1.0e5  ! total pressure (Pascals)


  !! ============== OCEAN ALBEDO CONSTANTS ============== !!
  real(r8), public, parameter :: exo_albdif = 0.06 ! 60 deg reference albedo, diffuse (default = 0.06)
  real(r8), public, parameter :: exo_albdir = 0.06 ! 60 deg reference albedo, direct  (default = 0.07)


  !! ============== LAND ALBEDO CONSTANTS ============== !!
  !! Used for soil_color = 21 in the land model (if active)
  !! The input surface data set (fsurdat) contains the soil_colors
  real(r8), public, parameter :: exo_lnd_albvis_dry = 0.30    ! land albedo, visible, dry soil
  real(r8), public, parameter :: exo_lnd_albifr_dry = 0.30    ! land albedo, infrared, dry soil
  real(r8), public, parameter :: exo_lnd_albvis_sat = 0.30    ! land albedo, visible, saturated soil
  real(r8), public, parameter :: exo_lnd_albifr_sat = 0.30    ! land albedo, infrared, saturated soil

  !! ============== LAND SURFACE (CLM; used only where the land model is active) ============== !!
  real(r8), public, parameter :: exo_lnd_watmin    = 1.0e-10_r8  ! minimum soil moisture (mm); CLM stock 0.01, crashes at 0.0
  real(r8), public, parameter :: exo_lnd_emis_soil = 0.96_r8  ! ground emissivity, snow-free soil (CLM stock 0.96)
  real(r8), public, parameter :: exo_lnd_emis_snow = 0.97_r8  ! ground emissivity, snow and glacier ice (CLM stock 0.97)
  logical,  public, parameter :: do_exo_lnd_q2m_gridbox = .false.  ! .true.: 2-m humidity = grid-box humidity (CLM stock .false.)

  !! ============== SURFACE CONDITIONS ============== !!
  real(r8), public, parameter :: t_int = 0.0_r8        ! internal temperature (K) - applied as a temperature forcing to the slab ocean

  !! ============== CO2 CONDENSATION ============== !!
  !! .true. condenses CO2 in the atmosphere (CO2 ice clouds) and onto the surface
  !! (CO2 frost), removing the condensed mass from the atmosphere. Assumes CO2 is
  !! the bulk gas: the mixing ratios stay fixed as mass leaves (exo_co2vmr is a
  !! compile-time constant). Build ExoRT with -DEXORT_CO2CLD for the cloud RT.
  logical,  public, parameter :: do_exo_condense_co2 = .false.
  !! CO2 ice and frost properties (any planet; not tuned to one)
  real(r8), public, parameter :: exo_co2latsub     = 5.9e5_r8   ! latent heat of sublimation (J/kg)
  real(r8), public, parameter :: exo_densityco2fr  = 910.0_r8   ! density of surface CO2 frost (kg/m3) (Smith 2001)
  real(r8), public, parameter :: exo_densityco2ice = 1620.0_r8  ! density of CO2 ice particles (kg/m3) (LMD)
  real(r8), public, parameter :: exo_cpco2ice      = 1000.0_r8  ! specific heat of CO2 ice (J/kg/K)
  real(r8), public, parameter :: exo_co2_emis      = 0.85_r8    ! emissivity of CO2 frost (Forget 2013)
  real(r8), public, parameter :: exo_co2_alvis     = 0.50_r8    ! visible albedo of CO2 frost (Forget 2013)
  real(r8), public, parameter :: exo_co2_alnir     = 0.50_r8    ! near-IR albedo of CO2 frost (Forget 2013)
  real(r8), public, parameter :: exo_co2ice_ti     = 1000.0_r8  ! thermal inertia of CO2 frost (J m-2 s-1/2 K-1)
  real(r8), public, parameter :: exo_co2ice_thick  = 0.05_r8    ! frost depth (m) that insulates the layers below
  !! CO2 ice cloud microphysics (fixed number of nuclei, the LMD method)
  real(r8), public, parameter :: exo_co2_ncloud    = 1.0e4_r8   ! cloud particles (nuclei) per kg of air. 1e4: a conservative baseline,
                                                                ! clouds about repay the warming lost by condensing (early Mars 0.5-4 bar
                                                                ! within ~1 K of no condensation, 2 bar ~5 K above Forget et al. 2013 at 1e4).
                                                                ! 1e5 = Forget et al. (2013) baseline, the warm end (Turbet et al. 2017);
                                                                ! fewer nuclei give larger, faster-falling particles and less cloud warming
  real(r8), public, parameter :: exo_co2_supersat  = 1.35_r8    ! saturation ratio needed to nucleate new ice (Glandorf et al. 2002: 35%)


  !! ===================================================================== !!
  !! ======================= FUNDAMENTAL CONSTANTS  ====================== !!
  !! ===================================================================== !!
  !! No modifications below this point
  !!

  ! molecular weights
  real(r8), parameter :: mwn2   = 28._r8
  real(r8), parameter :: mwh2   = 2._r8
  real(r8), parameter :: mwco2  = 44._r8
  real(r8), parameter :: mwo2   = 32._r8
  real(r8), parameter :: mwch4  = 16._r8
  real(r8), parameter :: mwc2h6 = 30._r8
  real(r8), parameter :: mwnh3  = 17.031_r8
  real(r8), parameter :: mwco   = 28.010_r8
  real(r8), parameter :: cpn2   = 1.039e3_r8
  real(r8), parameter :: cph2   = 14.32e3_r8
  real(r8), parameter :: cpco2  = 0.846e3_r8
  real(r8), parameter :: cpo2   = 0.918e3_r8
  real(r8), parameter :: cpch4  = 2.226e3
  real(r8), parameter :: cpc2h6 = 1.756e3
  real(r8), parameter :: cpnh3  = 2.175e3_r8  ! NH3 specific heat J/kg/K (300 K)
  real(r8), parameter :: cpco   = 1.040e3_r8  ! CO  specific heat J/kg/K (300 K)

  !! DERIVED CONSTANTS -- DO NOT MODIFY
  !! automatically calculated from above inputs in bar
  ! dry volume mixing ratios  kg/kmole
  real(r8), public, parameter :: exo_n2vmr   = exo_n2bar   / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_o2vmr   = exo_o2bar   / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_h2vmr   = exo_h2bar   / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_co2vmr  = exo_co2bar  / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_ch4vmr  = exo_ch4bar  / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_c2h6vmr = exo_c2h6bar / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_nh3vmr  = exo_nh3bar  / (exo_pstd/1.0e5)
  real(r8), public, parameter :: exo_covmr   = exo_cobar   / (exo_pstd/1.0e5)

  real(r8), public, parameter :: &   ! molecular weight of dry air
            exo_mwdair = exo_n2vmr*mwn2 + exo_h2vmr*mwh2 + exo_co2vmr*mwco2 + exo_ch4vmr*mwch4 + exo_c2h6vmr*mwc2h6 + exo_o2vmr*mwo2 + exo_nh3vmr*mwnh3 + exo_covmr*mwco

  !! dry mass mixing ratios
  real(r8), public, parameter :: exo_n2mmr   = exo_n2vmr   * mwn2/exo_mwdair
  real(r8), public, parameter :: exo_o2mmr   = exo_o2vmr   * mwo2/exo_mwdair
  real(r8), public, parameter :: exo_h2mmr   = exo_h2vmr   * mwh2/exo_mwdair
  real(r8), public, parameter :: exo_co2mmr  = exo_co2vmr  * mwco2/exo_mwdair
  real(r8), public, parameter :: exo_ch4mmr  = exo_ch4vmr  * mwch4/exo_mwdair
  real(r8), public, parameter :: exo_c2h6mmr = exo_c2h6vmr * mwc2h6/exo_mwdair
  real(r8), public, parameter :: exo_nh3mmr  = exo_nh3vmr  * mwnh3/exo_mwdair
  real(r8), public, parameter :: exo_commr   = exo_covmr   * mwco/exo_mwdair

  real(r8), public, parameter :: &   ! specific heat of dry, air J/kg/K
            exo_cpdair = exo_n2mmr*cpn2 + exo_h2mmr*cph2 + exo_co2mmr*cpco2 + exo_ch4mmr*cpch4 + exo_c2h6mmr*cpc2h6 + exo_o2mmr*cpo2 &
                       + exo_nh3mmr*cpnh3 + exo_commr*cpco


end module
