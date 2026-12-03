!===============================================================================
! SVN $Id: shr_const_mod.F90 6749 2007-10-04 20:58:20Z jwolfe $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/csm_share/release_tags/cesm1_2_x_n00_share3_130528/shr/shr_const_mod.F90 $
!===============================================================================

MODULE shr_const_mod

   use shr_kind_mod
   use exoplanet_mod

   integer(SHR_KIND_IN),parameter,private :: R8 = SHR_KIND_R8 ! rename for local readability only

   !----------------------------------------------------------------------------
   ! physical constants (all data public)
   !----------------------------------------------------------------------------
   public

   ! constant set by exoplanet_mod.F90 module parameters
   real(R8),parameter :: SHR_CONST_SCON    = exo_scon      ! solar constant ! W m-2
   real(R8),parameter :: SHR_CONST_MWDAIR  = exo_mwdair    ! molecular weight dry air ~ kg/kmole
   real(R8),parameter :: SHR_CONST_CPDAIR  = exo_cpdair    ! specific heat of dry air   ~ J/kg/K
   real(R8),parameter :: SHR_CONST_PSTD = exo_pstd         ! standard pressure
   real(R8),parameter :: SHR_CONST_SDAY = exo_sday         ! siderial day ~ sec
   real(R8),parameter :: SHR_CONST_REARTH = exo_planet_radius  ! planet radius
   real(R8),parameter :: SHR_CONST_G = exo_surface_gravity     ! surface gravity

   real(R8),parameter :: SHR_CONST_PI      = 3.14159265358979323846_R8  ! pi
   real(R8),parameter :: SHR_CONST_CDAY    = 86400.0_R8      ! sec in calendar day ~ sec, [DO NOT CHANGE]
   real(R8),parameter :: SHR_CONST_OMEGA   = 2.0_R8*SHR_CONST_PI/SHR_CONST_SDAY ! earth rot ~ rad/sec
   real(R8),parameter :: SHR_CONST_DLAPSE = SHR_CONST_G/SHR_CONST_CPDAIR 

   real(R8),parameter :: SHR_CONST_STEBOL  = 5.67e-8_R8      ! Stefan-Boltzmann constant ~ W/m^2/K^4
   real(R8),parameter :: SHR_CONST_BOLTZ   = 1.38065e-23_R8  ! Boltzmann's constant ~ J/K/molecule
   real(R8),parameter :: SHR_CONST_AVOGAD  = 6.02214e26_R8   ! Avogadro's number ~ molecules/kmole
   real(R8),parameter :: SHR_CONST_RGAS    = SHR_CONST_AVOGAD*SHR_CONST_BOLTZ       ! Universal gas constant ~ J/K/kmole
   real(R8),parameter :: SHR_CONST_MWWV    = 18.016_R8       ! molecular weight water vapor
   real(R8),parameter :: SHR_CONST_RDAIR   = SHR_CONST_RGAS/SHR_CONST_MWDAIR        ! Dry air gas constant     ~ J/K/kg
   real(R8),parameter :: SHR_CONST_RWV     = SHR_CONST_RGAS/SHR_CONST_MWWV          ! Water vapor gas constant ~ J/K/kg
   real(R8),parameter :: SHR_CONST_ZVIR    = (SHR_CONST_RWV/SHR_CONST_RDAIR)-1.0_R8 ! RWV/RDAIR - 1.0
   real(R8),parameter :: SHR_CONST_LOSCHMIDT = 2.6867774e25          ! Loschmidt number ~# m^-3
   real(R8),parameter :: SHR_CONST_KARMAN  = 0.4_R8          ! Von Karman constant
   real(R8),parameter :: SHR_CONST_PDB     = 0.0112372_R8    ! ratio of 13C/12C in Pee Dee Belemnite (C isotope standard)
 
   real(R8),parameter :: SHR_CONST_TKTRIP  = 273.16_R8       ! triple point of fresh water        ~ K
   real(R8),parameter :: SHR_CONST_TKFRZ   = 273.15_R8       ! freezing T of fresh water          ~ K 
   real(R8),parameter :: SHR_CONST_TKFRZSW = SHR_CONST_TKFRZ - 1.8_R8 ! freezing T of salt water  ~ K

   real(R8),parameter :: SHR_CONST_RHODAIR = &               ! density of dry air at STP  ~ kg/m^3
                         SHR_CONST_PSTD/(SHR_CONST_RDAIR*SHR_CONST_TKFRZ)
   real(R8),parameter :: SHR_CONST_RHOFW   = 1.000e3_R8      ! density of fresh water     ~ kg/m^3
   real(R8),parameter :: SHR_CONST_RHOSW   = 1.026e3_R8      ! density of sea water       ~ kg/m^3
   real(R8),parameter :: SHR_CONST_RHOICE  = 0.917e3_R8      ! density of ice             ~ kg/m^3
   real(R8),parameter :: SHR_CONST_CPWV    = 1.810e3_R8      ! specific heat of water vap ~ J/kg/K
   real(R8),parameter :: SHR_CONST_CPVIR   = (SHR_CONST_CPWV/SHR_CONST_CPDAIR)-1.0_R8 ! CPWV/CPDAIR - 1.0
   real(R8),parameter :: SHR_CONST_CPFW    = 4.188e3_R8      ! specific heat of fresh h2o ~ J/kg/K
   real(R8),parameter :: SHR_CONST_CPSW    = 3.996e3_R8      ! specific heat of sea h2o   ~ J/kg/K
   real(R8),parameter :: SHR_CONST_CPICE   = 2.11727e3_R8    ! specific heat of fresh ice ~ J/kg/K
   real(R8),parameter :: SHR_CONST_LATICE  = 3.337e5_R8      ! latent heat of fusion      ~ J/kg
   real(R8),parameter :: SHR_CONST_LATVAP  = 2.501e6_R8      ! latent heat of evaporation ~ J/kg
   real(R8),parameter :: SHR_CONST_LATSUB  = &               ! latent heat of sublimation ~ J/kg
                         SHR_CONST_LATICE + SHR_CONST_LATVAP
   real(R8),parameter :: SHR_CONST_OCN_REF_SAL = 34.7_R8     ! ocn ref salinity (psu)
   real(R8),parameter :: SHR_CONST_ICE_REF_SAL =  4.0_R8     ! ice ref salinity (psu)

   real(R8),parameter :: SHR_CONST_SPVAL   = 1.0e30_R8       ! special missing value

   ! CO2 ice and frost (set in exoplanet_mod.F90; used only with do_exo_condense_co2)
   real(R8),parameter :: SHR_CONST_CO2LATSUB     = exo_co2latsub     ! latent heat of sublimation ~ J/kg
   real(R8),parameter :: SHR_CONST_DENSITYCO2FR  = exo_densityco2fr  ! density of surface CO2 frost ~ kg/m^3
   real(R8),parameter :: SHR_CONST_DENSITYCO2ICE = exo_densityco2ice ! density of CO2 ice particles ~ kg/m^3
   real(R8),parameter :: SHR_CONST_CPCO2ICE      = exo_cpco2ice      ! specific heat of CO2 ice ~ J/kg/K
   real(R8),parameter :: SHR_CONST_CO2_EMIS      = exo_co2_emis      ! emissivity of CO2 frost
   real(R8),parameter :: SHR_CONST_CO2_ALVIS     = exo_co2_alvis     ! visible albedo of CO2 frost
   real(R8),parameter :: SHR_CONST_CO2_ALNIR     = exo_co2_alnir     ! near-IR albedo of CO2 frost
   real(R8),parameter :: SHR_CONST_CO2_TI        = exo_co2ice_ti     ! thermal inertia of CO2 frost
   real(R8),parameter :: SHR_CONST_CO2ICE_THICK  = exo_co2ice_thick  ! insulating frost depth ~ m

END MODULE shr_const_mod
