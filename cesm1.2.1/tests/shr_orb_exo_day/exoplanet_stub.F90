! Stand-in for exoplanet_mod: only exo_porb, set at compile time (-DPORB=...).
module exoplanet_mod
  use shr_kind_mod, only: SHR_KIND_R8
  implicit none
  real(SHR_KIND_R8), parameter :: exo_porb = PORB
end module exoplanet_mod
