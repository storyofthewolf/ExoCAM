! Stand-in for CESM's csm_share shr_kind_mod: only the kinds the tested
! modules use, so the test builds without a CESM tree.
module shr_kind_mod
  implicit none
  public
  integer, parameter :: SHR_KIND_R8 = selected_real_kind(12)
  integer, parameter :: SHR_KIND_IN = kind(1)
end module shr_kind_mod
