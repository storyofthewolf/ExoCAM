program test_shr_condense
! Checks shr_condense_co2_frost's guarantees (EXOCAM2_PLAN.md Phase 3b):
!   frost_new = frost_old + snow + dmass, exactly
!   frost_new >= 0
!   lh_flux = L * dmass / dtime
! over the branches, including the case the 1.x co2condense code got wrong:
! a surface below the frost point with net energy coming in and little or no
! frost (it sublimated frost that did not exist, creating CO2).
  use shr_kind_mod,     only: r8 => shr_kind_r8
  use exoplanet_mod,    only: exo_co2latsub, exo_densityco2fr
  use shr_condense_mod, only: shr_condense_co2_frost, get_condense_temp, igCO2, &
                              shr_condense_frost_cover
  implicit none

  real(r8), parameter :: dt = 1800._r8
  integer :: nfail = 0, ncase = 0
  real(r8) :: tc, fnew, dm, lh
  logical  :: atfp

  ! frost point: 610 Pa CO2 is near Mars's surface, about 148 K
  call get_condense_temp(igCO2, 610._r8, tc)
  call check('frost point at 610 Pa near 148 K', abs(tc - 148._r8) < 1.5_r8)
  call check('frost point rises with pressure', frost(2.e5_r8) > frost(610._r8))

  ! 1. bare, warm, no snow: nothing happens
  call run(160._r8, 0._r8, 0._r8, 50._r8)
  call check('warm bare: no exchange', dm == 0._r8 .and. fnew == 0._r8 .and. .not. atfp)

  ! 2. bare, cold, losing energy: deposits frost, held at the frost point
  call run(140._r8, 0._r8, 0._r8, 30._r8)
  call check('cold bare, losing energy: deposits', dm > 0._r8 .and. atfp)

  ! 3. bare, cold, GAINING energy (the 1.x mass-creation case): no exchange
  call run(140._r8, 0._r8, 0._r8, -30._r8)
  call check('cold bare, gaining energy: no sublimation of absent frost', &
             dm == 0._r8 .and. fnew == 0._r8 .and. .not. atfp)

  ! 4. thin frost, cold, gaining energy beyond it: capped at the frost there
  call run(140._r8, 1.e-3_r8, 0._r8, -500._r8)
  call check('thin frost, cold, big gain: capped', dm == -1.e-3_r8 .and. fnew == 0._r8 .and. .not. atfp)

  ! 5. frost, warm surface, gaining energy: sublimates part, stays at frost point
  call run(160._r8, 100._r8, 0._r8, -50._r8)
  call check('frost, partial sublimation', dm < 0._r8 .and. fnew > 0._r8 .and. atfp)

  ! 6. snowfall only, warm, gaining energy beyond it: snow and frost both go
  call run(160._r8, 0.2_r8, 0.3_r8, -1.e4_r8)
  call check('snow + frost fully sublimate', dm == -0.5_r8 .and. fnew == 0._r8)

  ! 7. snowfall onto warm bare ground, no energy: snow stays as frost
  call run(160._r8, 0._r8, 0.3_r8, 0._r8)
  call check('snowfall accumulates', dm == 0._r8 .and. fnew == 0.3_r8 .and. atfp)

  ! 8. frost cover: none without frost, half at depth 10*z0, rising toward 1
  call check('frost cover: 0 without frost', shr_condense_frost_cover(0._r8, 5.e-4_r8) == 0._r8)
  call check('frost cover: half at depth 10*z0 (sea ice, 5 mm)', &
       abs(shr_condense_frost_cover(5.e-3_r8*exo_densityco2fr, 5.e-4_r8) - 0.5_r8) < 1.e-12_r8)
  call check('frost cover: below 1, rising with depth', &
       shr_condense_frost_cover(100._r8, 5.e-4_r8) < 1._r8 .and. &
       shr_condense_frost_cover(100._r8, 5.e-4_r8) > shr_condense_frost_cover(1._r8, 5.e-4_r8))

  ! 9. a sweep: the invariants hold everywhere
  call sweep()

  write(*,'(a,i0,a,i0)') 'shr_condense: ', ncase - nfail, ' passed of ', ncase
  if (nfail > 0) stop 1

contains

  real(r8) function frost(p)
    real(r8), intent(in) :: p
    call get_condense_temp(igCO2, p, frost)
  end function frost

  subroutine run(tsfc, frost_old, snow, eresid)
    real(r8), intent(in) :: tsfc, frost_old, snow, eresid
    call shr_condense_co2_frost(dt, tsfc, tc, eresid, frost_old, snow, fnew, dm, lh, atfp)
    call invariants(frost_old, snow)
  end subroutine run

  subroutine invariants(frost_old, snow)
    real(r8), intent(in) :: frost_old, snow
    if (fnew /= frost_old + snow + dm .or. fnew < 0._r8 .or. &
        abs(lh - exo_co2latsub*dm/dt) > 1.e-12_r8*max(1._r8, abs(lh))) then
       write(*,*) 'INVARIANT FAILED: frost_old, snow, dmass, frost_new, lh =', &
                  frost_old, snow, dm, fnew, lh
       nfail = nfail + 1
       ncase = ncase + 1
    endif
  end subroutine invariants

  subroutine sweep()
    integer :: i, j, k, l
    real(r8) :: ts(3) = (/ 120._r8, 148._r8, 200._r8 /)
    real(r8) :: fr(4) = (/ 0._r8, 1.e-9_r8, 0.7_r8, 3.e3_r8 /)
    real(r8) :: sn(3) = (/ 0._r8, 1.e-6_r8, 2._r8 /)
    real(r8) :: er(5) = (/ -1.e5_r8, -40._r8, 0._r8, 40._r8, 1.e5_r8 /)
    integer :: before
    before = nfail
    do i = 1, 3; do j = 1, 4; do k = 1, 3; do l = 1, 5
       call run(ts(i), fr(j), sn(k), er(l))
    enddo; enddo; enddo; enddo
    call check('invariants over 180 sweep cases', nfail == before)
  end subroutine sweep

  subroutine check(name, ok)
    character(len=*), intent(in) :: name
    logical, intent(in) :: ok
    ncase = ncase + 1
    if (ok) then
       write(*,'(a,a)') 'ok    ', name
    else
       write(*,'(a,a)') 'FAIL  ', name
       nfail = nfail + 1
    endif
  end subroutine check

end program test_shr_condense
