program test_shr_orb_exo_day
! Checks shr_orb_exo_day (EXOCAM2_PLAN.md Phase 3b, orbit year length):
!   exo_porb = 365: returns calday exactly, every year
!   model year 1: returns calday exactly while calday < exo_porb + 1
!   always: equals modulo((yr-1)*365 + calday - 1, exo_porb) + 1, in [1, exo_porb+1)
!   stepping a 365-day calendar at 1800 s for 6 years: the orbit day advances
!   by one step each step, except that it drops by exo_porb at each orbit's end
!   (it never jumps back at 1 January)
  use shr_kind_mod,    only: r8 => shr_kind_r8
  use exoplanet_mod,   only: exo_porb
  use orb_exo_day_cut, only: shr_orb_exo_day
  implicit none
  real(r8), parameter :: dt = 1800._r8/86400._r8
  integer :: nfail = 0, ncase = 0
  integer :: yr, k, nwrap, nwrap_expect
  real(r8) :: calday, d, dprev, e, ref, worst
  logical :: ok_exact, ok_y1, ok_range, ok_step

  ok_exact = .true.; ok_y1 = .true.; ok_range = .true.; ok_step = .true.
  worst = 0._r8
  nwrap = 0
  dprev = -1._r8
  do yr = 1, 6
     do k = 0, 365*48 - 1
        calday = 1._r8 + real(k, r8)*dt
        d = shr_orb_exo_day(yr, calday)
        if (exo_porb == 365._r8 .and. d /= calday) ok_exact = .false.
        if (yr == 1 .and. calday < exo_porb + 1._r8 .and. d /= calday) ok_y1 = .false.
        if (.not. (d >= 1._r8 .and. d < exo_porb + 1._r8)) ok_range = .false.
        e = 365._r8*real(yr - 1, r8) + calday - 1._r8
        ref = modulo(e, exo_porb) + 1._r8
        worst = max(worst, min(abs(d - ref), abs(abs(d - ref) - exo_porb)))
        if (dprev >= 0._r8) then
           if (abs(d - dprev - dt) > 1.e-9_r8) then
              if (abs(d - dprev - dt + exo_porb) < 1.e-9_r8) then
                 nwrap = nwrap + 1
              else
                 ok_step = .false.
                 if (nfail == 0) write(*,'(a,i3,3f16.8)') '  bad step: yr, calday, dprev, d ', yr, calday, dprev, d
              end if
           end if
        end if
        dprev = d
     end do
  end do
  nwrap_expect = int((6._r8*365._r8 - dt) / exo_porb)
  if (exo_porb == 365._r8) call check('exo_porb = 365: calday returned exactly', ok_exact)
  call check('year 1: calday returned exactly', ok_y1)
  call check('orbit day within [1, exo_porb + 1)', ok_range)
  call check('matches elapsed days mod exo_porb (1e-9 d)', worst < 1.e-9_r8)
  call check('advances one step at a time, no jump at 1 January', ok_step)
  call check('wraps once per orbit', nwrap == nwrap_expect)

  ! year 0 (CESM permits it): elapsed time is negative; still in range and continuous into year 1
  d = shr_orb_exo_day(0, 365._r8 + 1._r8 - dt)
  call check('year 0 runs into year 1', abs(shr_orb_exo_day(1, 1._r8) - d - dt) < 1.e-9_r8 .or. &
                                        abs(shr_orb_exo_day(1, 1._r8) - d - dt + exo_porb) < 1.e-9_r8)

  write(*,'(a,i0,a,i0,a)') '  ', ncase - nfail, ' of ', ncase, ' checks passed'
  if (nfail > 0) error stop 1

contains

  subroutine check(name, ok)
    character(len=*), intent(in) :: name
    logical, intent(in) :: ok
    ncase = ncase + 1
    if (ok) then
       write(*,'(a,a)') '  pass  ', name
    else
       nfail = nfail + 1
       write(*,'(a,a)') '  FAIL  ', name
    end if
  end subroutine check

end program test_shr_orb_exo_day
