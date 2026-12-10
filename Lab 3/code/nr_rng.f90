! nr_rng.f90 -- ran2 and ran3 of Numerical Recipes (Press et al.), rewritten in Fortran 2008.
! Same numbers as the course module RNG.F90 (Fortran 77 style), but:
!   * the state lives in a derived type you own (no hidden SAVE / DATA variables): several independent
!     generators can coexist, e.g. one per OpenMP thread, and the state can be written to a file;
!   * kinds from iso_fortran_env, intent on every argument, pure procedures, no labelled DO / CONTINUE;
!   * ran2 returns real64 (the original returns a default REAL: only 24 bits of the 31 survive).
!   gfortran -std=f2008 -O2 -c nr_rng.f90
module nr_rng
  use, intrinsic :: iso_fortran_env, only: int32, real64
  implicit none
  private
  public :: ran2_state, ran2_init, ran2, ran3_state, ran3_init, ran3

  ! ---- ran2: L'Ecuyer's two combined LCGs + Bays-Durham shuffle, period > 2e18
  integer(int32), parameter :: IM1 = 2147483563, IM2 = 2147483399, IMM1 = IM1 - 1, &
       IA1 = 40014, IA2 = 40692, IQ1 = 53668, IQ2 = 52774, IR1 = 12211, IR2 = 3791, &
       NTAB = 32, NDIV = 1 + IMM1/NTAB
  real(real64), parameter :: AM = 1.0_real64/IM1, RNMX = 1.0_real64 - epsilon(1.0_real64)
  type :: ran2_state
    integer(int32) :: idum = 1, idum2 = 123456789, iy = 0, iv(NTAB) = 0
  end type

  ! ---- ran3: Knuth's subtractive generator (55 lags)
  integer(int32), parameter :: MBIG = 1000000000, MSEED = 161803398
  type :: ran3_state
    integer(int32) :: ma(55) = 0, inext = 0, inextp = 31
  end type

contains

  pure integer(int32) function schrage(x, a, q, r, m)     ! a*x mod m without overflow
    integer(int32), intent(in) :: x, a, q, r, m
    integer(int32) :: k
    k = x/q
    schrage = a*(x - k*q) - k*r
    if (schrage < 0) schrage = schrage + m
  end function

  pure subroutine ran2_init(s, seed)                     ! = the original's call with idum < 0
    type(ran2_state), intent(out) :: s
    integer(int32), intent(in) :: seed
    integer :: j
    s%idum = max(abs(seed), 1); s%idum2 = s%idum
    do j = NTAB + 8, 1, -1                               ! 8 warm-up steps, then fill the table
      s%idum = schrage(s%idum, IA1, IQ1, IR1, IM1)
      if (j <= NTAB) s%iv(j) = s%idum
    end do
    s%iy = s%iv(1)
  end subroutine

  impure elemental subroutine ran2(s, x)
    type(ran2_state), intent(inout) :: s
    real(real64), intent(out) :: x
    integer :: j
    s%idum  = schrage(s%idum,  IA1, IQ1, IR1, IM1)
    s%idum2 = schrage(s%idum2, IA2, IQ2, IR2, IM2)
    j = 1 + s%iy/NDIV                                    ! shuffle: the previous output picks the slot
    s%iy = s%iv(j) - s%idum2
    s%iv(j) = s%idum
    if (s%iy < 1) s%iy = s%iy + IMM1
    x = min(AM*s%iy, RNMX)                               ! never returns 1.0
  end subroutine

  pure subroutine ran3_init(s, seed)
    type(ran3_state), intent(out) :: s
    integer(int32), intent(in) :: seed
    integer(int32) :: mj, mk
    integer :: i, ii, k
    mj = mod(MSEED - abs(seed), MBIG)
    s%ma(55) = mj; mk = 1
    do i = 1, 54
      ii = mod(21*i, 55)
      s%ma(ii) = mk
      mk = mj - mk; if (mk < 0) mk = mk + MBIG
      mj = s%ma(ii)
    end do
    do k = 1, 4                                          ! "warm up" the table
      do i = 1, 55
        s%ma(i) = s%ma(i) - s%ma(1 + mod(i + 30, 55))
        if (s%ma(i) < 0) s%ma(i) = s%ma(i) + MBIG
      end do
    end do
    s%inext = 0; s%inextp = 31
  end subroutine

  impure elemental subroutine ran3(s, x)
    type(ran3_state), intent(inout) :: s
    real(real64), intent(out) :: x
    integer(int32) :: mj
    s%inext = s%inext + 1;   if (s%inext == 56) s%inext = 1
    s%inextp = s%inextp + 1; if (s%inextp == 56) s%inextp = 1
    mj = s%ma(s%inext) - s%ma(s%inextp)
    if (mj < 0) mj = mj + MBIG
    s%ma(s%inext) = mj
    x = mj*(1.0_real64/MBIG)
  end subroutine

end module nr_rng
