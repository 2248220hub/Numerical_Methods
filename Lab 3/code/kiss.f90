!=======================================================================
! Module  : kiss
! Purpose : Marsaglia's KISS pseudo-random generator (Fortran variant,
!           four 32-bit seeds x, y, z, w), with an interface that
!           mirrors the intrinsics RANDOM_NUMBER and RANDOM_SEED.
!
!   x <- 69069*x + 1327217885              (mod 2^32)   LCG,  period 2^32
!   y <- y^(y<<13); y^(y>>17); y^(y<<5)                 SHR3, period 2^32-1
!   z <- 18000*(z & 65535) + (z >> 16)                  MWC,  period 18000*2^15-1
!   w <- 30903*(w & 65535) + (w >> 16)                  MWC,  period 30903*2^15-1
!   kiss = x + y + (z << 16) + w           (mod 2^32)
!
!   Period Nc = 2^32 (2^32-1) (18000*2^15-1) (30903*2^15-1)
!             ~ 1.10e37 ~ 2^123.05   (component periods pairwise coprime)
!
! Public  : kiss_random(harvest)        impure elemental, generic:
!                                       integer(int32), integer(int64),
!                                       real(real32), real(real64)
!           kiss_seed([size, put, get]) same semantics as RANDOM_SEED
!           KISS_SEED_SIZE = 4
!
! Implementation notes
!   * The state is kept in integer(int64) holding values in [0, 2^32-1]
!     and every operation is masked to 32 bits.  No intermediate value
!     exceeds 2^49, so the arithmetic NEVER overflows: it is standard-
!     conforming, unlike the classic code that relies on wrap-around of
!     32-bit signed integers (undefined behaviour for the optimiser).
!   * The only processor-dependent step is the interpretation of a
!     32-bit pattern with bit 31 set as a negative integer(int32)
!     (two's complement).  test_kiss.f90 verifies it.
!   * Not thread-safe: the state is a single module variable.
!
! Standard: Fortran 2008 (impure elemental, popcnt, error stop).
! Ref.    : G. Marsaglia, A. Zaman (1993), "The KISS generator", FSU;
!           G. Marsaglia (2003), J. Stat. Softw. 8(14), doi:10.18637/jss.v008.i14
!           Integer-model checks and known-answer tests: test_kiss.f90
!=======================================================================
module kiss
   use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64, &
                                            error_unit
   implicit none
   private

   public :: kiss_random, kiss_seed

   integer, parameter, public :: KISS_SEED_SIZE = 4

   integer(int64), parameter :: M32 = 4294967295_int64     ! 2^32 - 1
   integer(int64), parameter :: M31 = 2147483647_int64     ! 2^31 - 1
   integer(int64), parameter :: M16 = 65535_int64          ! 2^16 - 1

   ! MWC multipliers and the corresponding primes p = a*2^16 - 1
   integer(int64), parameter :: AZ = 18000_int64, AW = 30903_int64
   integer(int64), parameter :: PZ = AZ*65536_int64 - 1_int64   ! 1179647999
   integer(int64), parameter :: PW = AW*65536_int64 - 1_int64   ! 2025259007

   ! Default seeds (Marsaglia)
   integer(int64), parameter :: X0 = 123456789_int64, Y0 = 362436069_int64, &
                                Z0 = 521288629_int64, W0 = 916191069_int64

   ! Generator state, values in [0, 2^32-1]
   integer(int64), save :: x = X0, y = Y0, z = Z0, w = W0

   interface kiss_random
      module procedure kiss_random_i32, kiss_random_i64, &
                       kiss_random_r32, kiss_random_r64
   end interface kiss_random

contains

   !--------------------------------------------------------------------
   ! Core step: advance the state, return the 32-bit output as an
   ! unsigned value u in [0, 2^32-1] stored in an int64.
   ! A subroutine (not a function) so that no compiler can merge or
   ! reorder two calls appearing in the same expression.
   !--------------------------------------------------------------------
   subroutine kiss_next(u)
      integer(int64), intent(out) :: u

      x = iand(69069_int64*x + 1327217885_int64, M32)

      y = ieor(y, iand(ishft(y, 13), M32))
      y = ieor(y, ishft(y, -17))
      y = ieor(y, iand(ishft(y, 5), M32))

      z = AZ*iand(z, M16) + ishft(z, -16)
      w = AW*iand(w, M16) + ishft(w, -16)

      u = iand(x + y + ishft(iand(z, M16), 16) + w, M32)
   end subroutine kiss_next

   !--------------------------------------------------------------------
   ! 32-bit pattern (0 <= u < 2^32) -> integer(int32) with the same bits.
   ! Uses only bit intrinsics: no out-of-range conversion.
   !--------------------------------------------------------------------
   elemental function u32_to_i32(u) result(i)
      integer(int64), intent(in) :: u
      integer(int32) :: i
      i = int(iand(u, M31), int32)
      if (btest(u, 31)) i = ibset(i, 31)
   end function u32_to_i32

   ! 32-bit pattern -> default integer (bit copy if default is 32 bit)
   elemental function u32_to_default(u) result(i)
      integer(int64), intent(in) :: u
      integer :: i
      if (digits(0) > 32) then
         i = int(u)                 ! value fits: default integer >= 64 bit
      else
         i = int(iand(u, M31))
         if (btest(u, 31)) i = ibset(i, 31)
      end if
   end function u32_to_default

   ! Is an MWC seed degenerate?  Iterate through the transient states
   ! (carry >= a, at most two steps) until s <= p, then reject the two
   ! fixed points 0 and p = a*2^16 - 1.
   pure function mwc_bad(s, a, p) result(bad)
      integer(int64), intent(in) :: s, a, p
      logical :: bad
      integer(int64) :: t
      t = s
      do while (t > p)
         t = a*iand(t, M16) + ishft(t, -16)
      end do
      bad = (t == 0_int64) .or. (t == p)
   end function mwc_bad

   !====================================================================
   ! kiss_random: same calling sequence as RANDOM_NUMBER(HARVEST).
   ! Impure elemental: for array arguments the elements are filled in
   ! array element order (F2008 12.8.3), hence reproducibly.
   !====================================================================

   ! integer(int32): all 2^32 values equiprobable, [-2^31, 2^31-1]
   impure elemental subroutine kiss_random_i32(harvest)
      integer(int32), intent(out) :: harvest
      integer(int64) :: u
      call kiss_next(u)
      harvest = u32_to_i32(u)
   end subroutine kiss_random_i32

   ! integer(int64): two draws, first = high word; [-2^63, 2^63-1]
   impure elemental subroutine kiss_random_i64(harvest)
      integer(int64), intent(out) :: harvest
      integer(int64) :: hi, lo
      call kiss_next(hi)
      call kiss_next(lo)
      harvest = ior(ishft(hi, 32), lo)
   end subroutine kiss_random_i64

   ! real(real32) in [0,1): top 24 bits of one draw, k*2^-24
   impure elemental subroutine kiss_random_r32(harvest)
      real(real32), intent(out) :: harvest
      integer(int64) :: u
      call kiss_next(u)
      harvest = real(ishft(u, -8), real32)*2.0_real32**(-24)
   end subroutine kiss_random_r32

   ! real(real64) in [0,1): 27+26 = 53 bits from two draws, k*2^-53
   impure elemental subroutine kiss_random_r64(harvest)
      real(real64), intent(out) :: harvest
      integer(int64) :: a, b
      call kiss_next(a)
      call kiss_next(b)
      harvest = real(ior(ishft(ishft(a, -5), 26), ishft(b, -6)), real64) &
                *2.0_real64**(-53)
   end subroutine kiss_random_r64

   !====================================================================
   ! kiss_seed: same interface and rules as RANDOM_SEED([SIZE,PUT,GET]).
   !   no argument : reset to Marsaglia's default seeds (reproducible)
   !   SIZE        : returns KISS_SEED_SIZE = 4
   !   PUT(1:4)    : [x, y, z, w]; only the low 32 bits of each element
   !                 are used (negative values = two's-complement pattern).
   !                 Degenerate y, z, w are replaced by the defaults,
   !                 with a warning on error_unit.
   !   GET(1:4)    : current state [x, y, z, w] as 32-bit patterns;
   !                 CALL kiss_seed(PUT=g) restores it exactly.
   !--------------------------------------------------------------------
   subroutine kiss_seed(size, put, get)
      integer, intent(out), optional :: size
      integer, intent(in),  optional :: put(:)
      integer, intent(out), optional :: get(:)
      integer(int64) :: s(KISS_SEED_SIZE)
      integer :: nargs

      nargs = count([present(size), present(put), present(get)])
      if (nargs > 1) error stop 'kiss_seed: at most one argument may be present'

      if (nargs == 0) then
         x = X0; y = Y0; z = Z0; w = W0
         return
      end if

      if (present(size)) size = KISS_SEED_SIZE

      if (present(put)) then
         ! the dummy SIZE hides the intrinsic: use UBOUND
         if (ubound(put, 1) < KISS_SEED_SIZE) &
            error stop 'kiss_seed: PUT must have at least 4 elements'
         s = iand(int(put(1:KISS_SEED_SIZE), int64), M32)
         x = s(1)                          ! any value: LCG has full period
         y = s(2)
         if (y == 0_int64) then
            write (error_unit, '(a)') 'kiss_seed: y = 0 is a fixed point of SHR3; default used'
            y = Y0
         end if
         z = s(3)
         if (mwc_bad(z, AZ, PZ)) then
            write (error_unit, '(a)') 'kiss_seed: degenerate MWC seed z; default used'
            z = Z0
         end if
         w = s(4)
         if (mwc_bad(w, AW, PW)) then
            write (error_unit, '(a)') 'kiss_seed: degenerate MWC seed w; default used'
            w = W0
         end if
      end if

      if (present(get)) then
         if (ubound(get, 1) < KISS_SEED_SIZE) &
            error stop 'kiss_seed: GET must have at least 4 elements'
         get(1:KISS_SEED_SIZE) = u32_to_default([x, y, z, w])
      end if
   end subroutine kiss_seed

end module kiss
