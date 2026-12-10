!=======================================================================
! test_kiss : regression and sanity tests for module kiss
!
!   1-9   integer/real model assumed by kiss (cf. Numerical Recipes F90,
!         ran_init). The generator arithmetic never overflows; what is
!         processor-dependent is the two's-complement reading of bit 31
!         (int32 output, kiss_seed GET/PUT).
!   10-11 known-answer tests against an independent uint32_t C code
!   12    GET/PUT round trip
!   13    real outputs in [0,1)
!   14    degenerate seeds replaced by the defaults (warnings expected
!         on stderr)
!   then  diagnostics: array order, moments, byte chi-square, speed.
!
! Build : gfortran -std=f2008 -O2 kiss.f90 test_kiss.f90 -o test_kiss
! Exit  : normal if all checks pass; otherwise prints the failed test
!         number and terminates with ERROR STOP (non-zero exit status)
!=======================================================================
program test_kiss
   use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
   use kiss
   implicit none
   integer(int64), parameter :: M32 = 4294967295_int64
   integer :: st, n, k, g(4)
   integer(int32), allocatable :: a(:)
   integer(int32) :: m2(3,4)
   integer(int64) :: cnt(0:255), i8
   real(real64), allocatable :: r(:)
   real(real64) :: chi2, t0, t1
   integer, parameter :: N1 = 12, NR = 10000000

   call model_and_kat_checks(st)
   if (st /= 0) then
      print '(a,i0,a)', 'FAILED: test ', st, ' (see header of test_kiss.f90)'
      error stop 'test_kiss: checks failed'
   end if
   print '(a)', 'checks 1-14: all passed'

   call kiss_seed(size=n);  print '(a,i0)', 'seed size = ', n

   ! elemental on rank-2 array: element order must equal sequential order
   call kiss_seed(); allocate(a(N1)); call kiss_random(a)
   call kiss_seed(); call kiss_random(m2)
   print '(a,l1)', 'rank-2 array order == sequence: ', all(reshape(m2,[12]) == a)

   ! real64 moments and byte chi-square on int32
   allocate(r(NR)); call kiss_random(r)
   print '(a,f10.7,a,f10.7)', 'real64 mean = ', sum(r)/NR, '  var*12 = ', &
         12*sum((r-0.5d0)**2)/NR
   cnt = 0
   deallocate(a); allocate(a(NR/4)); call kiss_random(a)
   do k = 1, size(a)
      cnt(iand(a(k),255_int32)) = cnt(iand(a(k),255_int32)) + 1
      cnt(iand(ishft(a(k),-24),255_int32)) = cnt(iand(ishft(a(k),-24),255_int32)) + 1
   end do
   chi2 = sum((cnt - 2*size(a)/256d0)**2/(2*size(a)/256d0))
   print '(a,f8.2,a)', 'chi2(low & high byte, 255 dof) = ', chi2, '  (expect 255 +- 22.6)'

   call kiss_random(i8); print '(a,i0)', 'int64 sample: ', i8
   call kiss_seed(get=g); print '(a,4(1x,i0))', 'state: ', g

   ! speed
   call cpu_time(t0); call kiss_random(r); call cpu_time(t1)
   print '(a,f7.2,a)', 'kiss_random   real64: ', 1d-6*NR/(t1-t0), ' M/s (2 draws each)'
   call cpu_time(t0); call random_number(r); call cpu_time(t1)
   print '(a,f7.2,a)', 'random_number real64: ', 1d-6*NR/(t1-t0), ' M/s'

contains

   ! 32-bit pattern (0 <= u < 2^32) -> default integer with the same bits
   elemental function pat(u) result(i)
      integer(int64), intent(in) :: u
      integer :: i
      if (digits(0) > 32) then
         i = int(u)
      else
         i = int(iand(u, 2147483647_int64))
         if (btest(u, 31)) i = ibset(i, 31)
      end if
   end function pat

   ! default integer -> unsigned 32-bit value in int64
   elemental function u32(i) result(u)
      integer, intent(in) :: i
      integer(int64) :: u
      u = iand(int(i, int64), M32)
   end function u32

   !--------------------------------------------------------------------
   ! status = 0 if all pass, otherwise the number of the first failure.
   ! Uses only the public interface; leaves the default seeds set.
   !--------------------------------------------------------------------
   subroutine model_and_kat_checks(status)
      integer, intent(out) :: status
      integer(int32) :: i32, hg, hgng, v(5)
      integer :: g(4), g2(4), k
      real(real64) :: r64(1000)
      real(real32) :: r32(1000)
      integer(int64), parameter :: Z0 = 521288629_int64, W0 = 916191069_int64

      status = 0
      tests: block
         ! --- integer / real model ------------------------------------
         if (bit_size(0_int32) /= 32 .or. bit_size(0_int64) /= 64) then
            status = 1; exit tests
         end if
         hg = huge(0_int32)
         if (hg /= 2147483647_int32 .or. digits(0) < 31) then
            status = 2; exit tests
         end if
         hgng = -hg - 1_int32
         if (hgng >= 0 .or. .not. btest(hgng, 31) .or. popcnt(hgng) /= 1 &
             .or. hgng + hg /= -1_int32) then
            status = 3; exit tests
         end if
         if (ibset(0_int32, 31) /= hgng) then
            status = 4; exit tests
         end if
         if (popcnt(-1_int32) /= 32 .or. not(0_int32) /= -1_int32 &
             .or. not(-1_int32) /= 0_int32) then
            status = 5; exit tests
         end if
         if (not(hg) >= 0 .or. not(hgng) /= hg) then
            status = 6; exit tests
         end if
         if (ishft(-1_int32, -1) /= hg) then
            status = 7; exit tests
         end if
         if (iand(int(-1_int32, int64), M32) /= M32) then
            status = 8; exit tests
         end if
         if (radix(1.0_real64) /= 2 .or. digits(1.0_real64) < 53 &
             .or. digits(1.0_real32) < 24) then
            status = 9; exit tests
         end if

         ! --- KAT: reference values from uint32_t C code --------------
         call kiss_seed()
         call kiss_random(v)
         if (any(v /= [543309434_int32, -1498436620_int32, 355199769_int32, &
                       -1713890275_int32, 1417999232_int32])) then
            status = 10; exit tests
         end if
         do k = 6, 1000000
            call kiss_random(i32)
         end do
         call kiss_seed(get=g)
         if (i32 /= -1968759687_int32 .or. any(u32(g) /= &
             [3378944981_int64, 596291974_int64, 1037731958_int64, 356503326_int64])) then
            status = 11; exit tests
         end if

         ! --- get/put round trip --------------------------------------
         call kiss_seed(get=g)
         call kiss_random(v)
         call kiss_seed(put=g)
         call kiss_seed(get=g2)
         call kiss_random(i32)
         if (any(g2 /= g) .or. i32 /= v(1)) then
            status = 12; exit tests
         end if

         ! --- real range ----------------------------------------------
         call kiss_random(r64)
         call kiss_random(r32)
         if (any(r64 < 0.0_real64) .or. any(r64 >= 1.0_real64) .or. &
             any(r32 < 0.0_real32) .or. any(r32 >= 1.0_real32)) then
            status = 13; exit tests
         end if

         ! --- degenerate seeds (fixed points and transients) -----------
         print '(a)', 'test 14: the following seed warnings are expected'
         call kiss_seed(put=pat([1_int64, 0_int64, 2359295998_int64, 4050518014_int64]))
         call kiss_seed(get=g)
         if (any(u32(g) /= [1_int64, 362436069_int64, Z0, W0])) then
            status = 14; exit tests
         end if
         call kiss_seed(put=pat([1_int64, 1_int64, 1179647999_int64, 2025259007_int64]))
         call kiss_seed(get=g)
         if (u32(g(3)) /= Z0 .or. u32(g(4)) /= W0) then
            status = 14; exit tests
         end if
      end block tests

      call kiss_seed()               ! leave the default seeds set
   end subroutine model_and_kat_checks

end program test_kiss
