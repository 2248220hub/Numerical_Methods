! tasks_1_2_3.f90 -- Tasks 1.2 and 1.3 of Lab 3 with module kiss (reproducible on any compiler).
!   gfortran -std=f2008 -O2 kiss.f90 tasks_1_2_3.f90 -o tasks && ./tasks
program tasks_1_2_3
  use, intrinsic :: iso_fortran_env, only: real64, int64
  use kiss, only: kiss_seed, kiss_random
  implicit none
  integer, parameter :: n = 1000000, imin = 1, imax = 6
  integer(int64) :: cnt_nint(imin:imax), cnt_int(imin:imax)
  integer :: i, k
  real(real64) :: s1, s2, v, na

  call kiss_seed(put=[20262027, 362436069, 521288629, 916191069])
  cnt_nint = 0; cnt_int = 0
  do i = 1, n
    k = getRandomNumberIn(imin, imax);  cnt_nint(k) = cnt_nint(k) + 1
    k = getRandomIntUniform(imin, imax); cnt_int(k) = cnt_int(k) + 1
  end do
  print '(a,6f7.3)', 'Task 1.2  NINT version, frequency x 6: ', 6.0_real64*cnt_nint/n
  print '(a,6f7.3)', 'Task 1.2  INT  version, frequency x 6: ', 6.0_real64*cnt_int/n

  s1 = 0; s2 = 0; na = 0
  do i = 1, n
    v = getRandomAorB(-1.0_real64, 3.0_real64)
    s1 = s1 + v; s2 = s2 + v*v
    if (v == -1.0_real64) na = na + 1
  end do
  s1 = s1/n
  print '(a,f7.4,a,f6.3,a,f6.3)', 'Task 1.3  P(a) = ', na/n, '  mean = ', s1, '  variance = ', s2/n - s1**2

contains

  function getRandomNumber() result(x)
    real(real64) :: x
    call kiss_random(x)                          ! in [0, 1): 1.0 never comes out
  end function

  function getRandomNumberIn(imin, imax) result(k)      ! the function of Task 1.2 (biased!)
    integer, intent(in) :: imin, imax
    integer :: k
    k = nint((imax - imin) * getRandomNumber()) + imin  ! the end points get half an interval each
  end function

  function getRandomIntUniform(imin, imax) result(k)    ! the fix: every integer gets width 1
    integer, intent(in) :: imin, imax
    integer :: k
    k = int((imax - imin + 1) * getRandomNumber()) + imin
  end function

  function getRandomAorB(a, b) result(v)                ! Task 1.3: a or b with probability 1/2
    real(real64), intent(in) :: a, b
    real(real64) :: v
    if (getRandomNumber() <= 0.5_real64) then
      v = a
    else
      v = b
    end if
  end function

end program tasks_1_2_3
