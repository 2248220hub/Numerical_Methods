! mh_knee.f90 -- Metropolis-Hastings for the knee posterior (Lecture 14), in Fortran.
! Reads the periodogram knee_P.txt (columns f, P) and the Laplace covariance knee_C.txt (3x3),
! both written by mcmc_knee.py. Proposal N(0, s^2 C) via the Cholesky factor of C.
!   python mcmc_knee.py          (once, to write the two files)
!   gfortran -O2 mh_knee.f90 -o mh_knee && ./mh_knee
module knee_post
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), allocatable :: f(:), P(:)
  real(dp), parameter :: lo(3) = [-3.25_dp, -2.0_dp, 0.0_dp]
  real(dp), parameter :: hi(3) = [-2.75_dp, 1.69897_dp, 3.0_dp]       ! log10(50) = 1.69897
contains
  function logpost(th) result(lp)                 ! ln posterior = -Whittle(-lnL), flat prior in the box
    real(dp), intent(in) :: th(3)
    real(dp) :: lp
    real(dp), allocatable :: S(:)
    if (any(th < lo) .or. any(th > hi)) then
      lp = -huge(1.0_dp); return                  ! outside the prior: never accepted
    end if
    S = 10.0_dp**th(1) * (1.0_dp + (10.0_dp**th(2) / f)**th(3))
    lp = -sum(log(S) + P / S)
  end function
  subroutine gauss(z)                              ! three N(0,1) numbers (Box-Muller)
    real(dp), intent(out) :: z(3)
    real(dp) :: u(4)
    call random_number(u)
    z(1) = sqrt(-2*log(1-u(1))) * cos(6.283185307179586_dp*u(2))
    z(2) = sqrt(-2*log(1-u(1))) * sin(6.283185307179586_dp*u(2))
    z(3) = sqrt(-2*log(1-u(3))) * cos(6.283185307179586_dp*u(4))
  end subroutine
end module

program mh_knee
  use knee_post
  implicit none
  integer, parameter :: nsteps = 20000, burn = 1000
  real(dp), parameter :: s = 1.4_dp
  real(dp) :: C(3,3), L(3,3), x(3), y(3), z(3), lpx, lpy, u, sum1(3), sum2(3)
  integer :: n, i, t, nacc, iu, ios
  integer, allocatable :: seed(:)

  open(newunit=iu, file="knee_P.txt", status="old")
  n = 0
  do
    read(iu, *, iostat=ios); if (ios /= 0) exit; n = n + 1
  end do
  rewind(iu); allocate(f(n), P(n))
  do i = 1, n
    read(iu, *) f(i), P(i)
  end do
  close(iu)
  open(newunit=iu, file="knee_C.txt", status="old"); read(iu, *) (C(i,:), i = 1, 3); close(iu)

  L = 0                                             ! Cholesky C = L L^T (3x3, by hand)
  L(1,1) = sqrt(C(1,1)); L(2,1) = C(2,1)/L(1,1); L(3,1) = C(3,1)/L(1,1)
  L(2,2) = sqrt(C(2,2) - L(2,1)**2); L(3,2) = (C(3,2) - L(3,1)*L(2,1))/L(2,2)
  L(3,3) = sqrt(C(3,3) - L(3,1)**2 - L(3,2)**2)

  call random_seed(size=i); allocate(seed(i)); seed = 14; call random_seed(put=seed)
  x = [-3.0_dp, 0.0_dp, 1.0_dp]; lpx = logpost(x)
  nacc = 0; sum1 = 0; sum2 = 0
  do t = 1, nsteps
    call gauss(z)
    y = x + s * matmul(L, z)
    lpy = logpost(y)
    call random_number(u)
    if (log(1.0_dp - u) < lpy - lpx) then         ! accept with probability min(1, pi(y)/pi(x))
      x = y; lpx = lpy; nacc = nacc + 1
    end if
    if (t > burn) then                              ! rejected steps count x again
      sum1 = sum1 + x; sum2 = sum2 + x**2
    end if
  end do
  sum1 = sum1 / (nsteps - burn)
  print '(a,i0,a,f6.3)', "N = ", n, " frequencies;  acceptance = ", real(nacc,dp)/nsteps
  print '(a,3f10.4)', "posterior means (log10 s2, log10 fk, alpha): ", sum1
  print '(a,3f10.4)', "posterior sds                              : ", sqrt(sum2/(nsteps-burn) - sum1**2)
end program
