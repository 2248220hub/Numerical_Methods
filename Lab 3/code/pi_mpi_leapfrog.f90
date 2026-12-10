! pi_mpi_leapfrog.f90 -- pi by hit-or-miss with MPI, one stream per rank by LEAPFROG.
!   mpif90 -O2 pi_mpi_leapfrog.f90 -o pi_mpi && mpirun -np 4 ./pi_mpi
! Generator: Park-Miller x_{k+1} = 16807 x_k mod (2^31 - 1). The serial sequence x_1, x_2, ... is dealt
! out like cards, one POINT (two numbers) at a time: point k uses x_{2k+1}, x_{2k+2}, and rank r takes
! points r, r+P, r+2P, ...  After a point the rank jumps 2P-1 steps with one multiplication by
! A = 16807^(2P-1) mod m, computed once by repeated squaring. Point i of the run always uses the same two numbers, so the
! total number of hits is the SAME for any number of ranks (compare -np 1, 2, 3, 4): random AND reproducible.
! Products are < 2^62: int64 arithmetic, no overflow, standard Fortran.
program pi_mpi_leapfrog
  use mpi_f08
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  integer(int64), parameter :: m = 2147483647_int64, a = 16807_int64, seed = 20262027_int64
  integer(int64), parameter :: npts = 2000000_int64          ! points of the whole run
  integer(int64) :: aJ, x, hits, total, k
  integer :: rank, nproc
  real(real64) :: u, v, pi_est

  call MPI_Init(); call MPI_Comm_rank(MPI_COMM_WORLD, rank); call MPI_Comm_size(MPI_COMM_WORLD, nproc)
  aJ = powmod(a, 2_int64*nproc - 1)                          ! jump to this rank's next point
  x = mod(powmod(a, 2_int64*rank + 1) * seed, m)             ! x_{2r+1}: first number of point r
  hits = 0
  do k = rank, npts - 1, nproc                               ! points k = r, r+P, r+2P, ...
    u = real(x, real64)/m;  x = mod(a*x, m)                  ! x_{2k+1}
    v = real(x, real64)/m;  x = mod(aJ*x, m)                 ! x_{2k+2}, then jump
    if (u*u + v*v < 1.0_real64) hits = hits + 1
  end do
  call MPI_Reduce(hits, total, 1, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD)
  if (rank == 0) then
    pi_est = 4*real(total, real64)/npts
    print '(a,i0,a,i0,a,f10.6,a,f8.6)', 'ranks = ', nproc, '  hits = ', total, '  pi = ', pi_est, &
          ' +- ', 4*sqrt(pi_est/4*(1 - pi_est/4)/npts)
  end if
  call MPI_Finalize()

contains

  pure integer(int64) function powmod(b, e)                  ! b^e mod m by repeated squaring
    integer(int64), intent(in) :: b, e
    integer(int64) :: base, k
    powmod = 1; base = b; k = e
    do while (k > 0)
      if (iand(k, 1_int64) == 1) powmod = mod(powmod*base, m)
      base = mod(base*base, m); k = ishft(k, -1)
    end do
  end function powmod

end program pi_mpi_leapfrog
