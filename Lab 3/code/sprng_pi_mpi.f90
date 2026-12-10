! sprng_pi_mpi.f90 -- Task 2.5: pi by hit-or-miss with SPRNG and MPI (SPRNG_EX2 + SPRNG_EX3 combined).
! NOT TESTED here (needs a SPRNG installation). Same conventions as the course files SPRNG_EX2.f90:
!   mpif90 -cpp -DUSE_MPI -I$SPRNG/include -o sprng_pi sprng_pi_mpi.f90 -L$SPRNG/lib -lsprng -lstdc++
!   mpirun -np 4 ./sprng_pi
! Check init_sprng's argument order in the manual of YOUR SPRNG version (2.0 and 5.0 differ).
! The header may be called fsprng.h instead of sprng_f.h.
#include "sprng_f.h"

program sprng_pi_mpi
  use mpi_f08
  use iso_fortran_env, only: real64, int32, int64
  implicit none
  integer(int64), parameter :: n = 1000000_int64          ! points PER PROCESS
  integer(int32), parameter :: seed = 985456376
  SPRNG_POINTER :: stream
  integer(int32) :: myid, nprocs, gtype, junk
  integer(int64) :: i, hits, total
  real(real64)   :: x, y, pi_est, p

  call MPI_Init(); call MPI_Comm_rank(MPI_COMM_WORLD, myid); call MPI_Comm_size(MPI_COMM_WORLD, nprocs)
#include "genf_types_menu.h"
  gtype = 0                                               ! 0 = LFG; try 0..5 and compare
  stream = init_sprng(gtype, myid, nprocs, seed, SPRNG_DEFAULT)   ! stream myid of nprocs, SAME seed
  if (myid == 0) junk = print_sprng(stream)

  hits = 0
  do i = 1, n
    x = sprng(stream); y = sprng(stream)
    if (x*x + y*y < 1.0_real64) hits = hits + 1
  end do
  call MPI_Reduce(hits, total, 1, MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD)
  if (myid == 0) then
    pi_est = 4*real(total, real64)/(real(n, real64)*nprocs)
    p = pi_est/4
    print '(a,i0,a,f10.6,a,f9.6)', 'processes = ', nprocs, '   pi = ', pi_est, &
          ' +- ', 4*sqrt(p*(1 - p)/(real(n, real64)*nprocs))     ! error falls as 1/sqrt(P N)
  end if
  junk = free_sprng(stream)
  call MPI_Finalize()
end program sprng_pi_mpi
