! ============================================================================
! SPRNG_EX2.f90 — Demonstrates SPRNG with one stream per MPI process.
!
! A distinct stream is created on each process; each process prints a few
! random numbers.
!
! Modernised from SPRNG_EX2.F (F77) to Fortran 2008:
!   - use mpi_f08  replaces  #include <mpif.h>
!   - MPI handles use the opaque Fortran 2008 types (TYPE(MPI_Comm), etc.)
!   - real*8 -> real(real64), do / end do, implicit none, intent
!
! Note: sprng_f.h is a C-preprocessor header shipped with the SPRNG library;
!       it cannot be replaced by a Fortran module and must be #include'd.
!       Uncomment the line below to enable pointer checking.
! ! #define CHECK_POINTERS
! ============================================================================

! Header name depends on the SPRNG version/installation:
!   sprng_f.h   — standard name in SPRNG 2.0 source distribution
!   fsprng.h    — alternate name used by some pre-built packages (e.g. Debian/Ubuntu libsprng2-dev)
! If compilation fails with "file not found", try the other name.
#include "sprng_f.h"

program sprng_ex2
  use mpi_f08,         only: MPI_Init, MPI_Comm_size, MPI_Comm_rank, &
                              MPI_Bcast, MPI_Finalize,                 &
                              MPI_COMM_WORLD, MPI_INTEGER
  use iso_fortran_env, only: real64, int32
  implicit none

  integer(int32)  :: streamnum, nstreams, seed
  SPRNG_POINTER   :: stream
  real(real64)    :: rn
  integer(int32)  :: i, myid, nprocs, ierror, junk
  integer(int32)  :: gtype

  call MPI_Init(ierror)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierror)
  call MPI_Comm_rank(MPI_COMM_WORLD, myid,   ierror)

  streamnum = myid
  nstreams  = nprocs
  seed      = 985456376

  ! Rank 0 reads the generator type, then broadcasts to all processes.
#include "genf_types_menu.h"
  if (myid == 0) then
    print *, 'Type in a generator type (integers: 0,1,2,3,4,5):'
    read *, gtype
  end if
  call MPI_Bcast(gtype, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierror)

  stream = init_sprng(gtype, streamnum, nstreams, seed, SPRNG_DEFAULT)
  write(*, '("Process ",i2,", stream information:")') myid
  junk = print_sprng(stream)

  do i = 1, 3
    rn = sprng(stream)
    write(*, '("Process ",i2,", random number ",i1,": ",f16.14)') myid, i, rn
  end do

  junk = free_sprng(stream)
  call MPI_Finalize(ierror)

end program sprng_ex2
