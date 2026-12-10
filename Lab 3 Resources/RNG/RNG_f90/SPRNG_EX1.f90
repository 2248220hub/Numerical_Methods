! ============================================================================
! SPRNG_EX1.f90 — Demonstrates SPRNG use without explicit initialisation.
!
! A few double-precision random numbers are generated without the user
! explicitly initialising the stream.  SPRNG automatically initialises a
! stream with a default seed and parameter the first time sprng() is called.
!
! Modernised from SPRNG_EX1.F (F77) to Fortran 2008.
! Note: sprng_f.h is a C-preprocessor header shipped with the SPRNG library;
!       it cannot be replaced by a Fortran module and must be #include'd.
! ============================================================================

#define SIMPLE_SPRNG
! Header name depends on the SPRNG version/installation:
!   sprng_f.h   — standard name in SPRNG 2.0 source distribution
!   fsprng.h    — alternate name used by some pre-built packages (e.g. Debian/Ubuntu libsprng2-dev)
! If compilation fails with "file not found", try the other name.
#include "sprng_f.h"

program sprng_ex1
  use iso_fortran_env, only: real64, int32
  implicit none

  integer(int32) :: i
  real(real64)   :: rn

  print *, 'Printing 3 random numbers in [0,1):'
  do i = 1, 3
    rn = sprng()
    write(*, '(f8.6)') rn
  end do

end program sprng_ex1
