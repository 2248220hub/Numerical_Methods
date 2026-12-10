! ============================================================================
! SPRNG_EX3.f90 — Monte Carlo estimate of pi using SPRNG (simple interface).
!
! Random points are drawn uniformly in [-1,1]^2; pi is estimated as four
! times the fraction of samples falling inside the unit circle.
! Supports checkpointing: state is saved/restored via pack_sprng/unpack_sprng.
!
! Modernised from SPRNG_EX3.F (F77) to Fortran 2008:
!   - External functions/subroutines moved into CONTAINS (explicit interface,
!     no need for EXTERNAL declarations or separate compilation).
!   - real*8 -> real(real64), character*N -> character(len=N).
!   - Labelled DO loops replaced by DO / END DO.
!   - OPEN with new-style keywords; INTENT added to dummy arguments.
!   - Arithmetic with pi uses a named constant (EXACT_PI).
!
! Note: sprng_f.h is a C-preprocessor header shipped with the SPRNG library;
!       it cannot be replaced by a Fortran module and must be #include'd.
! ============================================================================

#define SIMPLE_SPRNG
! Header name depends on the SPRNG version/installation:
!   sprng_f.h   — standard name in SPRNG 2.0 source distribution
!   fsprng.h    — alternate name used by some pre-built packages (e.g. Debian/Ubuntu libsprng2-dev)
! If compilation fails with "file not found", try the other name.
#include "sprng_f.h"

program sprng_ex3
  use iso_fortran_env, only: real64, int32
  implicit none

  real(real64), parameter :: EXACT_PI = 3.141592653589793238462643_real64

  integer(int32)       :: n, in_circle, in_old, n_old
  real(real64)         :: pi_est, error, stderror, p
  character(len=7)     :: filename
  integer(int32)       :: gtype

  ! Generator type menu provided by SPRNG
#include "genf_types_menu.h"
  print *, 'Type in a generator type (integers: 0,1,2,3,4,5):'
  read *, gtype

  p = EXACT_PI / 4.0_real64

  call initialize_run(gtype, n, in_old, n_old, filename)

  in_circle = count_in_circle(n)
  in_circle = in_circle + in_old   ! cumulative count inside circle
  n         = n + n_old            ! cumulative sample count

  pi_est   = (4.0_real64 * in_circle) / n
  error    = abs(pi_est - EXACT_PI)
  stderror = 4.0_real64 * sqrt(p * (1.0_real64 - p) / n)

  write(*, '("pi estimated as ",f18.16," from ",i12," samples.")') pi_est, n
  write(*, '("Error = ",g18.8,"  standard error = ",g18.8)')       error, stderror

  call save_state(filename, in_circle, n)

contains

  ! --------------------------------------------------------------------------
  integer(int32) function count_in_circle(n_samples)
    ! Count how many uniform random points in [-1,1]^2 fall inside the
    ! unit circle.  Uses the SPRNG simple interface (SIMPLE_SPRNG defined).
    integer(int32), intent(in) :: n_samples
    integer(int32) :: i, inside
    real(real64)   :: x, y

    inside = 0
    do i = 1, n_samples
      x = 2.0_real64 * sprng() - 1.0_real64
      y = 2.0_real64 * sprng() - 1.0_real64
      if (x*x + y*y < 1.0_real64) inside = inside + 1
    end do
    count_in_circle = inside
  end function count_in_circle

  ! --------------------------------------------------------------------------
  subroutine initialize_run(gtype_in, n_new, in_prev, n_prev, fname)
    ! Initialise SPRNG stream for a new run or restore from a checkpoint file.
    integer(int32),    intent(in)  :: gtype_in
    integer(int32),    intent(out) :: n_new, in_prev, n_prev
    character(len=7),  intent(out) :: fname

    integer(int32)                  :: seed, packed_size, junk
    SPRNG_POINTER                   :: junkPtr
    character(len=1)                :: first_char
    character(len=1)                :: buf(MAX_PACKED_LENGTH)

    print *, 'Enter 9 for a new run, or 2 to continue an old run:'
    read(*, '(a1)') first_char
    print *, 'Enter file name (7 characters) for checkpoint:'
    read(*, '(a7)') fname
    print *, 'Enter number of new samples:'
    read(*,*)  n_new

    if (first_char == '9') then
      seed    = make_sprng_seed()
      junkPtr = init_sprng(seed, CRAYLCG, gtype_in)
      junk    = print_sprng()
      in_prev = 0
      n_prev  = 0
    else
      open(unit=31, file=fname, status='old', form='unformatted', &
           action='read')
      read(31) in_prev, n_prev, packed_size, buf
      close(31)
      junkPtr = unpack_sprng(buf, gtype_in)
    end if
  end subroutine initialize_run

  ! --------------------------------------------------------------------------
  subroutine save_state(fname, in_circ, n_tot)
    ! Serialise the current SPRNG stream state to a checkpoint file.
    character(len=7), intent(in) :: fname
    integer(int32),   intent(in) :: in_circ, n_tot

    integer(int32)   :: packed_size
    character(len=1) :: buf(MAX_PACKED_LENGTH)

    packed_size = pack_sprng(buf)
    open(unit=31, file=fname, status='replace', form='unformatted', &
         action='write')
    write(31) in_circ, n_tot, packed_size, buf
    close(31)
  end subroutine save_state

end program sprng_ex3
