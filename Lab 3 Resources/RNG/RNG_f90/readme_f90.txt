================================================================================
 README — RNG_f90   (SPRNG examples, Fortran 2008)
================================================================================

Modernised from RNG_F77.  Functionality is identical; only style and language
standard have changed.  See readme_f77.txt for the description of what each
program does.

Dependencies
------------
  - SPRNG 2.0  (Scalable Parallel Random Number Generators library)
  - Open MPI >= 2.0  (required by SPRNG_EX2.f90 only)
  - Compiler with Fortran 2008 support (gfortran >= 6, ifort >= 17)

Header files included from the SPRNG installation:
  sprng_f.h  or  fsprng.h   — SPRNG Fortran interface.
    The name varies by installation:
      sprng_f.h  — SPRNG 2.0 source distribution (default in these files)
      fsprng.h   — some pre-built packages (e.g. Debian/Ubuntu libsprng2-dev)
    If compilation fails with "file not found", change the #include line
    in the affected source file.
  genf_types_menu.h          — generator-type constants (CRAYLCG, etc.)

Build
-----
  make                        # builds all three executables in bin/
  make SPRNG_DIR=/your/path   # override SPRNG installation prefix
  make clean

The Makefile passes -cpp to mpif90 so the C preprocessor is applied to
.f90 sources (required for #define / #include directives).

--------------------------------------------------------------------------------
Key changes from F77 to F2008
--------------------------------------------------------------------------------
  All files
    real*8        ->  real(real64)   from iso_fortran_env
    integer       ->  integer(int32) from iso_fortran_env
    DO n / CONTINUE  ->  DO / END DO
    character*N   ->  character(len=N)

  SPRNG_EX2.f90 (MPI)
    #include <mpif.h>  ->  use mpi_f08, only: ...
    MPI handles now use the opaque Fortran 2008 types (TYPE(MPI_Comm), etc.)
    exposed by the mpi_f08 module.

  SPRNG_EX3.f90 (Monte Carlo pi)
    External program units (count_in_circle, initialize_function, save_state)
    moved into CONTAINS inside the main program.  This provides automatic
    explicit interfaces and allows INTENT declarations on dummy arguments.
    initialize_function renamed initialize_run to avoid potential name clashes.
    OPEN uses action= and status='replace' instead of status='unknown'.
    pi stored as a named REAL(real64) PARAMETER (EXACT_PI).

================================================================================
