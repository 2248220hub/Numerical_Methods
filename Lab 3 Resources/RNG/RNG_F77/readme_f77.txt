================================================================================
 README — RNG_F77   (SPRNG examples, Fortran 77)
================================================================================

Dependencies
------------
  - SPRNG 2.0  (Scalable Parallel Random Number Generators library)
  - MPI (required by SPRNG_EX2.F only)

Header files included from the SPRNG installation:
  sprng_f.h          — SPRNG Fortran interface (macros, SPRNG_POINTER, etc.)
  genf_types_menu.h  — generator-type constants (CRAYLCG, etc.)

Build
-----
  See Makefile in this directory (adapt target names as needed).
  Compile with mpif90 or f77/f90 + the SPRNG include and library paths.

--------------------------------------------------------------------------------
SPRNG_EX1.F — Simple use without explicit initialisation
--------------------------------------------------------------------------------
Generates 3 double-precision random numbers in [0,1) using the SPRNG simple
interface (SIMPLE_SPRNG defined).  No explicit stream initialisation: SPRNG
creates a default stream on the first call to sprng().  Serial, no MPI.

--------------------------------------------------------------------------------
SPRNG_EX2.F — One independent stream per MPI process
--------------------------------------------------------------------------------
MPI parallel program.  Each process creates its own SPRNG stream via
init_sprng(), using its MPI rank as the stream index.  The generator type is
read on rank 0 and broadcast to all processes.  Each process prints 3 random
numbers from its own stream, then frees the stream before MPI_Finalize.
Uses: init_sprng, print_sprng, sprng, free_sprng.
MPI header: #include <mpif.h>

--------------------------------------------------------------------------------
SPRNG_EX3.F — Monte Carlo estimate of pi with checkpointing
--------------------------------------------------------------------------------
Serial program.  Estimates pi by counting uniform random points in [-1,1]^2
that fall inside the unit circle (standard hit-or-miss Monte Carlo).
Supports checkpointing: the SPRNG stream state and cumulative counts are
saved to / restored from a binary file via pack_sprng / unpack_sprng, so
runs can be interrupted and resumed.

Structure (all in one file, separate external program units):
  pif_simple          — main program: drives the estimate, prints result
  count_in_circle(n)  — integer function: draws n points, returns hit count
  initialize_function — subroutine: new run (make_sprng_seed + init_sprng)
                        or restore from checkpoint (unpack_sprng)
  save_state          — subroutine: serialises stream state to file

================================================================================
