! omp_streams.f90 -- random numbers inside an OpenMP parallel region.
!   gfortran -O2 -fopenmp omp_streams.f90 -o omp_streams && OMP_NUM_THREADS=4 ./omp_streams
! gfortran (>= 7): RANDOM_NUMBER is thread-safe and each thread gets its own xoshiro256** stream,
! jumped 2^128 steps from the master's. Fast and non-overlapping, but WHICH thread draws WHICH number
! depends on scheduling: the total changes with the number of threads. The module kiss, instead,
! has one shared state: never call it from several threads at once.
program omp_streams
  use, intrinsic :: iso_fortran_env, only: real64, int64
  use omp_lib
  implicit none
  integer, parameter :: n = 4000000
  integer, allocatable :: seed(:)
  integer :: i, k
  integer(int64) :: hits
  real(real64) :: x, y, first(0:63)

  call random_seed(size=k); allocate(seed(k)); seed = 20262027; call random_seed(put=seed)
  hits = 0; first = -1
  !$omp parallel private(x, y)
  call random_number(x)
  first(omp_get_thread_num()) = x                  ! the first number of each thread's stream
  !$omp do reduction(+:hits) schedule(static)
  do i = 1, n
    call random_number(x); call random_number(y)
    if (x*x + y*y < 1.0_real64) hits = hits + 1
  end do
  !$omp end do
  !$omp end parallel
  print '(a,i0,a)', 'threads: ', omp_get_max_threads(), '   first number of each thread:'
  print '(4f12.8)', pack(first, first >= 0)
  print '(a,i0,a,f10.6)', 'hits = ', hits, '   pi = ', 4*real(hits, real64)/n
end program omp_streams
