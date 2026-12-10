! intrinsic_seed.f90 -- Task 1.1: initialise RANDOM_NUMBER correctly, then do the same with module kiss.
!   gfortran -std=f2008 -O2 kiss.f90 intrinsic_seed.f90 -o intrinsic_seed && ./intrinsic_seed
! Writes intrinsic_1000.txt and kiss_1000.txt (1000 numbers each). Compile with another compiler (ifx)
! and compare: the intrinsic file changes, the kiss file does not.
program intrinsic_seed
  use, intrinsic :: iso_fortran_env, only: real64, compiler_version
  use kiss, only: kiss_seed, kiss_random
  implicit none
  integer :: i, n, u
  integer, allocatable :: seed(:), saved(:)
  real(real64) :: r, r2

  print '(2a)', 'compiler: ', compiler_version()
  call random_seed(size=n)                       ! 1. how big is the seed (the state)?
  print '(a,i0,a)', 'RANDOM_SEED size = ', n, ' default integers'
  allocate(seed(n), saved(n))
  seed = [(12345 + 7919*i, i = 1, n)]            ! 2. fill ALL of it (with MPI: build it from the rank)
  call random_seed(put=seed)                     ! 3. set it

  open(newunit=u, file='intrinsic_1000.txt', status='replace', action='write')
  do i = 1, 1000
    write(u, '(es24.16)') getRandomNumber()
  end do
  close(u)

  call random_seed(get=saved)                    ! 4. save the state ...
  r = getRandomNumber()
  call random_seed(put=saved)                    ! ... restore it: the next number repeats
  r2 = getRandomNumber()
  print '(a,l1)', 'restart from GET gives the same number: ', r == r2

  call kiss_seed(put=[12345, 6789, 1111, 2222])  ! the same with module kiss (4 seeds)
  open(newunit=u, file='kiss_1000.txt', status='replace', action='write')
  do i = 1, 1000
    call kiss_random(r)
    write(u, '(es24.16)') r
  end do
  close(u)
  print '(a,f18.16)', 'last kiss number: ', r
  print '(a)', 'wrote intrinsic_1000.txt and kiss_1000.txt'

contains

  function getRandomNumber() result(x)           ! a REAL(real64) in [0, 1)
    real(real64) :: x
    call random_number(x)
  end function getRandomNumber

end program intrinsic_seed
