# `kiss.f90` — generatore KISS di Marsaglia / Marsaglia's KISS generator

[Italiano](#italiano) · [English](#english)

Dettagli su algoritmo, verifiche e riferimenti: `README_Implementation.md`.
Algorithm, verification and references: `README_Implementation.md`.

---

## Italiano

### Cosa offre
Il modulo `kiss` è un generatore di numeri pseudo-casuali che si usa come gli intrinseci `RANDOM_NUMBER` e `RANDOM_SEED`, ma dà la stessa sequenza su qualsiasi compilatore.

| Procedura | Analogo intrinseco |
|---|---|
| `call kiss_random(harvest)` | `call random_number(harvest)` |
| `call kiss_seed([size=…, put=…, get=…])` | `call random_seed([size=…, put=…, get=…])` |

### Compilazione
```
gfortran -std=f2008 -O2 -c kiss.f90
gfortran -O2 kiss.o mio_programma.f90 -o mio_programma
```
Prova del modulo (da rifare dopo ogni modifica o cambio di compilatore):
```
gfortran -std=f2008 -O2 kiss.f90 test_kiss.f90 -o test_kiss && ./test_kiss
```
Gli avvisi sui semi stampati dal test 14 sono attesi.

### Esempio
```fortran
program esempio
   use, intrinsic :: iso_fortran_env, only: int32, int64, real64
   use kiss
   implicit none
   integer(int32) :: i, a(1000)
   integer(int64) :: j
   real(real64)   :: r(500)
   integer        :: n
   integer, allocatable :: s(:)

   call kiss_seed(put=[12345, 6789, 1111, 2222])   ! semi scelti dall'utente
   call kiss_random(i)        ! un intero
   call kiss_random(a)        ! un array (qualsiasi rango)
   call kiss_random(j)        ! intero a 64 bit
   call kiss_random(r)        ! reali in [0,1)

   call kiss_seed(size=n)     ! n = 4
   allocate(s(n))
   call kiss_seed(get=s)      ! salva lo stato ...
   call kiss_seed(put=s)      ! ... e lo ripristina esattamente

   call kiss_seed()           ! torna ai semi di default
end program esempio
```
Senza alcuna chiamata a `kiss_seed`, il generatore parte dai semi di default: ogni esecuzione dà la stessa sequenza.

### Valori prodotti
| Tipo di `harvest` | Intervallo |
|---|---|
| `integer(int32)` | da $-2^{31}$ a $2^{31}-1$, tutti i valori equiprobabili |
| `integer(int64)` | da $-2^{63}$ a $2^{63}-1$ |
| `real(real32)`, `real(real64)` | $[0,1)$: lo 0 può uscire, l'1 mai |

Uno scalare o un array di qualsiasi forma: un array viene riempito come con tante chiamate scalari in sequenza.

Interi uniformi in $[0, n)$, con $n \le 2^{31}$ e `i` di tipo `integer(int32)`:
```fortran
k = ishft(iand(int(i, int64), 4294967295_int64) * n, -32)
```
L'errore sulla probabilità di ciascun valore è al più $n/2^{32}$.

### Semi: `put = [x, y, z, w]`
Quattro interi di default. Vincoli:
* **x**: qualsiasi valore;
* **y**: diverso da 0;
* **z**: diverso da 0, 1179647999, 2359295998, 3538943997;
* **w**: diverso da 0, 2025259007, 4050518014.

`kiss_seed(put=…)` controlla i semi da sola: un seme non valido viene sostituito con il default, con un avviso su stderr. Conviene usare semi con cifre "mescolate", non 1, 2, 3, 4. Per avere semi diversi a ogni esecuzione:
```fortran
real(real64) :: q(4)
call random_seed()            ! gfortran: semina dal sistema operativo
call random_number(q)
call kiss_seed(put=int(q*2147483647.0_real64) + 1)
```

### Periodo e intervallo di utilizzo
* Periodo, uguale per ogni seme valido: $N_c \approx 1.1\times10^{37} \approx 2^{123}$.
* Numero massimo di estrazioni consigliato: molto meno di $\sqrt{N_c} \approx 3\times10^{18}$.
* Limite prudente: $N_c^{1/3} \approx 2\times10^{12}$ estrazioni, circa mezz'ora a $10^9$ estrazioni al secondo.

Per esercitazioni e codici di prova questi limiti non si raggiungono mai. Ogni estrazione `int64` o `real64` usa due numeri della sequenza.

### Limiti d'uso
* Non usarlo con più thread OpenMP contemporaneamente: lo stato è unico e condiviso.
* Non usarlo per crittografia.

---

## English

### What it provides
Module `kiss` is a pseudo-random number generator used exactly like the intrinsics `RANDOM_NUMBER` and `RANDOM_SEED`, but it gives the same sequence with any compiler.

| Procedure | Intrinsic counterpart |
|---|---|
| `call kiss_random(harvest)` | `call random_number(harvest)` |
| `call kiss_seed([size=…, put=…, get=…])` | `call random_seed([size=…, put=…, get=…])` |

### Building
```
gfortran -std=f2008 -O2 -c kiss.f90
gfortran -O2 kiss.o my_program.f90 -o my_program
```
Module test (rerun after any change or compiler switch):
```
gfortran -std=f2008 -O2 kiss.f90 test_kiss.f90 -o test_kiss && ./test_kiss
```
The seed warnings printed by test 14 are expected.

### Example
See the Italian section: the code is the same. If `kiss_seed` is never called, the generator starts from the default seeds, so every run gives the same sequence.

### Output
| `harvest` type | Range |
|---|---|
| `integer(int32)` | $-2^{31}$ to $2^{31}-1$, all values equally likely |
| `integer(int64)` | $-2^{63}$ to $2^{63}-1$ |
| `real(real32)`, `real(real64)` | $[0,1)$: 0 can occur, 1 never does |

`harvest` may be a scalar or an array of any shape. An array is filled as if by successive scalar calls. For uniform integers in $[0,n)$, use the multiply-and-shift line from the Italian section; the error on each value's probability is at most $n/2^{32}$.

### Seeds: `put = [x, y, z, w]`
Four default integers.
* **x**: any value.
* **y**: must be non-zero.
* **z**: must not be 0, 1179647999, 2359295998 or 3538943997.
* **w**: must not be 0, 2025259007 or 4050518014.

`kiss_seed(put=…)` checks the seeds itself: an invalid seed is replaced by the default, with a warning on stderr. Prefer well-mixed digits over 1, 2, 3, 4. See the Italian section for seeding from the system clock or OS.

### Period and usable range
* Period, the same for every valid seed: $N_c \approx 1.1\times10^{37} \approx 2^{123}$.
* Recommended maximum: far fewer than $\sqrt{N_c} \approx 3\times10^{18}$ draws.
* Conservative limit: $N_c^{1/3} \approx 2\times10^{12}$ draws, about half an hour at $10^9$ draws per second.

Each `int64` or `real64` value uses two draws from the sequence.

### Limitations
* Do not call it from several OpenMP threads at once: the state is single and shared.
* Not for cryptography.
