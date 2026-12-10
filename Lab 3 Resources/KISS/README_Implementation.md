# `kiss.f90` — Implementation notes / Note di implementazione

[Italiano](#italiano) · [English](#english)

---

## Italiano

### Contenuto
Modulo Fortran 2008 `kiss` con due procedure pubbliche:

| Procedura | Interfaccia | Analogo intrinseco |
|---|---|---|
| `kiss_random(harvest)` | `impure elemental`, generica | `RANDOM_NUMBER(HARVEST)` |
| `kiss_seed([size, put, get])` | stesse regole | `RANDOM_SEED([SIZE, PUT, GET])` |

e la costante `KISS_SEED_SIZE = 4`. I controlli sul modello numerico e i known-answer test sono nel programma separato `test_kiss.f90`.

### Uso
```fortran
use, intrinsic :: iso_fortran_env, only: int32, int64, real64
use kiss
integer(int32) :: i, a(1000), m(10,10)
integer(int64) :: j
real(real64)   :: r(500)
integer        :: n
integer, allocatable :: s(:)

call kiss_seed(size=n)            ! n = 4
allocate(s(n))
call kiss_seed(put=[12345, 6789, 1111, 2222])
call kiss_random(i)               ! scalare
call kiss_random(a)               ! array di qualsiasi rango
call kiss_random(j)               ! intero a 64 bit
call kiss_random(r)               ! reali in [0,1)
call kiss_seed(get=s)             ! salva lo stato ...
call kiss_seed(put=s)             ! ... e lo ripristina esattamente
call kiss_seed()                  ! torna ai semi di default di Marsaglia
```
Compilazione: `gfortran -std=f2008 -O2 -c kiss.f90`.

`kiss_random` è `impure elemental`: per un argomento array gli elementi sono riempiti in ordine di elemento d'array (F2008, 12.8.3), quindi `call kiss_random(m)` con `m(10,10)` dà esattamente la stessa sequenza di 100 chiamate scalari.

### Algoritmo
È la variante Fortran del KISS di Marsaglia (*Keep It Simple Stupid*, Marsaglia & Zaman 1993): somma modulo $2^{32}$ di tre generatori di struttura algebrica diversa.

$$
\begin{aligned}
x_{n+1} &= 69069\,x_n + 1327217885 \pmod{2^{32}} &&\text{(LCG)}\\
y &\leftarrow y \oplus (y \ll 13),\; y \leftarrow y \oplus (y \gg 17),\; y \leftarrow y \oplus (y \ll 5) &&\text{(xorshift SHR3)}\\
z &\leftarrow 18000\,(z \,\&\, 65535) + (z \gg 16) &&\text{(MWC, }a=18000,\ b=2^{16})\\
w &\leftarrow 30903\,(w \,\&\, 65535) + (w \gg 16) &&\text{(MWC, }a=30903)\\
\mathrm{kiss} &= x + y + (z \ll 16) + w \pmod{2^{32}}
\end{aligned}
$$

Lo stato è $(x,y,z,w)$, 128 bit. Nel modulo ogni componente è memorizzata in `integer(int64)` con valore in $[0, 2^{32}-1]$ e ogni operazione è mascherata a 32 bit: nessun risultato intermedio supera $2^{49}$, quindi **l'aritmetica non va mai in overflow** ed è conforme allo standard. Il codice classico invece sfrutta il wrap-around degli interi con segno a 32 bit, che per lo standard (e per l'ottimizzatore di gcc) è comportamento indefinito.

Nota: il KISS in C del 1999 (*"Random numbers for C: End, at last?"*) usa invece la terna xorshift (17,13,5) e moltiplicatori MWC 36969 e 18000. Ho verificato che la terna (17,13,5) **non** ha periodo massimo: partendo da $y=123456789$ il ciclo è lungo 306 706 140 invece di $2^{32}-1$. La terna (13,17,5) usata qui ha periodo pieno (verificato per enumerazione diretta). Per questo il modulo implementa la variante Fortran.

### Uscite e intervalli
| `harvest` | Valori | Costruzione |
|---|---|---|
| `integer(int32)` | $[-2^{31},\, 2^{31}-1]$, tutti i $2^{32}$ valori equiprobabili | una estrazione; i 32 bit sono copiati come pattern in complemento a due (lettura senza segno: $[0, 2^{32}-1]$) |
| `integer(int64)` | $[-2^{63},\, 2^{63}-1]$ | due estrazioni, la prima va nella parola alta |
| `real(real32)` | $\{k\,2^{-24}\}$, $k=0,\dots,2^{24}-1$, cioè $[0,1)$ | i 24 bit alti di un'estrazione |
| `real(real64)` | $\{k\,2^{-53}\}$, cioè $[0,1)$ | 27 + 26 bit da due estrazioni |

Lo zero può uscire, l'uno mai, come per `RANDOM_NUMBER`.
Interi in $[0, n)$: `k = ishft(iand(int(i, int64), 4294967295_int64) * n, -32)` (metodo moltiplica-e-shifta, Lemire 2019). Il bias è al più $n/2^{32}$; se serve una distribuzione esatta, usare il rigetto.

### Periodo $N_c$
| Componente | Periodo |
|---|---|
| LCG ($a \equiv 1 \bmod 4$, $c$ dispari) | $2^{32}$ per ogni $x_0$ (Hull–Dobell) |
| SHR3 (13,17,5) | $2^{32}-1$ per ogni $y_0 \neq 0$ |
| MWC $a=18000$: $p = a\,2^{16}-1 = 1179647999$, primo sicuro | $(p-1)/2 = 589823999 \approx 2^{29.14}$ |
| MWC $a=30903$: $p = 2025259007$, primo sicuro | $(p-1)/2 = 1012629503 \approx 2^{29.92}$ |

Il periodo dell'MWC è l'ordine di $b=2^{16}$ in $\mathbb{Z}_p^*$. Per entrambi i moltiplicatori ho verificato che $p$ e $(p-1)/2$ sono primi e che l'ordine è $(p-1)/2$. I quattro periodi sono coprimi a due a due, quindi

$$
N_c = 2^{32}\,(2^{32}-1)\,(18000\cdot 2^{15}-1)\,(30903\cdot 2^{15}-1) = 11017745545677080263467615103525847040 \approx 1.10\times10^{37} \approx 2^{123.05}.
$$

**Ogni** seme valido dà esattamente questo periodo: gli stati validi formano 4 cicli disgiunti di lunghezza $N_c$ (2 cicli per ciascun MWC).

### Scelta dei 4 semi `put = [x, y, z, w]`
Di ogni elemento contano solo i 32 bit bassi; i valori negativi valgono come pattern in complemento a due.

* **x**: qualsiasi valore.
* **y**: deve essere **≠ 0** (0 è punto fisso dello xorshift).
* **z**: no stati degeneri dell'MWC 18000, cioè i punti fissi $0$ e $p$ e i transitori che vi cadono: $z \notin \{0,\ 1179647999,\ 2359295998,\ 3538943997\}$.
* **w**: $w \notin \{0,\ 2025259007,\ 4050518014\}$.

Gli elenchi sono completi: li ho ottenuti enumerando tutti i $2^{32}$ valori. `kiss_seed(put=...)` rileva i semi degeneri, li sostituisce con i default e lo segnala su `error_unit`.
In pratica conviene usare semi "ben mescolati" (bit 0/1 bilanciati), non 1, 2, 3, 4. Per avere semi diversi a ogni esecuzione:
```fortran
real(real64) :: q(4)
call random_seed()            ! gfortran >= 7: semina dal sistema operativo
call random_number(q)
call kiss_seed(put=int(q*2147483647.0_real64) + 1)   ! tutti > 0
```
Il comportamento di `random_seed()` senza argomenti dipende dal compilatore.

### Intervallo d'uso ottimale
La regola classica (Knuth, TAOCP vol. 2; L'Ecuyer) è usare $n \ll \sqrt{N_c}$ estrazioni:

$$
\sqrt{N_c} \approx 3.3\times10^{18} \approx 2^{61.5}.
$$

Per i generatori lineari i test sulle *birthday spacings* e sui punti vicini rivelano il reticolo già a $n \sim 16\,N^{1/3}$ (L'Ecuyer, Cordeau & Simard 2000). Una stima prudente è quindi $N_c^{1/3} \approx 2.2\times10^{12} \approx 2^{41}$. KISS non è lineare su un unico anello (combina aritmetica mod $2^{32}$ e GF(2)), quindi questo limite è conservativo: è una mia valutazione, non un risultato pubblicato per questo generatore.
Ordini di grandezza: a $10^9$ estrazioni/s, $2^{41}$ si raggiunge in ~40 min e $\sqrt{N_c}$ in ~100 anni. Per lezioni e codici di prova il limite non è mai stringente.

Flussi paralleli con semi casuali indipendenti: non c'è jump-ahead, ma la probabilità di sovrapposizione fra $M$ flussi lunghi $L$ è $\lesssim M^2 L / N_c$. Con $M=10^3$, $L=10^{12}$ fa ~$10^{-19}$.

### Test: `test_kiss.f90`
```
gfortran -std=f2008 -O2 kiss.f90 test_kiss.f90 -o test_kiss && ./test_kiss
```
Da eseguire dopo ogni modifica del modulo o cambio di compilatore/opzioni. I controlli 1–14 sono ispirati a `ran_init` di *Numerical Recipes in Fortran 90*. Qui però l'aritmetica del generatore non dipende dal wrap-around, quindi i test riguardano solo ciò che resta dipendente dal processore:

1. `bit_size` di `int32`/`int64`;
2. `huge(int32) = 2^31-1`, intero di default con almeno 31 cifre;
3. $-\mathrm{huge}-1$ rappresentabile con pattern `100…0` (complemento a due);
4. `ibset(0_int32,31) = -2^31` (usato per costruire l'uscita);
5. `popcnt(-1)=32`, `not(0)=-1`, `not(-1)=0`;
6. `not(huge)<0`, `not(-huge-1)=huge`;
7. `ishft` logico sui negativi;
8. estensione del segno `int32 → int64`;
9. reali in base 2 con almeno 53/24 cifre;
10–11. known-answer test: prime 5 uscite e uscita $10^6$-esima con stato finale, confrontate con un'implementazione C indipendente in `uint32_t`;
12. round-trip `get`/`put`;
13. reali in $[0,1)$;
14. rilevamento dei semi degeneri.

In caso di errore stampa il numero del primo test fallito e termina con `error stop` (codice di uscita non nullo). I warning sui semi del test 14 sono attesi. Seguono diagnostiche: ordine degli elementi negli array, momenti, $\chi^2$ sui byte, velocità.

### Verifiche eseguite
* $10^5$ uscite identiche a un riferimento C con `uint32_t`, con `-O0 -fcheck=all -ftrapv` (nessuna trap di overflow), `-O3 -march=native -ffast-math`, `-fsanitize=undefined` e `-fdefault-integer-8`.
* Momenti real64: media 0.49993, $12\,\mathrm{Var}$ = 0.99987 ($10^7$ valori); $\chi^2$ su byte alto e basso: 252.2 con 255 gradi di libertà.
* TestU01 1.2.3 (L'Ecuyer & Simard 2007) sulla sequenza dai semi di default: **SmallCrush** (15 statistiche) e **Crush** (144 statistiche) superati, *All tests were passed*. BigCrush non eseguito (~4 h); per il KISS C del 1999, strutturalmente analogo, è documentato il superamento di tutti i test TestU01.
* Il KISS C del 1999 riproduce il valore di controllo di Marsaglia (1372460312): questo convalida il riferimento C usato.

### Limiti
Non è thread-safe (stato unico nel modulo). Non è crittografico. Il generatore intrinseco di gfortran (xoshiro256**) è più veloce, circa 175 contro 128 M reali/s: KISS serve per portabilità e riproducibilità tra compilatori.

---

## English

### Contents
Fortran 2008 module `kiss` with two public procedures:

| Procedure | Interface | Intrinsic counterpart |
|---|---|---|
| `kiss_random(harvest)` | `impure elemental`, generic | `RANDOM_NUMBER(HARVEST)` |
| `kiss_seed([size, put, get])` | same rules | `RANDOM_SEED([SIZE, PUT, GET])` |

plus the constant `KISS_SEED_SIZE = 4`. Numeric-model checks and known-answer tests live in the separate program `test_kiss.f90`.

### Usage
See the Italian section for a code example; the calls are identical to `RANDOM_NUMBER`/`RANDOM_SEED`. `harvest` may be `integer(int32)`, `integer(int64)`, `real(real32)` or `real(real64)`, scalar or an array of any rank. Arrays are filled in array element order (F2008, 12.8.3), so the sequence does not depend on the shape. With no argument, `kiss_seed()` restores Marsaglia's default seeds, so runs are reproducible.

### Algorithm
This is Marsaglia's Fortran variant of KISS (Marsaglia & Zaman 1993): the sum mod $2^{32}$ of an LCG ($69069x + 1327217885$), a 13/17/5 xorshift, and two multiply-with-carry generators with $a = 18000$ and $30903$, $b = 2^{16}$ (equations above). Each state word is stored in `integer(int64)` in $[0,2^{32}-1]$ with 32-bit masking. No intermediate value exceeds $2^{49}$, so the code never overflows and is standard-conforming. The classic code relies on signed 32-bit wrap-around, which is undefined behaviour.
The 1999 C KISS uses the xorshift triple (17,13,5). I checked that this triple is **not** full-period: from $y=123456789$ the cycle has length 306 706 140, not $2^{32}-1$. The (13,17,5) triple used here is full-period.

### Output ranges
`int32`: $[-2^{31}, 2^{31}-1]$, all $2^{32}$ values equally likely (unsigned reading: $[0,2^{32}-1]$). `int64`: $[-2^{63}, 2^{63}-1]$, built from two draws with the first as the high word. `real32`: $k\,2^{-24}$. `real64`: $k\,2^{-53}$. Both real kinds lie in $[0,1)$: 0 can occur, 1 never does.
For integers in $[0,n)$, use multiply-and-shift (Lemire 2019); its bias is at most $n/2^{32}$.

### Period
$N_c = 2^{32}(2^{32}-1)(18000\cdot2^{15}-1)(30903\cdot2^{15}-1) \approx 1.10\times10^{37} \approx 2^{123.05}$. The four component periods are pairwise coprime. Both MWC moduli $p=a\,2^{16}-1$ are safe primes, and the order of $2^{16}$ mod $p$ is $(p-1)/2$ (verified). Every valid seed gives exactly $N_c$: the valid states form 4 disjoint cycles.

### Seeds `put = [x, y, z, w]`
Only the low 32 bits of each element are used.
* `x`: any value.
* `y`: must be ≠ 0.
* `z`: $\notin\{0, 1179647999, 2359295998, 3538943997\}$.
* `w`: $\notin\{0, 2025259007, 4050518014\}$.

These lists are complete: they come from exhaustive enumeration of all $2^{32}$ values and cover the MWC fixed points and the transient states that fall into them. Degenerate seeds are replaced by the defaults, with a warning. Prefer well-mixed seeds over small integers.

### Recommended range of use
Use $n \ll \sqrt{N_c} \approx 3.3\times10^{18}$ draws. A conservative figure, by analogy with the $\sim16\,N^{1/3}$ birthday-spacing detection threshold for linear generators (L'Ecuyer, Cordeau & Simard 2000), is $N_c^{1/3} \approx 2.2\times10^{12}$. KISS is not linear over a single ring, so this is my own conservative estimate, not a published bound for this generator. For $M$ parallel streams of length $L$ with random seeds, the overlap probability is $\lesssim M^2L/N_c$.

### Tests: `test_kiss.f90`
Build and run with `gfortran -std=f2008 -O2 kiss.f90 test_kiss.f90 -o test_kiss && ./test_kiss` after any change to the module or to the compiler/flags. Tests 1–9 check the integer and real model that is still processor-dependent: two's-complement interpretation of bit 31, logical `ishft`, sign extension, and real radix and digits. Tests 10–11 are known-answer tests against an independent `uint32_t` C implementation. Tests 12–14 check the `get`/`put` round trip, the real ranges, and the rejection of degenerate seeds. On failure the program prints the number of the first failed test and ends with `error stop` (non-zero exit status). The seed warnings printed by test 14 are expected. Diagnostics follow: array element order, moments, byte $\chi^2$, speed.

### Verification
Identical to an independent `uint32_t` C reference for $10^5$ draws under `-ftrapv`, `-O3 -ffast-math`, `-fsanitize=undefined` and `-fdefault-integer-8`. TestU01 1.2.3: **SmallCrush** (15 statistics) and **Crush** (144 statistics) passed. BigCrush was not run.

### Limitations
The generator is not thread-safe and not cryptographic. gfortran's intrinsic xoshiro256** is faster; KISS is chosen here for portability and cross-compiler reproducibility.

---

## References
* G. Marsaglia, A. Zaman (1993), *The KISS generator*, Tech. Rep., Dept. of Statistics, Florida State University.
* G. Marsaglia (1999), *Random numbers for C: End, at last?*, posting to sci.stat.math / sci.math, 20 Jan 1999.
* G. Marsaglia (2003), *Xorshift RNGs*, J. Stat. Softw. 8(14), doi:10.18637/jss.v008.i14.
* P. L'Ecuyer, R. Simard (2007), *TestU01: A C library for empirical testing of random number generators*, ACM TOMS 33(4), 22, doi:10.1145/1268776.1268777.
* P. L'Ecuyer, J.-F. Cordeau, R. Simard (2000), *Close-point spatial tests and their application to random number generators*, Oper. Res. 48(2), 308–317.
* D. E. Knuth (1997), *The Art of Computer Programming*, Vol. 2, 3rd ed., §3.2–3.3.
* W. H. Press et al. (1996), *Numerical Recipes in Fortran 90*, CUP, §B7 (`ran_state`).
* D. Lemire (2019), *Fast random integer generation in an interval*, ACM TOMACS 29(1), 3, doi:10.1145/3230636.
