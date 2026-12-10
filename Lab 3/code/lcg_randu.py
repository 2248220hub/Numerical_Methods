"""lcg_randu.py -- linear congruential generators and the RANDU disaster (Lab 3, Part 1).

x_{k+1} = (a x_k + c) mod m,  u_k = x_k / m.
RANDU: a = 65539 = 2^16 + 3, c = 0, m = 2^31.  Since a^2 = 6a - 9 (mod 2^31), every triple obeys
9 u_k - 6 u_{k+1} + u_{k+2} = integer, so all points (u_k, u_{k+1}, u_{k+2}) lie on 15 planes.
"""
import numpy as np


def lcg(a, c, m, seed, n):
    x = np.empty(n, dtype=np.int64); x0 = seed
    for i in range(n):
        x0 = (a * x0 + c) % m
        x[i] = x0
    return x


def period(a, c, m, seed):
    """Brute force: steps until the seed comes back (small m only)."""
    x, k = (a * seed + c) % m, 1
    while x != seed:
        x, k = (a * x + c) % m, k + 1
    return k


print("toy LCG periods, m = 16:")
for a, c in ((5, 3), (5, 2), (3, 3), (13, 1)):
    print(f"  a = {a:2d}, c = {c}: period {period(a, c, 16, 1):2d}   (Hull-Dobell full period needs c odd, a = 1 mod 4)")

x = lcg(65539, 0, 2**31, 1, 30002)
u = x / 2**31
k = 9 * u[:-2] - 6 * u[1:-1] + u[2:]
print("\nRANDU, 30000 triples:  9u_k - 6u_k+1 + u_k+2  takes the values", sorted(set(np.round(k).astype(int).tolist())))
print("  max distance from an integer:", np.abs(k - np.round(k)).max().round(12), " -> all triples lie on 15 planes")
print(f"  RANDU period from seed 1: 2^{np.log2(period(65539, 0, 2**31, 1)):.0f}")

pm = lcg(16807, 0, 2**31 - 1, 1, 10000)   # Park-Miller "minimal standard"
print("\nPark-Miller x_10000 from seed 1 =", pm[-1], "(reference value 1043618065)")
