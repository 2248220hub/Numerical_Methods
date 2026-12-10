"""counter_repro.py -- counter-based streams: the same answer for any number of processes (Lab 3, Part 2).

Philox maps (key, counter) -> random bits. Point i of the run uses counter block i, whoever computes it,
so splitting N points over P workers in contiguous blocks gives bit-identical totals for every P.
"""
import numpy as np
from numpy.random import Philox, Generator

N, KEY = 1_200_000, 2026


def hits_points(start, n):
    """Point i uses block i exactly: random_raw gives 4 uint64 per block, we use 2 of them."""
    bg = Philox(key=KEY); bg.advance(int(start))
    raw = bg.random_raw(4 * n).reshape(n, 4)[:, :2]
    xy = (raw >> np.uint64(11)) * 2.0 ** -53
    return int(np.count_nonzero((xy ** 2).sum(1) < 1.0))


print("  P   total hits (counter-based)   total hits (per-rank seeds)")
for P in (1, 2, 3, 8, 24):
    edges = np.linspace(0, N, P + 1).astype(int)
    c = sum(hits_points(a, b - a) for a, b in zip(edges[:-1], edges[1:]))
    s = sum(int(np.count_nonzero((np.random.default_rng([KEY, r]).random((b - a, 2)) ** 2).sum(1) < 1))
            for r, (a, b) in enumerate(zip(edges[:-1], edges[1:])))
    print(f" {P:2d}   {c:12d}                  {s:12d}")
print("pi =", 4 * c / N)
