"""pi_streams.py -- the commonest parallel mistake, measured (Lab 3, Part 2).

P "processes" each estimate pi with N points and the results are averaged.
(a) every process seeded with the same number  -> P copies of one estimate: the error does not fall.
(b) one SeedSequence, P spawned children       -> independent streams: the error falls as 1/sqrt(P N).
"""
import numpy as np

N, REPS = 20000, 300


def pi_one(rng):
    x, y = rng.random(N), rng.random(N)
    return 4.0 * np.mean(x * x + y * y < 1.0)


print("   P   same seed   spawned streams   theory 1.64/sqrt(PN)")
for P in (1, 4, 16, 64):
    same, spawn = [], []
    for r in range(REPS):
        same.append(np.mean([pi_one(np.random.default_rng(1000 + r)) for _ in range(P)]))
        kids = np.random.SeedSequence(1000 + r).spawn(P)
        spawn.append(np.mean([pi_one(np.random.default_rng(s)) for s in kids]))
    print(f"  {P:2d}   {np.std(same):.2e}      {np.std(spawn):.2e}        {1.642 / np.sqrt(P * N):.2e}")
