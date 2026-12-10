"""tasks_part1.py -- Tasks 1.2 and 1.3 of Lab 3 in NumPy, to check the Fortran answers."""
import numpy as np

rng = np.random.default_rng(2026)
n, imin, imax = 10**6, 1, 6
r = rng.random(n)
bad = np.rint((imax - imin) * r).astype(int) + imin           # NINT version: end points half as likely
good = (np.floor((imax - imin + 1) * r)).astype(int) + imin   # INT version: uniform
for name, v in (("NINT", bad), ("INT ", good)):
    f = np.bincount(v, minlength=imax + 1)[imin:] / n * (imax - imin + 1)
    print(f"Task 1.2 {name}: frequency x 6 =", np.round(f, 3))

a, b = -1.0, 3.0
ab = np.where(rng.random(n) <= 0.5, a, b)
print(f"Task 1.3: P(a) = {np.mean(ab == a):.4f}, mean = {ab.mean():.3f} (theory {(a+b)/2}),"
      f" variance = {ab.var():.3f} (theory {(b-a)**2/4})")
