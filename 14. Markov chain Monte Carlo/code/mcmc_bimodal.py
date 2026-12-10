"""mcmc_bimodal.py -- the proposal scale on a two-peak target, 0.7 N(-1.5, 0.5^2) + 0.3 N(1.5, 0.5^2)."""
import numpy as np
from mcmc_tools import mh


def logpost(x):
    x = x[0]
    return np.log(0.7 * np.exp(-0.5 * ((x + 1.5) / 0.5) ** 2) + 0.3 * np.exp(-0.5 * ((x - 1.5) / 0.5) ** 2))


print(" sigma  acceptance  jumps  time in small peak (true 0.30)")
for s in (0.02, 0.1, 0.5, 1.0, 3.0):
    ch, acc = mh(logpost, [-1.5], s, 5000, np.random.default_rng(1))
    x = ch[:, 0]
    jumps = np.count_nonzero(np.diff(np.sign(x)) != 0)
    print(f" {s:5.2f}  {acc:10.2f}  {jumps:5d}  {np.mean(x > 0):.2f}")
