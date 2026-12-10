"""mcmc_gauss.py -- correlated targets: isotropic MH vs emcee (affine invariance), and Gibbs sampling."""
import numpy as np
from mcmc_tools import mh, autocorr_time

EPS = 0.01


def logpost(x, stretch=1.0):        # pi(x) ~ exp(-(x1-x2)^2/(2 eps) - (x1+x2)^2/2), optionally x1 -> x1/stretch
    x1, x2 = x[0] / stretch, x[1]
    return -(x1 - x2) ** 2 / (2 * EPS) - (x1 + x2) ** 2 / 2


def best_mh(stretch, steps=(0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20)):
    out = []
    for s in steps:
        ch, acc = mh(lambda x: logpost(x, stretch), [0, 0], s, 50000, np.random.default_rng(2))
        out.append((max(autocorr_time(c) for c in ch.T), s, acc))
    return min(out)


for st in (1, 100):
    tau, s, acc = best_mh(st)
    print(f"x1 stretched x{st:3d}: isotropic MH best step {s}, acceptance {acc:.2f}, tau = {tau:.0f}")
try:
    import emcee
    for st in (1, 100):
        p0 = np.random.default_rng(4).standard_normal((32, 2)) * 1e-2 * np.array([st, 1])
        s = emcee.EnsembleSampler(32, 2, lambda x: logpost(x, st)); s.run_mcmc(p0, 5000, progress=False)
        print(f"x1 stretched x{st:3d}: emcee tau = {s.get_autocorr_time(tol=0).max():.0f}")
except ImportError:
    pass

print("\nGibbs sampling, bivariate Gaussian with correlation rho (unit variances)")
print("  rho   tau measured  (1+rho^2)/(1-rho^2)")
rng = np.random.default_rng(5)
for rho in (0.0, 0.5, 0.9, 0.98, 0.99):
    n = 200000; x = np.zeros(n); y = 0.0; s = np.sqrt(1 - rho ** 2)
    for t in range(n):                                   # x | y ~ N(rho y, 1-rho^2), then y | x
        xt = rho * y + s * rng.standard_normal()
        y = rho * xt + s * rng.standard_normal()
        x[t] = xt
    print(f"  {rho:4.2f}  {autocorr_time(x, c=8):12.1f}  {(1 + rho**2) / (1 - rho**2):12.1f}")
