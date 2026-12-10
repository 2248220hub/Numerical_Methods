"""mcmc_knee.py -- sampling the posterior of the knee (Lectures 12-14) with Metropolis-Hastings and emcee.

theta = (log10 sigma2, log10 fk, alpha), flat priors in the box of Lecture 12, Whittle likelihood.
Prints: proposal-scale table, R-hat of 4 chains from the corners of the box, tau and the error of the mean,
thinning, emcee. Writes knee_P.txt and knee_C.txt for the Fortran sampler mh_knee.f90.
"""
import time
import numpy as np
from scipy.optimize import minimize
from knee import frequencies, simulate_periodogram, neg_log_like, TRUTH
from mcmc_tools import mh, gelman_rubin, autocorr_time, batch_means_error

rng = np.random.default_rng(12)                      # the same record as Lecture 12
f = frequencies(T=64.0)
P = simulate_periodogram(f, **TRUTH, rng=rng)
LO = np.array([-3.25, -2.0, 0.0]); HI = np.array([-2.75, np.log10(50.0), 3.0])   # prior box


def logpost(th):
    if np.any(th < LO) or np.any(th > HI):
        return -np.inf
    return -neg_log_like(th, f, P)


th = minimize(neg_log_like, (-3, 0, 1), args=(f, P), method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-8)).x
h = 1e-4; H = np.zeros((3, 3)); E = np.eye(3) * h
for i in range(3):
    for j in range(3):
        H[i, j] = (neg_log_like(th + E[i] + E[j], f, P) - neg_log_like(th + E[i] - E[j], f, P)
                   - neg_log_like(th - E[i] + E[j], f, P) + neg_log_like(th - E[i] - E[j], f, P)) / (4 * h * h)
C = np.linalg.inv(H)                                 # inverse Fisher matrix (Laplace covariance)
print("MLE:", np.round(th, 4), " widths:", np.round(np.sqrt(np.diag(C)), 4))
np.savetxt("knee_P.txt", np.c_[f, P]); np.savetxt("knee_C.txt", C)

# 1. the proposal scale: N(0, s^2 C), 20 000 steps from the maximum
print("\n scale  acceptance  tau(alpha)  Neff of 20000")
for s in (0.1, 0.4, 1.4, 4.0, 12.0):
    ch, acc = mh(logpost, th, s, 20000, np.random.default_rng(1), C)
    tau = autocorr_time(ch[:, 2])
    print(f" {s:5.1f}  {acc:10.3f}  {tau:10.1f}  {20000 / tau:12.0f}")
best = 0
for s in (0.005, 0.01, 0.02, 0.04):                  # isotropic proposal N(0, s^2 I)
    ch, acc = mh(logpost, th, s, 20000, np.random.default_rng(1))
    best = max(best, 20000 / max(autocorr_time(c) for c in ch.T))
print(f"isotropic proposal, best Neff (worst parameter) of 20000: {best:.0f}")

# 2. four chains from the corners of the prior box, s = 1.4
starts = [LO + (HI - LO) * np.array(c) for c in ([.02, .02, .02], [.98, .98, .98], [.02, .98, .5], [.98, .02, .5])]
chains = np.array([mh(logpost, s0, 1.4, 20000, np.random.default_rng(10 + k), C)[0] for k, s0 in enumerate(starts)])
print("\n R-hat, keeping the first N steps of each chain (burn-in included)")
for N in (50, 200, 1000, 5000, 20000):
    print(f" N = {N:5d}: ", np.round(gelman_rubin(chains[:, :N]), 3))
post = chains[:, 1000:]
print(" after a 1000-step burn-in:", np.round(gelman_rubin(post), 4), " split:", np.round(gelman_rubin(post, split=True), 4))

# 3. error of the mean of alpha
a = post[0, :, 2]
tau = autocorr_time(a)
print(f"\n alpha, one chain of {a.size}: tau = {tau:.1f}, Neff = {a.size / tau:.0f}")
print(f"  error of the mean: naive {a.std() / np.sqrt(a.size):.4f}, x sqrt(tau) {a.std() * np.sqrt(tau / a.size):.4f},"
      f" batch means {batch_means_error(a):.4f}, 4 chains {post[:, :, 2].mean(axis=1).std(ddof=1):.4f}")
for k in (1, 5, 20):
    b = a[::k]
    print(f"  thinning 1 in {k:2d}: error {b.std() * np.sqrt(autocorr_time(b) / b.size):.4f}")
flat = post.reshape(-1, 3)
print(" posterior means:", np.round(flat.mean(0), 4), " sds:", np.round(flat.std(0), 4))

# 4. emcee: 32 walkers x 2000 steps from a small ball
try:
    import emcee
    nw = 32; p0 = th + 1e-3 * np.random.default_rng(3).standard_normal((nw, 3))
    t0 = time.time()
    sampler = emcee.EnsembleSampler(nw, 3, logpost)
    sampler.run_mcmc(p0, 2000, progress=False)
    taus = sampler.get_autocorr_time(tol=0)
    fl = sampler.get_chain(discard=500, flat=True)
    print(f"\n emcee: {time.time() - t0:.1f} s, acceptance {sampler.acceptance_fraction.mean():.2f}, tau = {np.round(taus, 1)}")
    print("  means:", np.round(fl.mean(0), 4), " sds:", np.round(fl.std(0), 4))
    print(f"  Neff per 10^4 evaluations: emcee {1e4 / taus.max():.0f}")
except ImportError:
    print("\n (pip install emcee for the ensemble sampler)")
