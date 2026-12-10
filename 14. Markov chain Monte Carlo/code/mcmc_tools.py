"""mcmc_tools.py -- the building blocks of Lecture 14 (Markov chain Monte Carlo).

mh(logpost, x0, scale, nsteps, rng, cov)   Metropolis-Hastings with a Gaussian proposal N(0, scale^2 C)
gelman_rubin(chains, split=False)          potential scale reduction factor R-hat, one per parameter
autocorr_time(x, c=5)                      integrated autocorrelation time tau = 1 + 2 sum rho(t), Sokal window
batch_means_error(x, nb=50)                error of the mean of a correlated chain from block means
"""
import numpy as np


def mh(logpost, x0, scale, nsteps, rng, cov=None):
    """Random-walk Metropolis-Hastings. Returns (chain [nsteps, d], acceptance rate).
    Works with ln(posterior): the ratio of two likelihoods of thousands of bins would under/overflow."""
    x = np.atleast_1d(np.array(x0, float))
    L = np.linalg.cholesky(cov) if cov is not None else np.eye(x.size)
    lp = logpost(x)
    chain = np.empty((nsteps, x.size)); acc = 0
    for t in range(nsteps):
        y = x + scale * (L @ rng.standard_normal(x.size))     # symmetric proposal: Q cancels
        lpy = logpost(y)                                       # -inf outside the prior
        if np.log(rng.random()) < lpy - lp:                    # accept with prob min(1, pi(y)/pi(x))
            x, lp = y, lpy; acc += 1
        chain[t] = x                                           # rejected: x is counted again
    return chain, acc / nsteps


def gelman_rubin(chains, split=False):
    """chains: array [K, N, d]. R-hat = sqrt(V/W) for each parameter (Gelman & Rubin 1992)."""
    c = np.asarray(chains, float)
    if c.ndim == 2:
        c = c[..., None]
    if split:                                                  # each chain cut in two halves
        n = c.shape[1] // 2
        c = np.concatenate([c[:, :n], c[:, n:2 * n]], axis=0)
    K, N, _ = c.shape
    means, var = c.mean(axis=1), c.var(axis=1, ddof=1)
    B = N / (K - 1) * np.sum((means - means.mean(axis=0)) ** 2, axis=0)   # between chains
    W = var.mean(axis=0)                                                    # within chains
    V = (N - 1) / N * W + (K + 1) / (K * N) * B
    return np.sqrt(V / W)


def acf(x):
    """Normalised autocorrelation function rho(t) via FFT."""
    x = np.asarray(x, float) - np.mean(x)
    n = x.size
    f = np.fft.rfft(x, 2 * n)
    r = np.fft.irfft(f * np.conj(f))[:n]
    return r / r[0]


def autocorr_time(x, c=5.0):
    """tau = 1 + 2 sum_{t>=1}^{M} rho(t), with the smallest window M >= c tau(M) (Sokal; emcee uses it)."""
    rho = acf(x)
    taus = 2.0 * np.cumsum(rho) - 1.0                          # tau(M) for M = 0, 1, 2, ...
    m = np.arange(taus.size) < c * taus
    M = np.argmin(m) if not m.all() else taus.size - 1
    return taus[M]


def batch_means_error(x, nb=50):
    """Error of the mean from the scatter of nb block means."""
    x = np.asarray(x, float)
    L = x.size // nb
    b = x[:nb * L].reshape(nb, L).mean(axis=1)
    return b.std(ddof=1) / np.sqrt(nb)
