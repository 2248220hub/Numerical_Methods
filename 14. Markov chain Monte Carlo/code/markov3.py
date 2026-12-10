"""markov3.py -- the three-state chain of Lecture 14: stationary distribution, convergence, reversibility."""
import numpy as np

T = np.array([[0.5, 0.25, 0.25],
              [0.8, 0.12, 0.08],
              [0.3, 0.5, 0.2]])                 # T[i, j] = P(i -> j), rows sum to 1
w, V = np.linalg.eig(T.T)                       # left eigenvectors of T
k = np.argmin(abs(w - 1))
pi = np.real(V[:, k]); pi /= pi.sum()
lam2 = sorted(abs(w))[-2]
print("stationary pi =", np.round(pi, 4), "  pi T - pi =", np.abs(pi @ T - pi).max().round(15))
print(f"|lambda_2| = {lam2:.3f}   |lambda_2|^6 = {lam2**6:.1e}")
for n in (2, 5, 6):
    print(f"T^{n} =\n", np.round(np.linalg.matrix_power(T, n), 3))
u0 = np.array([0.4, 0.5, 0.1])
for n in (2, 5, 6, 12):
    u = u0 @ np.linalg.matrix_power(T, n)
    print(f"u({n:2d}) = {np.round(u, 3)}   max|u - pi| = {abs(u - pi).max():.1e}")
print(f"detailed balance? pi1 T12 = {pi[0]*T[0,1]:.3f}, pi2 T21 = {pi[1]*T[1,0]:.3f}")
