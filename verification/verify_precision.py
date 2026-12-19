"""Finite checks for the precision-dependent construction using Dicke states.

Run with Python 3, NumPy and SciPy. Two markers on an all-left path have
a_1 = a_2 = 1. The other marker has zero weight and stays in its vacuum.
A matrix entry (i,j) is a normalized Dicke amplitude for the two groups
of replicas. These tests cover finite examples only.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.linalg import expm
from scipy.special import gammaln


Y = np.array([0.8, 0.6])
RADIUS = 9 / 8


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=2e-10, rtol=2e-10)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def sq(x):
    return float(np.vdot(x, x).real)


def dicke_data(length):
    r = np.arange(length + 1)
    edges = np.sqrt(r[1:] * (length + 1 - r[1:]))
    lowering = np.diag(edges, 1)
    # H = R(pi/4) Z. Each Y eigenvector is a column of diag(1,i) H.
    h = expm((np.pi / 4) * (lowering.T - lowering)) * (-1.0)**r
    y_basis = (1j**r[:, None]) * h
    # Vacuum amplitudes in the sign basis, where r counts negative signs.
    vacuum = np.exp(0.5 * (gammaln(length + 1) - gammaln(r + 1)
                           - gammaln(length - r + 1) - length * np.log(2)))
    close(y_basis @ vacuum, np.eye(1, length + 1)[0])
    return r, edges, y_basis, vacuum


def group_numbers(state, r):
    return np.array([np.sum(r * (state**2).sum(axis=i)) for i in (1, 0)])


def lower(state, edges):
    out = np.zeros_like(state)
    out[:-1] = edges[:, None] * state[1:]
    return out


def raise_one(state, edges):
    out = np.zeros_like(state)
    out[1:] = edges[:, None] * state[:-1]
    return out


def trial(m):
    length = m**2
    r, edges, basis, vacuum = dicke_data(length)
    signed = length - 2 * r
    number = r[:, None] + r[None, :]
    s = (signed[:, None]**2 + signed[None, :]**2) / (2 * length)
    t = np.clip((s - 2) / 2, 0, 1)
    filt = 1 - t**3 * (10 - 15 * t + 6 * t**2)
    initial = np.outer(vacuum, vacuum)
    close(np.sum(initial**2 * s), 1)
    phi = filt * initial
    mass = sq(phi)
    check(0.5 - 1e-12 <= mass <= 1 + 1e-12, "filter normalization")
    close(phi[s >= 4], 0)
    phi /= np.sqrt(mass)

    def computational(sign_state):
        amplitudes = basis @ sign_state @ basis.T
        close(sq(amplitudes.imag), 0)
        close(sq(amplitudes), 1)
        return amplitudes.real

    zero = computational(phi)
    close(zero[number % 2 == 1], 0)
    n0 = group_numbers(zero, r)
    n02 = sq(number * zero)
    # In the sign basis N = L I - (X_1 + X_2)/2, with collective X.
    x1 = lower(phi, edges) + raise_one(phi, edges)
    action = length * phi - (x1 + x1.T) / 2  # phi is symmetric
    close(np.vdot(phi, action), n0.sum())
    close(sq(action), n02)

    theta = np.sqrt(m / length) * Y
    phase = np.exp(-1j * (theta[0] * signed[:, None] + theta[1] * signed))
    state = computational(phi * phase)
    n = group_numbers(state, r)
    close(n, length * np.sin(theta)**2 + np.cos(2 * theta) * n0)
    cutoff = int(RADIUS**2 * m)
    keep = number <= cutoff
    truncated = state * keep
    tail = sq(state - truncated)
    center = length * np.sum(np.sin(theta)**2)
    fluctuation = sq((number - center) * state)
    check(tail <= fluctuation / (cutoff + 1 - center)**2 + 1e-10,
          "second-moment tail bound")

    scale = edges / np.sqrt(length * m)
    uncut = [lower(state, scale), lower(state.T, scale).T]
    c = [lower(truncated, scale), lower(truncated.T, scale).T]
    adj = [raise_one(state, scale) * keep, raise_one(state.T, scale).T * keep]
    mean = np.array([np.vdot(state, v) for v in c])
    close(mean, [np.vdot(state, v) for v in adj])
    close([np.vdot(state, v) for v in uncut],
          np.sqrt(length / m) * np.sin(theta) * np.cos(theta) * (1 - 2*n0/length))
    # Sum C_j^* C_j is diagonal. Its norm is bounded by cutoff / m.
    spectrum = r * (length + 1 - r) / (length * m)
    column_sq = (spectrum[:, None] + spectrum[None, :]) * keep
    check(column_sq.max() <= RADIUS**2 + 1e-12, "column norm")
    close(sum(map(sq, c)), np.sum(column_sq * state**2))
    bias = np.linalg.norm(mean - Y)
    var = sum(sq(v - mu * state) for v, mu in zip(c, mean))
    adj_var = sum(sq(v - mu * state) for v, mu in zip(adj, mean))
    close(var + bias**2, sum(sq(v - y * state) for v, y in zip(c, Y)))
    # The missing term lowers total weight by one. Bound both endpoints
    # by high-weight tails to capture the second-order error.
    near_tail = sq(state * (number >= cutoff))
    discarded_energy = np.sum(number * (state - truncated)**2)
    check(discarded_energy <= center * tail + np.sqrt(fluctuation * tail) + 1e-10,
          "discarded occupation bound")
    missing = [np.vdot(state, u - v) for u, v in zip(uncut, c)]
    check(sq(missing) <= near_tail * discarded_energy / m + 1e-10,
          "projected mean bound")
    # |sin(2t)/2 - t| <= (2/3) |t|^3. The target has unit norm.
    raw_bias_bound = (2 * m / 3 + 2 * n0.max()) / length
    check(bias <= raw_bias_bound + np.sqrt(near_tail * discarded_energy / m) + 1e-10,
          "total mean bound")
    # For the uncut collective lowering operator its variance is at
    # most E[N]/m minus the squared mean, with a missing finite spin term.
    raw_var_bound = n.sum() / m - sq([np.vdot(state, u) for u in uncut])
    check(var <= 2 * raw_var_bound + 2 * discarded_energy / m + 1e-10,
          "lowering variance bound")
    # For the adjoint use P b^* and [b,b^*] <= I in each group.
    check(adj_var <= 2 * (raw_var_bound + 2 / m) + 2 * tail + 1e-10,
          "adjoint variance bound")
    print(f"{m:3d} {length:5d} {mass:7.4f} {n0.sum():7.4f} {n02:7.4f} "
          f"{mean[0]:8.5f} {mean[1]:8.5f} {m*bias:8.4f} {m*var:8.4f} "
          f"{m*adj_var:9.4f} {m*tail:8.4f}")


if __name__ == "__main__":
    print("Target mean (0.8, 0.6). N0 refers to the filtered vacuum.")
    print("  m     L    mass   E[N0] E[N0^2]    mu1      mu2   "
          "m*bias    m*var  m*adjvar   m*tail")
    for size in (4, 8, 12, 16, 24, 32):
        trial(size)
    print("All finite moment and cutoff checks passed.")
