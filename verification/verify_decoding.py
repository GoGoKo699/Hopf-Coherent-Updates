"""Finite examples for the sign, phase and storage lower bounds. Requires NumPy.

This checks idealized finite tests. The asymptotic conclusions in the note
depend on mathematical arguments, including the dilation error bound.
"""
from itertools import product
from math import cos, sin, pi, sqrt

import numpy as np


def rotation(size, j, angle):
    matrix = np.eye(size)
    c, s = cos(angle), sin(angle)
    matrix[0, 0], matrix[j, j] = c, c
    matrix[0, j], matrix[j, 0] = -s, s
    return matrix


def sweep(angles):
    u = np.eye(len(angles) + 1)
    for j, angle in enumerate(angles, start=1):
        u = rotation(len(u), j, angle) @ u
    return u


def real_cycle():
    # Test the noncommuting forward and inverse sweeps on each sign string.
    d, k, repetitions = 5, 16, 32
    t = pi / (8 * k * repetitions)
    bound = (2 + 3 * pi / 2) * sqrt(d) * t
    root = np.eye(d + 1)[0]
    worst = 0
    for signs in product((-1, 1), repeat=d):
        angles = -np.array(signs) * t
        u = sweep(angles)
        for j in range(1, d + 1):
            f = -np.eye(d + 1)
            f[0, 0] = f[j, j] = 1
            g = np.eye(d + 1)
            g[j, j] = -1
            others = angles.copy()
            others[j - 1] = 0
            axis = np.r_[1, np.tan(others / 2)]
            np.testing.assert_allclose(sweep(others) @ f @ axis, axis, atol=1e-12)
            test = np.linalg.matrix_power(u @ f, k)
            result = np.linalg.matrix_power(g @ test.T @ g @ test, repetitions) @ root
            target = root.copy()
            target[j] = -signs[j - 1]
            worst = max(worst, np.linalg.norm(result - target / sqrt(2)))
    assert worst <= bound + 1e-12
    print(f"160 real sign tests. Largest ideal error {worst:.4g} <= {bound:.4g}.")


def complex_cycle():
    # Test feedback at the largest step used in the theorem.
    n, k, repetitions, beta = 4, 3, 2, 1 / 8
    r = 2 * k * repetitions
    g = -np.eye(n + 1)
    g[0, 0] = 1
    worst = 0
    for labels in product(range(5), repeat=n):
        angles = -beta * np.cos(2*pi*np.array(labels)/5) / (r * sqrt(n))
        u = sweep(angles)
        test = np.linalg.matrix_power(u, k)
        out = np.linalg.matrix_power(g @ test.T @ g @ test, repetitions)[:, 0]
        worst = max(worst, np.linalg.norm(out[1:] - r * angles * out[0]))
    assert worst <= 3 * beta**3
    print(f"625 complex phase tests. Largest marker error {worst:.4g} <= {3*beta**3:.4g}.")


def fourier_readout():
    k = 256
    j = np.arange(k + 1)
    phases = np.exp(2j * np.pi * np.outer(j, j) / (k + 1))
    decoded = np.fft.fft(phases, axis=0) / (k + 1)
    np.testing.assert_allclose(decoded, np.eye(k + 1), atol=1e-12)
    print(f"Fourier readout distinguishes all {k+1} grid angles.")


def fourier_crossing():
    """Measure one oracle crossing and the negative marker norm by a finite FFT."""
    rng = np.random.default_rng(2026)
    n, r, beta = 4, 6, 1/8
    # Two queries at most. Modes from -2 to 2 fit the grid without aliasing.
    grid = (5,)*n
    axes = tuple(range(n))
    indices = np.indices(grid).reshape(n, -1).T
    z = np.exp(2j*pi*indices/5)
    v = np.zeros((len(z), n+2), complex)
    v[:, 1:-1] = z/(r*sqrt(n))
    v[:, -1] = sqrt(1-1/r**2)
    w = -v
    w[:, 0] = 1
    degree = np.where(indices <= 2, indices, indices-5)
    neg = (degree < 0).any(axis=1)

    def modes(state):
        raw = np.fft.fftn(state.reshape(*grid, -1), axes=axes)
        return raw.reshape(len(z), -1)/len(z)

    def query(state):
        return state-w*np.sum(w.conj()*state, axis=1, keepdims=True)

    # One query creates the coherent response. Mix before the second.
    root = np.zeros_like(v)
    root[:, 0] = 1
    np.testing.assert_allclose(query(root), v, atol=1e-13)
    unitary, _ = np.linalg.qr(rng.normal(size=(n+2, n+2))
                              + 1j*rng.normal(size=(n+2, n+2)))
    state = v @ unitary
    crossing = np.linalg.norm(modes(query(state))[neg])
    assert 1e-3 < crossing <= sqrt(2)/(r*sqrt(n)) + 1e-13

    # Use two components for the root's unobserved work vector.
    g = state[:, :2]
    ghat = modes(g)
    assert np.linalg.norm(ghat[neg]) < 1e-13
    markers = -beta*z.real[:, :, None]*g[:, None, :]/sqrt(n)
    actual = np.linalg.norm(modes(markers)[neg])**2
    predicted = beta**2/(4*n)*np.sum((degree == 0).sum(axis=1)
                                      * (abs(ghat)**2).sum(axis=1))
    np.testing.assert_allclose(actual, predicted, atol=1e-14, rtol=0)
    assert actual >= beta**2/8*np.linalg.norm(ghat)**2 > 0
    print(f"Negative-mode norm {crossing:.6g}. Marker identity on {len(z)} phases.")


def balanced_subtrees():
    """Build the actual tree and check the order of top cancellation."""
    n, b, beta, k = 5, 4, 1/8, 8192
    size = 2**n
    depth = n-int(np.log2(b))
    lam = pi*b*sqrt(depth)/(4*beta*k)
    old = np.eye(size)
    markers = []
    for level in range(n):
        stride = size >> level
        for start in range(0, size, stride):
            right = start + stride//2
            if 2**level < b:
                old[[start, right]] = np.array([[1., -1.], [1., 1.]]) @ old[[start, right]]/sqrt(2)
            elif start % (size//b) == 0:
                markers.append((start, right))
    response = np.zeros(size)
    response[0] = sqrt(1-lam**2)
    for i, (_, j) in enumerate(markers):
        response[j] = (-1)**i*lam/sqrt(b*depth)
    axis = old[:, 0] - old @ response
    oracle = np.eye(size)-2*np.outer(axis, axis)/(axis @ axis)
    v = old.T @ oracle @ old[:, 0]
    np.testing.assert_allclose(v, response, atol=1e-14)
    updated = old.copy()
    for start, j in markers:
        t = -beta*old[start, 0]*v[j]
        updated[[start, j]] = np.array([[cos(t), -sin(t)], [sin(t), cos(t)]]) @ updated[[start, j]]
    cancelled = updated @ old.T
    assert np.linalg.norm(old.T @ updated-cancelled) > 1e-5
    worst = 0.
    for start, j in markers:
        mask = -np.ones(size)
        mask[[start, j]] = 1
        out = np.linalg.matrix_power(cancelled*mask, k)[:, start]
        target = np.zeros(size)
        target[[start, j]] = np.array([1., -np.sign(v[j])])/sqrt(2)
        worst = max(worst, np.linalg.norm(out-target))
    assert worst <= (2+3*pi/2)*beta*lam/b
    print(f"{len(markers)} balanced subtree choices. Worst error {worst:.4g}.")


if __name__ == "__main__":
    real_cycle()
    complex_cycle()
    fourier_readout()
    fourier_crossing()
    balanced_subtrees()
