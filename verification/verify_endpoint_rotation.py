"""Finite joint-space checks for the four rotations at the exact threshold.

Use dense completions of prescribed columns. The substitution test perturbs
the completion itself, without synthesizing the restricted oracle words.
"""
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


SEED = 20260420
RNG = np.random.default_rng(SEED)
THETA = np.arcsin(.25)
LOSS = 1 - np.cos(THETA)
WIDTH = 4
DATA = np.eye(8)
IDENTITY = np.eye(len(DATA) * WIDTH)
ROOT = IDENTITY[:, :WIDTH]
SPARE = IDENTITY[:, -WIDTH:]
ACTIVE = IDENTITY[:, WIDTH:4*WIDTH]
FAILURE = IDENTITY[:, 4*WIDTH:]
FLIP = IDENTITY - 2*FAILURE @ FAILURE.T


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def close(left, right):
    np.testing.assert_allclose(left, right, atol=3e-12, rtol=0)


def norm(a):
    return np.linalg.norm(a, 2)


def frame(rows):
    size = (rows, WIDTH)
    return np.linalg.qr(RNG.normal(size=size) + 1j*RNG.normal(size=size))[0]


def rotation(x, y, angle):
    skew = x @ y.conj().T - y @ x.conj().T
    projector = x @ x.conj().T + y @ y.conj().T
    return np.eye(len(x)) + np.sin(angle)*skew - 2*np.sin(angle/2)**2*projector


def complete(z, f):
    """Extend the root and the prescribed spare-label column to a unitary."""
    j = z + f
    basis = np.linalg.qr(np.column_stack((ROOT, j)), mode="complete")[0]
    word = np.column_stack((ROOT, basis[:, 2*WIDTH:], j))
    close(word.conj().T @ word, IDENTITY)
    close(word @ ROOT, ROOT)
    close(word @ SPARE, j)
    close(FLIP @ j, z - f)
    return word


def four(word):
    def move(angle):
        return word @ rotation(ROOT, SPARE, angle) @ word.conj().T

    d = move(THETA)
    pair = d @ FLIP @ d @ FLIP
    full = pair @ FLIP @ pair @ FLIP
    close(full, d @ FLIP @ move(2*THETA) @ FLIP @ d)
    close(full.conj().T @ full, IDENTITY)
    return full, pair


def joint_check():
    left = ACTIVE @ frame(ACTIVE.shape[1])
    right = frame(WIDTH).conj().T
    outside = FAILURE @ frame(FAILURE.shape[1])
    for size in (0., 2.**-12, .03, .4, 1.):
        singular = size*np.array([0., .19, .73, 1.])
        z = (left * singular) @ right
        f = (outside * np.sqrt(1-singular**2)) @ right
        word = complete(z, f)
        full, pair = four(word)
        skew = z @ ROOT.T - ROOT @ z.conj().T
        leakage = 2*LOSS*(z @ f.conj().T - f @ z.conj().T)
        check(norm(pair - IDENTITY + .5*skew - leakage) <= 8*LOSS*size**2 + 3e-13,
              "pair expansion on the joint space")
        bound = 24*LOSS*norm(z)**2 + 3e-13
        check(norm(full - IDENTITY + skew) <= bound, "four-rotation remainder")
        if 0 < size < .001:
            # A single pair leaves a linear error on an inactive input.
            check(norm((pair - IDENTITY) @ FAILURE) > LOSS*size,
                  "missing first-order failure block")
            check(norm((full - IDENTITY) @ FAILURE) <= bound, "inactive return")

        for mass in (0., .3, .999, 1.):
            budget = .01*mass*(1-mass)
            altered = rotation(ROOT, SPARE, budget) @ word
            change = norm(altered - word)
            cost = norm(four(altered)[0] - full)
            check(change <= budget + 3e-14, "substitution budget")
            if budget:
                check(norm(altered @ ROOT - ROOT) > budget/2, "root stayed fixed")
                check(cost > 1e-12, "substitution did not affect the circuit")
            check(cost <= 8*change + 3e-13, "full-space substitution telescope")
    print("Joint rotation, inactive inputs and substitutions passed.")


def critical_check():
    """Use the exact phase root of a signed three-marker chain."""
    x, markers = DATA[0], DATA[1:4]
    angles = np.array([.2, -.4, np.sqrt(.8)])/8
    t = np.tan(angles/2)
    lo, hi = 0., 1.
    for _ in range(70):
        z = (lo + hi)/2
        if np.arctan(t*t/z).sum() > np.pi/2 + np.arctan(z):
            lo = z
        else:
            hi = z
    angle = 2*np.arctan(z)
    r = t/np.sqrt(z)
    alpha = np.arctan(r*r)
    phi = 2*np.cumsum(alpha) - alpha - alpha.sum()
    y = r*np.cos(alpha)*np.exp(1j*phi)
    d = np.sqrt(z)*np.sin(alpha.sum())
    scale = np.sqrt(np.vdot(y, y).real + d*d)
    p, b = (y @ markers - d*x)/scale, (y @ markers + d*x)/scale
    star = np.outer(x, t @ markers) - np.outer(t @ markers, x)
    bare = np.linalg.solve(DATA - star, DATA + star)
    ordered = DATA.copy()
    for marker, weight in zip(markers, angles):
        ordered = rotation(x[:, None], marker[:, None], weight) @ ordered
    close(bare @ p, b)
    close(ordered @ p, np.exp(1j*angle)*b)

    # Scalar prefix kernel for labels 01, 10, 11, with a positive borrowed tag.
    gram = np.array([[1., 0., 0.], [0., 1., .5], [0., .5, 1.]])
    weights = r*(gram @ (alpha*phi))
    tag = np.diag([.3, .5, .7, 1.])
    time = 2.**-10
    active = time*np.kron((weights @ markers)[:, None], tag)
    # This diagonal tag gives orthogonal active columns.
    failure = (FAILURE @ frame(FAILURE.shape[1])) * np.sqrt(1 - np.sum(active**2, axis=0))
    full, _ = four(complete(active, failure))
    delta = (np.kron(bare.T, np.eye(WIDTH)) @ (full.conj().T - IDENTITY)
             @ np.kron(ordered, np.eye(WIDTH)))
    slope = -2*d*np.cos(angle)*(y.imag @ weights)*tag/scale**2
    for sign, vector in ((1, p), (-1, p.conj())):
        test = np.kron(vector[:, None], np.eye(WIDTH))
        change = test.conj().T @ delta @ test
        projected = sign*(change - change.conj().T)/(2j)
        check(norm(projected - time*slope) <= 24*LOSS*norm(active)**2 + 3e-13,
              "signed projection or multiplication order")
        check(np.linalg.eigvalsh(projected)[-1] < 0, "critical gain sign")
    print("Both critical projections passed.")


if __name__ == "__main__":
    print(f"seed={SEED}")
    joint_check()
    critical_check()
