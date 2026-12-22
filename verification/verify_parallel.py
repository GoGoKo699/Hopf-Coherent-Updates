"""Controlled batches, file posteriors and rational bounds for the phase test."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt

import numpy as np


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-12, rtol=0)


def batch(matrix, state, calls):
    for k in range(calls):
        state = np.moveaxis(np.tensordot(matrix, state, axes=(1, k)), 0, k)
    return state


def posterior(m, signs, amplitudes, address, x, data):
    """A fixed measurement outcome on an entangled controlled probe."""
    masks = np.array(list(product((False, True), repeat=m)))
    chars = np.prod(np.where(masks[:, None, :], signs[None, :, :], 1), axis=2)
    likelihood = np.sum(abs(amplitudes)**2, axis=1)
    vectors = chars @ amplitudes/len(signs)/sqrt(likelihood.mean())
    weights = np.sum(abs(vectors)**2, axis=1)
    close(weights.sum(), 1.)
    close(weights[masks.sum(axis=1) > 2], 0.)
    r = weights @ masks
    mu = likelihood @ signs/likelihood.sum()
    assert r.sum() <= 2+1e-12 and np.all(mu**2 <= 4*r*(1-r)+1e-12)
    d = (x+mu @ data/sqrt(m))/sqrt(2)
    mean_loss = np.outer(address, d)+np.outer(d, address)
    close(np.linalg.eigvalsh(mean_loss)[0], -sqrt((1+mu @ mu/m)/2))


def test(m, calls, rng):
    n = 3*m+1
    eye = np.eye(n)
    x = eye[0]
    ad, data, spectator = np.split(eye[1:], 3)
    signs = np.array(list(product((-1, 1), repeat=m)))
    shape = (2*n,)*calls+(3,)
    probe = rng.normal(size=shape)+1j*rng.normal(size=shape)
    probe /= np.linalg.norm(probe)
    read = rng.normal(size=2*n)+1j*rng.normal(size=2*n)
    read /= np.linalg.norm(read)
    single = probe.reshape(2*n, -1)[:, :3].copy()
    single /= np.linalg.norm(single)
    witness, overlaps = np.zeros((2*n, 2*n)), []
    for j, a in enumerate(ad):
        p, q = (a+spectator[j])/sqrt(2), (a-spectator[j])/sqrt(2)
        base = np.eye(2*n)
        base[n:, n:] -= np.outer(x-p, x-p)
        ref = batch(base, probe, calls)
        amplitudes = []
        for s in signs:
            v = s @ data/sqrt(m)
            w = np.r_[np.zeros(n), (q-v)/sqrt(2)]
            hit = np.outer(w, w)
            witness += hit
            oracle = base.copy()
            oracle[n:, n:] -= np.outer(q-v, q-v)
            close(base.T @ oracle, np.eye(2*n)-2*hit)
            output = batch(oracle, probe, calls)
            overlap = np.vdot(ref, output)
            close(overlap.imag, 0.)
            missed = batch(np.eye(2*n)-hit, probe, calls)
            assert overlap.real >= 2*np.linalg.norm(missed)**2-1-1e-11
            overlaps.append(overlap.real)
            amplitudes.append(read.conj() @ oracle @ single)
        posterior(m, signs, np.array(amplitudes), a, x, data)
    close(np.linalg.norm(witness/len(overlaps), 2), 1/(2*m))
    assert np.mean(overlaps) >= 1-calls/m-1e-11
    print(f'm={m}, {calls} controlled calls, {len(overlaps)} settings, '
          f'mean real overlap {np.mean(overlaps):.6f}')


def finite():
    """Outward bounds. Truncate the positive entropy series and bound log(2) above."""
    m, target = 4096, Q('.94')
    tau = 2*(2*target-1)**2-1
    lo, hi = Q('.853553'), Q('.853554')
    assert (2*lo-1)**2 < Q(1, 2) < (2*hi-1)**2
    a, b = Q('.895735'), Q('.093739')
    assert a*a > target*hi and b*b > (1-target)*(1-lo)
    assert m*(1-a-b) > 43
    root = Q('.671715')
    assert root**2 > 1-tau and m*(1-root)/4 > 336
    z = Q(1, 3)
    log_upper = 2*(sum(z**k/k for k in range(1, 12, 2))+z**13/(13*(1-z*z)))
    assert m*sum(tau**k/(2*k*(2*k-1)) for k in range(1, 9))/log_upper > 1817
    print('m=4096 at 94% needs at least 44 parallel calls, '
          'or 337 adaptive calls and 1818 bits with a classical file.')


if __name__ == '__main__':
    generator = np.random.default_rng(6329)
    for size, count in [(2, 3), (4, 2), (8, 2)]:
        test(size, count, generator)
    finite()
