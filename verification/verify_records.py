"""Finite tests of the detached processor when its only data are independent copies."""
from itertools import product

import numpy as np
from numpy.linalg import norm

from verify_hopf_update import tree


rng = np.random.default_rng(8826)


def check_derivatives(theta, frame, markers):
    """Differentiate the row rotations directly along a random unit direction."""
    h = rng.normal(size=len(theta))
    h /= norm(h)
    w = np.eye(len(frame))
    first, second = np.zeros_like(w), np.zeros_like(w)
    for t, v, right in zip(theta, h, markers):
        pair = [right & (right-1), right]
        c, s = np.cos(t), np.sin(t)
        rot = np.array([[c, -s], [s, c]])
        dot = v*np.array([[-s, -c], [c, -s]])
        second[pair] = rot @ (second[pair] - v*v*w[pair]) + 2*dot @ first[pair]
        first[pair] = rot @ first[pair] + dot @ w[pair]
        w[pair] = rot @ w[pair]
    assert norm(w-frame) < 1e-12
    assert norm(first, 2) <= 1 + 1e-12
    assert norm(w.T @ second + first.T @ first, 2) <= 1/np.sqrt(2) + 1e-12
    assert norm(second, 2) <= 1 + 1/np.sqrt(2) + 1e-12


def unitary(d):
    return np.linalg.qr(rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)))[0]


def two_uses(n, theta, prob, samples, y):
    """Keep a reference, measure the high bit, adapt the second input, keep the bit."""
    d, beta = 2**n, 1/8
    state = unitary(2*d)[:, 0]
    controls = [np.kron(unitary(d), np.eye(2)) for _ in range(2)]

    def branches(estimate):
        u = np.kron(tree(n, theta-beta*estimate)[0], np.eye(2))
        first = u @ state
        outputs = []
        for bit, control in enumerate(controls):
            branch = first.copy()
            branch.reshape(2, d)[1-bit] = 0
            out = u @ control @ branch
            outputs.append(np.outer(out, out.conj()))
        return np.array(outputs)

    target = branches(y)
    # Enumerate all files of two observations. Reuse the same estimate in both calls.
    actual = sum(prob[i]*prob[j]*branches((samples[i]+samples[j])/2)
                 for i, j in product(range(len(prob)), repeat=2))
    error = sum(norm(block, 'nuc') for block in actual-target)
    bound = (2+1/np.sqrt(2))*beta**2 * 2**2 * (n-y@y)/2
    assert 0 < error <= bound + 1e-12
    return error/bound


def records():
    count, worst, ratios = 0, 0., []
    for n in range(2, 6):
        d = 2**n
        had = np.array([[1.]])
        for _ in range(n+1):
            had = np.kron(had, np.array([[1., 1.], [1., -1.]]))/np.sqrt(2)
        for trial in range(12):
            theta = rng.uniform(-np.pi, np.pi, d-1)
            if trial < 2:
                theta.fill(trial*np.pi/4)
            w, p, _, _, weights = tree(n, theta)
            markers = p.argmax(axis=1)
            check_derivatives(theta, w, markers)
            v = unitary(d)[:, 0]
            r = w.T @ (w[:, 0] - 2*v*np.vdot(v, w[:, 0]))
            prob = abs(had @ np.r_[np.eye(d)[0], r])**2/2
            samples = np.sign(had[:, d+markers])*weights
            y = weights*r[markers].real
            worst = max(worst, norm(prob @ samples-y))
            assert abs(prob @ np.sum((samples-y)**2, axis=1) - (n-y@y)) < 1e-12
            if n <= 3:
                ratios.append(two_uses(n, theta, prob, samples, y))
            count += 1
    assert worst < 1e-12
    print(f'{count} derivative and parity tests, largest mean error {worst:.3g}')
    print(f'{len(ratios)} shared-file adaptive tests, largest error/bound {max(ratios):.4f}')


def feedback():
    strength, count = .0125, 0
    for n, k, real in product(range(2, 7), (1, 2, 9, 23), (True, False)):
        z = rng.choice([-1, 1], n) if real else np.exp(2j*np.pi*rng.random(n))
        delta = -strength*z.real/(k*np.sqrt(n))
        theta = np.zeros(2**n-1)
        theta[2**np.arange(n)-1] = delta
        root = np.linalg.matrix_power(tree(n, theta)[0], k)[:, 0]
        c, u = root[0], root[2**np.arange(n-1, -1, -1)]
        assert c >= 1-strength**2/2-1e-12
        assert norm(u-k*delta*c) <= 2*strength**3+1e-12
        if real:
            assert np.min(-z*c*u)*np.sqrt(n) >= .97*strength
        count += 1
    print(f'{count} real and complex repeated-sweep tests')


def missing_modes():
    """Two independent phases. Compress all constant components into one label."""
    lam = .37
    for m in range(1, 5):
        size = m+3  # Distinguish every exponent from -1 through m+1.
        grid = np.indices((size, size))
        z = np.exp(2j*np.pi*grid/size)
        constant = np.full_like(z[0], np.sqrt(1-lam**2/2))
        copy = np.stack([constant, lam*z[0]/2, lam*z[1]/2], axis=-1)
        words = copy
        for _ in range(m-1):
            words = (words[..., None]*copy[..., None, :]).reshape(size, size, -1)
        # Apply one phase-independent isometry and select the root work vector.
        work = words @ unitary(3**m)
        coeff = np.fft.fft2(work, axes=(0, 1), norm='forward')
        assert norm(coeff[:, -1]) + norm(coeff[-1]) < 1e-12
        assert abs(np.sum(grid.sum(axis=0)[..., None]*abs(coeff)**2) - m*lam**2/2) < 1e-12
        g = work[..., :3**(m-1)]
        mass = np.sum(abs(coeff[..., :g.shape[-1]])**2, axis=-1)
        shifted = np.fft.fft2(z.real[..., None]*g, axes=(1, 2), norm='forward')
        negative = np.sum(abs(shifted[:, np.any(grid == size-1, axis=0)])**2)
        assert abs(4*negative - mass[0].sum() - mass[:, 0].sum()) < 1e-12
        assert 4*negative >= 2*mass.sum() - m*lam**2/2 - 1e-12
    print('Missing-coordinate Fourier identity passed for 1 to 4 copies')


if __name__ == '__main__':
    records()
    feedback()
    missing_modes()
