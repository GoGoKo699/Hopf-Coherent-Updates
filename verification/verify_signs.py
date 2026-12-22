"""Check the finite call bound and the delayed matching argument."""
from fractions import Fraction
from itertools import product
from math import comb, cos, exp, sin, sqrt, sinh

import numpy as np


def dimension_check():
    # At epsilon = beta^2 / 10^4, counting all subsets through degree 2q.
    n = 32
    bit_error = Fraction(2, 97**2)
    required = 1 - n*bit_error

    def upper(q):
        return Fraction(sum(comb(n, i) for i in range(2*q+1)), 2**n)

    assert upper(11) < required <= upper(12)
    print(f'All signs, n=32. Required {float(required):.9f}, '
          f'eleven-call ceiling {float(upper(11)):.9f}')


def matchings(vertices):
    if not vertices:
        yield []
    for j in range(1, len(vertices)):
        for rest in matchings(vertices[1:j] + vertices[j+1:]):
            yield [(vertices[0], vertices[j])] + rest


def conditional_file(signs, rng):
    """Test an actual one-call file, a rank-one measurement on the oracle output."""
    rows, n = signs.shape
    # Use the same random input and measurement for every sign string.
    x, y = rng.normal(size=(2, n+1)) + 1j*rng.normal(size=(2, n+1))
    x, y = x/np.linalg.norm(x), y/np.linalg.norm(y)
    w = np.column_stack((np.ones(rows), -signs/sqrt(n)))
    amplitude = (x - w*(w @ x)[:, None]) @ y.conj()
    likelihood = abs(amplitude)**2
    likelihood /= likelihood.mean()
    subsets = np.array(list(product([False, True], repeat=n)))
    chars = np.prod(np.where(subsets[:, None, :], signs[None, :, :], 1), axis=2)
    sizes = subsets.sum(axis=1)
    assert np.linalg.norm((chars @ amplitude)[sizes > 2])/rows < 1e-12
    fourier = chars @ likelihood / rows
    levels = [np.sum(abs(fourier[sizes == 2*l])**2) for l in range(n//2+1)]
    for l, level in enumerate(levels):
        assert level <= 4**l*comb(4, 2*l) + 1e-11
    bound = sum(comb(n//2, l)*levels[l]/comb(n, 2*l) for l in range(1, n//2+1, 2))
    assert bound <= sinh(32/n) + 1e-11
    return likelihood/rows, bound


def prediction():
    beta = 1/8
    guarantee = (1-beta**2)*(1-beta**2/3)
    rng = np.random.default_rng(542)
    for n in (4, 8):
        signs = np.array(list(product([-1, 1], repeat=n)))
        posterior, bound = conditional_file(signs, rng)
        t = beta/sqrt(n)
        state = -signs*sin(t)*cos(t)**np.arange(n)
        tv_squared = []
        for matching in matchings(list(range(n))):
            i, j = np.array(matching).T
            parity = signs[:, i]*signs[:, j]
            plus = (state[:, i]+state[:, j])**2/2
            minus = (state[:, i]-state[:, j])**2/2
            p = np.sum(plus+minus, axis=1)
            np.testing.assert_allclose(p, 1-cos(t)**(2*n), atol=1e-12)
            for b in (-1, 1):
                weights = b*parity
                bias = b*np.sum(weights*(plus-minus), axis=1)
                assert np.min(bias/p) >= guarantee - 1e-12

            masks = (parity > 0) @ (2**np.arange(n//2))
            law = np.bincount(masks, weights=posterior, minlength=2**(n//2))
            # Reversing b complements all bits of the edge weights.
            tv_squared.append((np.sum(abs(law-law[::-1]))/2)**2)
        assert np.mean(tv_squared) <= bound + 1e-12
        print(f'n={n}, {len(tv_squared)} matchings, {len(signs)} signs, '
              f'mean squared TV {np.mean(tv_squared):.6f} <= {bound:.6f}')
    success = .5 + .5*guarantee*(1-exp(-32*beta**2))
    assert success > .69265
    print(f'32 ideal roots, success bound including vacuum {success:.8f}')


if __name__ == '__main__':
    dimension_check()
    prediction()
