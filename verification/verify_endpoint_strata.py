"""Finite Clifford and coefficient checks for the stratified comparison."""

from math import comb, factorial, sqrt
import numpy as np


def sine_ladder():
    def close(a, b):
        np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-12)

    identity = np.eye(2)
    flip = np.array([[0., 1.], [1., 0.]])
    sign = np.diag([1., -1.])
    # Three coordinates using four-dimensional real Clifford representations.
    generators = [np.kron(flip, identity), np.kron(sign, flip),
                  np.kron(sign, sign)]
    banks = []
    for i in range(3):
        def enlarge(g):
            a = [np.eye(4)] * 3
            a[i] = g
            return np.kron(a[0], np.kron(a[1], a[2]))
        banks.append(np.stack([enlarge(g) for g in generators]))
    e, f, g = banks
    triple = e @ f @ g
    k, degree, divisor = 3, 9, 5.
    for widths in ([1.58, .9, .04], [1.23, 1.23, 0.], [.7, .4, .2]):
        a = np.array(widths)/sqrt(k)

        def series(coeff, basis):
            return np.einsum("j,jab->ab", coeff, basis)

        y1, y2, y3, h = [series(a, bank) for bank in (*banks, triple)]
        x = (y1 @ h + h @ y1)/2
        close(x, series(a*a, f @ g))
        powers = [np.eye(len(x))]
        for _ in range(degree):
            powers.append(powers[-1] @ x / divisor)

        total = np.zeros_like(x)
        absolute = 0.
        for m in range(degree+1):
            y = y2 if m % 2 == 0 else y3
            moment = y
            for _ in range(m):
                moment = (x @ moment + moment @ x)/2
            close(moment, series(a**(2*m+1), f))
            term = np.zeros_like(x)
            for r in range(m+1):
                coeff = ((-k)**m * divisor**(m+1) * comb(m, r) /
                         (factorial(2*m+1) * 2**m))
                term += coeff * powers[r].T @ (y/divisor) @ powers[m-r]
                absolute += abs(coeff)
            close(term, (-k)**m * moment / factorial(2*m+1))
            total += term
        close(absolute, sum(k**m * divisor**(m+1) / factorial(2*m+1)
                            for m in range(degree+1)))
        close(total, series(np.sin(widths)/sqrt(k), f))
    print("Three Clifford banks, 30 odd moments and the two power sequences passed.")


def sampled_centers():
    """Check compressed lags, finite Hardy inequalities and the signed gain."""
    rng = np.random.default_rng(641503)
    a = .90
    assert (3**a-2**a)/a < .914 < .96**2
    assert 3**(1+a)/a/.04**2 < 6000
    assert 6000 * (1-np.cos(.003)) / 2 < .015 < .99 * .49
    for k, m in ((1, 1), (19, 3), (48, 8), (99, 9)):
        tails = (m/(m+np.arange(k)))**a
        weights = -np.diff(np.append(tails, 0.))
        np.testing.assert_allclose(weights.sum(), 1.)
        shifts = np.stack([np.eye(k) - np.eye(k, k, -r)
                           for r in range(1, k+1)])
        diff = np.einsum('r,rij->ij', weights, shifts)
        increments = np.eye(k) - np.eye(k, k, -1)
        past = np.subtract.outer(np.arange(k), np.arange(k))
        triangular = (past >= 0)*tails[past.clip(min=0)]
        np.testing.assert_allclose(diff, triangular @ increments, atol=2e-15)
        assert np.linalg.norm(triangular, 2) <= sum(tails) + 2e-14
        # All truncated center lists at each cut, including the tail to zero.
        for cut in sorted({1, k//2+1, k}):
            terms = shifts[:, :cut, :cut]
            energy_matrix = np.einsum('r,rji,rjh->ih', weights, terms, terms)
            hardy = 6000*energy_matrix-np.diag(tails[:cut][::-1])
            assert np.linalg.eigvalsh(hardy)[0] > 0
        for mode in range(12):
            # The very small first increments test the increase of sin A.
            fall = rng.exponential(size=k)
            if mode % 3 == 0:
                fall *= .002 / sum(fall)
            else:
                fall[:k//3] *= .0001
                fall *= 1.569 / sum(fall)
            widths = np.pi/2+.0024-np.cumsum(fall)
            signs = rng.choice([-1., 1.], k) if mode % 2 else np.ones(k)
            x = np.cumsum(signs*fall)
            energy = weights @ np.sum((shifts @ x)**2, axis=1)/k
            gain = (np.sin(widths)*np.sin(x)) @ (diff @ x) / k
            assert gain >= .4*np.min(np.sin(widths))*np.cos(max(abs(x)))*energy
            quartic = np.sqrt(np.mean(x**4))
            assert quartic <= 2*np.sqrt(k)*energy+2*np.sqrt(a*k/m)*np.mean(x*x)
    print("Sampled centers. Finite Hardy forms and 48 signed comparisons passed.")


def grid_and_clipping():
    """Check the simultaneous unequal-bit test and the restricted mass budget."""
    x = np.array([[0., 1.], [1., 0.]])
    z = np.diag([1., -1.])
    y = 1j*x @ z
    mix = sum((np.eye(4) - np.kron(a, a))/6 for a in (x, y, z))
    swap = np.eye(4)[[0, 2, 1, 3]]
    np.testing.assert_allclose(mix, (2*np.eye(4)-swap)/3)
    assert np.linalg.eigvalsh(mix)[0] >= 1/3 - 1e-14
    for radix in (8, 11):
        for pair in np.ndindex(32, 32):
            bits = np.array([list(map(int, format(i, "05b"))) for i in pair])
            scales = radix**-np.arange(5, dtype=float)
            for j in range(5):
                digit = (bits[0, :j+1] @ scales[:j+1] - bits[1] @ scales)/scales[j]
                if bits[0, j] != bits[1, j]:
                    assert abs(digit) >= .5
                if np.array_equal(bits[0, :j+1], bits[1, :j+1]):
                    assert abs(digit) <= 1/(radix-1)+1e-10

    rng = np.random.default_rng(48571)
    length = 17
    grid = (0, 3, 7, 11, 14, length)
    for _ in range(64):
        points = rng.integers(0, 2**length, 75)
        weights = rng.dirichlet(np.full(len(points), .43))
        groups = [rng.choice(part) for part in np.array_split(np.arange(1, length+1), 8)]

        def mass(d, g=0):
            prefixes = points >> (length-d)
            same = points >> (length-g)
            keep = (prefixes != prefixes[0]) & (same == same[0])
            counts = np.bincount(prefixes[keep], weights[keep])
            return counts @ counts

        cap = max(mass(d) for d in grid)
        chosen = [max(a for a in grid if a < d) for d in groups]
        restricted = np.mean([mass(d, a) for d, a in zip(groups, chosen)])
        assert restricted <= max(chosen.count(a) for a in grid)/len(groups) + 1e-14
        assert -1e-14 <= np.mean([mass(d) for d in groups])-restricted <= cap+1e-14
    for n in (2, 5, 12, 39):
        values = np.r_[1/(100*n*n), np.linspace(1e-6, 1, 2401)]
        u = np.arcsin(np.sqrt(values))
        kernel = (np.sin(n*u)/(n*np.sin(u)))**2
        cheb = np.polynomial.chebyshev.chebval(1-2*values, [0]*n+[1])
        np.testing.assert_allclose(kernel, (1-cheb)/(2*n*n*values), atol=1e-9)
        assert np.max(np.sqrt(values)*kernel) <= 1/n+1e-12
        assert kernel[0] >= .99 and np.max(kernel) <= 1+1e-12
    print("Unequal-bit projections, 64 grid tests and normalized polynomial passed.")


def small_phase_echo():
    """Check the full complex projection, root coefficient and quadratic remainder."""
    from scipy.linalg import expm

    rng = np.random.default_rng(63652)
    m = 10
    x = np.diag([1., 1.] + [0.]*(m-2))
    f = np.zeros((m, m))
    f[:2, 2:] = rng.normal(size=(2, m-2))
    f -= f.T
    f /= np.linalg.norm(f, 2)
    for angle in (.001, .1, .83):
        for t in (1e-3, 1e-4, 1e-5):
            w = expm(-t*f)
            product = np.eye(m)
            for sign in (-1., 1.):
                phase = np.eye(m) + np.expm1(1j*sign*angle)*x
                product = product @ w @ phase @ w.T @ phase.conj().T
            linear = np.eye(m)-2*(1-np.cos(angle))*t*f
            assert np.linalg.norm(product-linear, 2) < 12*t*t
    print("Nine two-phase root echo tests passed.")


def simultaneous_tests():
    """Check the triangular redistributions, Clifford pairing and resource powers."""
    from fractions import Fraction as F

    c = np.polynomial.polynomial.polyfromroots([1, .5, .25])
    for s in (1, 2, 5, 8, 32):
        r = np.arange(-8*s, 8*s+1)
        kernel = np.zeros_like(r, dtype=float)
        for i, weight in enumerate(c):
            step = s*2**i
            prob = (np.arange(step)[:, None]//step ==
                    (np.arange(step)[:, None]+r)//step).mean(axis=0)
            np.testing.assert_allclose(prob, np.maximum(0, 1-abs(r)/step), atol=2e-15)
            kernel += weight*prob/step
        assert abs(kernel.sum()) < 1e-12
        assert np.max(abs(kernel[abs(r) <= s])) < 1e-13
        assert kernel[(4*s <= abs(r)) & (abs(r) <= 6*s)].min() >= 1/(32*s)-1e-14

    rng = np.random.default_rng(5059)
    flip = np.array([[0., 1.], [1., 0.]])
    z = np.diag([1., -1.])
    g = np.stack([np.kron(flip, np.eye(2)), np.kron(z, flip), np.kron(z, z)])
    for _ in range(24):
        y, e, v, b = rng.normal(size=(4, 3))
        a, h, u, w = np.einsum('ij,jab->iab', [y, e, v, b], g)
        observed = np.trace(a @ h @ (u @ w-w @ u))/8
        np.testing.assert_allclose(observed, (e@v)*(y@b)-(y@v)*(e@b), atol=1e-13)

    # Strict inequalities leave room for the powers of ln q.
    group, strength = F('2.2'), F('2.2')
    gamma, lag, center = F('0.90'), F('1.50'), F('1.335')
    prefix, clip = F('.99'), F('1.98')
    assert F('1.99')/2 + F('.995') > clip
    assert strength - clip + group/2 < center < gamma*lag
    assert max(strength - clip + lag/2, center-F('.50')) < prefix < 1
    assert (group-2)*F('.52') < F('.12')
    assert 2+strength == F(21, 5) == 2+group
    print("Triangular windows, 24 skew tests and strict exponent inequalities passed.")


if __name__ == "__main__":
    sine_ladder()
    sampled_centers()
    grid_and_clipping()
    small_phase_echo()
    simultaneous_tests()
