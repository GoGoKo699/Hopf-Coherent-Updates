"""Finite algebra for unknown profiles. No query simulation or asymptotic claim."""
from itertools import combinations, product
from math import factorial, comb

import numpy as np

rng = np.random.default_rng(260326)
close = np.testing.assert_allclose


def create(n, i):
    """Left exterior multiplication in the occupation basis."""
    a = np.zeros((1 << n, 1 << n))
    for col in range(1 << n):
        if not col & (1 << i):
            a[col | (1 << i), col] = (-1)**((col & ((1 << i)-1)).bit_count())
    return a


def polynomial():
    # Small banks for exact identities. The large-N condition is for moments.
    n, size, degree = 3, 2, 2
    dim = 1 << (n*(size+1))
    cs = [[create(n*(size+1), i*(size+1)+j) for j in range(size+1)]
          for i in range(n)]
    v = np.array([.4, -.23])
    x = sum(row[-1] @ sum(w*a.T for w, a in zip(v, row)) for row in cs)
    signs = dict(zip(combinations(range(n), degree), (1, -1, 1)))

    def tagged(indices):
        total = np.zeros_like(x)
        for subset, sign in signs.items():
            mat = np.eye(dim)
            for pos, copy in enumerate(subset):
                if pos < len(indices):
                    a = cs[copy][indices[pos]]
                    mat = mat @ (a + a.T)
                else:
                    mat = mat @ cs[copy][-1]
            total += sign*mat
        return total

    out = tagged(())
    close(np.sum(out**2)/dim, comb(n, degree)*2.**(-degree))
    terms = []
    for j in range(degree+1):
        for indices in product(range(size), repeat=j):
            y = tagged(indices)
            scalar = np.prod([v[i] for i in indices])
            a = y
            for _ in range(j):
                a = x @ a-a @ x
            close(a, factorial(j)*scalar*out, atol=1e-14)
            terms.append((j, rng.normal(), scalar, y))
    scale = 2*n
    z = x/scale
    powers = [np.linalg.matrix_power(z, j) for j in range(degree+1)]
    full = np.zeros_like(x)
    for r, s in product(range(degree+1), repeat=2):
        if r+s <= degree:
            mat = sum(c*y for j, c, _, y in terms if j == r+s)
            mat *= (-1)**s * scale**(r+s)/(factorial(r+s)*factorial(r)*factorial(s))
            full += powers[r] @ mat @ powers[s]
    expected = sum(c*w/factorial(j) for j, c, w, _ in terms)
    close(full, expected*out, atol=2e-14)
    print("  mixed degrees, repeated indices, common output and both power sequences")


def moments():
    n, d = 5, 2
    cs = [create(n, i) for i in range(n)]
    subsets = list(combinations(range(n), d))
    terms = np.array([cs[i] @ cs[j] for i, j in subsets])
    mean = len(subsets)*2.**(-d)
    fourth = []
    for signs in product((-1, 1), repeat=len(subsets)):
        s = np.einsum("i,ijk->jk", signs, terms)
        gram = s.T @ s
        close(np.trace(gram)/len(gram), mean)
        fourth.append(np.sum(gram**2)/len(gram))
    overlap = np.mean([2**len(set(t) & set(u)) for t, u in product(subsets, repeat=2)])
    assert np.mean(fourth) <= 3*overlap*mean**2
    assert overlap <= (1+d/n)**d
    print("  second and fourth moment checks over", len(fourth), "sign patterns")


def multiscale():
    for length in (11, 16, 23, 32):
        p = 1 << length.bit_length()
        levels = p.bit_length()-1
        w = rng.random(length)
        w[::3] = 0
        w /= w.sum()
        path = np.r_[1.56, 1.56-1.55*np.cumsum(w), np.full(p-length-1, .01)]
        changes = [path[:1]]
        for lev in range(1, levels+1):
            samples = path[::p >> lev]
            changes.append(samples-np.repeat(samples[::2], 2))
        for d in range(length+1):
            b = np.array([a[(d << i)//p] for i, a in enumerate(changes)])
            close(b.sum(), path[d], atol=1e-14)
            # Convolution indexes total level in ordered tuples.
            deg, h, s = 9, 7, .63
            poly = np.ones(1)
            sine = np.zeros(deg*levels+1)
            for j in range(1, deg+1):
                poly = np.convolve(poly, b)
                if j % 2:
                    sine[:len(poly)] += (-1)**(j//2)*poly/factorial(j)
            tail = np.exp(np.dot(np.abs(b), 2**(s*np.arange(len(b)))))*2**(-s*h)
            assert np.sum(np.abs(sine[h+1:])) <= tail
            close(sine.sum(), sum((-1)**(j//2)*path[d]**j/factorial(j)
                                   for j in range(1, deg+1, 2)), atol=2e-14)
    print("  dyadic path, non-power-of-two padding and ordered Taylor tails")


def tuples_and_cells():
    length = 5
    masses = rng.random(2**length)
    masses[5] += 10
    masses /= masses.sum()
    h = 5
    alpha = 1.55*masses
    phi = 2*np.cumsum(alpha)-alpha-alpha.sum()
    cells = []
    w = []
    for d in range(1, length+1):
        block = 1 << (length-d)

        def cellsum(x):
            return x.reshape(-1, block).sum(axis=1)

        prefix = h//block
        w.append(cellsum(masses)[prefix ^ 1])
        others = np.delete(cellsum(masses), prefix)
        off = others @ others
        assert w[-1]**2 <= off+1e-14 and off <= max(w)+1e-14
        c = alpha[:prefix*block].sum()-alpha[(prefix+1)*block:].sum()
        radius = cellsum(alpha)[prefix]
        wave = cellsum(np.sin(alpha)*np.exp(1j*phi))
        close(wave[prefix], np.sin(radius)*np.exp(1j*c), atol=1e-14)
        pred = np.zeros_like(wave.real)
        pred[prefix] = np.sin(radius)
        cells.append((off, c*c, np.linalg.norm(wave.real-pred)**2))
    p, k = 8, 4
    ix = np.arange(p) % length
    ws = np.array(w)[ix]
    labels = np.array(list(product(range(p), repeat=k)))
    averages = ws[labels].mean(axis=1)
    close(averages.var(), ws.var()/k)
    d, u, err = np.array(cells)[ix[labels]].mean(axis=1).T
    assert np.all(d >= averages**2-1e-14)
    assert np.all(err <= 1.55**2*d+k*u**2/4+1e-14)
    print("  interval integration and all", len(labels), "tuple labels including repeats")


def shifted_bands():
    for length in (5, 7):
        n = 2**length
        for h in (0, n//2-1, 2*n//3, n-3):
            idx = np.arange(n)
            dist = np.abs(idx-h)
            mass = rng.random(n)**3
            mass[h] = 2.
            mass /= mass.sum()
            alpha = 1.53*mass
            bands = []
            siblings = []
            for j in range(length):
                scale = 2**j
                far = dist >= scale
                band = far & (dist < 2*scale)
                mu = mass[band].sum()
                bands.append(mu)
                siblings.append(mass[(idx//scale) == ((h//scale) ^ 1)].sum())
                radii, off, centers = [], [], []
                for p in range(scale):  # A full period of shifts suffices.
                    cells = (idx+p)//scale
                    on = cells == cells[h]
                    radii.append(alpha[on].sum())
                    centers.append(np.sign(h-idx[~on]) @ alpha[~on])
                    off.append(np.sum(np.bincount(cells[~on], mass[~on])**2))
                tent = np.maximum(0., 1.-dist/scale)
                close(np.mean(radii), alpha @ tent, atol=1e-14)
                cutoff = np.sign(h-idx[far]) @ alpha[far]
                assert np.var(radii) <= 2*1.53**2*np.mean(off)+1e-14
                assert np.mean((np.array(centers)-cutoff)**2) <= 2*1.53**2*np.mean(off)+1e-14
                assert np.mean(off) >= mu**2/4-1e-14
                all_bands = [mass[(dist >= 2**l) & (dist < 2**(l+1))].sum()
                             for l in range(length)]
                assert np.mean(off) <= 12*np.dot(all_bands, all_bands)+1e-14
            assert np.dot(bands, bands) <= 4*np.dot(siblings, siblings)+1e-14
    print("  shifted radii, center residuals and band-to-sibling mass bounds")


def triple_slots():
    # Enumerate all multiplicity sectors of the three-copy representation.
    k = 2
    single = [create(k, i) for i in range(k)]
    single = [x+x.T for x in single]
    triple = [np.kron(g, np.kron(g, g)) for g in single]
    n = 2**k
    basis = []
    for a, b in product(range(n), repeat=2):
        origin = np.eye(n**3)[:, a*n+b]
        for mask in range(n):
            col = origin
            for i in reversed(range(k)):
                if mask & (1 << i):
                    col = triple[i] @ col
            basis.append(col)
    u = np.array(basis).T
    close(u.T @ u, np.eye(n**3))
    for g, f in zip(single, triple):
        close(u.T @ f @ u, np.kron(np.eye(n*n), g))
    print("  triple Clifford conjugation on all occupation sectors")


def separate_frequencies():
    # Test the finite-difference recovery used for the mixed ceiling.
    # Use well-separated phases here so roundoff does not hide the identity.
    for d in (2, 3, 5):
        n = np.arange(5*d)
        phases = np.exp(2j*np.pi*np.arange(-2, 3)/5)
        coeffs = rng.normal(size=(5, d))
        polynomials = np.polynomial.polynomial.polyval(n/(5*d), coeffs.T)
        values = (phases[:, None]**n * polynomials).sum(axis=0)
        for k, phase in enumerate(phases):
            row = values.copy()
            for j, other in enumerate(phases):
                if j != k:
                    for _ in range(d):
                        row = row[1:]-other*row[:-1]
            row /= phase**n[:d]
            # Delta is nilpotent on the degree < d subspace.
            delta = np.zeros((d, d), dtype=complex)
            for j in range(d-1):
                delta[j, j:j+2] = [-1, 1]
            delta[-1, -1] = -1
            delta[-1] += [(-1)**(d-i+1)*comb(d, i) for i in range(d)]
            close(np.linalg.matrix_power(delta, d), 0, atol=1e-12)
            for j, other in enumerate(phases):
                if j != k:
                    b = phase/(phase-other)
                    inverse = sum(comb(d+i-1, i)*(-b)**i*np.linalg.matrix_power(delta, i)
                                  for i in range(d))
                    row = inverse @ row/(phase-other)**d
            close(row, polynomials[k, :d], atol=1e-7)
    print("  separation by forward differences and finite inverse series")


def adaptive():
    x, a, nu = .003, .004, 1.57
    t = np.linspace(-.25, .25, 7)
    f = np.sin(a+np.outer(1+t, [1., 2.])*nu*(1-x)/3)
    for row, v in enumerate(t):
        bands = (1+v*np.array([1., 1., -2.]))*(1-x)/6
        close(2*bands.sum()+x, 1.)
        phases = np.r_[nu*bands[::-1], a, nu*bands]
        centers = 2*phases.cumsum()-phases-phases.sum()
        wave = np.sin(phases)*np.exp(1j*centers)
        for j in (1, 2):
            close(wave[3-j:4+j].sum(), f[row, j-1], atol=1e-14)
    # A degree-one direction and two-form cannot hide the gap components.
    vand = np.stack((np.ones_like(t), t), axis=1)
    sep = np.hstack([vand] + [col[:, None]*vand for col in f.T])
    assert np.linalg.matrix_rank(sep) == 6
    # Extraction from the two readouts after weak leakage is dropped.
    n = 4
    ops = [create(n, i) for i in range(n)]

    def gamma(v):
        return sum(w*(a+a.T) for w, a in zip(v, ops))

    tags = rng.normal(size=(6, n))
    weights = rng.dirichlet(np.ones(6))
    z = rng.normal(size=n)
    offset = rng.normal(size=(2**n, 2**n))
    block = [gamma(g) @ gamma(z)+offset for g in tags]
    a0, delta = 1.22, .03
    anchor = (a0+delta)*block[0]
    mean = a0*sum(w*b for w, b in zip(weights, block))+delta*weights[0]*block[0]
    first = anchor/(a0+delta)
    second = (mean-delta*weights[0]*first)/a0
    diff = tags[0]-weights @ tags
    scale = diff @ diff
    zz = gamma(diff) @ (first-second)
    close(zz, scale*gamma(z), atol=2e-14)
    close(scale*first-gamma(tags[0]) @ zz, scale*offset, atol=2e-14)
    print("  two path oscillations, interpolation rank, direction and offset readouts")


if __name__ == "__main__":
    polynomial()
    moments()
    multiscale()
    tuples_and_cells()
    shifted_bands()
    triple_slots()
    separate_frequencies()
    adaptive()
