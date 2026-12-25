"""Finite margin identities. These tests do not certify uniform constants."""
from math import sqrt
import numpy as np
from verify_endpoint_prefix import BETA, STAR, Z, phases, car_maps

rng = np.random.default_rng(81702)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=4.e-12, rtol=4.e-12)


def geometry():
    bits = 13
    n = 2**bits - 2
    labels = np.arange(1, n+1)
    bad, clean = 0, 0
    for h in (0, n//7, n//2, n-1):
        for _ in range(5):
            x = rng.uniform(.2, 1.8, n)
            x[h] = 0
            x *= (1-STAR)/sum(x)
            x[h] = STAR
            u = np.sqrt(x)*rng.choice([-1, 1], n)
            a = np.arctan(np.tan(BETA*u/2)**2/Z)
            f = phases(a)
            assert np.argmax(x) == h
            radius = a[h]/2
            mass, exceptional, siblings = [], [], []
            for d in range(1, bits+1):
                p = labels >> (bits-d)
                mh = p[h]
                sib = mh ^ 1
                mask = p == sib
                s = np.sign(sib-mh)
                y = np.bincount(p, weights=np.sin(a)*np.sin(f), minlength=2**d)
                width = np.bincount(p, weights=a, minlength=2**d)
                mid = 2*np.cumsum(width)-width-sum(a)
                close(y, np.sin(width)*np.sin(mid))
                if width[sib] and s*mid[sib] < radius/2:
                    exceptional.append(d)
                siblings.append(mask)
                mass.append(width[sib])
                assert np.all(np.sign(labels[mask]-labels[h]) == s)
            close(sum(mass), sum(a)-a[h])
            close(np.sum(siblings, axis=0), labels != labels[h])
            assert sum(np.square(mass))*bits >= sum(mass)**2-1.e-12
            if exceptional:
                bad += 1
                # The extra bits duplicate the singleton prefix on the h path.
                padded_energy = (np.sin(a[h])*np.sin(f[h]))**2/2
                assert padded_energy >= (np.sin(radius)*np.sin(radius/2))**2/2
            else:
                clean += 1
            selected = labels != labels[h]
            for sign in (-1, 1):
                delta = sign*(f-f[h])
                gain = sign*np.sign(labels-labels[h])*(np.sin(delta)
                        + .06*(np.sin(sign*f)-np.sin(sign*f[h])))
                assert min(gain[selected]) > 0
    assert min(bad, clean) > 0
    print("20 signed profiles. Adverse sibling and remaining cases", bad, clean)


def exterior():
    from itertools import combinations
    n, k = 8, 2
    up, down = car_maps(n, k)
    for _ in range(18):
        w = rng.normal(size=n)
        s = rng.choice([-1., 1.], n)

        def lift(t):
            return np.array([np.prod(s[list(j)]) for j in combinations(range(n), t)])

        for family, degree in ((up, k+1), (down, k-1)):
            direct = np.einsum("k,kij->ij", s*w, family)
            a = np.einsum("k,kij->ij", w, family)
            close(direct, lift(degree)[:, None]*a*lift(k))
    print("36 exterior sign transports passed.")


def addresses():
    # A complete Walsh average isolates the exact mean of the compressed map.
    from scipy.linalg import hadamard
    from scipy.linalg import block_diag
    total = 0
    for blocks in (1, 2, 4, 8):
        for d in (1, 3, 6):
            n = d*blocks
            b, j = divmod(np.arange(n), d)
            # Two-dimensional borrowed register, distinct real rotations per block.
            gates = block_diag(*(np.linalg.qr(rng.normal(size=(2, 2)))[0]
                                  for _ in range(blocks)))
            ts = [np.kron(row[None, :]/sqrt(blocks), np.eye(2*d)) @
                  np.kron(gates, np.eye(d)) for row in hadamard(blocks)]
            for t in ts:
                close(t@t.T, np.eye(2*d))
            for h in range(n):
                low = np.sign(j-j[h])
                high = np.sign(b-b[h])
                weights = low+2*high
                assert np.array_equal(np.sign(weights), np.sign(np.arange(n)-h))
                diag = np.diag(np.tile(np.sign(np.arange(d)-j[h]), 2))
                mat = sum(t.T@diag@t for t in ts)/blocks
                expected = np.diag(low.reshape(blocks, d).repeat(2, axis=0).ravel())
                close(mat, expected/blocks)
                total += 1
    print(total, "ordered address and Walsh averages passed.")


def root_phase():
    from scipy.linalg import expm, norm
    x = np.diag([1., 0., 0.])
    s = np.eye(3)-2*x
    y = np.array([[0., 0., 1.], [0., 0., 0.], [-1., 0., 0.]])

    def bracket(a, b):
        return a@b-b@a

    for m in np.linspace(0, 1, 51):
        j = m*(1-m)
        v = np.array([sqrt(m), sqrt(1-m), 0.])
        p = np.outer(v, v)
        a = bracket(1j*x, 1j*p)
        d = bracket(a, bracket(1j*x, a))
        close(d, 2j*j*np.diag([1., -1., 0.]))
        phase = expm(d/2)
        for q in (1, 4, 13):
            t = .0001
            u = np.linalg.matrix_power(phase@expm(t*y), q)
            word = u@s@u.conj().T@s
            close(word.conj().T@word, np.eye(3))
            assert norm(word-expm(2*q*t*y), 2) <= 4*q*q*j*t+2.e-12
    print("153 phase and root echo tests passed.")


def borrowed_levels():
    from itertools import combinations

    # Test the full operator inequality on all subsets, including noncommuting
    # conjugates. Checking just a trace would miss the sparse kernel.
    p, r, k, b = 8, 128, 2, 3
    bases = [np.linalg.qr(rng.normal(size=(p*b, p*b)))[0] for _ in range(r)]
    effects = np.array([sum(v[d*b:(d+1)*b].T@v[d*b:(d+1)*b]
                            for v in bases)/r for d in range(p)])
    close(sum(effects), np.eye(p*b))
    for size in range(k, p+1):
        for levels in combinations(range(p), size):
            assert np.linalg.eigvalsh(sum(effects[list(levels)]))[0] >= size/(2*p)
    for _ in range(40):
        z = rng.random(p)**5
        op = np.einsum("i,ijk->jk", z, effects)
        assert np.linalg.eigvalsh(op)[0] >= sum(sorted(z, reverse=True)[k:])/(2*p)
    one = sum(v[:b].T@v[:b] for v in bases[:3])
    assert np.linalg.matrix_rank(one, tol=1.e-10) == 3*b
    assert np.trace(one) > 0 and abs(np.linalg.eigvalsh(one)[0]) < 1.e-12

    # Keep complex test vectors. Each Hermitian block has a purely imaginary
    # skew part and vanishing trace, including after truncation.
    for _ in range(12):
        ds = 10**rng.uniform(-3, 1, p)
        f = np.zeros((p*b, p*b), dtype=complex)
        for d, mass in enumerate(ds):
            x = rng.normal(size=(b, b))+1j*rng.normal(size=(b, b))
            x = x+x.conj().T
            x -= np.trace(x)*np.eye(b)/b
            sl = slice(d*b, (d+1)*b)
            f[sl, sl] = sqrt(mass)*x/np.linalg.norm(x, 2)
        cost = np.einsum("i,ijk->jk", ds, effects)+np.eye(p*b)/r
        error = sum(v.T@f@v for v in bases)/r
        close(np.trace(error), 0)
        for sign in (-1, 1):
            assert np.linalg.eigvalsh(4*cost+sign*error)[0] >= 0
    print("Borrowed label subset, tail, sparse kernel and complex form checks passed.")


def symmetric_product():
    # Compare coefficients, avoiding finite-difference cancellation.
    from scipy.linalg import expm
    for count in (2, 5, 13):
        rows = rng.normal(size=(count, 7, 7))/10
        rows -= rows.transpose(0, 2, 1).copy()
        a, b, u = np.zeros((7, 7)), np.zeros((7, 7)), np.eye(7)
        t = .003
        for v in list(rows/2)+list(rows[::-1]/2):
            b += v@a+v@v/2
            a += v
            u = expm(t*v)@u
        close(a, sum(rows))
        close(b, a@a/2)
        close(u.T@u, np.eye(7))
        rad = t*sum(np.linalg.norm(v, 2) for v in rows)
        assert np.linalg.norm(u-np.eye(7)-t*a-t*t*b, 2) <= np.exp(rad)*rad**3/6
    print("Symmetric product coefficients and joint cubic remainder passed.")


def dyadic_spread():
    # Count the guaranteed distances by integer interval arithmetic, without
    # allocating vectors of length n or converting the largest powers to floats.
    for bits in (512, 1024, 2048, 4096):
        n = 1 << bits
        p0 = 1 << (bits//8)
        small = 1 << (bits//3)  # safe lower bound for M_1
        for center in (n//4, n//3, n//2-1, n//2, 3*n//4):
            for offset in (-p0//2, 0, p0//2):
                h = center+offset
                count, width = 0, 4*p0
                while width <= small//8:
                    lo = ((h//width)^1)*width
                    hi = lo+width-1
                    assert 1 <= lo <= hi <= n
                    assert max(abs(lo-center), abs(hi-center)) <= small//2
                    excluded = max(0, min(hi, center+p0-1)-max(lo, center-p0+1)+1)
                    assert 2*excluded <= width
                    width *= 2
                    count += 1
                assert 6*count >= bits
    print("Dyadic spread passed for 60 large integer center and offset pairs.")


def alternating():
    # Small explicit trees. The h path goes alternately left and right.
    # Padded levels repeat the singletons and are summed without allocating them.
    for bits in (17, 18, 19):
        labels = np.arange(1, 2**bits - 1)
        h = int(("01"*bits)[:bits], 2)
        for window in (2, 4, 6):
            x = np.zeros(len(labels))
            x[h-1] = STAR
            start = bits//3
            first = np.arange(start, start+window)
            for d in first:
                sibling = (h >> (bits-d)) ^ 1
                mask = (labels >> (bits-d)) == sibling
                x[mask] = (1-STAR)/(window*mask.sum())
            close(np.sum(x), 1.)
            assert np.argmax(x) == h-1
            u = np.sqrt(x)*rng.choice([-1, 1], len(x))
            r = np.tan(BETA*u/2)/sqrt(Z)
            alpha = np.arctan(r*r)
            phi = phases(alpha)
            v = np.sin(alpha)*np.sin(phi)
            raw = u*r*np.cos(alpha)*np.sin(phi)
            total, proj, prev = bits*(v@v), 0., 0.
            for d in range(1, bits+1):
                c = labels >> (bits-d)
                h_d = c[h-1]
                m = np.bincount(c, weights=x, minlength=2**d)
                m[h_d] = 0
                prev = prev/2 + (((1-STAR)/window)**2 if d in first else 0.)
                close(m@m, prev)
                mv = np.bincount(c, weights=v)
                total += mv@mv
                proj += (1-2*(h_d & 1))*raw[c == (h_d ^ 1)].sum()
            close(proj, raw@np.sign(labels-h))
            assert proj > .5
            assert (total/(2*bits))*bits*window < 5
    print("Nine alternating windows, prefix energies and raw signed projections passed.")


def branch_average():
    """Exercise noncommuting gains, leakage and both sides of a reused label."""
    from scipy.linalg import block_diag, expm, hadamard

    gen = np.random.default_rng(93514)

    def unitary(d):
        x = gen.normal(size=(d, d)) + 1j*gen.normal(size=(d, d))
        return np.linalg.qr(x)[0]

    def gram(x):
        return x.conj().T@x

    def positive(x):
        close(x, x.conj().T)
        assert np.linalg.eigvalsh(x)[0] >= -4.e-12

    dim = 6
    eye = np.eye(dim)
    trials = 0
    for labels in (1, 2, 4, 8):
        prep = np.kron(hadamard(labels)/sqrt(labels), eye)
        inclusion = np.eye(labels*dim)[:, :dim]
        for angle in (.00496, .15):
            for _ in range(4):
                branches, weights = [], []
                for _ in range(labels):
                    basis = unitary(dim)
                    theta = angle*gen.uniform(.2, .999, dim)*(-1.)**np.arange(dim)
                    q = (basis*np.exp(1j*theta))@basis.conj().T
                    v = unitary(3)[:, :1]
                    weight = np.kron(np.eye(2), v@v.conj().T)
                    # Fit the same noncommuting PSD matrix below both signed gaps.
                    gaps = [np.sin(angle)-s*np.sin(theta) for s in (-1, 1)]
                    roots = [(basis/np.sqrt(g))@basis.conj().T for g in gaps]
                    weight *= .99/max(np.linalg.eigvalsh(x@weight@x)[-1] for x in roots)
                    for gap in gaps:
                        positive((basis*gap)@basis.conj().T-weight)
                    assert np.linalg.norm(q@weight-weight@q) > 1.e-11
                    branches.append(q.conj().T)
                    weights.append(weight)
                mux = prep.conj().T@block_diag(*branches)@prep
                error = mux@inclusion-inclusion
                avg = sum(gram(v-eye) for v in branches)/labels
                close(gram(error), avg)
                positive((2-2*np.cos(angle))*eye-avg
                         -np.tan(angle/2)*sum(weights)/labels)
                if labels > 1:
                    assert np.linalg.norm(error[dim:]) > 1.e-5

                # Arbitrary action on the nonzero labels can move leaked inputs.
                # Small perturbations mix clean and dirty sectors on both sides.
                def outside():
                    ctrl = block_diag(eye, unitary((labels-1)*dim)) if labels > 1 else eye
                    a = unitary(labels*dim)
                    return expm(.0001*(a-a.conj().T))@ctrl

                before, after = outside(), outside()
                delta = after@mux@before@inclusion-inclusion
                moved = mux@before@inclusion-after.conj().T@inclusion
                close(gram(delta), gram(moved))
                close(np.linalg.norm(after.conj().T@inclusion-inclusion, 2),
                      np.linalg.norm(after@inclusion-inclusion, 2))
                cost = sum(np.linalg.norm(v@inclusion-inclusion, 2)
                           for v in (before, after))
                assert np.linalg.norm(moved-error, 2) <= cost+1.e-12
                trials += 1
    print(trials, "branch averages with weighted signed gaps and label reuse passed.")


def budget_split():
    """Test both cases of the mass split, including ties and the k=1 edge."""
    from math import ceil, log
    count = 0
    for length in (128, 255, 256, 1001, 4096, 32768):
        for a in range(length.bit_length()):
            cap = 2**a
            q = ceil(log(length)/cap)
            rows = q*cap
            k = ceil(length/rows)
            p = 1 << (length-1).bit_length()
            assert rows <= length and rows*k >= p/2
            for support in {1, k, min(length, 2*k), length}:
                mass = np.zeros(length)
                mass[:support] = .8/support
                if mass[k:].sum() >= .25:
                    assert (mass[k:]@mass[k:])/(2*p) >= 1/(64*length**2)
                else:
                    assert mass@mass >= rows/(8*length)
                count += 1
    print(count, "helper budgets and mass splits passed.")


if __name__ == "__main__":
    geometry()
    exterior()
    addresses()
    root_phase()
    borrowed_levels()
    symmetric_product()
    dyadic_spread()
    alternating()
    branch_average()
    budget_split()
