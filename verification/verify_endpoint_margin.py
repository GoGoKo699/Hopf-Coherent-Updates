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


def shifted_test(u, y, x, a0, middle):
    return (u*y.real/a0+.06*x)*(-np.sin(middle)) + (
        u*y.imag/a0)*(np.cos(middle)+.06)


def grouped_digits():
    """Test nonconsecutive digits, arbitrary code signs and the shifted phase."""
    bits, theta, padded = 13, .125, 5
    labels = np.arange(1, 2**bits-1)
    a0 = BETA/(2*sqrt(Z))
    trials = 0
    for h in (0, 1001, 5218, len(labels)-1):
        x = rng.uniform(.5, 1.5, len(labels))
        x[h] = 0
        x *= (1-STAR)/x.sum()
        x[h] = STAR
        u = np.sqrt(x)*rng.choice([-1., 1.], len(labels))
        r = np.tan(BETA*u/2)/sqrt(Z)
        alpha = np.arctan(r*r)
        phi = phases(alpha)
        y = r*np.cos(alpha)*np.exp(1j*phi)
        tr = shifted_test(u, y, x, a0, phi[h])
        for count in range(1, padded+1):
            ds = sorted(rng.choice(np.arange(1, bits+1), count, replace=False))
            code = np.zeros(len(labels))
            for j, d in enumerate(ds):
                code += theta**j*((labels >> (bits-d)) & 1)
            gain, lower, energy = 0., 0., 0.
            for j, d in enumerate(ds):
                c = labels >> (bits-d)
                a = np.arange(1 << d)
                code_c = sum(theta**l*((a >> (d-e)) & 1)
                             for l, e in enumerate(ds[:j+1]))
                sep = (code_c-code[h])/theta**j
                assert abs(sep[c[h]]) <= theta/(1-theta)+1.e-12
                assert abs(sep[c[h] ^ 1]) >= .5
                m = np.bincount(c, weights=x, minlength=len(a))
                b = sep*np.sign(a-c[h])*m
                z1 = np.bincount(c, weights=tr, minlength=len(a))*sep
                z2 = (code_c[c]*b[c])@tr - code[h]*(b[c]@tr)
                close(z1@b, z2/theta**j)
                gain += z1@b/padded
                lower += m[c[h] ^ 1]**2/(4*padded)
                energy += (b@b)/padded
                # Orthogonal dilation of the right factor, including zeros.
                diag = sep*np.sign(a-c[h])*(theta**count/2)
                sine = np.sqrt(1.-diag**2)
                close(diag**2+sine**2, np.ones_like(diag))
                close(.5*((diag+1j*sine)+(diag-1j*sine))*m,
                      b*(theta**count/2))
            assert gain > 0 and energy+1.e-12 >= lower
            trials += 1
    print(trials, "scattered groups with shifted phase and both code factors passed.")


def group_mixing():
    """Exhaust small supports and check the group projections on all inputs."""
    from itertools import combinations
    length, k, p, rows, s0 = 23, 3, 8, 64, 3
    groups = np.array([rng.permutation(p*k)//k for _ in range(rows)])
    bases = np.array([np.linalg.qr(rng.normal(size=(p, p)))[0]
                      for _ in range(rows)])
    smallest = 1.
    for support in combinations(range(length), s0):
        hit = (groups[:, support, None] == np.arange(p)).any(axis=1)
        assert hit.sum() >= rows*s0/4
        selected = bases[hit]
        smallest = min(smallest, np.linalg.eigvalsh(selected.T@selected)[0]/rows)
    assert smallest >= s0/(8*p)
    print("All three-level supports passed. Minimum mixed eigenvalue", smallest)


def interval_test():
    bits = 10
    labels = np.arange(1, 2**bits-1)
    for h in (1, 453, 1018):
        x = rng.uniform(.8, 1.2, len(labels))
        x[h] = 0
        x *= (1-STAR)/x.sum()
        x[h] = STAR
        alpha = np.arctan(np.tan(BETA*np.sqrt(x)/2)**2/Z)
        phi = phases(alpha)
        z = np.sin(alpha)*np.exp(1j*phi)
        prefixes = [(labels >> (bits-d)) == (labels[h] >> (bits-d))
                    for d in range(bits+1)]
        for a in range(bits):
            for b in range(a+1, bits+1):
                diff = prefixes[a] & ~prefixes[b]
                delta = -np.sign(labels[diff]-labels[h])@alpha[diff]
                left, right = z[prefixes[a]].sum(), z[prefixes[b]].sum()
                observed = np.imag(left.conj()*right)
                close(observed, abs(left)*abs(right)*np.sin(delta))
                assert delta*observed >= -1.e-13
    print("165 intervals with both endpoints and arbitrary first differences passed.")


def inverse_transfer():
    """Check the centered inverse and stacked query identity."""
    alpha = np.arctan(np.tan(BETA*sqrt(STAR)/2)**2/Z)
    scale = BETA**2/(4*Z)
    for n in (128, 512, 2048):
        p = 1./np.arange(n, 2*n)
        p *= (1-STAR)/(2*p.sum())
        r = np.where(np.arange(n) < n//3, .7, -.2)
        r -= (r@p)/p.sum()
        a = alpha+np.r_[0., np.cumsum(2*scale*p)]
        b = np.r_[0., np.cumsum(2*scale*p*r)]/np.sin(a)
        tilt = np.diff(b)/(2*scale*p)
        close(p@tilt, 0.)
        phase = (a[1:]+a[:-1])/2
        drift = (b[1:]+b[:-1])/2
        close(tilt*np.sin(phase)*np.cos(scale*p)+
              drift*np.cos(phase)*np.sinc(scale*p/np.pi), r)
        assert max(abs(tilt*np.sin(phase)+drift*np.cos(phase)-r)) < 10*max(p)

    dim, side = 12, 3
    for q in (1, 3, 6):
        mats = [np.linalg.qr(rng.normal(size=(dim, side)))[0].T*sqrt(2)
                for _ in range(q)]
        pi = np.vstack(mats)
        ordered = np.eye(dim)
        for m in mats:
            ordered = (np.eye(dim)-m.T@m)@ordered
        tri = np.kron(np.tril(np.ones((q, q)), -1), np.ones((side, side)))
        system = np.eye(q*side)+tri*(pi@pi.T)
        inv = np.linalg.inv(system)
        close(ordered, np.eye(dim)-pi.T@inv@pi)
        assert max(np.linalg.norm(factor, 2) for factor in
                   [inv@pi, pi.T@inv]) <= sqrt(2*q)+1.e-12
    print("Centered radial inverse and stacked query identities passed.")


def local_centers():
    """Test signed partial sums, dilation, and the length of a hidden excursion."""
    length = 15
    for width in (1, 3, 8, 15):
        signs = rng.choice([-1., 1.], length)
        weights = rng.random(length)
        weights /= 2*weights.sum()
        starts = (np.arange(length)//width)*width
        centers = np.r_[0., np.cumsum(signs*weights)]
        ids = np.arange(length)
        partial = ((ids[:, None] >= ids) & (starts[:, None] == starts))
        t = partial*signs/width
        close(t@weights, (centers[1:]-centers[starts])/width)
        u, s, vt = np.linalg.svd(t)
        assert max(s) <= 1.+1.e-12
        v = np.diag(np.sqrt(np.maximum(0., 1.-s*s)))
        o = np.block([[t, u@v], [v@vt, -np.diag(s)]])
        change = np.diag(np.repeat([1., -1.], length))
        close(o@o.T, np.eye(2*length))
        close(((o+change@o@change)/2)[:, :length], np.vstack([t, np.zeros_like(t)]))
    # Count plateau samples exactly, without allocating the ambient tree.
    for q in (512, 1024, 2048):
        g = int(np.ceil(sqrt(q*4)))
        for b in (q, q*q, q**3):
            size = 2*(b//8)
            assert size % 2 == 0 and 2*g < size
            for width in (q, q*q):
                count = max(0, (size-g-1)//width - (g-1)//width)
                if b <= width:
                    assert count == 0
                else:
                    assert count*width >= size-2*g-width
    print("Partial sums, dilation and the paired-cluster plateau counts passed.")


def selector_phase():
    """Check the eightfold selector and both regimes of ideal repeated phases."""
    from math import comb
    from fractions import Fraction
    from scipy.linalg import expm, norm
    for z in (Fraction(0), Fraction(1, 16), Fraction(1, 4), Fraction(1, 2)):
        def selector(t):
            return sum(comb(15, i)*t**i*(1-t)**(15-i) for i in range(8, 16))
        assert selector(z)+selector(1-z) == 1
        assert 0 <= selector(z) <= (2**15)*z**8
    refl = np.diag([-1., 1., 1.])
    gen = np.array([[0., 0., -1.], [0., 0., 0.], [1., 0., 0.]])
    rho = .015
    regimes = set()
    for q in (8, 32, 128, 512):
        for d in np.linspace(0., .25, 41):
            e = d*d*(1-d*d)
            regimes.add(e*q <= 1.)
            phase = np.diag(np.exp(1j*e*np.array([1., -1., 0.])))
            row = expm(-rho*(1./q**2+e*e)*gen)
            power = np.linalg.matrix_power(phase@row, q)
            echo = power@refl@power.conj().T@refl
            cost = norm(echo-np.eye(3)+2*rho*gen/q, 2)
            assert cost <= 20*(rho*e+(rho/q)**2)+1.e-11
    assert len(regimes) == 2
    print("Selector identities and 164 phase repetitions passed.")


def phase_coefficient():
    width = 4096
    x = np.full(2*width+1, (1-STAR)/(2*width))
    x[width] = STAR
    u = np.sqrt(x)*rng.choice([-1., 1.], x.size)
    a0 = BETA/(2*sqrt(Z))
    r = np.tan(BETA*u/2)/sqrt(Z)
    alpha = np.arctan(r*r)
    phi = phases(alpha)
    close(phi[width], 0.)
    y = r*np.cos(alpha)*np.exp(1j*phi)
    tr = shifted_test(u, y, x, a0, phi[width])
    sine = np.sin(alpha)*np.sin(phi)/a0**2
    assert np.abs(tr-1.06*sine).sum() < (1-STAR)**2/(2*width)
    assert np.abs(tr-sine).sum() > .03
    print("Shifted test at zero middle phase passed.")


def long_profiles():
    trials = 0
    for q in (31, 32, 63, 64):
        b = q*2**((q*q).bit_length()-1)
        length = 2*(b//8)
        for g in (int(np.ceil(sqrt(q))), int(np.ceil(q**.75))):
            for sign in (-1, 1):
                for first in (-1, 1):
                    bits = np.full(length, sign)
                    bits[-g:] = -sign
                    bits[g:-g] = np.tile([first, -first], length//2-g)
                    center = np.cumsum(bits)
                    same = np.r_[False, bits[1:] == bits[:-1]]
                    last = np.maximum.accumulate(np.where(same, np.arange(length), -1))
                    pred = np.where(last < 0, 0, bits[last])
                    assert center[-1] == 0
                    assert pred@center >= .8*g*length
                    assert np.count_nonzero(bits[2:] != bits[:-2]) <= 4
                    padded = np.pad(bits, (0, b-length))
                    for j in range((b//q).bit_length()):
                        step = q*2**j
                        changes = np.abs(padded.reshape(-1, step).sum(axis=1)).sum()
                        assert changes <= 2*g+1+b//step
                        if q % 2 and j == 0:
                            assert changes >= length//step
                    trials += 1
    print(trials, "cluster profiles, orientations and odd/even intervals passed.")


def transferred_pairs():
    """Reverse the center with the same address and unchanged pair totals."""
    bits = rng.choice([-1, 1], (512, 2))
    active = bits[:, 0] != bits[:, 1]
    base = np.repeat(active[:, None], 2, axis=1).astype(float)
    r, g = 16, 9
    idx = np.flatnonzero(active)
    assert idx[r-1] < 128 and idx[-r] >= 384
    a = np.zeros(len(bits))
    a[idx[:r]], a[idx[-r:]] = 1, -1
    center = np.cumsum(bits*base)
    for sign in (-1, 1):
        delta = sign*a[:, None]*bits*g/(2*r)
        mass = base+delta
        assert np.min(mass) >= 0
        close(mass.sum(axis=1), base.sum(axis=1))
        shift = np.cumsum(bits*mass)-center
        close(shift[256:768], sign*g)
        close(shift[-1], 0)
        path = -np.cumsum(delta)
        close(path[1::2], 0.)
        # Sum the prefix norm over all descendant generations.
        tail = 2*(1.-np.exp2(-np.arange(delta.size, 0, -1)))
        norm2 = path@path+tail@(delta.ravel()**2)
        assert norm2 <= 3*np.square(delta).sum()
    print("Paired transfers and the change in the prefix norm passed.")


def grouped_budgets():
    from math import ceil, log
    regimes = set()
    for log_l in (64, 1024, 4096, 100000):
        for a in (0, 1, 4, 8, 11, 16, 32, 64, 512, 2048):
            if a*log(2) > log_l:
                continue
            calls = (log_l+2**a-1)//2**a
            log_r = log(calls)+a*log(2)
            k = max(1, int(log_l/(100*log_r)))
            regimes.add((calls == 1, k == 1))
            if k >= 2:
                assert log_r <= .005*log_l
                log_cost = (6+8*k)*log_r-log_l
                assert log_cost <= -.89*log_l
                assert 2*log(k)+log(calls) <= 3*log_r
            assert 1 <= calls <= ceil(log_l)
    assert len(regimes) == 4
    print("Grouped budgets in all four call and group regimes passed.")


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
    grouped_digits()
    group_mixing()
    interval_test()
    inverse_transfer()
    local_centers()
    selector_phase()
    phase_coefficient()
    long_profiles()
    transferred_pairs()
    grouped_budgets()
