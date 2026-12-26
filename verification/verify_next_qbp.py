"""Test what a next QBP response, Jacobian or measured record can distinguish."""
from math import asin, atan2, cos, exp, expm1, factorial, pi, sin, sqrt

import numpy as np
from numpy.linalg import norm
from verify_hopf_update import tree

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")


def legal_pair():
    """Two legal updates have identical first columns and Jacobians."""
    beta = 1/8
    d = beta/4
    e = beta*sin(d)/4
    angles = np.zeros(7)
    angles[:2] = pi/2-d, pi/2-e
    root = np.eye(8)[:, 0]
    w, labels, _, tangent, incoming = tree(3, angles)
    frames, deriv = [], []
    for sign in (-1, 1):
        v = -(labels[0]+labels[1])/4 + sign*sqrt(7/8)*labels[3]
        objective = w@(np.eye(8)-np.outer(root-v, root-v))@w.T
        assert norm(objective@objective-np.eye(8)) < 1e-14
        step = angles-beta*incoming*(tangent.T@objective@w[:, 0])
        new, _, _, markers, a = tree(3, step)
        frames.append(new)
        deriv.append(markers*a)
    u, v = frames
    gap = 2*sin(beta*sqrt(7/8)*sin(d)*sin(e))
    assert gap > 1e-6 and abs(norm(u-v, 2)-gap) < 1e-14
    assert norm(u[:, 0]-v[:, 0]) < 1e-14 and norm(deriv[0]-deriv[1]) < 1e-14
    # Send the common first column to leaf zero inside the hidden split.
    n = u[:, 0]-root
    q = np.eye(8)-2*np.outer(n, n)/(n@n)
    assert abs(norm(u.T@q@u[:, 0]-v.T@q@v[:, 0])-gap) < 1e-14
    print(f"Three qubits, identical Jacobians and response separation {gap:.12f}")


def exchange():
    """Construct the maximizing real reflection by a symmetric Gram exchange."""
    rng = np.random.default_rng(92451)
    for n in (2, 3, 4, 5):
        for _ in range(15):
            theta = rng.normal(size=2**n-1)
            a = tree(n, theta)[-1]
            frames = []
            for _ in range(2):
                r = rng.normal(size=len(theta))
                frames.append(tree(n, theta-a*r/(8*norm(r)))[0])
            u, v = frames
            y, z = u[:, 0], v[:, 0]
            sep = 2*asin(norm(y-z)/2)
            left = np.column_stack((z, (y-(y@z)*z)/sin(sep)))
            rot = v@u.T
            values, vectors = np.linalg.eig(rot)
            k = np.argmax(np.angle(values))
            angle = np.angle(values[k])
            right = sqrt(2)*np.column_stack((vectors[:, k].real, -vectors[:, k].imag))
            f = left.T@right
            phi = atan2(f[0, 1]-f[1, 0], f.trace())
            right = right@np.array([[cos(phi), -sin(phi)], [sin(phi), cos(phi)]])
            assert abs((left.T@right)[0, 1]-(left.T@right)[1, 0]) < 1e-12
            # Exchange by negating the span of the differences.
            basis = np.linalg.qr(left-right)[0]
            q = np.eye(len(y))-2*basis@basis.T
            assert norm(q@q-np.eye(len(y))) < 1e-12
            assert norm(q@left-right) < 1e-9
            assert abs(norm(u.T@q@y-v.T@q@z)-2*sin((angle+sep)/2)) < 1e-9
    print("60 maximizing reflection exchanges passed.")


def diffuse_probe(size, beta, rng):
    """Use the signed harmonic profile on a symmetric band of distances."""
    d = np.arange(size, 2*size, dtype=float)
    mass = np.r_[1/d[::-1], 1/d]
    mass /= mass.sum()
    v = rng.choice([-1., 1.], len(mass))*np.sqrt(mass)
    t = np.cumsum(mass)-mass/2
    test = sqrt(12)*(t-.5)*v
    test /= np.linalg.norm(test)
    assert abs(test@v) < 1e-12
    c, s = np.cos(beta*v), np.sin(beta*v)
    prefix = np.r_[1., np.cumprod(c)]
    path = np.r_[prefix[-1], -s*prefix[:-1]]
    normal = np.r_[1., -v]
    alpha = normal@path
    # Apply the reflection, then literally undo the signed rotations.
    r = path-alpha*normal
    for i in reversed(range(len(v))):
        x, y = r[0], r[i+1]
        r[0], r[i+1] = c[i]*x-s[i]*y, s[i]*x+c[i]*y
    assert abs(r@r-1) < 2e-12
    # Independently evaluate U^T(x-v) by closed-form suffix sums.
    weighted = v*s*prefix[:-1]
    suffix = np.cumsum(weighted[::-1])[::-1]-weighted
    marker = alpha*(v*c-s*(prefix[-1]+suffix)/prefix[1:])
    assert np.max(abs(marker-r[1:])) < 2e-13
    return r, prefix[:-1]*r[1:], test


def self_probe():
    """Compare signed chains against the continuum projection at step 1/8."""
    rng = np.random.default_rng(8042)
    beta = 1/8
    lam = beta**2/2
    alpha = exp(-lam)-2*expm1(-lam)/beta
    # Integrate sqrt(12)*(t-1/2)*exp(-lam*(1-t)) term by term.
    moment = sqrt(12)*sum((-lam)**k/factorial(k)*(.5/(k+1)-1/(k+2))
                          for k in range(1, 16))
    target = alpha*moment*np.array([2-beta, 1.])
    assert np.all(target > [beta**2/4, beta**2/8])
    errors = []
    for size in (32, 128, 512, 2048):
        r, y, test = diffuse_probe(size, beta, rng)
        actual = np.array([test@r[1:], test@y])
        assert np.all(actual > [beta**2/4, beta**2/8])
        errors.append(np.max(abs(actual-target)))
    assert all(b < a/2 for a, b in zip(errors, errors[1:]))
    assert errors[-1] < 1e-7
    print(f"Repeated probe limits: response {target[0]:.12f}, "
          f"weighted gradient {target[1]:.12f}")
    print(f"4096 markers, maximum projection error {errors[-1]:.3g}")


def signs(n):
    return 1.-2*((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)


def parity_law():
    """Enumerate both measured ports and verify the literal Hadamard law."""
    rng = np.random.default_rng(511)
    r, _, test = diffuse_probe(4, 1/8, rng)
    chi = signs(len(test))
    n = len(chi)
    record = np.zeros(2*n)
    record[0], record[n] = 1., r[0]
    record[n+2**np.arange(len(test))] = r[1:]
    record /= sqrt(2)
    for i in range(len(test)+1):
        block = record.reshape(-1, 2, 1 << i)
        a, b = block[:, 0].copy(), block[:, 1].copy()
        block[:, 0], block[:, 1] = (a+b)/sqrt(2), (a-b)/sqrt(2)
    probs = (record**2).reshape(2, n)
    R = r[0]+chi@r[1:]
    expected = np.array([(1+R)**2, (1-R)**2])/(4*n)
    assert np.max(abs(probs-expected)) < 1e-15
    assert abs(probs.sum()-1) < 1e-14
    signed = probs[0]-probs[1]
    assert np.max(abs(signed@chi-r[1:])) < 1e-14
    assert abs(signed.sum()-r[0]) < 1e-14
    coeff = np.prod(np.cos(test))*np.tan(test)
    assert abs(signed@np.sin(chi@test)-coeff@r[1:]) < 1e-14
    print(f"Hadamard and parity identities passed for {2*n} outcomes.")


def povm_sine():
    """Test odd Fourier extraction with a nonprojective complex POVM."""
    rng = np.random.default_rng(951)
    n = 6
    sigma = signs(n)
    # Effects are two-row compressions of a random isometry.
    b = np.repeat([1., -1.], len(sigma))
    chi = np.tile(sigma, (2, 1))
    matrix = rng.normal(size=(2*len(b), n+1, 2))
    iso = np.linalg.qr(matrix[..., 0]+1j*matrix[..., 1])[0]
    rows = iso.reshape(len(b), 2, n+1)
    effects = rows.conj().transpose(0, 2, 1)@rows
    assert np.linalg.norm(effects.sum(axis=0)-np.eye(n+1)) < 1e-14
    mu = np.sqrt(np.array([1., 2., 3., 3., 2., 1.])/12)
    h = mu*np.array([-1., -1., -1., 1., 1., 1.])
    columns = np.c_[np.ones(len(sigma)), sigma*mu]/sqrt(2)
    probs = np.einsum("si,zij,sj->sz", columns, effects, columns).real
    assert probs.min() >= -1e-14 and np.max(abs(probs.sum(axis=1)-1)) < 1e-14
    observables = np.einsum("z,zi,zab->iab", b, chi, effects)
    linear = mu*observables[np.arange(n), 0, 1:].diagonal().real
    for t in (.3, 1., 1.7):
        statistic = b*np.sin(t*(sigma*h)@chi.T)
        observed = np.mean(np.sum(statistic*probs, axis=1))
        predicted = np.prod(np.cos(t*h))*np.tan(t*h)@linear
        assert abs(observed-predicted) < 1e-14
        assert abs(observed) > 1e-6
    print("Bounded sine test passed for 64 sign assignments and a complex POVM.")


def qbp_odd_test():
    """Check the diffuse obstruction, optimal branch weight and angle sum."""
    from decimal import Decimal, localcontext
    from math import atan, sqrt

    import numpy as np
    from scipy.optimize import brentq

    with localcontext() as ctx:
        ctx.prec = 60
        h = Decimal(1)/256

        def series(p, count=34):
            # atan(sqrt(p))/sqrt(p) for 0 <= p <= 1/25
            return sum((-p)**k/(2*k+1) for k in range(count))

        def arctan(t):
            return t*series(t*t)

        half_pi = 8*arctan(Decimal(1)/5)-2*arctan(Decimal(1)/239)

        def crossing(f, upper):
            lo, hi = upper/100, upper
            assert f(lo) > 0 > f(hi)
            for _ in range(135):
                mid = (lo+hi)/2
                if f(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            return (lo+hi)/2

        def state_peak(p):
            a = series(p)
            weak = h-p*a*a
            c = (-2*weak).exp()*(1-p)/(1+p)
            m = (1-c)/(weak+p)
            slope = (m-2*c)**2*(1-a/(1+p))-4*c*(m-c)*p*p/(1-p*p)
            return slope, 1-c*c-m*(1-c)

        def frame_peak(p):
            a = series(p)
            v = a/(1+p)
            z = p*(v/(1-v)).sqrt()
            return (h-p*a*a)/z+arctan(p/z)-half_pi-arctan(z), z

        z0 = crossing(lambda z: h/z-half_pi-arctan(z), h)
        odd = (1-(-4*h).exp())/2-2*h*(-2*h).exp()
        z1 = frame_peak(crossing(lambda p: frame_peak(p)[0], 2*h*h))[1]
        loss = state_peak(crossing(lambda p: state_peak(p)[0], 2*h*h))[1]
        frame = 2*z1/(1+z1*z1).sqrt()
        state = (2-2*(1-loss).sqrt()).sqrt()
        assert abs(frame-Decimal("0.00496572762383670189")) < Decimal("1e-20")
        assert abs(state-Decimal("0.000280810834800114811")) < Decimal("1e-21")

        def bounds(z, r):
            c, s = (1-z*z)/(1+z*z), 2*z/(1+z*z)
            cosine = c*(1-r).sqrt()-s*r.sqrt()
            sine = s*(1-r).sqrt()+c*r.sqrt()
            assert abs(cosine*cosine+sine*sine-1) < Decimal("1e-53")
            response = (2-2*cosine).sqrt()
            # Normalize (1,cosine) to maximize the record overlap.
            norm = (1+cosine*cosine).sqrt()
            a, b = 1/norm, cosine/norm
            overlap = (a+b*cosine)/Decimal(2).sqrt()
            assert overlap > (1+cosine)/2
            record = (2-2*overlap).sqrt()
            assert abs(overlap-(1-sine*sine/2).sqrt()) < Decimal("1e-52")
            return response, record, sine

        lower, rec_lo, proj = bounds(z0, odd)
        upper, rec_hi, _ = bounds(z1, loss)
        assert Decimal("0.005246537372420601") < lower < upper < Decimal("0.005246537544144077")
        assert Decimal("0.003709855771347943") < rec_lo < rec_hi < Decimal("0.003709855892774152")
        print(f"Diffuse root {z0:.22f}, odd norm {odd.sqrt():.22f}")
        print(f"Response {lower:.22f} to {upper:.22f}")
        print(f"Record {rec_lo:.22f} to {rec_hi:.22f}")
        print(f"Gaps {upper-lower:.10E}, {rec_hi-rec_lo:.10E}")

    rng = np.random.default_rng(68102)

    def chain(n):
        # Signs are arbitrary, while magnitudes are symmetric about the center.
        d = np.arange(n//2, n, dtype=float)
        weights = np.r_[1/d[::-1], 1/d]
        signs = rng.choice([-1., 1.], n)
        v = signs*np.sqrt(weights/weights.sum())
        theta = v/8
        t = np.tan(theta/2)
        z = brentq(lambda z: np.arctan(t*t/z).sum()-np.pi/2-atan(z),
                   .001, .004, xtol=1e-16)
        alpha = np.arctan(t*t/z)
        phase = 2*np.cumsum(alpha)-alpha-alpha.sum()
        modes = t/np.sqrt(z)*np.cos(alpha)*np.exp(1j*phase)
        scale = np.linalg.norm(modes.imag)
        test = np.r_[0., modes.imag/scale]
        e = np.r_[t@modes.real, modes.real]/scale
        c, s = (1-z*z)/(1+z*z), 2*z/(1+z*z)
        ct, st = np.cos(theta), np.sin(theta)

        def apply(vec, transpose=False):
            out = vec.copy()
            indices = range(n-1, -1, -1) if transpose else range(n)
            for j in indices:
                a, b = out[0], out[j+1]
                co, si = ct[j], (-st[j] if transpose else st[j])
                out[0], out[j+1] = co*a+si*b, co*b-si*a
            return out

        x = np.r_[1., np.zeros(n)]
        y = apply(x)
        assert np.linalg.norm(apply(test)-c*test-s*e) < 3e-12
        reverse = np.r_[y[0], signs*(signs*y[1:])[::-1]]
        even, odd_vec = (y+reverse)/2, (y-reverse)/2
        delta = np.linalg.norm(odd_vec)
        a, b = even/np.linalg.norm(even), odd_vec/delta
        # Two orthogonal Householder normals exchange the respective pairs.
        u, w = a-e, b-test
        u /= np.linalg.norm(u)
        w /= np.linalg.norm(w)
        assert abs(u@w) < 2e-11 and abs(v@test[1:]) < 2e-12

        def probe(vec):
            return vec-2*(u@vec)*u-2*(w@vec)*w

        assert np.linalg.norm(probe(a)-e) < 3e-11
        assert np.linalg.norm(probe(b)-test) < 3e-11
        assert np.linalg.norm(probe(probe(y))-y) < 3e-11
        response = apply(probe(y), transpose=True)
        expected = s*sqrt(1-delta**2)+c*delta
        assert abs(test@response-expected) < 4e-11
        return abs(delta-float(odd.sqrt())), abs(expected-float(proj))

    errors = np.array([chain(n) for n in (32, 512, 2048, 8192)])
    print("Odd norm and response coefficient deviations", errors)
    assert np.all(errors[1:] < errors[:-1]*.7)
    assert np.all(errors[-1] < [2e-10, 2e-9])

if __name__ == "__main__":
    legal_pair()
    exchange()
    self_probe()
    parity_law()
    povm_sine()
    qbp_odd_test()
