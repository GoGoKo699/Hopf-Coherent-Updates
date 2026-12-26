"""Check the state-only extremum, ordered correction and fresh marker groups."""
from decimal import Decimal, localcontext
from math import atan, cos, expm1, fsum, sin, sqrt

import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")

RNG = np.random.default_rng(56241)
BETA = 1/8


def extremum():
    """High-precision numerical bisection in p at step 1/8."""
    with localcontext() as ctx:
        ctx.prec = 60
        h = Decimal(1)/256

        def evaluate(p):
            # arctan(sqrt(p))/sqrt(p), with p <= h.
            a = sum((-p)**j/(2*j+1) for j in range(28))
            weak = h-p*a*a
            c = (-2*weak).exp()*(1-p)/(1+p)
            m = (1-c)/(weak+p)
            derivative = (m-2*c)**2*(1-a/(1+p))-4*c*(m-c)*p*p/(1-p*p)
            return derivative, 1-c*c-m*(1-c)

        lo, hi = Decimal(0), h
        for _ in range(130):
            p = (lo+hi)/2
            if evaluate(p)[0] > 0:
                lo = p
            else:
                hi = p
        assert evaluate(lo)[0] > 0 > evaluate(hi)[0]
        residual = evaluate(p)[1]
        eps = (2-2*(1-residual).sqrt()).sqrt()
        assert abs(p-Decimal("0.00002029194287543213369486")) < Decimal("1e-26")
        assert abs(eps-Decimal("0.00028081083480011481108713")) < Decimal("1e-26")
        assert residual > 1-(-4*h).exp()-(1-(-2*h).exp())**2/h
        print(f"State threshold at step 1/8: p = {p:.21f}, error = {eps:.21f}")
        return float(p), float(eps)


def chain(theta, cutoff):
    """Compare a literal signed chain to the corrected star on its anchor."""
    target = np.zeros(len(theta)+1)
    target[0] = 1
    for j, angle in enumerate(theta, 1):
        target[j] = -sin(angle)*target[0]
        target[0] *= cos(angle)
    t = np.tan(theta/2)
    p = t*t
    total = fsum(p)
    if not total:
        return np.zeros_like(t), 0.
    log_c = fsum(np.log1p(-2*np.sin(theta/2)**2))
    loss = -expm1(log_c)
    c, m = 1-loss, loss/total
    residual = -expm1(2*log_c)-loss*m
    eta = np.minimum(1., p/cutoff) if cutoff else np.ones_like(t)
    y = p*eta
    v = eta*(fsum(y)-2*np.cumsum(y)+y)
    j = (fsum(y)**3-fsum(y**3))/3
    w = t*(m+2*c*v)
    b = sqrt(m*m*total+4*c*c*j)
    assert np.linalg.norm(w) <= b+2e-15
    generator = atan(b/c)/b*w
    angle = np.linalg.norm(generator)
    star = np.r_[cos(angle), -sin(angle)/angle*generator]
    assert abs(t@target[1:]+loss) < 1e-14
    assert target@star >= sqrt(1-residual+4*c*c*j)-5e-14
    projected = np.r_[c, -m*t]/sqrt(1-residual)
    assert abs(np.linalg.norm(target-projected)**2 -
               2*residual/(1+sqrt(1-residual))) < 1e-15
    return generator, np.linalg.norm(target-star)


def signed_chains(pstar, eps):
    # Uniform energy on 256 markers beats the one-exception residual
    # if we simply normalize the projection onto the root and tangent.
    theta = np.tile([BETA/16, -BETA/16], 128)
    target = np.r_[cos(BETA/16)**256,
                   -np.sin(theta)*cos(BETA/16)**np.arange(256)]
    projection = np.r_[target[0], np.sign(theta)*(np.sign(theta)@target[1:])/256]
    raw = np.linalg.norm(target-projection/np.linalg.norm(projection))
    assert raw > eps+2e-9
    assert chain(theta, 0)[1] < eps/100
    print(f"256 alternating signs, uncorrected error {raw:.15f}")

    cases = [theta, np.zeros(3), np.array([0., -BETA, 0.])]
    for n in (2, 7, 31, 192, 1024):
        heavy = 2*atan(sqrt(pstar))
        weak = sqrt((BETA**2-heavy**2)/n)
        for pos in (0, n//2, n):
            a = np.insert(np.full(n, weak), pos, heavy)
            cases.append(a*RNG.choice([-1., 1.], n+1))
        for power in (.03, .5, 5.):
            cases.append(BETA*np.sqrt(RNG.dirichlet(np.full(n, power))) *
                         RNG.choice([-1., 1.], n))
    cutoffs = (0, pstar/2, pstar, 10*pstar)
    for a in cases:
        for k in cutoffs:
            chain(a, k)
    print(f"{len(cases)*len(cutoffs)} signed chains with and without cutoffs")


def fresh_groups(eps):
    """Reuse earlier coordinates as anchors. Only fresh groups start empty."""
    sizes = (3, 7, 1, 8, 4)
    dim = 1+sum(sizes)
    root = np.eye(dim)[0]
    for _ in range(24):
        angles = RNG.normal(size=dim-1)
        angles *= BETA/np.linalg.norm(angles)
        exact, approx = root.copy(), root.copy()
        offset, bound = 1, 0.
        for size in sizes:
            rows = slice(offset, offset+size)
            u = np.zeros(dim)
            u[:offset] = RNG.normal(size=offset)
            u /= np.linalg.norm(u)
            assert not np.any(exact[rows]) and not np.any(approx[rows])
            theta = angles[offset-1:offset+size-1]
            w = np.zeros(dim)
            w[rows], error = chain(theta, 1e-6)
            star = expm(np.outer(u, w)-np.outer(w, u))
            incoming = exact.copy()
            for j, angle in enumerate(theta, offset):
                a = u@exact
                exact += a*(cos(angle)-1)*u
                exact[j] = -a*sin(angle)
            bound += abs(u@incoming)*error
            assert abs(np.linalg.norm(exact-star@incoming)-abs(u@incoming)*error) < 1e-14
            before = np.linalg.norm(incoming-approx)**2
            increase = (u@incoming)*(u@approx)*error**2
            approx = star@approx
            assert abs(np.linalg.norm(exact-approx)**2-before-increase) < 1e-15
            assert np.linalg.norm(exact-approx) <= bound+1e-14
            offset += size
        assert bound < eps
    print("24 signed products of five groups with overlapping anchors")


def balanced_output(pstar, eps):
    """The left and right intervals cancel in signed integral, not length."""
    from math import atan, exp, log
    from scipy.optimize import brentq

    h, p = BETA**2/4, pstar
    u = atan(sqrt(p))**2
    weak = h-u
    atom = (1-p)/(1+p)
    c = atom*exp(-2*weak)
    m = (1-c)/(weak+p)
    b = -log(m*(1+p)/2)/2
    assert 0 < b < weak and abs(2*b-weak) > 1e-7
    loss = eps**2*(1-eps**2/4)

    def left(a):
        return m*((1+p)*expm1(2*a)/2-a)

    def right(a):
        return m*(a+(1-p)*expm1(-2*a)/2)

    assert abs(left(b)-right(weak-b)) < 1e-15
    deviations = []
    for count in (64, 256, 1024):
        # Use a harmonic band of distances on each side of the exception.
        weights = 1/np.arange(count, 2*count, dtype=float)
        ends = weak*np.cumsum(weights)/fsum(weights)
        a = np.array([0.] + [
            brentq(lambda t: left(t)-right(s-t), 0., s, xtol=1e-18)
            for s in ends[:-1]] + [b])
        d = np.r_[0., ends]-a
        d[-1] = weak-b
        widths = np.r_[np.diff(a)[::-1], u, np.diff(d)]
        assert widths.min() > 0 and abs(fsum(widths)-h) < 1e-16
        integral = np.r_[np.diff([left(t) for t in a])[::-1], 0.,
                         -np.diff([right(t) for t in d])]
        signs = RNG.choice([-1., 1.], len(widths))
        v = signs*np.sqrt(widths/h)
        test = -signs*integral/np.sqrt(widths)
        finite_loss = test@test
        test /= sqrt(finite_loss)
        paired = v*test
        assert np.max(abs(paired+paired[::-1])) < 3e-10
        assert abs(test@v) < 1e-10
        theta = BETA*v
        target = np.r_[np.prod(np.cos(theta)),
                       -np.sin(theta)*np.cumprod(np.r_[1., np.cos(theta[:-1])])]
        tangents = sqrt(h)*v
        tangents[count] = signs[count]*sqrt(p)
        projection = np.r_[c, -m*tangents]/(1-eps**2/2)
        assert abs(np.linalg.norm(projection)-1) < 1e-14
        assert abs(projection[1:]@test) < 1e-10
        deviations.append(np.linalg.norm(target-(1-eps**2/2)*projection -
                                         sqrt(finite_loss)*np.r_[0., test]))
        assert 0 < finite_loss < loss
    assert deviations[2] < deviations[1]/3 < deviations[0]/9
    print("Balanced output decomposition residuals", [float(x) for x in deviations])


def skew_product():
    """Compute the exact first derivative in a noncommuting product."""
    from scipy.linalg import expm_frechet

    size, dim, rows = 4, 8, 7
    eye = np.eye(dim)
    a = RNG.normal(size=(size, size))
    a = np.kron((a-a.T)/rows, eye)
    factors = []
    scalar = np.eye(size*dim)
    tangent = np.zeros_like(scalar)
    for _ in range(rows):
        u, _ = np.linalg.qr(RNG.normal(size=(dim, dim)))
        e = np.zeros_like(a)
        for j in range(1, size):
            f = RNG.normal(size=(dim, dim))
            f = u.T@(f-f.T)@u/rows
            e[:dim, j*dim:(j+1)*dim] = f
            e[j*dim:(j+1)*dim, :dim] = f
        factors.append(e)
        m, dm = expm_frechet(a, e)
        tangent = dm@scalar + m@tangent
        scalar = m@scalar
    y = RNG.normal(size=size)
    test = np.kron(y/np.linalg.norm(y), eye)
    z = test@tangent[:, :dim]
    assert np.linalg.norm(z) > .01 and np.linalg.norm(z+z.T) < 1e-13

    def overlap_change(t):
        prod = np.eye(size*dim)
        for e in factors:
            prod = expm(a+t*e)@prod
        delta = test@(prod-scalar)[:, :dim]
        return np.linalg.norm((delta+delta.T)/2, ord=2)

    ratio = overlap_change(.002)/overlap_change(.001)
    assert 3.97 < ratio < 4.03
    print(f"Skew blocks cancel to first order. Quadratic ratio {ratio:.7f}")


if __name__ == "__main__":
    peak, threshold = extremum()
    signed_chains(peak, threshold)
    fresh_groups(threshold)
    balanced_output(peak, threshold)
    skew_product()
