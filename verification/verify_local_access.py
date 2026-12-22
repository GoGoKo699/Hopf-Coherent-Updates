"""Certified score intervals, adaptive signal recurrence and terminal decoder."""
from fractions import Fraction as F
from math import isqrt, sqrt

import numpy as np


def root(x):
    scale = 10**16
    n = isqrt(x.numerator*scale**2//x.denominator)
    return F(n, scale), F(n+1, scale)


def check_score(name, t2, lo, hi):
    """Outward rational enclosures, using the exact optimal decoder value."""
    assert 0 < t2 < F(1, 4)
    t0, t1 = root(t2)
    g0, g1 = root(8-7*t2)
    b0, b1 = (g0-t1)/4, (g1-t0)/4
    a0 = root((1-b1*b1-t2)/2)[0]
    a1 = root((1-b0*b0-t2)/2)[1]
    lower, upper = F(1, 2)+a0*(b0+t0), F(1, 2)+a1*(b1+t1)
    assert F(lo) < lower <= upper < F(hi)
    print(f'{name:34s} {float(lower):.10f}   in ({lo}, {hi})')


def finite():
    r0, r1 = root(F(1, 128))
    e, gamma = F('.001382'), F('2.76')
    assert 4*(1-r1**2)-(1+root(F(2))[1])/2 > gamma
    assert 4*(1-r1**2/2)-(1+root(F(2))[1])/2 > F('2.77')
    assert r1**2*root(F(1, 2))[1]/4 < e
    assert e/gamma < r0*F('.0057')
    assert F('2.01')*e/gamma < r0*F('.0115')
    low, high = F('.0623779'), F('.062501')
    assert low < (1-r1**2/4)/16
    assert F(1,16)+e**2/(4*gamma) < high < F('1.01')*low
    check_score('10 calls using signal ceiling', 1-(1-high**2)**10, '.93921', '.93922')
    check_score('11 calls using gradient floor', 1-(1-low**2)**11, '.94243', '.94244')
    check_score('11 calls using signal ceiling', 1-(1-high**2)**11, '.94257', '.94258')
    check_score('11 calls, scaled step floor', 1-(1-(F('.97')*low)**2)**11, '.94027', '.94028')
    sparse = F('.059948')
    assert (root(F(1, 2))[1]+r1**2)*r1*root(F('.90'))[1] < sparse
    check_score('11 calls, sparse ceiling', 1-(1-sparse**2)**11, '.93962', '.93963')
    # Alternating Taylor bounds for 1-exp(-z).
    for z, terms, lo, hi in [(F(11,256)*(1-F(1,768))**2, 8, '.9424', '.94242'),
                              (F(11,256), 9, '.9425', '.9426')]:
        term, val = F(-1), F(0)
        for j in range(1, terms+1):
            term *= -z/j
            val += term
        check_score('balanced exponential bound', val, lo, hi)


def val(t):
    b = (sqrt(8-7*t*t)-t)/4
    a = sqrt(1-b*b-t*t)
    return .5+a*(b+t)/sqrt(2), a, b


def check_decoder(t):
    """Check the attaining state, both signs, and a matrix upper certificate."""
    p, a, b = val(t)
    x, axis, v = np.eye(3)
    for tau in (-1, 1):
        d = (x+tau*v)/sqrt(2)
        loss = np.outer(axis,d)+np.outer(d,axis)
        state = b*x-a*axis+tau*t*v
        assert abs((1-state @ loss @ state)/2-p) < 1e-12
        assert abs(state @ state-1) < 1e-12
    lam, mu = a/(2*b), a/(2*t)
    assert mu >= lam-1e-12
    for lead in (lam,mu):
        cert = np.array([[lead,-.5,-.5],[-.5,lam,0.],[-.5,0.,mu]])
        # Test positivity by diagonal congruence to avoid 1/t conditioning.
        scale = 1/np.sqrt(cert.diagonal())
        assert min(np.linalg.eigvalsh(scale[:,None]*cert*scale)) >= -1e-12
    assert abs(.5+(lam*(1-t*t)+mu*t*t)/sqrt(2)-p) < 1e-12


def first_crossing(signal):
    """Check the partial final call when the bound first reaches perfect decoding."""
    r = 0.
    while r+(1-r)*signal**2 < .25:
        r += (1-r)*signal**2
    w = (.25-r)/((1-r)*signal**2)
    assert 0 < w <= 1
    # The first label queries the maximizing setting, the second skips,
    # and the third uses the old setting on the difference component.
    pair = np.array([[sqrt((1-r)*w*(1-signal**2)), tau*sqrt((1-r)*w)*signal,
                      sqrt((1-r)*(1-w)), tau*sqrt(r)] for tau in (1, -1)])
    np.testing.assert_allclose(pair @ pair.T, [[1, .5], [.5, 1]], atol=1e-12, rtol=0)
    assert abs(np.linalg.norm(pair[0]-pair[1])-1) < 1e-12


def adaptive(rng, optimal):
    """Test coherent control on many labels, including nonorthogonal E and D."""
    labels = np.linspace(0, .0625, 5)
    dim = len(labels)
    # In label h, choose coordinates aligned with its even and odd response.
    def call(vec, tau):
        return np.r_[np.sqrt(1-labels**2)*vec, tau*labels*vec]
    e, d = np.eye(dim)[-1], np.zeros(dim)
    deficit = 0.
    for j in range(1,12):
        if not optimal:
            u = np.linalg.qr(rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim)))[0]
            e,d = u@e,u@d
        plus, minus = call(e+d,1), call(e-d,-1)
        common, diff = (plus+minus)/2, (plus-minus)/2
        actual = np.linalg.norm(diff)**2
        forecast = np.linalg.norm(d)**2+labels**2 @ (abs(e)**2-abs(d)**2)
        cap = 1-(1-max(labels)**2)**j
        # Discounted deficits from the common and difference components.
        deficit *= 1-max(labels)**2
        deficit += (max(labels)**2-labels**2) @ abs(e)**2+labels**2 @ abs(d)**2
        assert abs(cap-actual-deficit) < 1e-12
        assert abs(actual-forecast) < 1e-12 and actual <= cap+1e-12
        if optimal:
            assert abs(actual-cap) < 1e-12 and abs(np.vdot(common,diff)) < 1e-12
            e = sqrt(1-actual)*np.eye(dim)[-1]
            d = sqrt(actual)*np.eye(dim)[0]
        else:
            # Jointly compress E,D by a sign-independent isometry.
            q = np.linalg.qr(np.column_stack([common,diff]))[0]
            e = np.pad(q.conj().T @ common,(0,dim-2))
            d = np.pad(q.conj().T @ diff,(0,dim-2))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable assertions.')
    finite()
    generator = np.random.default_rng(6201)
    for point in np.linspace(1e-6,.5,1001):
        check_decoder(point)
    for signal in (1/16, 1/64, 1/256):
        first_crossing(signal)
    adaptive(generator, True)
    for _ in range(200):
        adaptive(generator, False)
    print('1,001 decoder values and 201 coherent protocols passed.')
