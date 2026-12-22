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


def feedback_bounds():
    """Bounds for both geometries. One group has 1 or m**2 calls."""
    lo, hi = F('.06237'), F('.062501')
    x = F(1, 128)
    g0, g1 = 1-2*hi**2, 1-2*lo**2
    assert g0 < 1-x < 1-x+x*x/2 < g1
    check_score('11 groups, parallel at step', (1-g1**11)/2, '.94172', '.94173')
    check_score('11 groups, classical ceiling', (1-g0**11)/2, '.94187', '.94188')
    check_score('5+6 groups, coherent enable', 1-(1+g1**5)*(1+g1**6)/4, '.94210', '.94211')
    check_score('12 groups, parallel at step', (1-g1**12)/2, '.94476', '.94477')

    # Four balanced addresses. Enclose sin(delta)**2/2 from both sides.
    y = x/16
    for calls, lower, upper in [(175, '.94230', '.94231'), (176, '.94250', '.94251')]:
        for u2 in (y*(1-y/6)**2/2, y*(1-y/6+y**2/120)**2/2):
            check_score(f'balanced, {calls} active calls', 1-(1-u2)**calls, lower, upper)

    # Any strategy clearing the target has a small cumulative deficit.
    check_score('random inspection cutoff', F('.04145'), '.94197', '.94198')
    z, cap = F(11, 256), F('.04215')
    assert max(1-(1-hi**2)**11, z-z*z/2+z**3/6) < cap
    assert 1-cap > F('.957')
    assert (1-x/6)/16 > lo and (1-x/4)/16 > lo
    radius = root(x)[1]
    slope, curve = F('.001382'), F('2.76')
    assert slope < curve*root(x)[0]
    far = F('.0572')
    assert F(1, 16)+slope*radius/2-curve*x/4 < far
    assert F(1, 16)-F('2.77')*x/4 < far
    assert lo**2-far**2 > F('.00061')
    assert (cap-F('.04145'))/(11*F('.957')*F('.00061')) < F('.11')
    assert 11*hi**2/2 < F('.022')
    assert (root(F('.11'))[1]+root(F('.022'))[1])**2 < F(1, 4)


def batches(rng):
    """Check fresh entangled labels, the simulator flags and a coherent second batch."""
    signals = np.array([0., .042, 1/16])
    even = np.sqrt(1-signals**2)
    g = 1-2*max(signals)**2
    for size in range(1, 5):
        labels = np.indices((len(signals),)*size).reshape(size, -1)
        probe = rng.normal(size=(labels.shape[1], 2))+1j*rng.normal(size=(labels.shape[1], 2))
        probe /= np.linalg.norm(probe)
        # Retain labels and a spectator. Attach a fresh two-dimensional response per call.
        pair = []
        for tau in (1, -1):
            out = probe
            for row in labels:
                response = np.stack((even[row], tau*signals[row]), axis=1)
                out = (out[:, :, None]*response[:, None, :]).reshape(len(row), -1)
            pair.append(out.ravel())
        c = np.vdot(*pair)
        forecast = np.sum(abs(probe)**2*np.prod(1-2*signals[labels]**2, axis=0)[:, None])
        assert abs(c-forecast) < 1e-12 and g**size <= forecast <= 1
        overlap = g**size/forecast
        flagged = np.array([np.kron(pair[0], [1, 0]),
                            np.kron(pair[1], [overlap, sqrt(1-overlap**2)])])
        np.testing.assert_allclose(flagged.conj() @ flagged.T,
                                   [[1, g**size], [g**size, 1]], atol=1e-12, rtol=0)

    cases = [(1/16, 1)]
    for m in (1, 2, 4, 8):
        delta = 1/(8*sqrt(2)*m)
        cases.append((np.sin(delta)/sqrt(2), m*m))
    for signal, group in cases:
        factor = 1-2*signal**2
        assert 1-2*.062501**2 < factor**group < 1-2*.06237**2
        # In the symmetric basis, odd occupations are precisely the difference.
        first = parity_pair(signal, 5*group)
        second = parity_pair(signal, 6*group)
        common, diff = first.mean(axis=0), (first[0]-first[1])/2
        routed = np.array([np.r_[np.kron(common, response), tau*diff]
                           for tau, response in zip((1, -1), second)])
        measured = np.linalg.norm(routed[0]-routed[1])**2/4
        predicted = 1-(1+factor**(5*group))*(1+factor**(6*group))/4
        assert abs(measured-predicted) < 1e-12
        assert val(sqrt(measured))[0] > .9421


def parity_pair(signal, count):
    # Construct normalized symmetric occupation coefficients by the binomial recurrence.
    coeff = [sqrt(1-signal**2)**count]
    for j in range(count):
        ratio = sqrt((count-j)/(j+1))*signal/sqrt(1-signal**2)
        coeff.append(coeff[-1]*ratio)
    coeff = np.array(coeff)
    return np.stack((coeff, coeff*(-1.)**np.arange(count+1)))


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
    feedback_bounds()
    batches(np.random.default_rng(6212))
    generator = np.random.default_rng(6201)
    for point in np.linspace(1e-6,.5,1001):
        check_decoder(point)
    for signal in (1/16, 1/64, 1/256):
        first_crossing(signal)
    adaptive(generator, True)
    for _ in range(200):
        adaptive(generator, False)
    print('1,001 decoder values and 201 coherent protocols passed.')
