"""Finite checks for the two-input lower bound and both scaling constructions.

The tests cover contractions and joint return in small examples. No finite
matrix computation establishes the asymptotic budgets.
"""
import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.linalg import eigvalsh, expm, norm, polar
from verify_chain import critical
from math import pi, sin, cos, sqrt, atan
from itertools import combinations
from fractions import Fraction

rng = np.random.default_rng(432596)
beta = .125


def op(X):
    return norm(X, 2)


def gram():
    """Use the most damaging codimension-r projector on the anchor span."""
    tails = []
    for r in [4, 8, 12, 16, 24]:
        k = r*r
        theta = 1.5*beta**2/r
        s = np.exp(theta*(np.arange(1, k+1)-k))/r
        D = np.tril(np.broadcast_to(np.sqrt(np.diff(np.r_[0., s*s])), (k, k)))/s[:, None]
        G = np.exp(-theta*np.abs(np.subtract.outer(np.arange(k), np.arange(k))))
        assert np.max(abs(D@D.T-G)) < 2e-13
        spectrum = eigvalsh(G)[::-1]
        lo = np.sinh(theta)/(np.cosh(theta)-np.cos(pi*np.arange(1, k+1)/(k+1)))
        assert min(spectrum-lo) > -2e-11
        # Removing the top left singular vectors from the list of rows
        # gives the same residual as projecting the directions themselves.
        u, _, _ = np.linalg.svd(D, full_matrices=False)
        residual = D - u[:, :r] @ (u[:, :r].T @ D)
        assert abs(norm(residual)**2 - sum(spectrum[r:])) < 1e-9
        assert np.max(abs(np.sum(residual*(D-residual), axis=1))) < 1e-11
        tails.append(sum(spectrum[r:])/k/beta**2)
    print("Gram tails divided by beta squared:", np.round(tails, 6))


def constants():
    """Check slack in the lower bound, taper loss and pair gains exactly."""
    # Outward estimates using pi < 22/7 and an arctangent remainder.
    f = Fraction
    upper_pi = f(22, 7)
    x = f(3, 128)/upper_pi
    assert 3/upper_pi**2*(1-x*x/3) > f(303, 1000)
    t = f(142, 100)
    p = f(5504, 10000)
    assert p*p < f(303, 1000)
    gain = 2*t*f(14, 100)*(2*p-f(4, 100))
    loss = (f(201, 100)+t*t)*f(32, 100)**2
    assert gain-loss > f(9, 1000)
    # A surviving entry is forced above .18 z^2. The low taper then
    # loses less than .000024 J, including the 1.001 conversion factor.
    assert f(2, 3)*f(18, 100)*f(158, 100) < f(197, 1000)
    assert f(2, 3)*f(1001, 1000)*f(1, 10**6)/f(17, 100)**2 < f(24, 10**6)
    assert f(17, 100)*f(199, 100) - f(17, 100)**2*3*f(117, 100)/f(638, 1000) > f(179, 1000)
    assert f(4, 100)*f(62, 100) - f(4, 100)**2*3*f(136, 100)/f(569, 1000) > f(13, 1000)


def row_check():
    """Check the comparison sign, ordered quadratic term and its remainder."""
    n, L, D = 8, 3, 8
    v = rng.normal(size=n)
    v /= norm(v)
    rows = []
    mean = np.zeros((n, n))
    for level in list(range(L))*3:
        prefix = np.arange(n) >> (L-level)
        bit = (np.arange(n) >> (L-level-1)) & 1
        U = [polar(rng.normal(size=(D, D)))[0] for _ in range(2**level)]
        B = np.vstack([v[i]*U[prefix[i]] for i in range(n)])
        X = np.zeros((D, (n+1)*D))
        X[:,:D] = np.eye(D)
        generators = []
        for b in (0, 1):
            C = np.vstack([np.zeros((D, D)), np.repeat(bit == b, D)[:, None]*B])
            generators.append(C@X-X.T@C.T)
        a, c = generators
        R = a@c-c@a
        signs = np.subtract.outer(bit, bit)
        explicit = np.kron(signs, np.ones((D, D)))*(B@B.T)
        assert op(R[D:, D:]-explicit)+op(R[:D]) < 1e-13
        rows.append(explicit)
        mean += signs*(prefix[:, None] == prefix[None,:])
    assert np.max(abs(mean/3-np.sign(np.subtract.outer(np.arange(n), np.arange(n))))) == 0
    F = sum(rows)
    G = sum(a@a/2 for a in rows) + sum(a@b for a, b in combinations(rows, 2))
    errors = []
    for h in [.04, .02, .01, .005]:
        P = np.eye(n*D)
        for a in rows:
            P = P@expm(h*a)
        errors.append(op(P-np.eye(n*D)-h*F-h*h*G))
    assert np.all(np.array(errors[:-1])/errors[1:] > 7.5)
    print("Ordered product remainders for four halved steps:", np.array(errors))


def commutator_check():
    """Test cancellation of degrees three and four for both borrowed sectors."""
    anchor = np.eye(5)[0]
    c0 = np.array([0., .24, -.36, 0., 0.])
    c1 = np.array([0., 0., 0., -.39, .51])
    response = c0+c1
    response[0] = sqrt(1-response@response)
    axis=anchor-response
    eye = np.eye(5)
    H = eye-2*np.outer(axis, axis)/(axis@axis)
    Z = eye-2*np.outer(anchor, anchor)

    def product(parts):
        result = eye
        for part in parts:
            result = result @ part
        return result

    for sign in (-1, 1):
        groups = []
        for column in (c0, c1):
            P = np.diag((column != 0).astype(float))
            D = eye-2*P
            U = eye+(1j*sign-1)*P
            terms = [H, -D@H@D, -Z@H@Z, D@Z@H@Z@D]
            terms = [(-1j*sign/4)*U@term@U.conj().T for term in terms]
            assert op(sum(terms)-skew(column, anchor)) < 1e-13
            groups.append(terms)

        def word(a, order):
            if order == 2:
                split = []
                for group in groups:
                    half = [expm(a*k/2) for k in group]
                    split.append(product(half+half[::-1]))
                A, B = split
                return A@B@A.conj().T@B.conj().T
            p = 1/sqrt(2-2**(2/order))
            first = word(p*a, order-1)
            second = word(2**(1/order)*p*a, order-1)
            return first@first@second.conj().T

        target = skew(c1, c0)
        for order in (2, 3, 4):
            err = [op(word(a, order)-expm(a*a*target)) for a in (.08, .04, .02)]
            assert min(err[0]/err[1], err[1]/err[2]) > .85*2**(order+1)
    print("Borrowed sectors and commutator cancellation through degree four passed.")


def skew(a, b):
    return np.outer(a, b)-np.outer(b, a)


def move(a, b):
    S = skew(b, a)
    return np.eye(len(a))+S+S@S/(1+a@b)


def rotate(a, e, t):
    S = skew(a, e)
    return np.eye(len(a))+sin(t)*S+(1-cos(t))*S@S


def root(g):
    return critical(g)[0]


def approx(theta, lam):
    """Direct construction including both tapers and both Cayley maps."""
    g = norm(theta)
    z = root(max(g, beta/2))
    t = np.tan(theta/2)
    r = t/sqrt(z)
    p = r*r
    a = np.arctan(p)
    R = sum(a)
    e = np.minimum(1, p/(1e-6*z**3))*np.clip((2.2*z-p)/(.1*z), 0, 1)
    y = e*np.sin(a)
    s = sum(y)
    k = .17-.13*np.clip((s-.035)/.005, 0, 1)
    chi = np.clip((R-pi/2)/(z/2), 0, 1)
    W = np.diag(e*r)+.06*np.outer(r, y)/max(.99, sin(R))
    signs = np.sign(np.subtract.outer(np.arange(len(r)), np.arange(len(r))))
    E = ((1-lam)*k*chi*(W@signs@W.T)+lam*signs*np.outer(r, r))*np.clip(4*g/beta-2, 0, 1)
    q = sqrt(1+t@t)
    I = np.eye(len(r))
    D = I-np.outer(t, t)/(q*(1+q))
    Y = -z*D@E@D/(1+z*z)
    H = np.block([[np.array([[1/q]]), t[None, :]/q], [-t[:, None]/q, D]])
    C = np.eye(len(r)+1)
    C[1:, 1:] = np.linalg.solve(I-Y, I+Y)
    return H@C@H


def chain_check():
    """Straddle the ramp and the mass boundary with sparse and dense chains."""
    eps = 2*sin(atan(root(beta)))
    ratios = []
    for n in (2, 4, 13, 35, 70):
        I = np.eye(n+1)
        for mass in (1e-5, .25, .35, .5625, .7, .90001, .999999, 1.):
            for skewness in (.001, .2, 1., 100.):
                weights = rng.dirichlet(np.full(n, skewness))
                theta = beta*np.sqrt(mass*weights)*rng.choice([-1., 1.], size=n)
                U = I.copy()
                for i, angle in enumerate(theta):
                    U = rotate(I[0], I[i+1], angle) @ U
                for lam in (1e-6, .01):
                    P = approx(theta, lam)
                    assert op(P.T@P-I) < 1e-12
                    ratios.append(op(U-P)/(2*sin(atan(root(beta))*mass**.75)))
    assert max(ratios) < 1
    print("Live threshold at beta = 1/8:", format(eps, '.15g'))
    print("Sampled chain angle-bound chord ratios:", len(ratios), "cases, max", max(ratios))


def transport_check():
    """Test first-order transport with older markers in later directions."""
    # For the terms inside the distinguished bin, the entire anchor changes.
    n = 10
    I = np.eye(n+2)
    delta = .017
    gamma = .03
    anchors = []
    old = I[0]
    for i in range(n):
        if i == 3:
            old = move(old, cos(gamma)*old+sin(gamma)*I[2])@old
        if i == 7:
            old = move(old, cos(gamma)*old+sin(gamma)*I[5])@old
        anchors.append(old)
    h = range(3, 7)
    new = [cos(delta)*a+sin(delta)*I[1] for a in anchors]
    O = move(anchors[h.start], new[h.start])
    u = rng.normal(size=n)
    mask = np.isin(np.arange(n), list(h))
    u[mask] /= norm(u[mask])
    u[~mask] /= norm(u[~mask])
    X = polar(rng.normal(size=I.shape))[0]
    errors = []
    for outside in (.64, .16, .04, .01, .0025):
        angles = beta*u*np.sqrt(np.where(mask, 1-outside, outside))
        def parts(dirs, ix):
            P = I.copy()
            A = np.zeros_like(P)
            for i in ix:
                P = rotate(dirs[i], I[i+2], angles[i])@P
                A += angles[i]*skew(dirs[i], I[i+2])
            return P, A
        A, Ad = parts(anchors, range(h.stop, n))
        B, Bd = parts(anchors, range(h.start))
        D, _ = parts(anchors, h)
        a, ad = parts(new, range(h.stop, n))
        b, bd = parts(new, range(h.start))
        d, _ = parts(new, h)
        left = a@O@A.T
        right = B.T@O.T@b
        assert op(left@A@D@B@right-a@d@b) < 1e-12
        first = O@X@O.T+(ad@O-O@Ad)@X@O.T+O@X@(O.T@bd-Bd@O.T)
        errors.append(op(left@X@right-first)/(outside*op(O-I)))
    assert max(errors) < .1 and min(errors) > .00001
    print("Transport remainders / (outside mass x anchor change):", np.round(errors, 7))


def mask_check():
    """Erase an exposed marker prefix against the selected ancestor."""
    # First difference, mask, and uncompute against a coarser ancestor.
    # Keeping arbitrary finest labels after projection would break this step.
    n = 27
    kept = 0
    for level in range(1, 6):
        u = rng.normal(size=n)
        u /= norm(u)
        bins = rng.integers(0, 2**level, size=n)
        anchors = rng.normal(size=(n, 4))
        anchors /= np.linalg.norm(anchors, axis=1)[:, None]
        h = np.arange(2**6)
        ancestor = h>>(6-level)
        masses = rng.dirichlet(np.full(len(h), .2))
        lhs = np.zeros(anchors.T.shape)
        for bit in range(level):
            s = level-bit-1
            encoded = np.zeros((2**bit, 4, n))
            for i, b in enumerate(bins):
                if (b>>s)&1:
                    encoded[b>>(s+1),:, i] = u[i]*anchors[i]
            assert op(encoded.reshape(-1, n)) <= 1+1e-12
            for a, m in zip(ancestor, masses):
                if not ((a>>s)&1):
                    lhs += m*m*encoded[a>>(s+1)]
                    kept += 1
        direct = (anchors*(u*((bins[:, None] > ancestor)@(masses**2)))[:, None]).T
        assert op(lhs-direct) < 1e-13
    print("Weighted prefix erasure:", kept,"contributions verified")


def amplification():
    """Check the odd reflection transform and fresh half-scale cubic step."""
    for b in (3, 7, 15, 101, 1001):
        sig = np.linspace(.9, 1.1, 201)
        clean = np.sin(b*np.arcsin(sig*sin(pi/(2*b))))
        d = 1-clean
        assert min(d) > -2e-15 and max(d) < 1/3
        assert np.all(d <= 3*(1-sig**2)**2+2e-15)
        s = np.sin(3*np.arcsin(clean/2))
        assert np.allclose(s, (3*clean-clean**3)/2, atol=1e-14, rtol=0)
        assert np.all(1-s <= 1.5*d*d+2e-15)
    print("Cubic amplification: 1005 singular-value checks passed")


def refinement_check():
    """Compose transports over two nested refinements with eight path markers."""
    n = 8
    I = np.eye(n+1)
    old = I.copy()
    anchors = []
    prob = []
    for i in range(n):
        a = old.T@I[0]
        anchors.append(a)
        prob.append(a[0]**2)
        old = rotate(I[0], I[i+1], -np.arcsin(sqrt(.025/prob[-1])))@old
    lam = .002
    level_sizes = (8, 4, 2)

    def group(level, h):
        size=level_sizes[level]
        return range(h*size, (h+1)*size)

    def anchor(level, i):
        size=level_sizes[level]
        return anchors[(i//size)*size]

    pi_w = 2.**(-np.arange(3)/4)
    pi_w /= pi_w.sum()
    losses = []
    for outside in (1., .8, .1, .001, 1e-7, 0.):
        u = rng.normal(size=n)
        u[:2] *= sqrt(1-outside)/norm(u[:2])
        u[2:] *= sqrt(outside)/norm(u[2:])
        u *= np.sqrt(prob)

        def product(level, indices):
            mat = I.copy()
            der = np.zeros_like(I)
            for i in indices:
                a = anchor(level, i)
                mat = rotate(a, I[i+1], beta*u[i])@mat
                der += beta*u[i]*skew(a, I[i+1])
            return mat, der

        def transport(level, h):
            r = group(level, h)
            O = move(anchor(level-1, r.start), anchor(level, r.start))
            A, Ad = product(level-1, range(r.stop, n))
            a, ad = product(level, range(r.stop, n))
            B, Bd = product(level-1, range(0, r.start))
            b, bd = product(level, range(0, r.start))
            return (a@O@A.T, B.T@O.T@b, O, ad@O-O@Ad, O.T@bd-Bd@O.T)

        P = []
        T = []
        weights = []
        for level, size in enumerate(level_sizes):
            layer = I.copy()
            masses = []
            T.append(product(level, range(n))[0])
            for h in range(n//size):
                r = group(level, h)
                V = np.stack([anchor(level, r.start)]+[I[i+1] for i in r], axis=1)
                layer = (I+V@(approx(beta*u[r], lam)-np.eye(size+1))@V.T)@layer
                masses.append(norm(u[r])**2)
            weights.append(masses)
            P.append(layer)

        Q = []
        for j in range(3):
            moved = P[j].copy()
            approx_moved = P[j].copy()
            for k in range(j+1, 3):
                big = int(np.argmax(weights[k]))
                L, R, *_ = transport(k, big)
                assert op(L@T[k-1]@R-T[k]) < 1e-12
                moved = L@moved@R
                for h, m in enumerate(weights[k]):
                    const = P[j].copy()
                    lin = np.zeros_like(I)
                    for ell in range(j+1, k+1):
                        _, _, O, Ld, Rd = transport(ell, h>>(k-ell))
                        new = O@const@O.T
                        newlin = Ld@const@O.T+O@lin@O.T+O@const@Rd
                        if ell == k:
                            approx_moved += m*m*(new-const+newlin-lin)
                        const, lin = new, newlin
            assert abs(op(moved-T[-1])-op(P[j]-T[j])) < 1e-12
            Q.append(moved)
            bound = sum((1-max(weights[k]))*max(op(transport(k, h)[2]-I)
                        for h in range(len(weights[k]))) for k in range(j+1, 3))
            assert op(moved-approx_moved) < 20*bound+1e-12
        mean = sum(t*Z for Z, t in zip(Q, pi_w))
        spread = sum(pi_w[i]*pi_w[j]*(Q[i]-Q[j]).T@(Q[i]-Q[j])
                   for i, j in combinations(range(3), 2))
        assert op(I-mean.T@mean-spread) < 1e-12
        losses.append(op(polar(mean)[0]-T[-1]))
    assert max(losses) < 2*sin(atan(root(beta)))
    print("Two successive refinements and polar reduction:", np.round(losses, 8))


if __name__ == "__main__":
    constants()
    gram()
    row_check()
    commutator_check()
    chain_check()
    transport_check()
    refinement_check()
    mask_check()
    amplification()
    print("All finite diagnostics passed.")
