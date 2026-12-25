"""Direct signed chains, midpoint probes and the ordered-pair correction.

The finite tests include complete matrices. For very long diffuse intervals
we integrate the projected critical vector to check the pair estimates alone.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from math import atan, cos, pi, sin, sqrt, tan
import numpy as np
from scipy.linalg import block_diag, eigvalsh, norm, solve
from scipy.optimize import brentq

RNG = np.random.default_rng(388877)


def phase(z):
    return pi/2 + atan(z)


def critical(g):
    """Solve in the p coordinate, independently of the integer b bracket."""
    h = g*g/4

    def peak(z):
        def derivative(p):
            t = sqrt(z*p)
            return 1/(1+p*p) - atan(t)/(t*(1+t*t))
        p = brentq(derivative, .5*z, 2*z, xtol=1e-20)
        return p, (h-atan(sqrt(z*p))**2)/z + atan(p)-phase(z)

    z = brentq(lambda z: peak(z)[1], .6*h, .65*h, xtol=1e-20)
    return z, peak(z)[0]


def cayley(a):
    eye = np.eye(len(a))
    return solve(eye-a, eye+a)


def star(t):
    a = np.zeros((len(t)+1, len(t)+1))
    a[0, 1:] = t
    a[1:, 0] = -t
    return a


def chain(b):
    """Ordered product from literal rotations and the two half-rotations."""
    t = np.tan(b)
    q = sqrt(1+t@t)
    D = np.eye(len(t))-np.outer(t, t)/(q*(1+q))
    U = np.eye(len(b)+1)
    H = (U+star(t)) @ block_diag(1/q, D)
    for i, v in enumerate(b, 1):
        c, s = cos(2*v), sin(2*v)
        U[[0, i]] = np.array([[c, s], [-s, c]]) @ U[[0, i]]
    S = np.tril(np.outer(t, t), -1)
    S = S - S.T
    assert norm(U-H@block_diag(1, cayley(-D@S@D))@H) < 5e-12
    return t, U, D, H, S


def profile(t, z):
    r = t/sqrt(z)
    a = np.arctan(r*r)
    R = sum(a.tolist())
    u = r*np.cos(a)*np.exp(1j*(2*np.cumsum(a)-a-R))
    assert abs(r@u-sin(R)) < 2e-12
    return r, a, R, u


def midpoint(g, z, pstar, count):
    """Check the signs of both companion vectors and the displacement."""
    center = atan(sqrt(z*pstar))
    b = np.insert(np.full(count, sqrt((g*g/4-center**2)/count)), count//2, center)
    b *= RNG.choice([-1., 1.], len(b))
    t, U, D, H, S = chain(b)
    zm = brentq(lambda x: np.sum(np.arctan(t*t/x))-phase(x), z/2, 2*z, xtol=1e-19)
    _, _, _, u = profile(t, zm)
    P = np.r_[0, u.imag]/norm(u.imag)
    qm = np.r_[-t@u.real, u.real]/norm(u.imag)
    qp = np.r_[t@u.real, u.real]/norm(u.imag)
    c, s = cos(2*atan(zm)), sin(2*atan(zm))
    assert abs(P[1+count//2]) < 5e-13 and abs(P[1:]@t) < 5e-13
    assert abs(norm(U@P-P) - 2*zm/sqrt(1+zm**2)) < 5e-13
    assert norm(U@P-c*P-s*qp) < 5e-13
    assert norm(U.T@P-c*P+s*qm) < 5e-13
    assert norm(H@H@qm-qp) < 5e-13
    # Check the separate mean-plane Schur complement by elimination.
    l = brentq(lambda l: l*phase(l)-g*g/4, 0, .01, xtol=1e-19)
    lam = l*(1+4*l*l)
    X = star(t)-block_diag(0, S)
    Y = star(b)
    eye = np.eye(len(P))
    test = 1j*(X-Y)+lam*(eye-Y@Y)@np.linalg.inv(eye+1j*lam*Y)
    reduced = (test[1:, 1:]-np.outer(test[1:, 0], test[0, 1:])/test[0, 0])/lam
    expected = np.eye(len(t))+np.outer(t, t)-1j*S/lam
    expected -= (1+lam**-2)*np.outer(t-b, t-b)/(1+g*g/4)
    assert norm(reduced-expected) < 1e-10 and eigvalsh(reduced)[0] > 0


def pairs(z, tau, r, a, R, u, positions):
    """Apply the ordered correction to u without forming a dense operator."""
    p = r[positions]**2
    eta = np.clip(np.minimum(p/tau-1, (2.2-p/z)*10), 0, 1)
    y = eta*np.sin(a[positions])
    s = np.sum(y)
    J = (s**3-np.sum(y**3))/3
    delta = R-phase(z)
    assert delta <= (.006 if s >= .035 else .15)*J+.01*tau+3e-14
    W = .06*np.outer(r, y)/sin(R)
    W[positions, np.arange(len(y))] += eta*r[positions]
    col = W.T@u
    vu = W@(2*col.cumsum()-col-col.sum())
    gain = (1j*np.vdot(u, vu)).real
    assert gain >= (1.99 if s <= .04 else .62)*J-1e-14
    assert norm(vu)**2 <= 3*(1.17 if s <= .04 else 1.36)*J+1e-14
    k = np.interp(s, [.035, .04], [.17, .04])*np.clip(delta/tau, 0, 1)
    if delta > 0:
        d = -cos(R)/sin(R)-z
        B = sqrt(1.001)+.06*sqrt(1.58*s)/sin(R)
        gap = 1-2*(r@r)/(3*pi)-k*B**2*s-d*(r@r)
        loss = norm(1j*k*vu-d*r*sin(R))**2/gap
        assert gap > .57 and k*gain-d*sin(R)**2-loss >= -2*tau-1e-14
    return k, W, s


def dense(z, weights, tau):
    b = np.sqrt(weights/np.sum(weights))/16
    b *= RNG.choice([-1., 1.], len(b))
    t, U, D, H, S = chain(b)
    r, a, R, u = profile(t, z)
    idx = np.arange(len(b))
    k, W, _ = pairs(z, tau, r, a, R, u, idx)
    E = k * W @ np.sign(np.subtract.outer(idx, idx)) @ W.T
    assert norm(E) <= .08
    M = np.eye(len(t))+np.outer(t, t)-1j*S/z
    assert eigvalsh(M+1j*E, subset_by_index=[0, 0])[0] >= -2*tau-1e-13
    Y = -z*(D@E@D)/(1+z*z)
    candidate = H @ block_diag(1, cayley(Y)) @ H
    error = U-candidate
    distance = sqrt(eigvalsh(error.T@error, subset_by_index=[len(b), len(b)])[0])
    assert distance <= 2*z/sqrt(1+z*z)+6*z*tau+1e-13
    if np.all(weights == 1) and len(b) == 512:
        assert norm(U-H@H, 2) > .00496573721
        assert distance < .00476
    return k


def diffuse(g, z, pstar):
    """Each gap uses its own diffuse coordinate. No truncation of the phase."""
    m = int(RNG.choice([0, 1, 2, 3, 8, 12, 15, 16, 19, 60, 70, 104]))
    p = z*RNG.choice([RNG.uniform(.0001, 2.201, m), np.full(m, pstar/z),
                      np.full(m, .943), np.full(m, 2.11), RNG.uniform(.005, 2.3, m)])
    tau = z*10**RNG.uniform(-10, -1.01)
    mass = (g*g/4-np.sum(np.arctan(np.sqrt(z*p))**2))/z
    r, a = np.empty(2*m+1), np.empty(2*m+1)
    r[1::2] = np.sqrt(p)*RNG.choice([-1., 1.], m)
    a[1::2] = np.arctan(p)
    a[::2] = RNG.dirichlet(np.full(m+1, .06))*mass
    r[::2] = np.sqrt(a[::2])
    R = np.sum(a)
    u = r*np.exp(1j*(2*np.cumsum(a)-a-R))
    u[::2] *= np.sinc(a[::2]/pi)
    u[1::2] *= np.cos(a[1::2])
    assert abs(r@u-sin(R)) < 1e-13
    _, _, s = pairs(z, tau, r, a, R, u, np.arange(1, len(r), 2))
    return np.array([R > phase(z), 0 < R-phase(z) < tau, .035 < s < .04], dtype=int)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    steps = [1/8, .118, .097, .082, 1/16, .05, .041, 1/32]
    counts = np.zeros(3, dtype=int)
    for g in steps:
        z, pstar = critical(g)
        for m in (2, 4, 10, 32, 64, 128):
            midpoint(g, z, pstar, m)
        for _ in range(300):
            counts += diffuse(g, z, pstar)
    assert min(counts) > 0
    print('48 signed midpoint probes. 2,400 diffuse cases. Positive, ramp, middle:', counts)
    z, _ = critical(1/8)
    assert abs(2*z/sqrt(1+z*z)-.004965727623836702) < 1e-17
    # Nonzero excess with every marker cut off, so the pair sum is empty.
    p = tan(1/(16*sqrt(30000)))**2/z
    assert p < .0001 and 0 < 30000*atan(p)-phase(z) < .01*.0001
    for m in (1, 2, 64, 300, 316, 317, 320, 400, 512, 750):
        k = dense(z, np.ones(m), 1e-11)
        assert (k > 0) == (m >= 317)
    for sigma in (.15, .4, 1.6):
        dense(z, RNG.lognormal(0, sigma, 512), 1e-11)
    for w in (.9, .04, .009, .008, .007, .0034, .0033):
        dense(z, np.r_[np.full(511, (1-w)/511), w], 1e-11)
    assert 0 < dense(z, np.ones(320), 1e-6) < .04
    dense(z, np.r_[0., np.full(510, 1/510), 1e-11], 1e-11)
    print('22 full signed chain comparisons through 750 markers passed.')


if __name__ == '__main__':
    main()
