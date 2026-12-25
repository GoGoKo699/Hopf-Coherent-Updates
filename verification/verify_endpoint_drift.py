"""Finite signed tests of a high path and its mass-weighted transport.

Run with Python 3 and NumPy. These examples check the compressed drift,
the orientation of the conjugation, and the effect of local comparison
weights. They give no uniform bound or certification of circuit cost.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

BETA = 1 / 8
STAR = (2 * .00286696732235 / BETA) ** 2
EPS = .004965727623836702
Z = EPS / np.sqrt(4 - EPS**2)
SEED = 20261226
RNG = np.random.default_rng(SEED)
D, DELTA, CUTOFF = 5e-4, .125, 1e-10


def close(a, b, tol=3e-12):
    np.testing.assert_allclose(a, b, atol=tol, rtol=1e-11)


def transport(w, v):
    """exp(w x^T - x w^T) v for root x, w perpendicular to x."""
    angle = np.linalg.norm(w)
    if angle == 0:
        return v.copy()
    axis = w / angle
    s, c = np.sin(angle), -2*np.sin(angle/2)**2
    out = v + (s*v[0]+c*(axis @ v))*axis
    out[0] += c*v[0] - s*(axis @ v)
    return out


def path_data(d, signs, rho):
    """Known directions, bin labels, first anchors and their rotation logs."""
    assert d[0] == 0 and np.all(np.diff(d) >= 0) and d[-1] < D
    n = len(rho)
    q = signs * np.sqrt(np.diff(d))
    p = 1 / (1 + d)
    a = np.zeros((n, n+1))
    a[:, 0] = 1
    a[:, 1:-1] = np.tri(n, n-1, -1) * q
    a *= np.sqrt(p)[:, None]
    close(np.sum(a*a, axis=1), 1)
    root = a[0]
    u = rho*np.sqrt(p)
    x = u*u
    close(np.sum(x*(1+d)), 1)
    edges = [0.]
    while edges[-1] < D:
        edges.append(edges[-1] + DELTA*(edges[-1]+CUTOFF))
    labels = np.searchsorted(edges, d, side="right") - 1
    bins, first, h = np.unique(labels, return_index=True, return_inverse=True)
    left = np.array(edges)[bins]
    widths = DELTA*(left+CUTOFF)
    s = (d-left[h])/widths[h]
    r = np.bincount(h, x)
    logs = []
    for k, start in enumerate(first):
        theta = np.arctan(np.sqrt(d[start]))
        w = (a[start]-a[start, 0]*root) / np.sinc(theta/np.pi)
        close(transport(w, root), a[start])
        for i in np.flatnonzero(h == k):
            # Undo the top anchor without disturbing any marker in the bin.
            moved = transport(-w, a[i])
            close(moved[0], np.sqrt(p[i]/p[start]))
            close(moved[1:start+1], 0.)
            close(moved[start+1:i+1], np.sqrt(p[i])*q[start:i])
            close(moved[i+1:], 0.)
        logs.append(w)
    # Each m_h occurs once, with neither squaring nor normalization.
    weighted = r @ np.array(logs)
    close(weighted, x @ np.array(logs)[h])
    return a, u, h, r, left, widths, s, weighted, np.array(logs)


def chain(anchors, u, vector):
    """Ordered rotations acting on one complex vector, first row (cos,sin)."""
    v = vector.copy()
    for i, (a, angle) in enumerate(zip(anchors, BETA*u), 1):
        s, c = np.sin(angle), -2*np.sin(angle/2)**2
        av, ev = a @ v, v[i]
        v += (c*av+s*ev)*a
        v[i] += c*ev-s*av
    return v


def critical(u):
    t = np.tan(BETA*u/2)
    r = t / np.sqrt(Z)
    alpha = np.arctan(r*r)
    phi = 2*np.cumsum(alpha) - alpha - alpha.sum()
    y = r*np.cos(alpha)*np.exp(1j*phi)
    d = np.sqrt(Z)*np.sin(alpha.sum())
    close(t @ y, d)
    norm = np.sqrt(d*d + np.vdot(y, y).real)
    return np.r_[-d, y]/norm, np.r_[d, y]/norm, phi


def comparisons(u, h, r, left, s, b, phi):
    """Use exact square-root values to isolate the bin and sign tests."""
    x = u*u
    pair = np.outer(x, x)
    same = h[:, None] == h[None, :]
    cross = (~same)*np.sqrt(np.maximum.outer(left[h], left[h])/D)
    local = same*np.sqrt(abs(np.subtract.outer(s, s)))
    cross_mass = .5*np.sum(pair*cross)
    order = np.sign(np.subtract.outer(np.arange(len(u)), np.arange(len(u))))
    phase = np.sin(np.subtract.outer(phi, phi))
    amp = np.abs(u*b[1:])
    results = {}
    for name, kernel in (("cross", cross), ("plain", local),
                         ("weighted", r[h, None]*local)):
        skew = np.outer(u, u)*order*kernel
        close(skew.T, -skew)
        norm2 = np.sum(skew*skew)
        gain = np.sum(np.outer(amp, amp)*phase*order*kernel)
        for sign in (1, -1):
            out = b[1:] if sign == 1 else b[1:].conj()
            measured = sign*1j*np.vdot(out, skew @ out)
            close(measured, gain)
            if gain > 0:
                close(measured.real/gain, 1., 2e-8)
            # Left correction exp(-time*skew) gives a negative signed derivative.
            change = sign*(np.exp(2j*sign*np.arctan(Z))*np.vdot(out, skew @ out)).imag
            close(change, -np.cos(2*np.arctan(Z))*gain)
            assert change < 0 or norm2 == 0
        assert gain > 0 or norm2 == 0
        results[name] = (norm2, gain)
    energy = .5*np.sum(pair*(cross + r[h, None]**2*local))
    assert results["weighted"][0] + results["cross"][0] <= 2*energy+1e-14
    return cross_mass, energy, results


def example(d, signs, rho):
    a, u, h, r, left, widths, s, omega, logs = path_data(d, signs, rho)
    pin, bout, phi = critical(u)
    cross_mass, energy, results = comparisons(u, h, r, left, s, bout, phi)
    common = np.broadcast_to(a[0], a.shape)
    k = np.argmax(r)
    x = u*u
    heavy = np.argmax(x)
    K = 1-x.sum()+(x[heavy]-STAR)**2 + np.sum(np.delete(x, heavy)**2)
    ideal = logs[k] if r[k] > .99 else np.zeros_like(omega)
    assert np.linalg.norm(omega-ideal) <= 6*np.sqrt(D)*(K+cross_mass) + 1e-13
    if r[k] > .99:
        assert widths[k] <= DELTA*((1-x.sum())/r[k]+CUTOFF) + 1e-15
    signed = []
    for sign in (1, -1):
        p, b = (pin, bout) if sign == 1 else (pin.conj(), bout.conj())
        target = chain(common, u, p)
        drift = []
        for w in (0*omega, omega, -omega, ideal):
            value = transport(-w, chain(a, u, transport(w, p)))
            close(np.linalg.norm(value), 1)
            drift.append(np.vdot(b, value-target))
        signed.append(sign*np.imag(drift))
    close(signed[0], signed[1])
    return np.array(signed[0]), results, energy


def early_outliers():
    # Put the exceptional response on the marker that causes the entire tilt.
    n = 640
    rho = np.sqrt(np.r_[STAR, np.full(n, (1-STAR)/n)])
    rho *= RNG.choice([-1., 1.], len(rho))
    signs = RNG.choice([-1., 1.], n)
    observed = []
    for tilt in (1e-4, 7e-7, 1e-9):
        d = np.r_[0., np.full(n, tilt)]
        for first in (1, -1):
            signs[0] = first
            drift, _, _ = example(d, signs, rho)
            raw, moved, reverse, ideal = drift
            assert abs(raw) > 1e-9 and abs(moved) < .02*abs(raw)
            assert abs(ideal) < .02*abs(raw) and abs(reverse) > 1.8*abs(raw)
            observed.append(drift)
        assert observed[-2][0]*observed[-1][0] < 0
    values = np.array(observed)
    print("Early outlier signed drift [raw, weighted, reversed, top only]")
    print(np.array2string(values[:2], precision=6))
    print("Largest weighted/raw magnitude", f"{max(abs(values[:, 1]/values[:, 0])):.6g}")


def local_weight_test():
    # A tiny late bin has two active markers. All other local gaps vanish.
    n = 640
    d = np.r_[np.zeros(n), 8e-5, 8.01e-5]
    signs = RNG.choice([-1., 1.], len(d)-1)
    rows = []
    for tail in (1e-3, 1e-5, 1e-7):
        x = np.r_[np.full(n, (1-tail)/n), tail*.45, tail*.55]
        rho = np.sqrt(x)*RNG.choice([-1., 1.], len(d))
        _, results, _ = example(d, signs, rho)
        plain, weighted = (results[tag] for tag in ("plain", "weighted"))
        rows.append([plain[0]/plain[1], weighted[0]/weighted[1]])
    arr = np.array(rows)
    assert arr[-1, 0] > 9000*arr[0, 0]
    assert max(arr[:, 1]) < 1.01*min(arr[:, 1])
    print("Local Frobenius norm squared / gain [plain, weighted]")
    print(np.array2string(arr, precision=6))


def mixed_paths():
    n = 640
    examples = []
    for kind in ("diffuse", "dominant", "flat"):
        rho = RNG.choice([-1., 1.], n)
        if kind == "dominant":
            rho[:4] *= .25
            rho[-3:] *= .35
            d = np.r_[np.linspace(0, 2e-6, 4), np.linspace(3e-5, 3.001e-5, n-7),
                      np.linspace(1e-4, 3e-4, 3)]
        elif kind == "diffuse":
            d = np.r_[0., np.geomspace(1e-13, D*.95, n-1)]
        else:
            d = np.zeros(n)
        rho /= np.linalg.norm(rho)
        drift, results, energy = example(d, RNG.choice([-1., 1.], n-1), rho)
        if kind == "flat":
            close(drift, 0.)
            close(energy, 0.)
        else:
            assert energy > 0 and results["cross"][1] > 0
            assert results["weighted"][1] > 0
            examples.append((kind, drift[1], energy))
    for kind, drift, energy in examples:
        print(f"{kind} projected drift={drift:.6g}, comparison energy={energy:.6g}")


def product(a, u):
    """Build the ordered rotation product on all input columns."""
    I = np.eye(len(u)+1)
    Q = I.copy()
    for i, (v, t) in enumerate(zip(a, BETA*u), 1):
        sine, cosm1 = np.sin(t), -2*np.sin(t/2)**2
        b, c = v @ Q, Q[i].copy()
        Q += np.outer(v, cosm1*b+sine*c)
        Q[i] += -sine*b+cosm1*c
    np.testing.assert_allclose(Q.T @ Q, I, atol=3e-13)
    return Q


def trial(D, delta, kind, cutoff, rng):
    n = 300
    I = np.eye(n+1)
    root = I[0]
    ell = [0.]
    while ell[-1] < D:
        ell.append((1+delta)*ell[-1]+delta*cutoff)
    ell = np.array(ell)
    k = max(1, len(ell)//2)
    w = np.diff(ell)
    d = np.zeros(n)
    rho = rng.uniform(.93, 1.07, n)*rng.choice([-1., 1.], n)
    if kind == "single":
        d[:] = np.sort(rng.random(n))*w[0]*.99
        d[0] = 0.
    elif kind == "tilted":
        d[1:-1] = ell[k]+w[k]*np.sort(rng.random(n-2))
        d[-1] = D*.99
        rho[-1] *= 1e-3
    elif kind == "boundary":
        d[1:5] = np.nextafter(ell[k], 0.)
        d[5:] = ell[k]
    elif kind == "sparse":
        d[1:] = np.geomspace(1e-5*cutoff, .96*D, n-1)
        rho[::9] = 0
    else:
        raise ValueError(kind)
    rho *= np.sqrt(1-rng.uniform(0., 1e-6))/np.linalg.norm(rho)
    h = np.searchsorted(ell, d, side="right")-1
    labels, first = np.unique(h, return_index=True)
    p = 1/(1+d)
    a = np.zeros((n, n+1))
    a[:, 0] = 1.
    a[:, 1:n] = np.tri(n, n-1, -1)*(np.sqrt(np.diff(d))*rng.choice([-1.,1.], n-1))
    a *= np.sqrt(p)[:, None]
    u, x = np.sqrt(p)*rho, p*rho**2
    m = np.bincount(h, weights=x, minlength=len(w))
    np.testing.assert_allclose(np.sum(x*d)+1-rho@rho, 1-x.sum(), atol=3e-15)

    # Compress the root and occupied first anchors to their known span.
    axes = a[first]-np.outer(a[first, 0], root)
    axes /= np.sinc(np.arctan(np.sqrt(d[first]))/np.pi)[:, None]
    basis = np.linalg.qr(a[first].T, mode='reduced')[0]
    V = basis.T @ axes.T
    r = basis.T @ root
    compressed = np.zeros((len(first), len(first)))
    # Sum the quadratic response factors as produced by the port in the anchor block.
    moment = np.bincount(h, weights=rho**2*p, minlength=len(w))
    for j, l in enumerate(labels):
        A = np.outer(V[:, j], r)
        compressed += moment[l]*(A-A.T)
    M = basis @ compressed @ basis.T
    axis = m[labels] @ axes
    direct = np.outer(axis, root)
    np.testing.assert_allclose(M, direct-direct.T, atol=1e-13)
    angle = np.linalg.norm(axis)
    Om = I + np.sinc(angle/np.pi)*M + .5*np.sinc(angle/(2*np.pi))**2*(M @ M)
    np.testing.assert_allclose(Om.T @ Om, I, atol=1e-13)
    T = product(np.broadcast_to(root, a.shape), u)
    drift = Om.T @ product(a, u) @ Om - T
    pin, bout, _ = critical(u)
    projection = abs(np.vdot(bout, drift @ pin))
    np.testing.assert_allclose(projection, abs(np.vdot(bout.conj(), drift @ pin.conj())), atol=1e-13)
    s = (d-ell[h])/w[h]
    cross = np.sqrt(np.maximum.outer(ell[h], ell[h])/D)
    local = m[h, None]**2 * np.sqrt(abs(np.subtract.outer(s, s)))
    mass = .5*x @ np.where(h[:, None] == h, local, cross) @ x
    K = 1-x.sum()+(max(x)-STAR)**2+x@x-max(x)**2
    scale = (np.sqrt(delta)+np.sqrt(D))*(K+mass+cutoff)
    return (np.linalg.norm(drift, 2)**2+projection)/scale


if __name__ == "__main__":
    print(f"seed={SEED}")
    early_outliers()
    local_weight_test()
    mixed_paths()
    print("All finite signed transport checks passed.")
    rng = np.random.default_rng(2439)
    for kind in ("single","tilted","boundary","sparse"):
        vals = [trial(D, delta, kind, cutoff, rng) for D in (.06, .0003, 1e-6)
                for delta in (.2, .03, .005) for cutoff in (1e-10, 1e-14)]
        print(f"{kind}: max drift ratio {max(vals):.6g}")
        assert max(vals) < 1.
    print("All 72 full matrix drift and anchor compression checks passed.")
