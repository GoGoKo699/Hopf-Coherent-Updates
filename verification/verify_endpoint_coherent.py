"""Finite tests for the three coherent-depth arguments. No query simulation claim."""
from itertools import combinations

import numpy as np

rng = np.random.default_rng(629160)
close = np.testing.assert_allclose


def translated_sine():
    n = 67
    shift = np.eye(n, k=-1)
    a, nu, total = .003, 1.571, .998
    powers = [np.linalg.matrix_power(shift, j) for j in range(n)]
    count = 0
    for m in (2, 4, 9, 16, 27):
        w = total / m
        diff = np.diff(np.sin(a + nu*w*np.arange(m+1))) / w
        f = sum(x*p for x, p in zip(diff, powers))
        f = f @ (np.eye(n)-shift) @ sum(powers[::m])
        assert np.linalg.norm(f, 2) <= 10*n/m
        for start in range(1, n-m-1):
            mass = np.zeros(n)
            mass[start:start+m] = w
            path = np.r_[0., mass.cumsum()[:-1]]
            close(np.sin(a)+f @ path, np.sin(a+nu*path), atol=2e-14)
            for mu in (1/np.log(2), 1.78):
                eta = 2-mu
                err = rng.uniform(-1, 1, n)*mass*np.sqrt(m/n)*.02
                # Evaluate the tent features directly on narrow shells.
                distance = np.exp2(np.arange(n))*(mu-err/w)
                t = np.maximum(0., 1-distance[None, :]/np.exp2(np.arange(n))[:, None]) @ mass
                rhs = 2*t[1:]-t[:-1]
                close(rhs, path[:-1]*(1-eta)+eta*path[1:]+err[:-1], atol=1e-14)
                rec = np.zeros(n)
                if eta > .5:
                    for j in range(n-1):
                        rec[j+1] = (rhs[j]-(1-eta)*rec[j])/eta
                else:
                    rec[-1] = total
                    for j in reversed(range(n-1)):
                        rec[j] = (rhs[j]-eta*rec[j+1])/(1-eta)
                assert np.max(np.abs(f @ (rec-path))) < 10/np.sqrt(m*n)
                count += 1
    return count


def monotone_filter():
    count = 0
    n = 117
    for m in (2, 4, 8, 16, 32):
        for _ in range(18):
            masses = np.sort(rng.uniform(.05, 1., m))[::-1]
            masses *= .998/masses.sum()
            steps = np.r_[0., -np.diff(np.r_[masses, 0.])/masses[0]]
            assert np.min(steps) >= 0
            close(sum(steps), 1.)
            mean = np.arange(m+1) @ steps
            close(mean, .998/masses[0])
            visits = np.zeros(n)
            visits[0] = 1.
            for j in range(1, n):
                s = min(j, m)
                visits[j] = steps[1:s+1] @ visits[j-s:j][::-1]
            assert max(np.convolve(visits, np.ones(m))) <= 1+2*m/mean
            shape = np.diff(np.sin(.003+1.57*np.r_[0., masses.cumsum()]))
            filt = np.convolve(visits, np.convolve([1., -1.], shape))[:n]/masses[0]
            close(np.convolve(filt, masses)[:n], np.pad(shape, (0, n-m)), atol=1e-14)
            for offset in (1, 14, 78):
                path = np.pad(masses, (offset, n-m-offset)).cumsum()
                close(np.sin(.003)+np.convolve(filt, path)[:n],
                      np.sin(.003+1.57*path), atol=3e-14)
                count += 1
    return count


def shifted_cells():
    n = 256
    count = 0
    for h in (96, 127, 128, 143):
        for tilt in (0., .21, -.21, 1.):
            x = np.zeros(n)
            x[h] = .002
            for j in range(2, 6):
                r = np.arange(2**j, 2**(j+1))
                for side in (1, -1):
                    x[h+side*r] = (.998/8)*(1+side*tilt*(1 if j < 4 else -1))/(r*sum(1/r))
            alpha = 1.57*x
            phi = 2*alpha.cumsum()-alpha-alpha.sum()
            z = np.sin(alpha)*np.exp(1j*phi)
            d = dot = 0.
            for j in range(8):
                width = 2**j
                ts = []
                for s in range(width):
                    idx = (np.arange(n)+s)//width
                    mass = np.bincount(idx, weights=x)
                    zz = np.bincount(idx, weights=z.real)+1j*np.bincount(idx, weights=z.imag)
                    side = np.sign(np.arange(len(mass))-idx[h])
                    ts.append(mass[idx[h]])
                    b = mass*side
                    d += b @ b/(8*width)
                    dot += b @ zz.imag/(8*width)
                    radius = 1.57*mass
                    center = 2*radius.cumsum()-radius-radius.sum()
                    close(zz, np.sin(radius)*np.exp(1j*center), atol=2e-14)
                    count += 1
                close(np.mean(ts), x @ np.maximum(0., 1-abs(np.arange(n)-h)/width),
                      atol=1e-14)
            assert d >= (.998**2)/(4*8*4)
            assert dot > .002*d
    return count


def exterior_moments():
    n, k = 8, 3

    def create(j, degree):
        src = list(combinations(range(n), degree))
        dst = list(combinations(range(n), degree+1))
        out = np.zeros((len(dst), len(src)))
        for i, v in enumerate(src):
            if j not in v:
                row = dst.index(tuple(sorted(v+(j,))))
                out[row, i] = (-1)**sum(u < j for u in v)
        return out

    plus = np.array([create(j, k) for j in range(n)])
    minus = np.array([create(j, k-1).T for j in range(n)])
    dim = plus.shape[-1]
    p = k/n
    count = 0
    for _ in range(25):
        v, w = np.linalg.qr(rng.normal(size=(n, 2)))[0].T
        for b in (-1, -.3, 0, .5, 1):
            z = b*v + np.sqrt(1-b*b)*w
            def apply(vec, tags):
                return np.tensordot(vec, tags, axes=(0, 0))
            mat = apply(v, plus).T @ apply(z, plus) - apply(v, minus).T @ apply(z, minus)
            close(mat, mat.T, atol=1e-14)
            mat -= (1-2*p)*b*np.eye(dim)
            close(np.trace(mat)/dim, 0., atol=1e-14)
            close(np.sum(mat**2)/dim, 4*p*(1-p)*b*b+2*k*(n-k)*(1-b*b)/(n*(n-1)))
            count += 1
    return count


def order_checks():
    for _ in range(120):
        def pos():
            a = rng.normal(size=(5, 5)) + 1j*rng.normal(size=(5, 5))
            return a @ a.conj().T+.01*np.eye(5)
        a, b = pos(), pos()
        mid = (a+b)/2
        def entropy(x):
            e = np.linalg.eigvalsh(x)
            return e @ np.log(e)
        gap = (entropy(a)+entropy(b))/2-entropy(mid)
        assert gap >= np.linalg.norm((a-b)/2, 'nuc')**2/(4*np.trace(mid).real)
    # The Gram inner product gives the Clifford Hermitian part.
    for bits in (3, 5, 7):
        n = 2**bits
        g = np.zeros((n, 2*n))
        for i in range(n):
            for j in range(bits):
                g[i, (n+i) >> j] = 1/np.sqrt(bits)
        jg = g[:, np.arange(2*n) ^ 1]*np.tile([-1, 1], n)
        close(g @ jg.T, np.sign(np.subtract.outer(np.arange(n), np.arange(n)))/bits)
    return 120


def cutoff_features():
    count = 0
    for bits in (6, 8, 12):
        n = 4*(2**bits)
        distances = np.minimum(np.arange(n), n-np.arange(n))
        for j in range(bits):
            width = 2**j
            delta = width//bits
            box = (distances < width).astype(float)
            smooth = np.mean([np.roll(box, shift) for shift in range(-delta, delta+1)], axis=0)
            valid = abs(distances-width) > delta
            close(smooth[valid], box[valid])
            coeff = np.fft.fft(smooth)/n
            close(coeff.imag, 0., atol=1e-14)
            norm = np.sum(abs(coeff.real))
            assert norm <= 3*(1+np.log(bits))
            for diff in (0, width-delta, width, width+delta, -width-1):
                f = np.sqrt(abs(coeff.real)/norm)
                phase = 2*np.pi*np.arange(n)/n
                left = np.r_[f*np.cos(phase*(7+diff)), f*np.sin(phase*(7+diff))]
                h = f*np.sign(coeff.real)
                right = np.r_[h*np.cos(phase*7), h*np.sin(phase*7)]
                close(norm * (left @ right), smooth[diff], atol=2e-11)
                count += 1
    return count


def overlap_slope():
    # Differentiate the real overlap, including the factor from target phase.
    from scipy.linalg import expm
    n = 6
    w = rng.normal(size=(n, n))
    skew = w-w.T
    v = rng.normal(size=n)+1j*rng.normal(size=n)
    v /= np.linalg.norm(v)
    for sign in (-1, 1):
        u = v if sign == 1 else v.conj()
        for angle in (.005, .25):
            target = np.exp(1j*angle*sign)*u
            def overlap(t):
                return np.vdot(target, expm(-t*skew) @ u).real
            slope = (overlap(1e-5)-overlap(-1e-5))/2e-5
            close(slope, np.sin(angle)*sign*np.vdot(u, 1j*skew @ u).real, atol=1e-9)
    return 4


if __name__ == "__main__":
    print("Translated predictions", translated_sine())
    print("Shifted partitions", shifted_cells())
    print("Exterior moments", exterior_moments())
    print("Entropy tests", order_checks())
    print("Fourier cutoffs", cutoff_features())
    print("Real overlap slopes", overlap_slope())
    print("Translated monotone profiles", monotone_filter())
