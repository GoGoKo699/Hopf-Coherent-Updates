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


if __name__ == "__main__":
    geometry()
    exterior()
    addresses()
    root_phase()
