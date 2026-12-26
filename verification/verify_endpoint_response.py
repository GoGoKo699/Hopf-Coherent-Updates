"""Finite identities used in the centered estimates and the sampled-depth ceiling."""
from fractions import Fraction as F
import numpy as np

rng = np.random.default_rng(4508)
close = np.testing.assert_allclose


def matrix(rows, cols):
    return rng.normal(size=(rows, cols)) + 1j*rng.normal(size=(rows, cols))


def interval_profiles():
    for bits in (10, 12, 15):
        n = 1 << bits
        h = int(("01" * bits)[:bits], 2)
        for start, length in ((3, 4), (4, 6)):
            x = np.zeros(n)
            x[h] = .002
            w = (1-x[h])/length
            for d in range(start, start+length):
                size = 1 << (bits-d)
                lo = ((h//size) ^ 1)*size
                x[lo:lo+size] = w/size
            close(x.sum(), 1.)
            close(x[:h].sum(), x[h+1:].sum())
            total = 0.
            for d in range(1, bits+1):
                size = 1 << (bits-d)
                masses = x.reshape(-1, size).sum(axis=1)
                path = h//size
                center = masses[:path].sum() - masses[path+1:].sum()
                count = max(0, min(length, d-start+1))
                close(abs(center), w*(count % 2), atol=1e-14)
                masses[path] = 0
                observed = masses @ masses
                close(observed, sum(w*w*2**(l-d) for l in range(start, start+count)))
                total += observed
            assert total <= 2*length*w*w
    # Exponent pairs record powers of q and ln(q) after stripping L factors.
    k, rows = (F(11, 5), 0), (0, 1)
    s0_inv = (2, -1)
    s1_inv = tuple(a+b for a, b in zip(k, rows))
    for u in (0, 1):
        time = (k[0], 1+u)
        middle = tuple(a+b for a, b in zip(time, s0_inv))
        concentrated = (2+s1_inv[0], s1_inv[1])
        assert middle == (F(21, 5), u) <= concentrated
        assert (middle == concentrated) == (u == 1)


def common_kernel():
    # The starting circuit need not preserve the common kernel. Move the
    # grouped factors onto the target side of the overlap in reverse order.
    b = 20
    constraints = []
    product = np.eye(b)
    for r in (3, 2, 4):
        u = np.linalg.qr(matrix(b, r))[0]
        constraints.append(u.conj().T)
        product = (np.eye(b)-2*u@u.conj().T) @ product
    _, _, vh = np.linalg.svd(np.vstack(constraints), full_matrices=True)
    xi = vh[-1].conj()
    initial = np.linalg.qr(matrix(b, b))[0]
    close(product.conj().T @ xi, xi, atol=1e-13)
    close(np.vdot(xi, product @ initial @ xi), np.vdot(xi, initial @ xi), atol=1e-13)
    assert np.linalg.norm((product-np.eye(b)) @ initial @ xi) > .1


def phase_transfer():
    # Check the cell identities before weak-angle Taylor approximation.
    for m in (32, 47, 128):
        p = rng.uniform(.5, 1.5, m)
        p *= .49/p.sum()
        kappa = 1.47
        angle = .09 + 2*kappa*np.r_[0, p.cumsum()]
        z = .002*np.sin(np.linspace(0, 4*np.pi, m+1))
        for s in (.5, 1.):
            change = np.arcsin(s*z/np.sin(angle))
            delta = np.diff(change)/(2*kappa)
            assert np.max(abs(delta)/p) < .5
            close(delta.sum(), 0, atol=1e-15)
            plus, minus = angle+change, angle-change

            def integral(a):
                mid = (a[1:]+a[:-1])/2
                return np.exp(1j*mid)*np.sin(np.diff(a)/2)/kappa

            odd = (integral(plus)-integral(minus))/2
            even = (integral(plus)+integral(minus))/2-integral(angle)
            close(odd.imag, s*np.diff(z)/(2*kappa), atol=1e-14)
            target = np.sqrt(np.sin(angle)**2-s*s*z*z)-np.sin(angle)
            close(even.real, np.diff(target)/(2*kappa), atol=1e-14)


def dyadic_potential():
    def values(a):
        return np.linalg.svd(a, compute_uv=False)

    for r in (.025, .1, .2):
        def huber(s):
            low = np.minimum(s, r)
            return np.sum(low**2/(2*r)+s-low)

        tau = r**1.5
        for scale in (.001, .05, 1.):
            y, z = scale*matrix(8, 4), scale*matrix(8, 4)
            y[:, -1] = 0
            y *= min(1., 1/values(y)[0])
            yp = (1-r)*y
            u, s, vh = np.linalg.svd(yp, full_matrices=True)
            p, q = u[:, np.sum(s > r/2):], vh[s <= r/2].conj().T
            a, d, v = np.linalg.svd(z, full_matrices=False)
            zc = (a*np.where(d <= 1, d, 0)) @ v
            increment = sum(huber(values(yp+t*zc)) for t in (-1, 1))/2-huber(s)
            lower = np.minimum(values(p.conj().T @ zc @ q), tau) @ np.minimum(
                values(p.conj().T @ zc @ q), tau)
            assert increment+1e-12 >= lower/(2*r)
            x = yp+z
            root = np.linalg.cholesky(np.eye(8)+x @ x.conj().T)
            close(values(np.linalg.solve(root, x)), values(x)/np.sqrt(1+values(x)**2),
                  atol=1e-12)

    # A moving average of orthogonal martingale differences.
    raw = matrix(256, 6)
    for r in (.03, .2, .45):
        prev = raw.mean(axis=0)
        centered = np.zeros_like(raw)
        energy = 0.
        for size in (128, 64, 32, 16, 8, 4, 2, 1):
            avg = np.repeat(raw.reshape(-1, size, 6).mean(axis=1), size, axis=0)
            centered = (1-r)*centered + avg-prev
            energy += np.linalg.norm(centered)**2
            prev = avg
        assert energy*(1-(1-r)**2) <= np.linalg.norm(raw)**2


def step_rows():
    # Adjacent differences of signed rows reproduce disjoint blocks.
    b = 4
    centers = [2, 7, 13, 21, 29]
    indices = [i for i in range(32) if i not in centers]
    diagonal = [matrix(b, b) for _ in indices]
    rows = np.array([np.hstack([np.sign(i-h)*a for i, a in zip(indices, diagonal)])
                     for h in centers])
    diff = np.vstack((rows[:-1]-rows[1:])/2)
    gram = diff @ diff.conj().T
    for j, (lo, hi) in enumerate(zip(centers, centers[1:])):
        block = slice(j*b, (j+1)*b)
        close(gram[block, block], sum(a @ a.conj().T
              for i, a in zip(indices, diagonal) if lo < i < hi), atol=1e-12)
        gram[block, block] = 0
    close(gram, 0, atol=1e-12)


if __name__ == "__main__":
    interval_profiles()
    common_kernel()
    phase_transfer()
    dyadic_potential()
    step_rows()
    print("Interval profiles, timing, adjoint overlap, shell transfers, dyadic potential and step rows passed.")
