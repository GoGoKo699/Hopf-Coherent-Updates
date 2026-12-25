"""Check the signed features, weighted columns and coherent return at equality.

The finite mesh tests the cancellation identity and sample errors. Uniform
control at arbitrarily small spacings follows from the proof.
"""
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def close(a, b, tol=2e-12):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def det(x, y):
    return x[..., 0] * y[..., 1] - x[..., 1] * y[..., 0]


MESH = 64
M = 48 * MESH
RATIO = 2.0 ** (1 / MESH)
DECAY = RATIO ** (-M / 4)
FREQ = 2.0 ** (np.arange(-24 * MESH, 88 * MESH) / MESH)
WEIGHT = 2 * (1 - 2 ** (-0.5 / MESH)) / np.sqrt(2 * np.pi * FREQ)
RANK = 2 * M + 2
NORM2 = WEIGHT.sum() * (1 + DECAY) / (1 - DECAY) + 2


def features(t):
    """L(s) R(t)^T gives the kernel with positive sign when t > s."""
    phase = t[:, None] * FREQ
    xy = np.stack([np.cos(phase), np.sin(phase)], axis=-1)
    xy *= np.sqrt(WEIGHT)[None, :, None]
    chunks = [xy[:, k:k+M] for k in range(0, len(FREQ), M)]
    X = np.zeros((len(t), M, 2))
    Z = np.zeros(len(t))
    for ch in chunks:
        # The earlier chunks in X contain precisely the k < l congruent to l.
        prefix = X[:, :ch.shape[1]]
        Z -= det(prefix, ch).sum(axis=1)
        prefix += ch
    left = np.column_stack((X[:, :, 0], X[:, :, 1], np.ones(len(t)), -Z))
    right = np.column_stack((X[:, :, 1], -X[:, :, 0], Z, np.ones(len(t))))
    assert max(abs(Z)) <= WEIGHT.sum() * DECAY / (1 - DECAY) < 1
    for mat in (left, right):
        assert mat.shape == (len(t), RANK)
        assert np.max(np.sum(mat**2, axis=1)) <= NORM2
    return left, right, chunks


def check_grouping():
    # Nonzero starting points and both signs, plus very small gaps from zero.
    rng = np.random.default_rng(318)
    s = np.r_[np.zeros(257), rng.random(72), 0.5, 0.5, 0.75, 1.]
    t = np.r_[np.geomspace(2.0**-44, 1., 257), rng.random(72),
              0.5, 0.5 + 2.0**-12, 0.25, 1.]
    ls, _, a = features(s)
    _, rt, b = features(t)
    kernel = (ls * rt).sum(axis=1)
    uncorrected = (ls[:, :-2] * rt[:, :-2]).sum(axis=1)
    diag = sum(det(u, v).sum(axis=1) for u, v in zip(a, b))
    off = np.zeros_like(s)
    for j, later in enumerate(a):
        n = later.shape[1]
        for k in range(j):
            u, v = a[k][:, :n], b[k][:, :n]
            p, q = later, b[j]
            raw = det(u, q) + det(p, v)
            cooked = det(u - v, p + q)
            close(raw - det(v, q) + det(u, p), cooked, 5e-15)
            off += cooked.sum(axis=1)
    close(kernel, diag + off, 5e-13)
    d = t - s
    root = np.sqrt(abs(d))
    exact = np.sign(d) * root
    good = d != 0
    close(kernel[~good], 0)
    # Large, separately rounded phases lose absolute precision for nonzero s.
    direct = np.sin(d[:, None] * FREQ) @ WEIGHT
    close(diag[s == 0], direct[s == 0], 2e-13)
    roundoff = WEIGHT @ np.minimum(2., 4 * np.finfo(float).eps * FREQ)
    assert np.max(abs(diag - direct)) <= roundoff
    majorant = (2 * DECAY / (1 - DECAY)
                * (np.minimum(2, abs(d[:, None]) * FREQ) @ WEIGHT))
    assert np.all(abs(off) <= majorant + 1e-14)

    def relative(a):
        return np.max(abs(a[good]) / root[good])

    assert relative(diag - exact) < .008
    assert relative(majorant) < .0012
    assert relative(kernel - exact) < .01
    assert relative(uncorrected - exact) > 100
    print(f'Group identity residual {np.max(abs(kernel - diag - off)):.3e}')
    print(f'Max relative errors: diagonal {relative(diag - exact):.6f}, '
          f'cross {relative(off):.6f}, cross bound {relative(majorant):.6f}, '
          f'corrected {relative(kernel - exact):.6f}, '
          f'without Z {relative(uncorrected - exact):.2f}')


def check_bins(B, seed):
    rng = np.random.default_rng(seed)
    H = np.arange(B)
    D = 0.075
    # Geometrically increasing edges. The first bin starts at zero.
    ell = D * (2.0**(H - B) - 2.0**(-B))
    q = np.sqrt(ell / D)
    X = np.diag(np.sqrt(q))
    Y = (H[:, None] < H) * np.sqrt(q)
    sign = np.sign(H[:, None] - H)
    row = sign * q[np.maximum.outer(H, H)]
    close(X @ Y.T - Y @ X.T, row)
    counts = 2 + H % 2
    if B > 4:
        counts[2] = 0  # Include an empty bin.
    h = np.repeat(H, counts)
    n = len(h)
    t = np.concatenate([np.sort(rng.random(m)) for m in counts])
    # Swap the features since the matrix has positive sign for larger row index.
    V, U, _ = features(t)
    base = U @ V.T
    dt = t[:, None] - t
    ideal = np.sign(dt) * np.sqrt(abs(dt))
    assert np.all(abs(base - ideal) <= .01 * abs(ideal) + 2e-12)
    same = h[:, None] == h
    cross = row[np.ix_(h, h)]
    # Direct sum of one slot per bin, plus the two rows per possible larger bin.
    L = np.zeros((n, B * (RANK + 2)))
    R = np.zeros_like(L)
    for j in H:
        sl = slice(j * RANK, (j + 1) * RANK)
        L[h == j, sl], R[h == j, sl] = U[h == j], V[h == j]
    L[:, -2*B:] = np.c_[X[h], Y[h]]
    R[:, -2*B:] = np.c_[Y[h], -X[h]]
    alpha = NORM2 + 1 / (np.sqrt(2) - 1)
    for mat in (L, R):
        assert np.max((mat**2).sum(axis=1)) <= alpha
    close(L @ R.T, cross + same * base)
    p = 1 / (1 + ell[h])
    worst = 0.
    for mode in ('empty', 'one bin', 'dispersed', 'near concentrated'):
        rho = rng.normal(size=n)
        if mode == 'empty':
            rho[:] = 0.
        else:
            if mode == 'one bin':
                rho[h != 0] = 0
            if mode == 'near concentrated':
                rho[h != 0] *= 1e-4
            rho *= (0.8 if mode == 'dispersed' else 1.) / np.linalg.norm(rho)
        u = rho * np.sqrt(p)
        x = u**2
        r = np.bincount(h, weights=x, minlength=B)
        # A real reflection sends root to the signed response plus a slack label.
        v = np.r_[0., rho, np.sqrt(max(0., 1. - rho @ rho))]
        w = np.eye(n + 2)[0] - v
        O = np.eye(n + 2) - np.outer(w, w)
        close(O @ O, np.eye(n + 2))
        close(O[:, 0], v)
        mask = (h[:, None] == H) * p[:, None]
        moments = O[0, 1:-1] @ (mask * O[1:-1, 0, None])
        close(moments, r)
        middle = np.r_[np.repeat(moments, RANK), np.ones(2 * B)]
        # Project and expand the query port with one common feature register.
        proj = O[0, 1:-1] * np.sqrt(p / alpha)
        block = ((proj[:, None] * L) * middle) @ (R * proj[:, None]).T
        wanted = (cross + same * r[h, None] * base) * np.outer(u, u)
        close(alpha * block, wanted)
        close(alpha * (block + block.T), 0)
        ideal_local = same * r[h, None] * ideal
        error = (alpha * block - (cross + ideal_local) * np.outer(u, u))
        close(error[~same], 0)
        cost = np.sum(abs(error) * abs(np.outer(u, u)))
        budget = np.sum(abs(ideal_local) * np.outer(x, x))
        assert cost <= .01 * budget + 2e-12
        if budget > 1e-12:
            worst = max(worst, cost / budget)
    print(f'B={B:2d}, feature dimension {len(middle):6d} = {len(middle)//B} B, '
          f'max weighted local error ratio {worst:.6f}')


def weighted_columns():
    """Test the weighted internal sum and deliberately overlap the rejects."""
    rng = np.random.default_rng(227)
    for m in (1, 3, 17):
        eye = np.eye(4)
        rho = rng.normal(size=m)
        rho *= .93 / np.linalg.norm(rho)
        p = np.linspace(.86, .99, m)
        tags = np.array([np.linalg.qr(rng.normal(size=(4, 4)))[0] for _ in p])
        # Each column acts on an arbitrary four-dimensional borrowed input.
        # The tags are orthogonal, so only the residual root and attenuation fail.
        active = np.sqrt(p)*rho/2
        Z = np.vstack([np.sqrt(1-rho@rho/4)*eye,
                       np.kron((np.sqrt(1-p)*rho/2)[:, None], eye)])
        blank = np.zeros_like(Z)
        left = np.vstack([np.kron(active[:, None], eye), Z, blank])
        right = np.vstack([np.vstack(active[:, None, None]*tags), blank, Z])
        close(left.T @ left, eye)
        close(right.T @ right, eye)
        wanted = np.einsum("i,ijk->jk", p*rho**2/4, tags)
        close(left.T @ right, wanted)
        # Share attenuation rejects only, leaving the residual roots disjoint.
        q = 4*(m+1)
        right[q:q+4*m], right[q*2:] = Z[4:], 0
        close(right.T @ right, eye)
        excess = left.T @ right - wanted
        close(excess, ((1-p) @ rho**2/4)*eye)
        assert np.linalg.norm(excess) > 1e-3
    print("Weighted internal sums and overlapping reject controls passed.")


def norm(A):
    return np.linalg.norm(A, 2)


def op_close(A, B, tol=3e-12):
    assert norm(A-B) <= tol, norm(A-B)


def dilation(A):
    # The first coordinate of the flag is success.
    U, s, Vh = np.linalg.svd(A)
    complement = np.sqrt(1-s*s)
    return np.block([[A, (U*complement) @ U.T],
                     [(Vh.T*complement) @ Vh, -A.T]])


def sequential_blocks(rng):
    """Reuse one nontrivial label sector, with a failure bit."""
    for n in (1, 4, 13):
        X, Y = rng.normal(size=(2, n, n))
        X /= 1.25*norm(X)
        Y /= 1.25*norm(Y)
        # One reusable label and one fresh flag. Index order flag, label, data.
        U1 = np.kron(np.eye(2), dilation(X))
        U2 = np.eye(4*n)
        U2[:2*n, :2*n] = dilation(Y)
        S = np.eye(4*n).reshape(2, 2, n, 4*n)
        S[:, 1] = S[::-1, 1].copy()
        product = U2 @ S.reshape(4*n, 4*n) @ U1
        op_close(product.T @ product, np.eye(4*n))
        op_close(product[:n, :n], Y @ X)
    print("Flagged label reuse on noncommuting contractions passed.")


def amplify(X, order, b, rng):
    n = len(X)
    I = np.eye(n)
    N = I + X
    if order == 2:
        N += .5*(X @ X)
    alpha = 1/np.sin(np.pi/(2*b))
    # Randomize the inactive rows and columns while preserving the clean block.
    U = dilation(N/alpha).astype(complex)
    for side in (0, 1):
        Q = np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))[0]
        if side:
            U[n:] = Q @ U[n:]
        else:
            U[:, n:] = U[:, n:] @ Q
    J = np.eye(2*n)[:, :n]
    R = np.eye(2*n)-2*J @ J.T
    # The leading minus sign matters at the level of literal joint error.
    V = np.linalg.matrix_power(-U @ R @ U.conj().T @ R, (b-1)//2) @ U @ J
    op_close(V.conj().T @ V, I)
    L, s, H = np.linalg.svd(N)
    angles = b*np.arcsin(s/alpha)
    op_close(J.T @ V, (L*np.sin(angles)) @ H)
    leakage = norm(V[n:])
    assert abs(leakage - max(abs(np.cos(angles)))) < 3e-12
    joint_polar = norm(V - J @ L @ H)
    assert joint_polar <= 2*max(abs(s-1)) + 3e-12
    # Independent reference via Hermitian spectral theorem on -iX.
    w, A = np.linalg.eigh(-1j*X)
    target = (A*np.exp(1j*w)) @ A.conj().T
    joint = norm(V - J @ target)
    assert leakage <= joint + 3e-12
    assert joint <= 2*norm(X)**(order+1) + 3e-12
    return joint, leakage


if __name__ == "__main__":
    check_grouping()
    for B in [1, 2, 3, 5, 9, 12]:
        check_bins(B, 583 + B)
    print('All grouped feature checks passed.')
    weighted_columns()
    rng = np.random.default_rng(725)
    sequential_blocks(rng)
    vals = {1: [], 2: []}
    for n in (2, 3, 8, 17):
        A = rng.normal(size=(n, n))
        A -= A.T.copy()
        for r in (0., 1e-3, .03, .2):
            X = r*A/norm(A)
            for order in (1, 2):
                for b in (3, 17, 101, 501):
                    joint, leakage = amplify(X, order, b, rng)
                    if r:
                        vals[order].append((joint/r**(order+1), leakage/r**(2*order)))
    for order in (1, 2):
        j, l = np.max(vals[order], axis=0)
        print(f"Taylor order {order}: max joint/r^{order+1} = {j:.6f}, "
              f"max leakage/r^{2*order} = {l:.6f}")
    print("All 128 matrix amplification tests passed.")
