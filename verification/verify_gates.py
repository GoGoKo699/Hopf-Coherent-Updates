"""One-use native resource bounds. Finite identities, not a full circuit compiler."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, isqrt, pi, sqrt
import random

import numpy as np
from scipy.linalg import block_diag, expm, norm
from verify_hopf_update import tree

RNG = np.random.default_rng(72312)


def frame(n, theta):
    W, markers, subtrees, _, _ = tree(n, theta)
    depth = np.floor(np.log2(np.arange(1, 2**n)))
    return W, subtrees.T @ W, markers.argmax(axis=1), depth


def address(a, C):
    """The selected binary prefixes at each depth are given by a."""
    n = len(a)
    r = (C*(C*n+1)).bit_length()
    if n <= r:
        return 0
    tags = {0: 0}
    cols = []
    for i, P in enumerate(a):
        u = [tags[p << (n-i)] for p in P]
        if i < r:
            h = 1 << i
        else:
            bad = {v ^ w for v in u for w in tags.values()}
            h = next(x for x in range(1 << r) if x not in bad)
        cols.append(h)
        for p, v in zip(P, u):
            tags[(2*p+1) << (n-i-1)] = v ^ h
    assert len(set(tags.values())) == len(tags) == 1+sum(len(p) for p in a)
    mask = (1 << (n-r))-1
    t = {v: (m & mask) for m, v in tags.items()}

    def addr(m):
        y, h = m, 0
        while y:
            b = y & (-y)
            h ^= cols[n-b.bit_length()]
            y -= b
        return h+(((m & mask) ^ t.get(h, 0)) << r)

    assert all(addr(k) == w for k, w in tags.items())
    if n <= 9:
        assert len(set(addr(x) for x in range(1 << n))) == 1 << n
    return 1


def grow(a, c, n):
    if len(a) == n:
        yield a
        return
    branch = [j for k in a[-1] for j in (k*2, k*2+1)]
    for k in range(min(c, len(branch))+1):
        for next_ in combinations(branch, k):
            yield from grow(a+[next_], c, n)


def routing():
    random.seed(41)
    trees = sum(address(a, c) for c, n in ((1, 9), (2, 6)) for a in grow([(0,)], c, n))
    assert trees == 6139
    print(trees, "small rooted trees passed.")
    count = 0
    for c in [1, 2, 5, 10, 20]:
        for n in (16, 33, 64, 128):
            for _ in range(4):
                front = [0]
                levels = []
                for _ in range(n):
                    levels.append(front)
                    children = [2*p+z for p in front for z in (0, 1)]
                    front = random.sample(children, min(c, len(children)))
                count += address(levels, c)
    assert count == 80
    print('Deep cases:', count)

    # Compare both maps before their common inverse.
    M = 64
    W = np.array([[1.]])
    while len(W) < M:
        W = np.kron(W, np.array([[1., 1.], [1., -1.]]))
    W /= M**.5
    hs = random.choices(range(128), k=M)
    p = np.zeros((M, M))
    p[0, 0] = 1
    I = np.eye(M)
    bmax = count = 0
    for x in range(128):
        d = np.array([(-1)**((h & x).bit_count()) for h in hs])
        V = (W*d) @ W
        for good in (False, True):
            t = p if good else np.zeros_like(p)
            before = np.vstack((I-t, t))
            for phase in [1j, -1]:
                mid = I+(phase-1)*(V.T @ p @ V)
                after = np.vstack([I-t, mid @ t])
                ideal = np.vstack([I-t, phase*t]) if x == 0 else before
                err = np.linalg.norm(after-ideal, 2)
                assert abs(err-(abs(phase-1)*abs(np.mean(d)) if good and x else 0)) < 1.e-12
                count += 1
        if x:
            bmax = max(bmax, abs(np.mean(d)))
    print('Phase checks in operator norm:', count, 'max bias', bmax)


def up(x):
    s = 10**14
    return F(isqrt(x.numerator*s*s//x.denominator)+1, s)


def budgets():
    """Check the call budgets using rational upper bounds for all radicals."""
    b = F(1, 8)
    h = 2*b/(1-b)
    assert 1/(1-h) == F(7, 5) < 2
    assert b**3 < F('.002')
    amp = F('2.01')
    assert (2/F('1.998'))**2+F('3.002') < amp**2
    assert amp*b**3+b/16+F(1, 512) < F(1, 64)
    assert amp*10000*b**5+F(1, 3) < 1
    a = F(1, 4)
    inside = sum(a*a*(k*a)/6+a*(k*a)**2/3 for k in (3, 2, 1))
    assert inside == F(17, 192)
    m = 511
    assert F(1, 6)+up(F(m))/3+m*inside/4 < 20
    assert up(F(1, 2))/128+F(1, 128)+F(20, 512*25)+F(1, 2048) < F('0.015388') < F(1, 64)
    print('Live error at 6 calls bounded by', float(amp*b**3+b/16+F(1, 512)))
    print('Error/target at 18 calls bounded by', float(amp*10000*b**5+F(1, 3)))
    assert 5*m*2*7*2 == 71540
    print('Zero-initialization query cap:', 5*m*2*7*2)


def borrowed_signal():
    """Full-space checks, ordered signal, data and a borrowed spectator."""
    X, Z = np.eye(2)[::-1], np.diag([1., -1.])
    W = np.kron(frame(2, np.array([.1, -.4, .7]))[0], np.eye(2))
    v = np.array([1., -2., 0., 1.])/sqrt(6)
    O = np.kron(np.eye(4)-2*np.outer(v, v), np.eye(2))
    H = W.T @ O @ W
    I = np.eye(len(W))
    # The traversal is specified only at signal one. Mix the sectors slightly.
    U = block_diag(1j*np.roll(I, 1, axis=0), W)
    C = U.conj().T @ block_diag(I, O) @ U
    np.testing.assert_allclose(C, block_diag(I, H), rtol=0, atol=1e-13)
    noisy = expm(.003j*np.kron(X, I)) @ U
    nu = norm((noisy-U)[:, len(W):], 2)
    assert 0 < norm(noisy.conj().T @ block_diag(I, O) @ noisy-C, 2) <= 4*nu
    # Writing the eigenvalue bit XORs it into an arbitrary signal input.
    had = np.kron((X+Z)/sqrt(2), I)
    T = had @ C @ had
    xor = np.kron(np.eye(2), (I+H)/2)+np.kron(X, (I-H)/2)
    np.testing.assert_allclose(T, xor, rtol=0, atol=1e-13)
    pulse = T @ np.kron(expm(.37j*Z), I) @ T
    np.testing.assert_allclose(pulse, expm(.37j*np.kron(Z, H)), rtol=0, atol=1e-13)

    # Seed, borrowed bit, target. Equal predicates select exactly. Otherwise
    # the overlap mu bounds the commutator on all three registers jointly.
    P = np.diag([1., 0.])
    A = np.eye(8)+np.kron(P, np.kron(X, np.eye(2))-np.eye(4))
    for mu in (0., .0001, .05, 1.):
        v = np.array([mu, sqrt(1-mu**2)])
        Q = np.outer(v, v)
        for gate, action in ((block_diag(np.eye(2), X), np.kron(np.eye(2), X)),
                             (np.kron(Z, np.eye(2)), -np.eye(4))):
            B = np.eye(8)+np.kron(Q, gate-np.eye(4))
            exact = block_diag(action, np.eye(4)) if mu == 1 else np.eye(8)
            assert norm(A @ B @ A @ B-exact, 2) <= (0 if mu == 1 else 8*mu)+1e-13
    print('Live-flag traversal, borrowed eigenvalue bit and zero tests passed.')


def compact_copy(y):
    """Simulate bad-branch erasure, including the phase on the junk label."""
    good = np.r_[1/sqrt(2), -y/2]
    b = (2-y @ y)/4
    bad = np.r_[np.zeros(len(good)), .5, sqrt(b-.25)]/sqrt(b)
    initial = np.r_[good, 0., 0.] + sqrt(b)*bad
    zero = np.eye(len(initial))[0]
    u = zero-initial
    A = np.eye(len(u))-2*np.outer(u, u)/(u @ u)
    omega = np.exp(1j*pi/3)
    source = np.diag([omega]+[1.]*(len(u)-1))
    reject = np.diag([1.]*len(good)+[omega, omega])
    for i in range(4):
        # Flag the rejected branch, leaving the good component unchanged.
        amplitude = bad @ A[:, 0]
        phase = amplitude.conj()/abs(amplitude)
        blank = A.conj().T @ bad
        assert norm(blank-phase*zero) <= sqrt(2)*(1-b)**(3**i/2)+1e-12
        chi = np.r_[good, sqrt(b)*phase]
        reflection = np.eye(len(chi))-2*np.outer(chi, chi.conj())
        np.testing.assert_allclose(reflection[1:-1, 0], y/sqrt(2), atol=1e-13)
        A = A @ source @ A.conj().T @ reject @ A
    return chi


def bank(chi, m):
    """Test the uniform controlled-swap implementation on the full query space."""
    d = len(chi)
    copies = np.ones(1)
    for _ in range(m):
        copies = np.kron(copies, chi)
    J = np.kron(np.eye(d), copies[:, None])
    state = J.reshape((d,)*(m+2))
    average = sum(state.swapaxes(0, i) for i in range(m+1))/(m+1)
    # Each inverse controlled swap fixes this symmetric vector.
    for i in range(m+1):
        np.testing.assert_allclose(average.swapaxes(i, 0), average, atol=1e-13)
    out = J - 2*average.reshape(J.shape)
    P = np.outer(chi, chi.conj())
    error = out - J @ (np.eye(d)-2*P)
    np.testing.assert_allclose(error.conj().T @ error, 4*(np.eye(d)-P)/(m+1), atol=1e-12)


def grouped(n, theta, beta=1/8):
    """Construct every exponential in both sectors of the borrowed signal."""
    W, C, J, _ = frame(n, theta)
    dim = len(W)
    a = C[:, 0]
    v = a[:, None]*C
    x = np.eye(dim)[0]
    X = np.outer(x, x)
    A = RNG.normal(size=(dim, 1+dim//4))
    U = np.linalg.qr(A)[0]
    O = np.eye(dim)-2*U @ U.T
    H = W.T @ O @ W
    r = H[J, 0]
    y = a*r
    A = np.zeros_like(W)
    A[J] = r[:, None]*v
    K = A-A.T
    new = frame(n, theta-beta*y)[0]
    frozen = norm(new-W @ expm(-beta*K), 2)
    assert frozen <= beta**2*np.linalg.norm(y)**2/np.sqrt(8)+1e-12
    h = 1/256.35
    level = np.floor(a*a/h).astype(int)
    tops = {}
    for j, q in enumerate(level):
        if not q:
            continue
        top = j
        while top and level[(top-1)//2] == q:
            top = (top-1)//2
        tops.setdefault(top, []).append(j)
    assert len(tops) <= 511
    approx = np.zeros_like(W)
    signal = np.array([1., -1.])[:, None, None]
    twirl = np.zeros((2, dim, dim), dtype=complex)
    Z = np.eye(dim)-2*X
    half_steps = []
    dt = beta/5
    for root, inds in tops.items():
        selected = J[inds]
        approx[selected] = r[inds, None]*v[root]
        np.testing.assert_allclose(np.sum((v[inds]-v[root])**2, axis=1),
                                   a[root]**2-a[inds]**2, atol = 1e-12)
        u = v[root]/abs(a[root])
        P = np.zeros_like(W)
        P[selected, selected] = 1
        np.testing.assert_allclose(P @ u, 0, atol=1e-12)
        D = np.eye(dim)-2*P
        twirled = H*(1-np.outer(D.diagonal(), D.diagonal()))*(1-np.outer(Z.diagonal(), Z.diagonal()))/4
        p = (u+x)/norm(u+x)
        R = np.eye(dim)-2*np.outer(p, p)
        # F_z and zH must use the same signal. The twirled generator
        # is signal-independent even though the split products need not be.
        conjugator = R @ (np.eye(dim)+(1j*signal-1)*P)
        adjoint = conjugator.conj().swapaxes(-1, -2)
        twirl -= abs(a[root])*conjugator @ (signal*twirled) @ adjoint
        # One half step for the four signed reflection conjugates.
        # Each conjugate squares to identity, so its exponential is exact here.
        reflected = (H, D @ H @ D, Z @ H @ Z, D @ Z @ H @ Z @ D)
        step = np.eye(dim, dtype=complex)
        for idx in (0, 1, 2, 3, 2, 1, 0):
            weight = -abs(a[root])*(1, -1, -1, 1)[idx]/4
            t = dt*weight/(2 if idx == 3 else 4)
            involution = conjugator @ (signal*reflected[idx]) @ adjoint
            gate = np.cos(t)*np.eye(dim)+1j*np.sin(t)*involution
            step = gate @ step
        half_steps.append(step)
    approx = approx-approx.T
    outer = np.eye(dim)
    for step in half_steps+half_steps[::-1]:
        outer = step @ outer
    split = np.linalg.matrix_power(outer, 5)
    ideal = expm(-beta*approx)
    # Operator norm of the direct sum covers entangled signal inputs.
    split_error = max(norm(s-ideal, 2) for s in split)
    m = len(tops)
    assert split_error <= beta**3/25*(1/6+np.sqrt(m)/3+17*m/768)+1e-11
    assert max(norm(new-W @ s, 2) for s in split) <= beta**2/np.sqrt(8)+beta/16+20*beta**3/25+1e-11
    for generator in twirl:
        np.testing.assert_allclose(generator, 1j*approx, rtol=0, atol=2e-12)
    assert norm(K-approx, 2) <= 1/16+1e-12
    coarsened = norm(W @ ideal-new, 2)
    assert coarsened <= beta**2/np.sqrt(8)+beta/16+1e-12
    return frozen, coarsened, split_error


def trial(n, theta, cutoff, beta=1/8, degree=8):
    """Compare ordered rotations with the transfer recurrence through degree eight."""
    dim = 2**n
    W, C, J, D = frame(n, theta)
    a = C[:, 0]
    mask = np.abs(a) >= cutoff
    active = np.r_[0, J[mask]]
    m = int(mask.sum())
    p = np.eye(m+1)[1:]
    c = C[mask][:, active]
    v = np.r_[0., RNG.normal(size=dim-1)]
    v /= norm(v)
    full = a*v[J]
    y = full[mask]
    # Complete the column by a real Householder. v has no root amplitude.
    axis = np.eye(dim)[0]-v
    O = W @ (np.eye(dim)-np.outer(axis, axis)) @ W.T
    np.testing.assert_allclose((W.T @ O @ W)[:, 0], v, atol=2e-13)
    B = y[:, None]*c
    G = np.vstack((B, p))
    R = (B @ B.T)*(D[mask, None] > D[mask])
    T = np.zeros((2*m, 2*m))
    T[:m] = np.hstack((R, B @ p.T))
    h = [np.zeros_like(T)]
    z = np.zeros((m, m))
    for k in range(1, degree+1):
        coef = (-1)**(k//2)*(-beta)**k/factorial(k)
        if k%2:
            f = np.diag(coef*y**(k-1))
            h.append(np.block([[z, -f], [f, z]]))
        else:
            h.append(np.block([[np.diag(coef*y**(k-2)), z], [z, np.diag(coef*y**k)]]))
    coeff = [np.eye(m+1)]
    mids = [np.zeros_like(G)]
    for k in range(1, degree+1):
        mids.append(h[k] @ G+sum(h[j] @ T @ mids[k-j] for j in range(1, k)))
        coeff.append(G.T @ mids[k])
    # Compute the same series directly on physical rows in tree order.
    poly = np.zeros((degree+1, dim, dim))
    poly[0] = np.eye(dim)
    angles = np.zeros(dim-1)
    angles[mask] = -beta*y
    for j, marker in enumerate(J):
        b = marker-(marker & -marker)
        rows = poly[:, [b, marker]].copy()
        poly[:, [b, marker]] = 0.
        for order in range(degree+1):
            angle = theta[j]+pi*order/2
            cs, sn = np.cos(angle), np.sin(angle)
            rot = np.array([[cs, -sn], [sn, cs]])*(angles[j]**order/factorial(order))
            poly[order:, [b, marker]] += rot @ rows[:degree+1-order]
    sub = (W.T @ poly)[:, active, :][:, :, active]
    np.testing.assert_allclose(coeff, sub, atol=1e-12, rtol=0)
    truncated = frame(n, theta+angles)[0]
    ideal = (W.T @ truncated)[np.ix_(active, active)]
    # Compare the entire frame, including columns outside the short address set.
    lifted = np.eye(dim)
    lifted[np.ix_(active, active)] = ideal
    np.testing.assert_allclose(W @ lifted, truncated, rtol=0, atol=1e-12)
    exact = frame(n, theta-beta*full)[0]
    assert norm(exact-truncated, 2) <= beta*cutoff+1e-12
    alpha = 2
    errors = []
    for d in (2, 6):
        tol = beta**(d+1)
        M = sum(coeff[:d+1])
        left, s, right = np.linalg.svd(M)
        g = 3*np.arcsin(s/alpha)
        top = (left*np.sin(g)) @ right
        # Full clean vector error includes all the leaked singular-vector components.
        err = norm(np.vstack((top-ideal, np.cos(g)[:, None]*right)), 2)
        delta = norm(M-ideal, 2)
        np.testing.assert_allclose(top, (3*M-M @ M.T @ M)/2, atol=2e-13)
        assert delta <= tol+1e-13 and err <= 2.01*delta+1e-12
        errors.append(err)
    return errors


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    budgets()
    routing()
    borrowed_signal()
    for y in (np.zeros(2), np.array([1., 0.]), np.array([.3, -.5])):
        chi = compact_copy(y)
        for m in (1, 3):
            bank(chi, m)
    print('3 compact preparations, 4 recursion levels and 6 swap banks passed.')
    results = []
    for n in range(1, 7):
        m = 2**n-1
        tests = [np.zeros(m), np.full(m, np.pi/4), RNG.choice([0., np.pi/2, -np.pi], m)]
        tests += [RNG.normal(0, scale, m) for scale in (.01, .05, .25, 1., 3.) for _ in range(3)]
        for theta in tests:
            results.append(grouped(n, theta))
    print(len(results), 'full-frame cases in both signal sectors. Maximum frozen, clustered and splitting errors:',
          np.max(results, axis=0))
    RNG = np.random.default_rng(157)
    cases = []
    for n in range(1, 6):
        for scale in (0., .02, .5, 2.):
            for threshold in (0., .18, .6):
                cases.append(trial(n, RNG.normal(0, scale, 2**n-1), threshold))
    print(len(cases), 'transfer series verified to degree eight.')
    print('Max observed clean errors for orders 2,6:', np.max(cases, axis=0))
