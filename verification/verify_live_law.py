"""Finite checks for the live call law and the stronger endpoint bound.

Dense toy examples include a complex enabled
circuit with nontrivial borrowed input. The checks do not certify asymptotic
rates or the existence argument for simultaneous comparison tags.
"""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import product
from math import atan, cos, log, pi, sin, sqrt, tan
import numpy as np
from scipy.linalg import block_diag, expm, norm
from scipy.optimize import brentq

rng = np.random.default_rng(20261225)


def check(a, b, tol=2e-11):
    err = norm(np.asarray(a) - np.asarray(b))
    assert err <= tol, err


def random_unitary(d):
    return np.linalg.qr(rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)))[0]


def frame(theta):
    U = np.eye(1 + len(theta))
    for i, v in enumerate(theta, 1):
        U[[0, i]] = np.array([[cos(v), sin(v)], [-sin(v), cos(v)]]) @ U[[0, i]]
    return U


def phase(z):
    return pi/2 + atan(z)


def critical(beta):
    h = beta**2/4

    def best(z):
        def slope(b):
            t = tan(b)
            return t*(1+t*t)/(1+(t*t/z)**2) - b
        return brentq(slope, 0.2*z, 2*z, xtol=1e-17)

    def residual(z):
        b = best(z)
        return (h-b*b)/z + atan(tan(b)**2/z) - phase(z)

    z = brentq(residual, 0.6*h, 0.65*h, xtol=1e-18)
    return z, best(z)


def taper(M, d):
    return np.maximum(1 - np.asarray(d)/M, 0.)


def weights(s):
    r = np.arange(s, 0, -1)
    return 2*r/(s*(s+1)), (r/s)**2


def profile_and_slope():
    for beta in [1/8, 1/16, 1/32]:
        z0, b = critical(beta)
        h = beta**2/4
        tb = tan(b)**2
        e2 = 4*z0*z0/(1+z0*z0)
        D2 = ((h-b*b)/z0 + tb*z0/(z0*z0+tb*tb) + z0/(1+z0*z0))/2
        mu = 2*z0**1.5/sqrt(D2)/(1+z0*z0)**1.5
        lam = 4*h*z0/(D2*(1+z0*z0)**2)
        check(e2*lam/(4*mu*mu), h)

        def shifted(d2):
            z = brentq(lambda z: (h*(1-d2)-b*b)/z + atan(tb/z) - phase(z),
                       0.55*h, 0.7*h, xtol=1e-18)
            return 4*z*z/(1+z*z)
        dh = 1e-4
        check((shifted(-dh)-shifted(dh))/(2*dh*lam), 1., 1e-8)

        M = np.array([8, 16, 32, 64])
        dist = np.arange(3, M[-1])
        w = weights(len(M))[0] @ taper(M[:, None], dist)
        side = np.sqrt((w/dist) * (beta**2-4*b*b)/(2*sum(w/dist)))
        theta = np.r_[side[::-1], 0., 2*b, 0., 0., side]
        theta *= rng.choice([-1, 1], len(theta))
        check(norm(theta), beta)
        U = frame(theta)
        t = np.tan(theta/2)
        z = brentq(lambda z: sum(np.arctan(t*t/z))-phase(z), z0/2, 2*z0, xtol=1e-18)
        a = np.arctan(t*t/z)
        y = (t/sqrt(z))*np.cos(a)*np.exp(1j*(2*np.cumsum(a)-a-phase(z)))
        D = norm(y.imag)
        P, f = np.r_[0., y.imag/D], np.r_[0., y.real/D]
        root = np.eye(len(P))[0]
        rho = sqrt(z)*sin(phase(z))/D
        c, sz = (1-z*z)/(1+z*z), 2*z/(1+z*z)
        check(2*D**2, norm(y)**2+z*sin(phase(z))**2)
        check(P[2+len(side)], 0.)
        check(U@P, c*P+sz*(f+rho*root))
        check(U.T@P, c*P-sz*(f-rho*root))
        check((U@P-P)@(U@root-root), -2*sz*rho)
        check(norm(U@P-P)**2, 4*z*z/(1+z*z))
        d = len(P)
        X = random_unitary(d+6)[:d, :d]
        cs = 1-e2/2
        F = (U.T@X+X.conj().T@U)/2-cs*np.eye(d)
        check(X.conj().T@U@P-U@P+2*sz*rho*root,
              2*F@P-U.T@(X@P-P)-2*(c-cs)*P)
    print("PASS  Critical planes, mixed signs, saturation and endpoint slope for 3 steps")
    k = log(2)/(pi*tan(pi/512))
    print(f"      Equality coefficient {k:.9f}, uniform-slack coefficient {k/2:.9f}")


def compare_windows():
    N, P0 = 181, 4
    idx = np.arange(N)[:, None]
    centers = np.arange(60, 121)
    C = len(centers)
    d = abs(idx-centers)
    band = (d >= P0) & (d < 48)
    f = np.sin(1.7*np.log1p(d)/np.log(49))
    K = f*band/np.where(band, idx-centers, 1)
    R = rng.normal(size=(N, 7)) @ rng.normal(size=(7, C))
    bound = norm(K, 2)
    for M in [6, 12, 24, 48]:
        tap = taper(M, d)
        pair = np.sum(tap*K*R)/C
        E = np.sum(tap*R**2)/(C*M)
        total, energy = 0., 0.
        for start in range(1-M, N):
            inside = (idx >= start) & (idx < start+M)
            inside = inside & ((centers >= start) & (centers < start+M))
            a, b = np.sum((K*R)[inside]), np.sum(R[inside]**2)
            assert abs(a) <= bound*sqrt(7*b)+1e-12
            total += a
            energy += b
        check(total/(C*M), pair)
        check(energy/(C*M*M), E)
        assert abs(pair) <= bound*sqrt(2*N/C*7*E)
    for s in range(1, 19):
        a, b = weights(s)
        M = 8*2**np.arange(s)[:, None]
        d = np.unique(np.r_[np.arange(1, 100), M.ravel()-1, M.ravel(),
                             np.geomspace(1, M[-1, 0]-1, 2000).astype(int)])
        taps = taper(M, d)
        assert np.all((b/M.ravel())@taps <= 16*(a@taps)/d+1e-15)
        assert sum(a*a/b) <= 4/s+1e-15
    print("PASS  Exact window multiplicities, trace estimate and 18 taper scales")


def extraction(*, displacement=False):
    # Two controlled queries interleaved with random complex gates.
    n, A, B, q = 16, 2, 2, 2
    d = A*B
    I = np.eye(n*d)
    J = np.kron(np.eye(n), np.eye(d)[:, :B])
    X, Y, Z = [random_unitary(n*d) for _ in range(q+1)]
    baseline = Z@Y@X
    pre = [X, Y@X]
    projections = []
    for ranks in [3, 2]:
        F = random_unitary(d)[:, :ranks]
        projections.append(F@F.conj().T)
    E = I.reshape(n*d, n, d).transpose(1, 0, 2)
    D = np.stack([(V@J).conj().T.reshape(n, B, n, d) for V in pre])
    diag = np.stack([D[:, i, :, i, :] for i in range(n)], axis=1)
    kernel = np.concatenate([E[0].T@V@J[:, B:] for V in pre])
    W = np.linalg.svd(kernel, full_matrices=True)[2][q*d:].conj().T
    check(kernel@W, 0.)
    assert W.shape[1] == (n-1)*B-q*d
    tau = sqrt(1-0.2**2)
    mu = np.sqrt([0.1, 0.4, 0.4, 0.1])
    matrices = []
    for k in range(4, 13):
        weak = k + np.array([-3, -2, 2, 3])
        mean_G = np.zeros((q, d, B), complex)
        Ysign = np.zeros((4, B, B), complex)
        mismatch = np.zeros_like(Ysign)
        for m, signs in product([k-1, k, k+1], product([-1, 1], repeat=5)):
            sig = np.array(signs[:4])
            v = np.zeros(n)
            v[m] = signs[4]*0.2
            v[weak] = tau*mu*sig
            P = np.zeros(n)
            P[weak] = [-1, -1, 1, 1]*mu*sig
            U = frame(v[1:]/8)
            goal = J@np.kron((U@P)[:, None], np.eye(B))
            T = np.kron(v[:, None], np.eye(d))-E[0]
            calls = [I-T@F@T.T for F in projections]
            actual = Z@calls[1]@Y@calls[0]@X
            if displacement:
                # Use the circuit's own displacement, correlated with every sign.
                pin = np.kron(P[:, None], np.eye(B))
                goal = (actual-baseline)@J@pin
                assert norm(goal, 2) <= 2+1.e-12
            suffix = [Z@calls[1]@Y, Z]
            G = np.stack([-F@T.T@S.conj().T@goal for F, S in zip(projections, suffix)])
            assert max(norm(g, 2) for g in G) <= sqrt(2)*(2 if displacement else 1)+1e-12
            transfer = J.T@(actual-baseline).conj().T@goal
            check(transfer, sum((V@J).conj().T@T@g for V, g in zip(pre, G)))
            if displacement:
                check(pin.conj().T@transfer, goal.conj().T@goal)
                assert norm(transfer) <= 2*norm(goal)+1.e-12
            mean_G += G/96
            Ysign += sig[:, None, None]*transfer.reshape(n, B, B)[weak]/96
            for i, row in enumerate(weak):
                rem = v.copy()
                rem[0], rem[row] = -1, 0
                mismatch[i] += sig[i]*np.einsum('tbjd,j,tdh->bh', D[:, row], rem, G)/96
        R = tau*np.einsum('tibd,tdh->ibh', diag, mean_G)
        check(Ysign-mismatch, mu[:, None, None]*R[weak])
        matrices.append(R[1:].reshape(-1, B))
    RR = np.hstack(matrices)
    rank = np.linalg.matrix_rank(RR, tol=1e-11)
    assert rank <= q*A*B < min(RR.shape)
    test = "displacement" if displacement else "target"
    print(f"PASS  Adjoint transfer, common kernel and sign extraction on {9*96} objectives ({test})")
    print(f"      Extracted matrix {RR.shape[0]} by {RR.shape[1]}, rank {rank}, cap {q*A*B}")


def compact_block():
    # Simulate the signed swap on a stored address and a prepared port.
    n = 8
    r = rng.normal(size=n)
    r /= norm(r)
    e = np.eye(n)[:, 0]
    H = np.eye(n)-np.outer(r-e, r-e)/(1-r[0])
    check(H@e, r)
    # Marker order need not agree with the numerical order of port labels.
    # Give the anchor and unused addresses zero success amplitude.
    A = np.array([4, 7, 1, 5, 2])
    pos = {x: i+1 for i, x in enumerate(A)}
    sign = np.sign(np.subtract.outer(np.arange(len(A)), np.arange(len(A))))
    prep = np.kron(np.eye(n), np.kron(H, np.eye(2)))
    blank = np.kron(np.eye(n), np.eye(2*n)[:, :1])
    swap = np.zeros_like(prep)
    for j, x, f in product(range(n), range(n), range(2)):
        i = pos.get(x, 0)
        col = (j*n+x)*2+f
        if i and j in pos.values() and i != j:
            swap[(i*n+A[j-1])*2+f, col] = np.sign(i-j)
        else:
            swap[col ^ 1, col] = 1
    check(swap.T@swap, np.eye(len(swap)))
    joint = prep.T@swap@prep
    check(joint.T@joint, np.eye(len(joint)))
    success = blank.T@joint@blank
    target = np.zeros((n, n))
    target[1:6, 1:6] = np.outer(r[A], r[A])*sign
    check(success, target)
    clean = success[1:6, 1:6]
    for scale in [1, 1/4, 1/16, 1/64]:
        theta = scale*r[A]/8
        t = np.tan(theta/2)
        D = np.diag(t/r[A])
        G = np.zeros((len(t)+1,)*2)
        G[0, 1:] = t
        G[1:, 0] = -t
        G[1:, 1:] = -D@clean@D
        I = np.eye(len(G))
        U = frame(theta)
        check(U, np.linalg.solve(I-G, I+G))
        other = G.copy()
        other[0, 1:] = theta/2
        other[1:, 0] = -theta/2
        other[1:, 1:] = -np.outer(theta/2, theta/2)*sign
        M = I+2*other+2*other@other
        check_amplification(M, U, scale**2*0.02)
    print("PASS  Flagged signed swap, exact Cayley orientation and amplified compact subblocks")


def check_amplification(M, U, budget):
    n = len(M)
    I = np.eye(n)
    L, s, Rh = np.linalg.svd(M/2)
    a, b = np.diag(s), np.diag(np.sqrt(1-s*s))
    V = block_diag(L, I)@np.block([[a, -b], [b, a]])@block_diag(Rh, I)
    J = np.eye(2*n)[:, :n]
    R = block_diag(-I, I)
    W = -V@R@V.conj().T@R@V
    check(W.conj().T@W, np.eye(2*n))
    check(J.T@W@J, M@(3*I-M.conj().T@M)/2)
    leakage = norm(W[n:, :n], 2)
    check(leakage**2, max((1-4*s*s)**2*(1-s*s)))
    joint = norm(W@J-J@U, 2)
    assert joint <= budget
    return joint


def batches():
    m, p, e = 6, 2, 2
    q = p*e
    rho = rng.normal(size=m)
    rho /= norm(rho)
    ds = [random_unitary(e) for i in range(m)]
    D = block_diag(*[np.kron(np.eye(p), d) for d in ds])
    rows, tagged = [], []
    for shift in [2, 1, 0, 2, 1, 0]:
        bits = (np.arange(m) >> shift) % 2
        prefixes = np.arange(m) >> (shift+1)
        tags = [np.linalg.qr(rng.normal(size=(p, p)))[0] for _ in range(m)]
        U = [np.kron(tags[k], np.eye(e)) for k in prefixes]
        R = np.block([[rho[i]*rho[j]*(bits[i]-bits[j])*U[i]@U[j].T
                       for j in range(m)] for i in range(m)])
        C = [D@np.vstack([(bits[i] == b)*rho[i]*U[i] for i in range(m)])
             for b in [0, 1]]
        T = C[1]@C[0].conj().T-C[0]@C[1].conj().T
        check(T, D@R@D.conj().T)
        rows.append(R)
        tagged.append(T)
    check(sum(tagged), D@sum(rows)@D.conj().T)
    check(sum(T@S for i, T in enumerate(tagged) for S in tagged[i+1:]),
          D@sum(T@S for i, T in enumerate(rows) for S in rows[i+1:])@D.conj().T)
    errors = []
    for t in [1/16, 1/32, 1/64, 1/128]:
        target = np.eye(m*q)
        for T in tagged:
            target = target@expm(t*T)
        M = np.eye(m*q)+t*sum(tagged)
        errors.append(check_amplification(M, target, 20*t*t))
    ratios = np.array(errors[:-1])/errors[1:]
    assert np.all((ratios > 3.8) & (ratios < 4.2))
    print("PASS  Shared nonlinear weights, ordered products and joint batch leakage")
    print("      Joint error ratios on halving time", *(f"{v:.5f}" for v in ratios))


def tagged_tuples():
    """Check endpoint and class order on one noncommutative register."""
    n, D = 5, 4
    rho = rng.normal(size=n)
    rho /= norm(rho)
    x = rho*rho
    coeff = (0.04, 0.01, 0.006)
    I = np.eye(D)

    def orth():
        a, r = np.linalg.qr(rng.normal(size=(D, D)))
        return a@np.diag(np.sign(np.diag(r)))

    for shift in [2, 1, 0]:
        prefix = np.arange(n) >> (shift+1)
        bits = (np.arange(n) >> shift) % 2
        U = [orth() for p in range(n)]
        T = np.array([[[orth() for i in range(n)] for h in range(2)] for b in range(2)])
        blocks = []
        for i in range(n):
            L = T[bits[i]]
            weighted = np.zeros((D, D))
            direct = np.zeros_like(weighted)
            for l, c in enumerate(coeff):
                front = I.copy()
                for h in range(l):
                    front = front@L[h, i]
                ans = front.copy()
                for h in reversed(range(l)):
                    ans = ans@sum(x[j]*L[h, j].T for j in range(n))
                weighted += c*ans
                for indices in product(range(n), repeat=l):
                    Q = front.copy()
                    for h in reversed(range(l)):
                        Q = Q@L[h, indices[h]].T
                    if all(j == i for j in indices):
                        check(Q, I)
                    direct += c*np.prod([x[j] for j in indices])*Q
            check(direct, weighted)
            blocks.append(rho[i]*U[prefix[i]]@weighted)
        C = [np.vstack([blocks[i]*(bits[i] == b) for i in range(n)]) for b in [0, 1]]
        R = C[1]@C[0].T-C[0]@C[1].T
        for i, j in product(range(n), repeat=2):
            check(R[i*D:(i+1)*D, j*D:(j+1)*D], (bits[i]-bits[j])*blocks[i]@blocks[j].T)
        assert norm(R, 2) <= sum(coeff)**2
    print("PASS  Noncommuting shared-register tags, reverse tuple order and bit classes")


def tilt_and_projection():
    """Dense Gram, kernel and cost tests with two borrowed basis states."""
    r, B, d0 = 6, 2, 0.025
    K = r*r
    s = np.r_[0., np.exp((np.arange(1, K+1)-K)*d0/r)/r]
    D = np.triu(np.sqrt(np.diff(s*s))[:, None]/s[1:])
    G = np.exp(-d0*abs(np.subtract.outer(np.arange(K), np.arange(K)))/r)
    check(D.T@D, G)
    w = np.linalg.eigvalsh(G)[::-1]
    floor = np.sinh(d0/r)/(np.cosh(d0/r)-np.cos(pi*np.arange(1, K+1)/(K+1)))
    assert min(w-floor) > -1e-11
    d = K*B
    J = np.eye(d+4)[:, :d]
    W = random_unitary(d+4)
    V = expm(0.001*(W-W.conj().T))
    L = V@J-J
    M = (np.eye(d)+J.T@V@J)/2
    N = random_unitary(d)[:, r*B:]
    T = np.linalg.qr(M@N)[0]
    P = T@T.conj().T
    proj = []
    for i in range(K):
        vec = np.kron(D[:, i:i+1], np.eye(B))
        p = norm(P@vec)**2/B
        proj.append(p)
        z = np.linalg.solve(M, P@vec/sqrt(p))
        check(N@N.conj().T@z, z)
        check(np.trace(vec.T@M@z).real/B, sqrt(p))
        assert 0.005**2*norm(z)**2-norm(L@z)**2 <= 0.005**2*B+1e-14
    assert np.mean(proj) >= sum(w[r:])/K-1e-13
    # Check the mixed identity after imposing both root constraints.
    # Use an arbitrary complex baseline with one returned root row.
    markers, B = 5, 2
    dim = 1+markers+3
    E = np.eye(dim*B)
    old = E[:, B:(1+markers)*B]
    x = E[:, :B]
    W = random_unitary(dim*B)
    V = expm(0.001*(W-W.conj().T))
    prefix = random_unitary(dim*B)
    rows = np.vstack([x.T@prefix@old, x.T@V@old])
    N = np.linalg.svd(rows, full_matrices=True)[2][2*B:].conj().T
    M = (np.eye(markers*B)+old.T@V@old)/2
    T = np.linalg.qr(M@N)[0]
    direction = np.arange(1., markers+1)
    direction /= norm(direction)
    d = np.kron(direction[:, None], np.eye(B))
    projected = T@(T.conj().T@d)
    p = norm(projected)**2/B
    z = old@np.linalg.solve(M, projected/sqrt(p))
    check(x.T@V@z, 0.)
    check(x.T@prefix@z, 0.)
    delta = 0.04
    u = sqrt(1-delta**2)*np.eye(dim)[0]-delta*np.r_[0., direction, np.zeros(3)]
    support = np.column_stack([u, np.eye(dim)[:, -3:]])
    mixed = 0.
    for sig in product([-1, 1], repeat=3):
        theta = np.array([0.05, 0.006, 0.05])*sig
        chain = frame(theta)
        U = np.eye(dim)+support@(chain-np.eye(4))@support.T
        P = np.kron((support@np.r_[0., -sig[0], 0., sig[2]])[:, None]/sqrt(2), np.eye(B))
        L = V-E
        change = np.kron(U, np.eye(B))-E
        # Remove the O(R_0 delta) term explicitly before checking the mean.
        mixed += (np.vdot((L-change)@P, (L-change)@z)
                  + np.vdot(L@P, change@z)).real/(B*8)
        gain = (chain[0, 3]*sig[2]-chain[0, 1]*sig[0])/sqrt(2)
    check(mixed, 2*gain*delta*sqrt(p), 2e-14)
    print("PASS  Tilt Gram spectrum, preconditioned kernel, second-input cost and mixed identity")



if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are active")
    profile_and_slope()
    compare_windows()
    extraction()
    compact_block()
    batches()
    tagged_tuples()
    tilt_and_projection()
    extraction(displacement=True)
