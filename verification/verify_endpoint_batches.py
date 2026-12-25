"""Noncommuting threshold batches and coherent reuse of one initialized label."""
import os
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.linalg import expm, norm

rng = np.random.default_rng(20261225)


def op(a):
    return norm(a, 2)


def close(a, b, tol=3e-12):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def trial_data(B, mode):
    # Known signed path including zero gaps and empty bins.
    D, delta = .12, .22
    cutoff = D / np.expm1(B*np.log1p(delta))
    left = cutoff*np.expm1(np.arange(B)*np.log1p(delta))
    w = delta*(left+cutoff)
    counts = 2 + np.arange(B) % 2
    counts[2::5] = 0
    h = np.repeat(np.arange(B), counts)
    z = np.concatenate([np.sort(rng.random(c)) for c in counts])
    z[:2] = 0
    if B > 1:
        z[h == 1] = [.1, .5, .9]  # Force nonzero gaps on both sides of z_i + z_j = 1.
    d = left[h]+w[h]*z
    p = 1/(1+d)
    n = len(d)+1
    rho = rng.normal(size=n-1)
    if mode == "dominant":
        rho[h < B-1] *= 1.e-4
    if mode == "ties":
        rho[h != 0] = 0.
    if mode == "empty":
        rho[:] = 0.
    else:
        rho *= (.01 if mode == "small" else 1)/norm(rho)
    u = np.sqrt(p)*rho
    x = u**2
    m = sum(x)
    K0 = max(0., 1-m)  # lower bound on the K used in the proof
    mass = np.bincount(h, weights=x, minlength=B)
    assert sum(x*d) <= K0+2e-15
    q = np.sqrt(np.diff(d))*rng.choice([-1, 1], n-2)
    root = np.eye(n)[0]
    generators = np.zeros((B, n, n))
    for k in np.unique(h):
        i = np.flatnonzero(h == k)[0]
        v = np.zeros(n)
        v[1:i+1] = q[:i]
        theta = np.arctan(np.sqrt(d[i]))
        v *= np.sqrt(p[i])/np.sinc(theta/np.pi)
        M = np.outer(v, root)-np.outer(root, v)
        close(op(M), theta)
        generators[k] = mass[k]*M

    # Build the full comparison directly. The perturbation exercises both
    # extremes of the kernel tolerance without assuming an exact square root.
    later = np.maximum.outer(h, h)
    order = np.sign(np.subtract.outer(np.arange(n-1), np.arange(n-1)))
    location = np.sqrt(abs(np.subtract.outer(z, z)))
    same = h[:, None] == h
    cross = np.sqrt(left[later]/D)
    rel = np.where(np.add.outer(z, z) <= 1, 1.01, .99)
    if B > 1 and mode == "diffuse":
        active = same & (location > 0) & (np.outer(x, x) > 0)
        assert set(rel[active]) == {.99, 1.01}
    weighted = np.where(same, mass[h, None]*location*rel, cross)
    E = .5*x @ np.where(same, mass[h, None]**2*location, cross) @ x
    F = np.zeros((n, n))
    F[1:, 1:] = np.outer(u, u)*order*weighted
    f = norm(F, "fro")
    close(F, -F.T)
    assert f**2 <= 1.01**2*min(2*E, m*m)+1e-14
    per_bin = np.zeros_like(generators)
    # Construct from the two cross coordinates of each bin, plus the local block.
    for k in range(B):
        equal, before = (h == k).astype(float), (h < k).astype(float)
        a = np.sqrt(left[k]/D)
        mat = a*(np.outer(equal, before)-np.outer(before, equal))
        mat += np.outer(equal, equal)*order*mass[k]*location*rel
        per_bin[k, 1:, 1:] = np.outer(u, u)*mat
    close(np.sum(per_bin, axis=0), F)
    return F, per_bin, generators, m, K0, D


def amplified(X, degree, r):
    """Test the full amplification on a synthetic complex unitary completion."""
    n = len(X)
    I = np.eye(n)
    J = np.eye(2*n)[:, :n]
    N = I+X if degree == 1 else I+X+X@X/2
    alpha = 1/np.sin(np.pi/(2*r))
    L, s, H = np.linalg.svd(N/alpha)
    t = np.sqrt(1-s*s)
    U = np.block([[N/alpha, (L*t)@L.T],
                  [(H.T*t)@H, -N.T/alpha]]).astype(complex)
    # Vary the off-block completion so leakage can return to the clean space.
    U[n:] *= np.exp(2j*np.pi*rng.random(n))[:, None]
    U[:, n:] *= np.exp(2j*np.pi*rng.random(n))[None, :]
    R = np.diag(np.repeat([-1., 1.], n))
    V = np.linalg.matrix_power(-U@R@U.conj().T@R, (r-1)//2) @ U
    close(V.conj().T@V, np.eye(2*n))
    close(V[:n, :n], (L*np.sin(r*np.arcsin(s)))@H)
    err = op(V@J-J@expm(X))
    cap = (2 if degree == 1 else 1)*op(X)**(degree+1)
    assert err <= cap+1e-12
    return V


def schedule(data, groups, tau, r):
    F, pieces, generators, m, K0, D = data
    n = len(F)
    J = np.eye(2*n)[:, :n]
    I = np.eye(n)
    batches = [pieces[g].sum(axis=0) for g in groups]
    xs = [generators[g].sum(axis=0) for g in groups]
    M = generators.sum(axis=0)
    S = sum(map(op, xs))
    f2 = norm(F, "fro")**2
    close(sum(map(abs, batches)), abs(F))
    close(sum(norm(v, "fro")**2 for v in batches), f2)
    assert S**3 <= np.sqrt(D)*min(K0, D*m**3)+1e-14
    cmp_ideal, cmp_actual = I, np.eye(2*n)
    for chunk in batches:
        cmp_ideal = expm(-tau*chunk) @ cmp_ideal
        cmp_actual = amplified(-tau*chunk, 1, r) @ cmp_actual
    eps = 4e-12
    target_F = expm(-tau*F)
    assert op(cmp_ideal-target_F) <= 2*tau**2*f2+eps
    cmp_err = op(cmp_actual@J-J@target_F)
    assert cmp_err <= 4*tau**2*f2+eps
    sweeps = []
    for sign in (1., -1.):
        sweep, actual = I, np.eye(2*n)
        for part in xs+xs[::-1]:
            X = sign*part/2
            sweep = expm(X) @ sweep
            actual = amplified(X, 2, r) @ actual
        target = expm(sign*M)
        assert op(sweep-target) <= S**3/3+eps
        assert op(actual@J-J@target) <= 7*S**3/12+eps
        sweeps.append(actual)
    # No reset or projection at any intermediate stage. Known test rotations
    # stand in for the unchanged parts of the path circuit.
    U, V = [np.linalg.qr(rng.normal(size=(n, n)))[0] for _ in range(2)]
    actual = sweeps[0] @ np.kron(np.eye(2), U) @ cmp_actual
    actual = actual @ np.kron(np.eye(2), V) @ sweeps[1]
    ideal = expm(M) @ U @ target_F @ V @ expm(-M)
    err = op(actual@J-J@ideal)
    bound = 4*tau**2*f2 + 7*S**3/6
    assert err <= bound+3*eps
    return err, bound


def main():
    results = []
    for B in (1, 4, 9, 16):
        for mode in ("diffuse", "dominant", "ties", "small", "empty"):
            data = trial_data(B, mode)
            for capacity in sorted(set([1, min(B, 2), min(B, 5), B])):
                for r in (3, 17):
                    for shuffled in (False, True):
                        order = rng.permutation(B) if shuffled else np.arange(B)
                        groups = [order[i:i+capacity] for i in range(0, B, capacity)]
                        results.append(schedule(data, groups, .25, r))
    nonzero = [e/c for e, c in results if c > 1.e-10]
    print(f"{len(results)} batch schedules passed, including zero, tied and sparse inputs.")
    print(f"Max observed total joint error / (summed bounds) above 1e-10: {max(nonzero):.6f}")
    print("All comparison, cubic sweep and coherent reuse checks passed.")


if __name__ == "__main__":
    main()
