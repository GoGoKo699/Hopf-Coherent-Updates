"""Seeded finite checks of the common-anchor formulas, using NumPy on CPU.

The dense examples check algebra and signs. They do not prove uniform
interpolation, Haar concentration, or the existence of a depth-independent cap.
"""
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


SEED = 20260418
rng = np.random.default_rng(SEED)


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def close(left, right, tol=3e-11):
    np.testing.assert_allclose(left, right, rtol=0, atol=tol)


def adj(a):
    return a.conj().T


def op(a):
    return np.linalg.norm(a, 2)


def skew_exp(a):
    # Diagonalize the Hermitian matrix i*a, independently of the Cayley code.
    d, u = np.linalg.eigh(1j * a)
    return (u * np.exp(-1j * d)) @ adj(u)


def cayley(a):
    eye = np.eye(len(a))
    return np.linalg.solve(eye - a, eye + a)


def star(b):
    r, d = b.shape
    return np.block([[np.zeros((d, d)), adj(b)], [-b, np.zeros((r, r))]])


def dense(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def schur_and_cayley():
    worst, ratio, smallest = 0., 0., np.inf
    cases = 0
    for z in (0.00248287, 0.031, 0.17):
        for d in (1, 2, 4):
            for _ in range(4):
                # A real target and a noncommuting complex perturbation.
                theta = rng.normal(size=5)
                theta *= .125 / np.linalg.norm(theta)
                t0 = np.tan(theta / 2)
                t = np.kron(t0[:, None], np.eye(d))
                S = np.kron(np.sign(np.subtract.outer(np.arange(5), np.arange(5)))
                            * np.outer(t0, t0) / z, np.eye(d))
                noise = dense(t.shape)
                b = t + (.18 * z / op(noise)) * noise
                R = dense(S.shape)
                E = (R - adj(R)) / op(R - adj(R))
                G, Y0 = star(t), star(b)
                G[d:, d:] = -z * S
                delta = np.zeros_like(Y0)
                delta[d:, d:] = -z * E
                Y = Y0 + delta
                I, J = np.eye(len(Y)), np.eye(len(E))
                k = 1 + z * z
                H = (1j * (G - Y)
                     + z * (I - Y @ Y) @ np.linalg.inv(I + 1j * z * Y))
                close(H, adj(H))
                close(H, 1j * G - I / z + (z + 1 / z) * np.linalg.inv(I + 1j * z * Y))
                T = np.linalg.inv(J - 1j * z**2 * E - z**2 * b @ adj(b))
                close(H[:d, :d], z * (np.eye(d) + k * adj(b) @ T @ b))
                schur = (H[d:, d:] - H[d:, :d]
                         @ np.linalg.solve(H[:d, :d], H[:d, d:])) / z
                A = J - 1j * z**2 * E + b @ adj(b)
                X = J + b @ adj(t)
                check(np.linalg.eigvalsh(A)[0] > .9, "Schur weight")
                formula = (-1j * S
                           + (-J - t @ adj(t) + k * adj(X) @ np.linalg.solve(A, X)) / z**2)
                worst = max(worst, op(formula - schur))
                close(schur, formula, 5e-10)
                lower = (J + t @ adj(t) - 1j * S + 1j * k * E
                         - k / z**2 * (t - b) @ adj(t - b))
                remainder = k / z**2 * adj(X - A) @ np.linalg.solve(A, X - A)
                close(schur - lower, remainder)
                smallest = min(smallest, np.linalg.eigvalsh(schur - lower)[0])
                check(smallest > -1e-11, "negative lower-bound defect")

                # Test the support factorization before taking determinants.
                U, V = cayley(G), cayley(Y)
                omega = (1 + 1j * z) / (1 - 1j * z)
                R0 = (I - Y) @ np.linalg.inv(I + 1j * z * Y)
                close(H, 1j / (1 + omega) * (I - G) @ (U - omega * V) @ R0)

                # Check both multiplication conventions against a central difference.
                C0 = cayley(Y0)
                right = np.linalg.inv(I + Y0)
                left = np.linalg.inv(I - Y0)
                K = 2 * right @ delta @ adj(right)
                diff = 2 * left @ delta @ left
                close(C0 @ K, diff)
                close(2 * left @ delta @ adj(left) @ C0, diff)
                step = 1e-5
                close((cayley(Y0 + step * delta) - cayley(Y0 - step * delta))
                      / (2 * step), diff, 2e-10)
                check(op(K @ C0 - diff) > 1e-6, "side test is insensitive")
                errors = [op(cayley(Y0 + s * delta) - C0 @ skew_exp(s * K))
                          for s in (.2, .1)]
                ratio = max(ratio, errors[1] / errors[0])
                check(ratio < .27, "first-order correction has large remainder")
                cases += 1
    print(f"PASS  {cases} Schur tests, maximum identity error {worst:.2e}, "
          f"minimum defect eigenvalue {smallest:.2e}")
    print(f"PASS  Cayley side and support factorization, worst halving ratio {ratio:.4f}")


def pauli_banks(n):
    I = np.eye(2)
    X, Z = np.array([[0., 1.], [1., 0.]]), np.diag([1., -1.])

    def word(f):
        a = np.ones((1, 1))
        for j in range(n):
            a = np.kron(a, f(j))
        return a

    flips = np.array([word(lambda j: X if j == i else I) for i in range(n)])
    before = np.array([word(lambda j: Z if j < i else I) for i in range(n)])
    others = np.array([word(lambda j: Z if j != i else I) for i in range(n)])
    return flips, before, others, flips @ before


def internal_moments_and_star():
    n = 4
    _, _, P, gamma = pauli_banks(n)
    eye = np.eye(2**n)
    x = rng.dirichlet(np.ones(n)) * .97
    u = np.sqrt(x) * rng.choice([-1., 1.], n)
    L = sum(x[i] * gamma[i] for i in range(n))
    q = x @ x
    close(L @ L, q * eye)
    tau, c = 1 / 16, .13
    b = np.vstack([u[i] * (tau * eye + c * gamma[i] @ L) for i in range(n)])
    norm2 = x.sum() * tau**2 + 2 * tau * c * q + x.sum() * c**2 * q
    close(adj(b) @ b, norm2 * eye)
    Y = star(b)
    close(np.linalg.inv(np.eye(len(Y)) + Y),
          np.eye(len(Y)) + (Y @ Y - Y) / (1 + norm2))

    tags = [rng.normal(size=(3, 3)) for _ in range(n)]
    tag_eye = np.eye(3)
    R = np.kron(sum(x[i] * P[i] for i in range(n)), tag_eye)
    G = np.kron(L, tag_eye)
    for k in range(2, 8):
        M = sum(x[i] * np.kron(gamma[i] @ np.linalg.matrix_power(P[i], k - 2),
                               tags[i]) for i in range(n))
        for _ in range(k - 2):
            M = (M @ R + R @ M) / 2
        M = (M @ G + G @ M) / 2
        close(M, np.kron(eye, sum(x[i]**k * tags[i] for i in range(n))))
    print("PASS  Clifford star Gram, inverse and tagged internal powers 2 through 7")


def order_sign():
    # Isolate the leading ordered expression. Replace each heavy selector by
    # the exact heavy tag. Two independent Hadamard sign rows cancel all
    # off-diagonals exactly on these four labels, without statistical tests.
    n, d = 4, 3
    X, Q, _, _ = pauli_banks(n)
    signs = np.array([[1., 1., 1., 1.], [1., -1., 1., -1.],
                      [1., 1., -1., -1.], [1., -1., -1., 1.]])
    eye = np.eye(d * 2**n)
    x = np.array([.15, .22, .28, .35])
    u = np.sqrt(x) * np.array([1., -1., -1., 1.])
    phi = np.array([-1.4, -.7, .3, 1.24])
    y = u * np.exp(1j * phi)
    U = [np.linalg.qr(rng.normal(size=(d, d)))[0] for _ in range(n)]
    V = [np.linalg.qr(rng.normal(size=(d, d)))[0] for _ in range(n)]
    for h in range(n):
        qh = np.kron(Q[h], np.eye(d))
        direction = np.sign(np.arange(n) - h)
        ordered, mass, heavy = (np.zeros_like(eye, dtype=complex) for _ in range(3))
        for su in signs:
            T = [su[i] * np.kron(X[i], U[i]) for i in range(n)]
            tail = sum(x[i] * T[i] for i in range(n) if i != h)
            M = qh @ adj(tail) @ adj(qh)
            close(M, sum(direction[i] * x[i] * adj(T[i]) for i in range(n)))
            mass += M @ tail / n
            W = su[h] * U[h] @ sum(su[i] * y[i] * u[i] * adj(U[i]) for i in range(n))
            heavy += np.kron(np.eye(2**n), W) / (n * x[h])
            for sv in signs:
                F = sum(u[i] * y[i] * (eye - sv[h] * sv[i]
                        * np.kron(np.eye(2**n), adj(V[h]) @ V[i])) @ T[i]
                        for i in range(n))
                ordered += M @ F / n**2
        close(heavy, np.exp(1j * phi[h]) * eye)
        close(mass, (direction @ (x**2)) * eye)
        close(ordered, np.sum(direction * x**2 * np.exp(1j * phi)) * eye)
        B, Z = ordered + .06 * mass, heavy + .06 * eye
        gain = 1j * (adj(B) @ Z - adj(Z) @ B)
        expected = 2 * np.sum(direction * x**2 * (
            np.sin(phi - phi[h]) + .06 * (np.sin(phi) - np.sin(phi[h]))))
        close(gain, expected * eye)
        check(expected > 0., "incorrect sign on the ordered skew")
    print("PASS  Endpoint tag order and positive projected gain at all four positions")


def interpolation_velocities():
    root, marker, other = np.eye(3)
    eye = np.eye(3)
    D = eye - 2 * np.outer(marker, marker)
    K = np.outer(marker, root) - np.outer(root, marker)

    def path(t, s, xi, zeta, sign):
        v = s * marker + np.sqrt(1 - s**2) * (np.cos(xi) * root + np.sin(xi) * other)
        r = (root + 1j * sign * zeta * v) / np.sqrt(2.)
        R = np.outer(r, r.conj())
        W = eye + np.expm1(1j * t) * R
        return W @ D @ adj(W) @ D

    h = 1e-5
    for zeta in (-1, 1):
        phase = np.diag([1., zeta, 1.])
        for s in (0., .11, .91, 1.):
            xi = rng.uniform(-np.pi, np.pi)
            velocity = sum(sign * (path(h, s, xi, zeta, sign)
                                   - path(-h, s, xi, zeta, sign))
                           for sign in (-1, 1)) / (2 * h)
            close(phase @ velocity @ phase, -2 * s * K, 2e-10)
        data = []
        for xi in np.arange(32) * (2 * np.pi / 32):
            def words(s):
                A = path(.68, s, xi, zeta, 1)
                B = path(-.43, s, xi, zeta, -1)
                return np.array([A, B, A @ B])
            close(words(0.), np.repeat(eye[None], 3, axis=0))
            slopes = (words(h) - words(-h)) / (2 * h)
            close(slopes[2], slopes[0] + slopes[1], 5e-10)
            data.append(slopes)
        harmonics = np.fft.fft(data, axis=0) / len(data)
        check(np.max(abs(harmonics[5:-4])) < 1e-10, "high Fourier modes in zero jet")

    # Independent check of the five samples used for the small-column bracket.
    Z = np.linalg.qr(dense((9, 3)))[0]
    B = dense((9, 3)) * .012
    F, G = -star(Z), -star(B)
    samples = np.arange(5) * (2 * np.pi / 5)
    weights = 2 / 5 * (np.sin(samples) + 2 * np.sin(2 * samples))
    derivative = sum(w * skew_exp(t * F) @ G @ skew_exp(-t * F)
                     for t, w in zip(samples, weights))
    close(derivative, F @ G - G @ F)
    close(derivative[:3, :3], adj(B) @ Z - adj(Z) @ B)
    close(derivative[3:, 3:], B @ adj(Z) - Z @ adj(B))
    print("PASS  Both borrowed velocities, additive first jets and five-sample bracket")


def spectator_check():
    """Keep the full inactive space and both columns' noncommuting blocks."""
    dim, nwork = 16, 2
    # Each column is a compression of a different isometry. Reuse the
    # inactive labels so an erroneous uncancelled path is visible.
    anchor = np.eye(dim)[:, :nwork]
    active = np.diag([0]*nwork + [1]*6 + [0]*8)
    flip = 2*(active + anchor @ anchor.T) - np.eye(dim)

    def pair():
        w, _ = np.linalg.qr(rng.normal(size=(dim-nwork, dim-nwork)))
        col = np.vstack([np.zeros((nwork, nwork)), w[:, :nwork]])
        f = col @ anchor.T - anchor @ col.T
        return active @ col, (f, flip @ f @ flip)

    b, path_b = pair()
    z, path_z = pair()
    main = b @ z.T - z @ b.T
    side = b.T @ z - z.T @ b
    check(op(side) > .01, "spectator must be detectable")
    total = main + anchor @ side @ anchor.T
    close(active @ total @ active, main)
    close(adj(anchor) @ total @ anchor, side)

    def word(pair, t):
        return skew_exp(pair[0]*t/2) @ skew_exp(pair[1]*t/2)

    errors = []
    for t in (.08, .04, .02, .01):
        x, y = word(path_z, t), word(path_b, t)
        comm = x @ y @ adj(x) @ adj(y)
        close(adj(comm) @ comm, np.eye(dim))
        errors.append(op(comm - skew_exp(t*t*total)))
        check(op(comm - skew_exp(t*t*main)) > .8*t*t*op(side),
              "test would miss a discarded anchor")
    ratios = np.array(errors[:-1])/errors[1:]
    check(min(ratios) > 7.5 and max(ratios) < 8.5, "commutator remainder")
    print("PASS  Full-space commutator with spectator, halving ratios",
          np.round(ratios, 4))


if __name__ == "__main__":
    print(f"CPU checks for the common-anchor formulas, seed {SEED}")
    schur_and_cayley()
    internal_moments_and_star()
    order_sign()
    interpolation_velocities()
    spectator_check()
