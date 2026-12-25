"""Seeded finite checks for the Fock commutator and the weak comparison.

Run with Python 3 and NumPy. These checks exercise identities on small examples.
The asymptotic statements use the analytic estimates in the proof.
"""
import math
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


SEED = 20260417
RNG = np.random.default_rng(SEED)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def occupations(modes, cutoff):
    """All multi-indices with total occupation at most cutoff."""
    if modes == 0:
        yield ()
        return
    for i in range(cutoff + 1):
        for tail in occupations(modes - 1, cutoff - i):
            yield (i,) + tail


def fock_check(modes, degree, cutoff):
    # Dense matrices, with no substitution of infinite-space commutators.
    basis = sorted(occupations(modes, cutoff), key=sum)
    row = {state: i for i, state in enumerate(basis)}
    dim = math.comb(cutoff + modes, modes)
    rank = math.comb(cutoff - degree + modes, modes)
    padded = 1 << (dim - 1).bit_length()
    check(len(basis) == dim and 3 * rank >= padded, "dimension or cover")
    if cutoff == 8 * degree * modes:
        check(4 * rank >= 3 * dim, "interior fraction")
    annihilators = np.zeros((modes, dim, dim))
    for col, state in enumerate(basis):
        for j, occupation in enumerate(state):
            if occupation:
                previous = list(state)
                previous[j] -= 1
                annihilators[j, row[tuple(previous)], col] = math.sqrt(occupation)

    # Both a real and an imaginary Taylor polynomial, evaluated on a
    # weighted list of centers with independent two-dimensional tags.
    labels = 4
    scale = 3
    x = RNG.dirichlet(np.ones(labels))
    v = RNG.uniform(-0.6, 0.6, (labels, modes - 1))
    w = RNG.uniform(-0.6, 0.6, v.shape)
    a_weight, w_weight = 1.21 + 0.19 * x, 0.93 - 0.11 * x
    b = (x * a_weight) @ w
    phi = scale * (v @ b)
    tags = np.array([np.linalg.qr(RNG.normal(size=(2, 2)))[0]
                     for _ in range(labels)])
    X = np.einsum("j,jab->ba", np.r_[1.0, b], annihilators)
    H = annihilators[0]
    Y = np.zeros((2, 2, 2, dim, dim))
    moment = np.zeros((2, 2, 2))
    for i in range(labels):
        A = np.einsum("j,jab->ab", v[i], annihilators[1:])
        for ell in range(degree + 1):
            part = ell % 2
            coeff = (-1) ** (ell // 2) / math.factorial(ell)
            tag = x[i] * w_weight[i] * tags[i] * coeff
            poly = (np.linalg.matrix_power(A, ell)
                    @ np.linalg.matrix_power(H, degree - ell))
            Y[part] += tag[:, :, None, None] * (scale ** ell * poly)
            moment[part] += tag * phi[i] ** ell

    # Test every input and output coordinate after right projection.
    # Reassemble the padded identity by conjugating with a permutation
    # on each input set. The unprojected boundary should fail the test.
    powers = [np.linalg.matrix_power(X, j) for j in range(degree + 1)]
    err, boundary = 0.0, 0.0
    groups = np.array_split(np.arange(padded), math.ceil(padded / rank))
    for index in np.ndindex(moment.shape):
        matrix = np.zeros((dim, dim))
        for j in range(degree + 1):
            coeff = (-1) ** j * math.comb(degree, j) / math.factorial(degree)
            matrix += coeff * (powers[j] @ Y[index] @ powers[degree - j])
        # Multiply the two-label triangular product on a full second
        # block of inputs. Independent normalizations must cancel.
        ax, ay = 17., 61.
        top, bottom = np.zeros_like(X), np.eye(dim)
        for j in range(degree, -1, -1):
            weight = (-1) ** j * math.comb(degree, j) / (2 ** degree)
            top = ((X @ top) / ax + weight * (Y[index] @ bottom) / ay) / 3.
            bottom = (X @ bottom) / (3. * ax)
        top *= 3 ** (degree + 1) * 2 ** degree * ax ** degree * ay / math.factorial(degree)
        check(np.allclose(top, matrix, rtol=1.e-11, atol=1.e-10),
              "two-label recurrence or product order")
        matrix[np.diag_indices(dim)] -= moment[index]
        err = max(err, np.max(abs(matrix[:, :rank])))
        boundary = max(boundary, np.max(abs(matrix[:, rank:])))
        matrix[np.diag_indices(dim)] += moment[index]
        restricted = np.zeros((padded, padded))
        restricted[:dim, :rank] = matrix[:, :rank]
        recovered = np.zeros_like(restricted)
        for group in groups:
            perm = np.empty(padded, dtype=int)
            perm[group] = np.arange(group.size)
            rest = np.setdiff1d(np.arange(padded), group)
            perm[rest] = np.arange(group.size, padded)
            recovered[:, group] = restricted[np.ix_(perm, perm[group])]
        recovered[np.diag_indices(padded)] -= moment[index]
        err = max(err, np.max(abs(recovered)))
    check(boundary > 1e-4, "the cutoff boundary was not exercised")
    check(err < 1e-9, "right projection or padded reconstruction")
    print(f"Fock p={modes} d={degree} N={cutoff} D={dim} rank={rank} "
          f"padded={padded} pieces={len(groups)} max_error={err:.2e} "
          f"unprojected_boundary={boundary:.2e}")


def clifford_family(count):
    """Real symmetric generators, each squaring to identity."""
    X = np.array([[0.0, 1.0], [1.0, 0.0]])
    Z = np.diag([1.0, -1.0])
    family = []
    for j in range(count):
        block = np.eye(1)
        for k in range(count):
            block = np.kron(block, Z if k < j else X if k == j else np.eye(2))
        family.append(block)
    return np.asarray(family)


def signed_order_sum(weights):
    return 2 * np.cumsum(weights) - weights - np.sum(weights)


def comparison_check():
    beta = 1 / 8
    # Rounded scalar solution at this step for the numerical example.
    epsilon = 0.004965727623836702
    z = epsilon / math.sqrt(4 - epsilon ** 2)
    x_star = (2 * 0.00286696732235 / beta) ** 2
    n = 4094
    L = math.ceil(math.log2(n + 2))
    d = math.ceil(5 * math.log(L) / math.log(math.log(L)))
    labels = np.arange(n)
    width = 2 * (2 ** L - 1)
    # At each level, use the child node itself as the feature index.
    indices, partners, signs = [], [], []
    for level in range(1, L + 1):
        child = labels >> (L - level)
        offset = (1 << level) - 2
        indices.append(offset + child)
        partners.append(offset + (child ^ 1))
        signs.append(1 - 2 * (child & 1))
    indices, partners, signs = map(np.asarray, (indices, partners, signs))
    left, right = RNG.integers(n, size=(2, 8192))
    observed = np.sum((indices[:, left] == partners[:, right]) * signs[:, right], axis=0)
    check(np.array_equal(observed, np.sign(left - right)), "comparison features")

    def weighted_feature(weights, which):
        values = np.zeros(width, dtype=weights.dtype)
        for level in range(L):
            if which == "a":
                np.add.at(values, indices[level], weights)
            else:
                np.add.at(values, partners[level], weights * signs[level])
        return values / math.sqrt(L)

    # The projection only uses the span of Re f, Im f, their two
    # polynomial estimates and b. An orthogonal change of coordinates
    # realizes their Clifford algebra with five explicit generators.
    generators = clifford_family(5)
    identity = np.eye(generators.shape[1])
    for h in (0, n // 3, n // 2, n - 1):
        x = RNG.uniform(0.3, 1.7, n)
        x[h] = 0
        x *= (1 - x_star) / np.sum(x)
        x[h] = x_star
        u = np.sqrt(x) * RNG.choice([-1, 1], size=n)
        K = x @ x - x[h] ** 2
        check(np.argmax(x) == h and K <= L ** -3, "test outside the narrow band")
        r = np.tan(beta * u / 2) / math.sqrt(z)
        alpha = np.arctan(r ** 2)
        phi = signed_order_sum(alpha)
        y = r * np.cos(alpha) * np.exp(1j * phi)
        exact = u * y
        s, f = np.sum(exact), weighted_feature(exact, "a")
        b = weighted_feature(x, "b")
        A0, W0 = beta ** 2 / (4 * z), beta / (2 * math.sqrt(z))
        Ah, Wh = alpha[h] / x[h], u[h] * r[h] * np.cos(alpha[h]) / x[h]
        phase = signed_order_sum(x * (A0 + (Ah - A0) * x / x_star))
        # Stress the allowed worst-case phase perturbation from compression.
        phase += RNG.uniform(-1, 1, size=n) / L ** 3
        poly = sum((1j * phase) ** j / math.factorial(j) for j in range(d + 1))
        approx = x * (W0 + (Wh - W0) * x / x_star) * poly
        s_hat, f_hat = np.sum(approx), weighted_feature(approx, "a")
        basis = np.column_stack((f.real, f.imag, f_hat.real, f_hat.imag, b))
        _, coeffs = np.linalg.qr(basis, mode="reduced")
        F0, F1, H0, H1, B = np.einsum("ij,ikl->jkl", coeffs, generators)
        F, F_hat = F0 + 1j * F1, H0 + 1j * H1

        def compressed(s0, F_est):
            # y^* C, then y^* i(CD^* - DC^*) y.
            yc = (abs(s0) ** 2 * F.conj() - s.conjugate()
                  * (F_est * s0.conjugate()).real) @ B
            return 1j * (yc * s - (yc * s).conj().T)

        gain = compressed(s, F)
        noisy_gain = compressed(s_hat, F_hat)
        v = (f * s.conjugate()).imag
        expected = 2 * abs(s) ** 2 * (v @ b)
        direct = np.dot((exact * s.conjugate()).imag, signed_order_sum(x))
        check(abs(L * (v @ b) - direct) < 2e-12, "ordering sum")
        check(np.linalg.norm(gain - expected * identity, 2) < 2e-12,
              "the centered Clifford terms failed to cancel")
        least = np.linalg.eigvalsh(noisy_gain)[0]
        check(L * least > 0.005, "insufficient gain in this example")

        # The left correction exp(-tE) contributes exp(+tE) to B^* T.
        # Check the signed imaginary derivatives on both critical inputs.
        angle = 2 * math.atan(z)
        for sign in (-1, 1):
            projected_E = -1j * noisy_gain
            if sign < 0:
                projected_E = projected_E.conj()
            derivative = np.exp(1j * sign * angle) * projected_E
            signed_imag = sign * (derivative - derivative.conj().T) / (2j)
            check(np.linalg.eigvalsh(signed_imag)[-1] < 0, "wrong update sign")
        print(f"Comparison n={n} L={L} d={d} h={h} K={K:.3e} "
              f"scaled_exact={L * expected:.6f} scaled_min={L * least:.6f}")


if __name__ == "__main__":
    print(f"seed={SEED}")
    fock_check(modes=2, degree=2, cutoff=32)  # N = 8 d p
    fock_check(modes=3, degree=3, cutoff=15)  # smaller cutoff, three pieces
    comparison_check()
    print("All finite checks passed.")
