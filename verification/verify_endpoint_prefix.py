"""Finite checks of the prefix comparison on signed chains and borrowed work.

The dense tests cover every borrowed input in the small matrices tested.
Sampling directions does not certify the uniform averaging or query bounds.
"""
import itertools
import math
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


SEED = 20261225
RNG = np.random.default_rng(SEED)
# Rounded scalar solution at beta = 1/8 for the numerical examples.
BETA = 1 / 8
EPSILON = .004965727623836702
Z = EPSILON / math.sqrt(4 - EPSILON ** 2)
STAR = (2 * .00286696732235 / BETA) ** 2
A0 = BETA / (2 * math.sqrt(Z))
R_STAR = math.tan(BETA * math.sqrt(STAR) / 2) / math.sqrt(Z)
SLOPE = (math.atan(R_STAR ** 2) / STAR - A0 ** 2) / STAR


def close(left, right):
    np.testing.assert_allclose(left, right, atol=5e-13, rtol=5e-12)


def phases(weights):
    return 2 * np.cumsum(weights) - weights - sum(weights)


def feature(labels, bits, weights, sibling=False):
    """Sum the child-prefix tags g or their signed sibling tags f."""
    levels = []
    for level in range(1, bits + 1):
        child = labels >> (bits - level)
        index = child ^ 1 if sibling else child
        values = (1 - 2 * (child & 1)) * weights if sibling else weights
        levels.append(np.bincount(index, values, minlength=1 << level))
    return np.concatenate(levels) / math.sqrt(bits)


def tags(labels, bits):
    g, f = [np.array([feature(labels, bits, row, sibling) for row in np.eye(len(labels))])
            for sibling in (False, True)]
    close(bits * (g @ f.T), np.sign(np.subtract.outer(labels, labels)))
    return g, f


def intervals(labels, bits, alpha):
    phi = phases(alpha)
    v = feature(labels, bits, np.sin(alpha) * np.sin(phi))
    b = feature(labels, bits, alpha * phi)
    partner = feature(labels, bits, alpha, True)
    total = math.fsum(alpha)
    # Integrate consecutive unions of cells independently of the tag sums.
    edges = 2 * np.r_[0., np.cumsum(alpha)] - total
    start = 0
    for level in range(1, bits + 1):
        boundaries = np.arange((1 << level) + 1) << (bits - level)
        endpoints = edges[np.searchsorted(labels, boundaries)]
        lo, hi = endpoints[:-1], endpoints[1:]
        rows = slice(start, start + len(lo))
        close(v[rows], (np.cos(lo) - np.cos(hi)) / (2 * math.sqrt(bits)))
        close(b[rows], (hi ** 2 - lo ** 2) / (4 * math.sqrt(bits)))
        start += len(lo)
    assert np.all(v * b >= -1e-12)
    assert np.all(np.abs(v) <= np.abs(b) + 1e-12)
    assert np.all(np.abs(b) <= 2 * np.abs(v) + 1e-12)
    close(bits * (v @ partner), phi @ (np.sin(alpha) * np.sin(phi)))
    close(bits * (b @ partner), (total ** 3 - sum(alpha ** 3)) / 3)
    return v, b


def check_prefixes():
    tags(np.arange(64), 6)  # Every first difference, both orders and equality.
    # Prefix 01 spans a symmetric interval, then two asymmetric crossings.
    labels = np.array([1, 4, 5, 6, 11, 12, 15])
    for delta in (0., 1e-10, -.03):
        a = np.array([.4 + delta, .1, .7, 0., .4 - delta, 0., 0.])
        intervals(labels, 4, a)
    bits, n = 12, 4094
    labels = np.arange(1, n + 1)
    least = math.inf
    for h in (0, n // 7, n // 2, n - 1):
        x = RNG.uniform(.2, 1.8, n)
        x[h] = 0
        x *= (1 - STAR) / sum(x)
        x[h] = STAR
        u = np.sqrt(x) * RNG.choice([-1, 1], n)
        r = np.tan(BETA * u / 2) / math.sqrt(Z)
        alpha = np.arctan(r ** 2)
        assert np.argmax(x) == h and 1.54 < sum(alpha) < 1.6 and max(alpha) < .01
        v, b = intervals(labels, bits, alpha)
        least = min(least, bits * np.linalg.norm(v))
        for sign in (-1, 1):
            y = r * np.cos(alpha) * np.exp(1j * sign * phases(alpha))
            close(r @ y, math.sin(sum(alpha)))
            close(feature(labels, bits, (r * y).imag), sign * v)
        proxy = x * (A0 ** 2 + SLOPE * x)
        approx = feature(labels, bits, proxy * phases(proxy))
        limit = (sum(abs(alpha)) + sum(abs(proxy))) * sum(abs(alpha - proxy))
        assert np.linalg.norm(approx - b) <= limit + 1e-12
    assert least >= .3
    print(f"prefix crossings=3 signed_chains=4 n={n} min_scaled_norm={least:.6f}")


def car_maps(n, k):
    """Exterior multiplication and contraction out of degree k."""
    def sector(t):
        return {s: i for i, s in enumerate(itertools.combinations(range(n), t))}

    above, middle, below = map(sector, (k + 1, k, k - 1))
    up = np.zeros((n, len(above), len(middle)))
    down = np.zeros((n, len(below), len(middle)))
    for state, col in middle.items():
        for j in range(n):
            pos = sum(i < j for i in state)
            if j in state:
                target = state[:pos] + state[pos + 1:]
                down[j, below[target], col] = (-1) ** pos
            else:
                target = state[:pos] + (j,) + state[pos:]
                up[j, above[target], col] = (-1) ** pos
    return up, down


def rotations(rows, dim):
    q, r = np.linalg.qr(RNG.normal(size=(rows, dim, dim)))
    return q * np.sign(np.diagonal(r, axis1=1, axis2=2))[:, None, :]


def linear(weights, matrices):
    return np.tensordot(weights, matrices, axes=(-1, 0))


def factors(maps, embedding):
    """Split each adjacent sector into square blocks, padding only the last."""
    width = embedding.shape[1]
    for sign, family in zip((1, -1), maps):
        product = family @ embedding
        padded = np.pad(product, ((0, 0), (0, -product.shape[1] % width), (0, 0)))
        for block in padded.reshape(len(family), -1, width, width).swapaxes(0, 1):
            yield sign, block


def check_car(n, k):
    up, down = car_maps(n, k)
    dim = math.comb(n, k)
    width = 1 << (dim.bit_length() - 1)
    eye = np.eye(dim)
    for i, j in itertools.product(range(n), repeat=2):
        close(up[i].T @ up[j] + down[j].T @ down[i], (i == j) * eye)
    single = up[0].T @ up[0] - down[0].T @ down[0]
    close(np.linalg.eigvalsh(single[:width, :width])[0], -1.)
    rows = rotations(64, dim)

    def average(matrix):
        # Rotate on the full sector, then restrict the averaged operator.
        full = np.mean(rows.swapaxes(1, 2) @ matrix @ rows, axis=0)
        return full[:width, :width]

    v, b = RNG.normal(size=(2, n))
    dv, db = linear(v, down), linear(b, down)
    direct = (v @ b) * eye - dv.T @ db - db.T @ dv
    split = np.zeros((width, width))
    for row in rows:
        for sign, block in factors((up, down), row[:, :width]):
            split += sign * linear(v, block).T @ linear(b, block)
    close(split / len(rows), average(direct))
    least = math.inf
    for w in np.vstack((np.eye(n), RNG.normal(size=(32, n)))):
        lower = linear(w / np.linalg.norm(w), down)
        number = lower.T @ lower
        close(number @ number, number)
        close(np.trace(number), math.comb(n - 1, k - 1))
        least = min(least, np.linalg.eigvalsh(average(eye - 2 * number))[0])
    assert least > 0
    print(f"CAR n={n} k={k} dim={dim} width={width} rows={len(rows)} "
          f"directions={n + 32} single_min=-1 sampled_min={least:.6f}")


def clifford(n):
    flip = np.array([[0., 1.], [1., 0.]])
    z = np.diag([1., -1.])
    bank = []
    for i in range(n):
        tag = np.eye(1)
        for j in range(n):
            tag = np.kron(tag, z if j < i else flip if i == j else np.eye(2))
        bank.append(tag)
    return np.array(bank)


def contract(weights, tags, left, right, target):
    """Check the half anticommutator before discarding the identity factor."""
    terms = np.array([np.kron(t, c) for t, c in zip(tags, left)])
    a = linear(weights, terms)
    b = np.kron(np.eye(tags.shape[1]), linear(weights, right))
    joint = (a @ b + b @ a) / 2
    size = left.shape[1]
    close(joint, np.kron(target, np.eye(size)))
    return joint[::size, ::size]


def check_column(u):
    # Three signed entries on labels 01, 10, 11. The samples can be far
    # from concentration. We test the polynomial column exactly as written.
    g, f = tags(np.arange(1, 4), 2)
    gamma, bank = clifford(3), clifford(6)
    x = u ** 2
    proxy = x * (A0 ** 2 + SLOPE * x)
    b = (proxy * phases(proxy)) @ g
    delta = R_STAR / math.sqrt(STAR) - A0

    def selector(terms):
        return contract(x, terms, gamma, gamma, linear(x ** 2, terms)) / STAR ** 2

    hgamma = selector(gamma)
    maps = car_maps(6, 1)
    embeddings = rotations(3, 6)[:, :, :4]
    column = np.zeros((3, 32, 32))
    noncommuting = 0.
    for embedding in embeddings:
        for sign, block in factors(maps, embedding):
            right = linear(g, block)
            left = right.swapaxes(1, 2)
            htag = selector(left)
            # L = 2. Reversing g and f would reverse the sign of the moment.
            moment = 2 * contract(proxy, right, linear(g, bank), linear(f, bank),
                                  linear(b, block) / 2)
            noncommuting = max(noncommuting, np.linalg.norm(left @ moment - moment @ left))
            for i in range(3):
                endpoint = (A0 * np.kron(left[i], np.eye(8))
                            + delta * np.kron(htag, gamma[i] @ hgamma))
                column[i] += sign * u[i] * endpoint @ np.kron(moment, np.eye(8))
    assert noncommuting > 1e-12

    def kernel(w):
        # Independent degree-one formula for the unsplit, averaged product.
        matrix = (w @ b) * np.eye(6) - np.outer(w, b) - np.outer(b, w)
        return np.mean([p.T @ matrix @ p for p in embeddings], axis=0)

    selected = kernel((x ** 2 @ g) / STAR ** 2)
    reversed_error = 0.
    for i in range(3):
        # Recover the ordered product independently using the opposite order.
        reverse = linear(x ** 2, gamma) @ gamma[i] / STAR ** 2
        forward = 2 * (x[i] / STAR) ** 2 * np.eye(8) - reverse
        direct = A0 * np.kron(kernel(g[i]), np.eye(8)) + delta * np.kron(selected, forward)
        close(column[i] / len(embeddings), u[i] * direct)
        error = np.linalg.norm(u[i] * delta * np.kron(selected, forward - reverse))
        reversed_error = max(reversed_error, error)
    assert reversed_error > 1e-13
    r = np.tan(BETA * u / 2) / math.sqrt(Z)
    alpha = np.arctan(r ** 2)
    phi = phases(alpha)
    ideal = np.array([weight * kernel(tag) for weight, tag in zip(r, g)])
    for sign in (-1, 1):
        y = r * np.cos(alpha) * np.exp(1j * sign * phi)
        projected = linear(y.conj(), ideal)
        close(sign * 1j * (projected - projected.conj().T),
              2 * kernel((np.sin(alpha) * np.sin(phi)) @ g))


if __name__ == "__main__":
    print(f"seed={SEED}")
    check_prefixes()
    check_car(13, 1)
    check_car(12, 2)
    for sample in ([-.4, .2, .1], [0., -.0459, .031], [.012, .046, -.009], [-.09, 0., .2]):
        check_column(np.array(sample))
    print("Signed columns=4. All finite checks passed.")
