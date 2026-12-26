"""Finite checks for the centered scale test and two construction limits."""
from math import comb
import numpy as np

rng = np.random.default_rng(91319)
close = np.testing.assert_allclose


def random_matrix(m, n):
    return rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))


def contraction(m, n):
    a = random_matrix(m, n)
    return a / np.linalg.norm(a, 2)


def unitary(n):
    return np.linalg.qr(random_matrix(n, n))[0]


def logdet(a):
    return np.linalg.slogdet(a)[1]


def shell_and_entropy():
    def entropy(x):
        w = np.linalg.eigvalsh(x)
        w = w[w > 0]
        return w @ np.log(w)

    for m in (16, 32, 64):
        psi = rng.random(m)
        psi[1::3] = 0
        psi /= psi.sum()
        alpha, phi = 0.04, 1.58
        a = np.cos(alpha) - np.cos(phi)
        angle = np.arccos(np.cos(alpha) - a * np.r_[0, psi.cumsum()])
        close(angle[[0, -1]], [alpha, phi], atol=1e-13)
        close(2 * np.sin((angle[1:] + angle[:-1])/2) * np.sin(np.diff(angle)/2),
              a * psi, atol=1e-14)
        # Include singular, noncommuting leaves and a zero leaf.
        leaves = [contraction(4, j % 4 + 1) for j in range(m)]
        cells = [a @ a.conj().T for a in leaves]
        cells[0] *= 0
        mu = np.trace(sum(cells)).real / (4*m)
        energy = 0.
        while len(cells) > 1:
            parents, variation = [], []
            for x, y in zip(cells[::2], cells[1::2]):
                z = (x+y)/2
                parents.append(z)
                norm = np.abs(np.linalg.eigvalsh(x-y)).sum()
                gap = (entropy(x) + entropy(y))/2 - entropy(z)
                assert gap * np.trace(x+y).real >= norm**2/8 - 1e-11
                variation.append(norm/8)
            energy += np.mean(variation)**2
            cells = parents
        assert energy <= 4 * mu**2 * np.log(4/mu) + 1e-12


def matrix_estimates():
    for b, r in [(2, 1), (3, 2), (5, 3)]:
        reg = 0.01
        g = reg * np.eye(r*b)
        earlier = []
        stack = []
        for _ in range(9):
            a, p = contraction(b, r*b), contraction(r*b, b)
            nxt = g + a.conj().T @ a

            def volume(tag):
                x = tag @ p
                return logdet(np.eye(b) + x.conj().T @ x/reg)

            increment = logdet(nxt) - logdet(g)
            assert increment >= volume(a) - sum(map(volume, earlier)) - 1e-10
            earlier.append(a)
            # Normalize a new column by its predecessors and cap singular values.
            root = np.linalg.cholesky(g)
            e = a.conj().T
            u, s, vh = np.linalg.svd(np.linalg.solve(root, e), full_matrices=False)
            capped = np.minimum(s, 1)
            correction = e - root @ (u * capped) @ vh
            rank = np.count_nonzero(s > 1)
            assert np.linalg.matrix_rank(correction, tol=1e-10) == rank
            close(np.log1p(s*s).sum(), increment, atol=1e-11)
            assert (rank + capped @ capped)*np.log(2)/2 <= increment + 1e-11
            stack.append(e)
            g = nxt
        frame = np.hstack([np.sqrt(reg)*np.eye(r*b)] + stack)
        o = random_matrix(r*b, b)
        z = np.linalg.solve(g, o)
        d = frame.conj().T @ z
        close(frame @ d, o, atol=1e-11)
        close(d.conj().T @ d, o.conj().T @ z, atol=1e-11)


def query_derivatives():
    # The last two markers are empty. Test both with the same controlled calls.
    n, b = 7, 3
    basis = np.eye(n)
    x = basis[0]
    response = (basis[1] - 2*basis[2] + basis[4])/np.sqrt(6)
    identity = np.eye(n*b)
    for q in (1, 2, 5):
        gates = [unitary(n*b) for _ in range(q+1)]
        enables = []
        v, prefixes = gates[0], []
        for j in range(q):
            u = unitary(b)[:, :1 + j % b]
            enables.append(u @ u.conj().T)
            prefixes.append(v)
            v = gates[j+1] @ v

        def circuit(w):
            product = gates[0]
            for gate, enable in zip(gates[1:], enables):
                query = identity - np.kron(np.outer(x-w, x-w), enable)
                product = gate @ query @ product
            return product

        def rows(w):
            return np.vstack([np.kron(w, e) @ u for e, u in zip(enables, prefixes)])

        lower = np.kron(np.tril(np.ones((q, q)), -1), np.ones((b, b)))
        pi = rows(x-response)
        h = np.linalg.inv(np.eye(q*b) + lower * (pi @ pi.conj().T))
        close(v - v @ pi.conj().T @ h @ pi, circuit(response), atol=1e-12)
        for marker in basis[-2:]:
            embed = np.kron(marker[:, None], np.eye(b))
            dpi = -rows(marker)
            bi = -dpi @ embed
            dt = lower * (dpi @ pi.conj().T + pi @ dpi.conj().T)
            dh = -h @ dt @ h
            leading = v @ pi.conj().T @ h @ bi
            residual = v @ (dpi.conj().T @ h + pi.conj().T @ dh) @ pi @ embed
            step = 1e-5
            left, right = response*np.cos(step), marker*np.sin(step)
            direct = (circuit(left+right)-circuit(left-right)) @ embed/(2*step)
            close(leading - residual, direct, atol=1e-9, rtol=1e-9)


def difference_and_tags():
    for m in (2, 4, 6):
        nodes = (np.arange(m+1) - m/2)/(2*m)
        coeff = np.array([(-1)**(m-i)*comb(m, i) for i in range(m+1)])
        close(coeff @ np.vander(nodes, m), 0, atol=1e-14)
        close(abs(coeff @ np.sin(.9 + 2*nodes)),
              np.sin(.9)*(2*np.sin(2/(4*m)))**m, atol=2e-14)
        # Inverse expansion with a noncommuting pencil and a rank-one tail.
        size = 2*m + 2
        base = np.eye(size) + .2*contraction(size, size)
        h0 = np.linalg.inv(base)
        small = .13*contraction(size, size)
        full = small + contraction(size, 1) @ contraction(1, size)
        result = np.zeros_like(base)
        for c, t in zip(coeff, nodes):
            ht = np.linalg.inv(base+t*full)
            tail = np.linalg.matrix_power(-t*h0 @ full, m) @ ht
            capped = np.linalg.matrix_power(-t*h0 @ small, m) @ ht
            assert np.linalg.matrix_rank(tail-capped, tol=1e-12) <= m
            result += c*(ht-tail)
        close(result, 0, atol=1e-12)

    # A Hermitian-part test misses nonzero skew leakage on earlier prefixes.
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    tags = [np.kron(x, np.eye(2)), np.kron(z, x), np.kron(z, y), np.kron(z, z)]
    for a in tags:
        for p in tags:
            product = a @ p
            close(product.conj().T @ product, np.eye(4))
            close((product + product.conj().T)/2, np.eye(4) if a is p else 0)


if __name__ == "__main__":
    shell_and_entropy()
    matrix_estimates()
    query_derivatives()
    difference_and_tags()
    print("Shell and entropy, matrix estimates, query derivatives, differences and tags passed.")
