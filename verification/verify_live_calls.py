"""Tests of the live call bound. Large widths use rational inequalities only."""
from fractions import Fraction
from itertools import product
from math import isqrt, pi, sin, sqrt

import numpy as np
from numpy.linalg import norm
from scipy.linalg import null_space, orth

from verify_hopf_update import tree
from verify_initialization import near, random_unitary


def certificates():
    """Round the signal down and the finite loss up at m=32 and beta=1/8."""
    def root(n, upper=False):
        return Fraction(isqrt(n * 10**12) + int(upper), 10**6)

    # sin(sqrt(2)/64) >= (sqrt(2)/64) * c, also valid in the cutoff test.
    c = 1 - Fraction(1, 12288)
    assert 17 * c**2 > 16
    assert Fraction(1, 4) - Fraction(1, 4)**3 / 6 > Fraction(2, 64)
    # Calls, upper bound on rho, sufficient chain length, control convention.
    for q, r, length, mode in ((6, 12, 19000, 'arbitrary'),
                                (7, 14, 54000, 'arbitrary'),
                                (8, 14, 70000, 'mixed'),
                                (15, 15, 500000, 'all controlled')):
        assert r == {'arbitrary': 2*q, 'mixed': 2*q-2, 'all controlled': q}[mode]
        signal = root(32-r) * c / 256
        loss = (q*root(2, True) + 2*q*q)*root(r, True) / (8*length)
        assert signal - loss > Fraction(1, 64)
        digits = int((signal - loss) * 10**9)  # Truncate the positive bound down.
        print(f'{mode}, {q} calls, n >= {length+5}, error >= 0.{digits:09d}')


def example(h, length):
    n = h + length
    theta = np.zeros(2**n - 1)
    theta[:2**h - 1] = pi/4
    W, _, _, tangents, incoming = tree(n, theta)

    def updated(oracle):
        delta = -incoming * (tangents.T @ (oracle @ W[:, 0])) / 8
        return tree(n, theta + delta)[0]

    return W, updated


def swap(x, y):
    return np.eye(len(x)) - np.outer(x-y, x-y)


def targets():
    """Recompute every angle, then compare every column with one plane rotation."""
    count = 0
    for h, length in ((1, 3), (2, 3), (3, 3), (5, 2)):
        W, updated = example(h, length)
        psi = W[:, 0]
        basis = np.eye(len(W))
        for i, ell, sign in product(range(2**h), range(length), (-1, 1)):
            left = i << length
            right = left + (1 << ell)
            oracle = swap(psi, sign*basis[right])
            near(oracle @ psi, sign*basis[right])
            near(oracle @ oracle, basis)
            angle = -sign/(8*sqrt(2**h))
            c, s = np.cos(angle), sin(angle)
            exact = W.copy()
            exact[[left, right]] = np.array([[c, -s], [s, c]]) @ W[[left, right]]
            near(updated(oracle), exact)
            count += 1
    assert count == 212
    print(count, 'signed full-frame targets passed.')


def physical(oracle, gates, enables, inputs):
    """Apply the forward circuit directly in port and side coordinates."""
    state = gates[0] @ inputs
    for gate, E in zip(gates[1:], enables, strict=True):
        change = np.kron(oracle - np.eye(len(oracle)), E @ E.conj().T)
        state = gate @ (state + change @ state)
    return state


def controls():
    W, updated = example(2, 1)
    size = len(W)
    O = swap(W[:, 0], W[:, size//2])
    relative = updated(O).T @ updated(-O)
    near(norm(relative - relative.T, 2)/2, sin(1/4))
    # One borrowed qubit and one initialized helper. Move the single
    # controlled call through all four slots, then use bare calls only.
    J = np.kron(np.eye(size), np.eye(4)[:, :2])
    gates = [random_unitary(4*size) for _ in range(5)]
    for pos in range(5):
        enables = [np.eye(4)[:, :2 if t == pos else 4] for t in range(4)]
        plus, minus = (physical(s*O, gates, enables, J) for s in (1, -1))
        overlap = plus.conj().T @ minus
        near(overlap, overlap.conj().T)
        assert norm(overlap - np.kron(relative, np.eye(2)), 2) >= sin(1/4) - 1e-12
    print('Root sign and compressed Hermiticity passed.')


def circuit(h, B, ranks, repeat=False):
    """Compare physical circuits with the kernel and signed trace calculation."""
    length, m, side, q = 2, 2**h, 2*B, len(ranks)
    W, updated = example(h, length)
    size, psi = len(W), W[:, 0]
    J = np.kron(np.eye(size), np.eye(side)[:, :B])
    C = J @ np.kron(W.T[:, ::2**length], np.eye(B))
    I = np.eye(size*side)
    gates = [random_unitary(len(I)) for _ in range(q+1)]
    enables = [random_unitary(side)[:, :r] for r in ranks]
    if repeat:  # Same prefix and enabled space, making the rank bound strict.
        gates[1] = I
        enables[1] = enables[0]

    V, prefixes = I, []
    for gate in gates:
        V = gate @ V
        prefixes.append(V.conj().T)

    def pullback(v):
        return [prefixes[t] @ np.kron(v[:, None], E) for t, E in enumerate(enables)]

    X = pullback(psi)
    basis = orth(np.hstack(X))
    d = basis.shape[1]
    R = basis @ basis.conj().T
    F = I - 2*R
    kernel = C @ null_space(basis.conj().T @ C)
    k = kernel.shape[1]
    assert d <= sum(ranks) < m*B and k >= m*B-d
    if repeat:
        assert d < sum(ranks)
    H = kernel @ (kernel.conj().T @ C)
    near(basis.conj().T @ H, 0)
    near(norm(H)**2, k)
    col = norm(H, axis=0).argmax()
    u = H[:, col] / norm(H[:, col])
    assert abs(np.vdot(C[:, col], u))**2 >= k/(m*B) - 1e-12

    actual_sum = ideal_sum = 0j
    first = np.zeros(q)
    second = np.zeros(q)
    weight = []
    for i, ell in product(range(m), range(length)):
        block = slice(i*B, (i+1)*B)
        Hi = H[:, block]
        z = np.eye(size)[(i << length) + (1 << ell)]
        Z = pullback(z)
        out = J @ np.kron(z[:, None], np.eye(B))
        Y = V.conj().T @ out
        oracles = [swap(psi, sign*z) for sign in (1, -1)]
        plus, minus = (physical(O, gates, enables, Hi) for O in oracles)
        odd = out.conj().T @ (plus-minus)/2
        actual_sum += np.trace(odd)
        target = (updated(oracles[0]) - updated(oracles[1]))/2
        ideal = out.conj().T @ J @ np.kron(target, np.eye(B)) @ J.T @ Hi
        near(ideal, -sin(1/(8*sqrt(m))) * C[:, block].T @ Hi)
        ideal_sum += np.trace(ideal)
        if i == col // B:
            mass = sum(norm(zj.conj().T @ u)**2 for zj in Z)
            weight.append(mass)
            near(norm(np.kron(target, np.eye(B)) @ J.T @ u),
                 sin(1/(8*sqrt(m)))*norm(C[:, block].T @ u))
            for O in oracles:
                assert norm(physical(O, gates, enables, u) - V @ u) <= sqrt(2*q*mass) + 1e-11

        Sp = Sm = I
        total = np.zeros_like(odd)
        for t in reversed(range(q)):
            x, zt = X[t], Z[t]
            M = Y.conj().T @ (Sp @ (x-zt) + Sm @ (x+zt))/2
            D = zt.conj().T @ Hi
            total += M @ D
            first[t] += norm(M)**2
            second[t] += norm(D)**2
            cap = sqrt(2)*norm(R @ Y) + norm(R @ zt)
            cap += 2*sqrt(2)*sum(norm(R @ w) for w in Z[t+1:])
            assert norm(M) <= cap + 1e-11
            Qp = I - (x-zt) @ (x-zt).conj().T
            Qm = I - (x+zt) @ (x+zt).conj().T
            assert norm(Qm - F @ Qp @ F) <= 4*norm(R @ zt) + 1e-11
            Sp, Sm = Sp @ Qp, Sm @ Qm
        near(total, odd)
    assert min(weight) <= q/length + 1e-12
    near(ideal_sum, -length*k*sin(1/(8*sqrt(m))))
    assert np.all(second <= k + 1e-10)
    cap = (q + sqrt(2)*q*q)*sqrt(d*k)
    assert abs(actual_sum) <= np.sqrt(first*second).sum() + 1e-10 <= cap + 2e-10


if __name__ == '__main__':
    certificates()
    targets()
    controls()
    for b in (1, 2):
        for slots in ([2*b], [b, 2*b], [b, b, b]):
            circuit(2, b, slots)
    circuit(2, 2, [1, 3, 1])
    circuit(2, 2, [2, 2, 2], repeat=True)
    circuit(3, 2, [2]*6)
    print('Nine circuits passed the kernel, hybrid and signed trace checks.')
