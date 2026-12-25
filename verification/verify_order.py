"""Finite checks of borrowed Pauli tags and real skew generators.

Run with Python 3.11+ and NumPy. No query device is needed.
The first check stores Pauli words as bit masks. The remaining small dense
tests use full joint matrices, without initializing or tracing out any qubit.
These checks do not certify the dimension-independent error estimates.
"""
from itertools import product
from math import sqrt
import numpy as np


def check(actual, expected, tol=3e-13):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=tol)


def op(matrix):
    return np.linalg.norm(matrix, 2)


def comm(left, right):
    return left @ right - right @ left


def pauli_product(*words):
    """Each word is (-1)^p X^x Z^z, with p in {0,1} and bit masks x,z."""
    p = x = z = 0
    for q, a, b in words:
        p ^= q ^ ((z & a).bit_count() & 1)
        x ^= a
        z ^= b
    return p, x, z


def check_pauli_words():
    pairs = orders = 0
    for m, d in [(2, 2), (3, 5), (7, 9), (11, 16)]:
        def E(i, s):
            # Anticommute with the earlier slots (k,t) with k<i and t<s.
            return (0, 1 << (s*m+i),
                    sum(((1 << i)-1) << (m*t) for t in range(s)))

        for i, j in product(range(m), repeat=2):
            p = (0, 1 << i, 0)
            q = (0, 0, sum(1 << k for k in range(j+1, m)))
            assert pauli_product(p, q, p, q) == (int(i > j), 0, 0)
            orders += 1
            # Compute (sum_s E_is E_js)^2 in the real Pauli algebra.
            # Every summand is symmetric since same-slot tags commute.
            terms = []
            for s in range(d):
                ei, ej = E(i, s), E(j, s)
                assert pauli_product(ei, ei) == (0, 0, 0)
                term = pauli_product(ei, ej)
                assert term == pauli_product(ej, ei)
                for other in terms:
                    p1, x1, z1 = pauli_product(term, other)
                    p2, x2, z2 = pauli_product(other, term)
                    assert (x1, z1) == (x2, z2)
                    assert (p1 ^ p2) == int(i != j)
                    pairs += 1
                terms.append(term)
            square = {}
            for u, v in product(terms, repeat=2):
                sign, x, z = pauli_product(u, v)
                square[x, z] = square.get((x, z), 0) + (-1)**sign
            nonzero = {k: v for k, v in square.items() if v}
            assert nonzero == {(0, 0): d*d if i == j else d}
    print(f"Exact Pauli checks passed for {orders} order pairs and "
          f"{pairs} pairs of equality terms.")


def word(x, z, bits):
    """Dense X^x Z^z in a little-endian computational basis."""
    out = np.zeros((1 << bits, 1 << bits))
    for j in range(1 << bits):
        out[j ^ x, j] = (-1)**((z & j).bit_count())
    return out


def two_labels(d):
    # Only E_0s and E_1t with s<t anticommute. This smaller representation
    # has the same relations as the bit-mask construction for two labels.
    return [[word(1 << s if s < d-1 else 0, 0, d-1),
             word(0, (1 << s)-1, d-1)] for s in range(d)]


def star(anchor, column):
    # Full data order is root, spare, then the markers of this chain.
    b = column.shape[1]
    out = np.zeros((2*b+column.shape[0],)*2)
    out[2*b:, anchor*b:(anchor+1)*b] = column
    return out - out.T


def check_stars():
    X, Z = word(1, 0, 1), word(0, 1, 1)
    I = np.eye(2)
    # P_i Q_j P_i Q_j = (-1)^[i>j] I for i,j in {0,1}.
    P, Q = [I, X], [Z, I]
    cases = 0
    worst_root = worst_joint = 0.0
    for d in (2, 3):
        tags = two_labels(d)
        ident = np.eye(1 << (d-1))
        for i, j in product(range(2), repeat=2):
            twirl = sum(row[i] @ row[j] for row in tags) / d
            check(op(twirl), 1.0 if i == j else 1/sqrt(d))
        b = 2 * len(ident)**2
        for r in (np.array([.6, -.8]), np.array([-.45, -.25]),
                  np.array([0., 1.])):
            raw = np.kron(r[:, None], np.eye(b))
            average = np.zeros((4*b, 4*b))
            retained = np.zeros_like(average)
            correction = np.zeros_like(average)
            exact_cross = np.zeros_like(average)
            for s, t in product(range(d), repeat=2):
                A = [np.kron(P[i], np.kron(tags[s][i], ident)) for i in range(2)]
                B = [np.kron(Q[i], np.kron(ident, tags[t][i])) for i in range(2)]
                left = np.vstack([r[i]*A[i] for i in range(2)])
                right = np.vstack([r[i]*B[i] for i in range(2)])
                # Derive a map from root to spare with loop weight L_A.
                LA, LB = raw.T @ left, raw.T @ right
                loop_A = comm(star(0, left), star(1, raw))
                loop_B = comm(star(0, right), star(1, raw))
                check(loop_A[b:2*b, :b], LA)
                check(loop_B[b:2*b, :b], LB)
                once = comm(star(1, left), loop_B)
                check(once, star(0, left @ LB))
                # Swap the data anchors, then concatenate the second loop.
                swap = np.arange(4*b)
                swap[:2*b] = np.r_[b:2*b, :b]
                twice = comm(once[np.ix_(swap, swap)], loop_A)
                U = left @ LB @ LA
                check(twice, star(0, U))
                actual = comm(twice, star(0, right)) / 2
                check(actual[2*b:, 2*b:], (right @ U.T - U @ right.T)/2)
                check(actual[:b, :b], (right.T @ U - U.T @ right)/2)
                average += actual / d**2
                # Independently retain only paths k=i and l=j in
                # (UV^T)_ij = r_i r_j sum_kl r_k^2 r_l^2 A_i B_l A_k B_j.
                kept = np.block([[r[i]**3 * r[j]**3 * (A[i] @ B[j] @ A[i] @ B[j])
                                  for j in range(2)] for i in range(2)])
                retained[2*b:, 2*b:] += (kept.T - kept)/(2*d**2)
                # An asymmetric cross term has three loops and one free
                # endpoint. Form (chi_ji - chi_ij)/2 before taking the skew
                # part. Swapping P and Q reverses the order test.
                for first, last, factor in [(P, Q, -.5), (Q, P, .5)]:
                    a = [np.kron(first[i], np.kron(tags[s][i], ident))
                         for i in range(2)]
                    v = [np.kron(last[i], np.kron(ident, tags[t][i]))
                         for i in range(2)]
                    la = sum(r[i]**2*a[i] for i in range(2))
                    lv = sum(r[j]**2*v[j] for j in range(2))
                    u = raw @ la @ lv @ la
                    end = np.vstack([r[j]*v[j] for j in range(2)])
                    correction += factor*comm(star(0, end), star(0, u))/d**2
                    matched = np.block([
                        [sum(r[k]*r[i]**4*r[j]**3*(a[i] @ v[j] @ a[i] @ v[j])
                             for i in range(2)) for j in range(2)] for k in range(2)])
                    exact_cross[2*b:, 2*b:] += factor*(matched-matched.T)/d**2
            target = np.zeros((4, 4))
            target[3, 2] = (r[0]*r[1])**3
            target[2, 3] = -target[3, 2]
            target = np.kron(target, np.eye(b))
            check(retained, target)
            # Expand the corrected vectors r_i e_i + c r_i^2 r.
            coeff = .37
            corrected = np.diag(r) + coeff*np.outer(r, r**2)
            weights = np.array([[0., -1.], [1., 0.]])*np.outer(r**2, r**2)
            direct = corrected @ weights @ corrected.T
            check((retained + coeff*exact_cross)[2*b:, 2*b:], np.kron(direct, np.eye(b)))
            assert op(correction-exact_cross) <= 2*np.linalg.norm(r)**8/sqrt(d) + 3e-13
            check(average, -average.T)
            check(average[b:2*b, :], np.zeros((b, 4*b)))
            root_error = op(average[:b, :b])
            error = op(average - target)
            # The bound covers the root residue as well as the marker block.
            scale = np.linalg.norm(r)**6 / sqrt(d)
            assert error <= scale + 3e-13
            worst_root = max(worst_root, root_error/scale)
            worst_joint = max(worst_joint, error/scale)
            cases += 1
    print(f"{cases} nested star and corrected wedge tests passed. "
          "Largest star residuals relative to "
          f"the bound were {worst_root:.6g} on the root and "
          f"{worst_joint:.6g} on the joint space.")


def bank(dst, src, block):
    n = len(block)
    temp = np.zeros((3*n, 3*n))
    temp[dst*n:(dst+1)*n, src*n:(src+1)*n] = block
    return temp


def edge(dst, src, block):
    directed = bank(dst, src, block)
    return directed - directed.T


def check_banks():
    # Three data banks suffice to concatenate powers of a real skew matrix.
    # The first bank holds the desired generator. The second holds a copy
    # with opposite sign until conjugations on that bank suppress it.
    rng = np.random.default_rng(1377)
    n, d = 3, 3
    # For three labels omit the unused last X row and the last X column.
    # This leaves four borrowed qubits in this test.
    bits = (n-1)*(d-1)
    b = 1 << bits

    def tag(i, s):
        x = 1 << (s*(n-1)+i) if i < n-1 and s < d-1 else 0
        z = sum(((1 << i)-1) << (t*(n-1)) for t in range(s))
        return word(x, z, bits)

    tags = [[tag(i, s) for i in range(n)] for s in range(d)]
    for i, j in product(range(n), repeat=2):
        avg = sum(tags[s][i] @ tags[s][j].T for s in range(d)) / d
        check(op(avg), 1.0 if i == j else 1/sqrt(d))
    cases = 0
    worst = 0.0
    for _ in range(5):
        M = rng.normal(size=(n, n))
        B = M - M.T
        B *= 0.4 / op(B)
        segment = comm(edge(1, 0, np.eye(n)), bank(0, 0, B))
        check(segment, edge(1, 0, B))
        dest = 1
        for p in range(1, 8):
            if p > 1:
                next_dest = 3-dest
                step = comm(edge(next_dest, dest, np.eye(n)), bank(dest, dest, B))
                segment = comm(step, segment)
                dest = next_dest
            power = np.linalg.matrix_power(B, p)
            check(segment, edge(dest, 0, power))
            if p % 2 == 0:
                continue
            assert dest == 1
            signed = comm(segment, edge(1, 0, np.eye(n))) / 2
            goal = bank(0, 0, power)
            check(signed, goal - bank(1, 1, power))
            total = np.zeros((3*n*b, 3*n*b))
            for s in range(d):
                control = np.eye(3*n*b)
                for i in range(n):
                    block = slice((n+i)*b, (n+i+1)*b)
                    control[block, block] = tags[s][i]
                total += control @ np.kron(signed, np.eye(b)) @ control.T / d
            delta = total - np.kron(goal, np.eye(b))
            check(delta[:n*b, :], np.zeros((n*b, 3*n*b)))
            scale = np.linalg.norm(power, 'fro') / sqrt(d)
            assert op(delta) <= scale + 3e-13
            worst = max(worst, op(delta)/scale)
            cases += 1
    print(f"{cases} bank tests passed through degree 7. Largest residual "
          f"relative to the Frobenius bound was {worst:.6g}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_pauli_words()
    check_stars()
    check_banks()
