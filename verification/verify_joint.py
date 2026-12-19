"""Finite checks for detached Hopf programs. Run with Python 3 and NumPy.

The sign test evaluates the diagonal phases exactly up to floating-point
roundoff. It does not simulate a query algorithm or prove an asymptotic bound.
"""
from itertools import product
from math import atan, exp, factorial, prod, sqrt

import numpy as np


# A two-level tree. The root split has cosine 3/5 and sine -4/5.
A = np.array([1.0, 0.6, -0.8])
V = np.array([0.53, -0.69, 0.44])  # the unused column norm can go on the root
Y = A * V
DEPTH = 2
M = 2  # number of candidate states in the joint phase test
L = 2  # replicas of each marker within a candidate
B = atan(1 / sqrt(L))
TOL = 1e-11


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=TOL)


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def tensor(factors):
    result = np.ones(1)
    for factor in factors:
        result = np.kron(result, factor)
    return result


def from_y_basis(amplitudes, qubits):
    """Apply the Y eigenbasis change one qubit at a time."""
    basis = np.array([[1, 1], [1j, -1j]]) / sqrt(2)
    state = amplitudes.reshape((2,) * qubits)
    for axis in range(qubits):
        state = np.tensordot(basis, state, axes=(1, axis))
        state = np.moveaxis(state, 0, axis)
    return state.ravel()


def phase_test():
    close(A @ A, DEPTH)
    check(V @ V <= 1, "invalid column")
    qubits = M * len(A) * L
    signs = np.array(list(product([1, -1], repeat=qubits)))
    sums = signs.reshape(-1, M, len(A), L).sum(axis=(1, 3))
    weights = B * A * sums
    norm_sq = np.sum(weights**2, axis=1)
    close(norm_sq.mean(), M * L * B**2 * DEPTH)
    check(norm_sq.mean() <= M * DEPTH, "second moment exceeds budget")

    phases = weights @ V
    exact = from_y_basis(np.exp(1j * phases) / sqrt(len(signs)), qubits)
    one = tensor([np.array([np.cos(B * y), -np.sin(B * y)])
                  for y in Y for _ in range(L)])
    product_error = np.linalg.norm(exact - tensor([one] * M))
    close(product_error, 0)

    # A small radius deliberately leaves nonempty exceptional sectors.
    radius = 1.5 * sqrt(M * DEPTH)
    outside = norm_sq > radius**2
    tail = outside.mean()
    check(0 < tail < 1, "the test must exercise both sides of the cap")
    check(tail <= norm_sq.mean() / radius**2, "Markov bound failed")
    capped = np.exp(1j * np.where(outside, 0.0, phases)) / sqrt(len(signs))
    error = np.linalg.norm(from_y_basis(capped, qubits) - exact)
    check(error <= 2 * sqrt(tail) + TOL, "cap error exceeds norm bound")
    print(f"Product of rotations agrees over {len(signs):,} sign sectors "
          f"(vector error {product_error:.2e}).")
    print(f"Cap excludes {outside.sum()} sectors. Vector error {error:.6f} "
          f"is at most {2 * sqrt(tail):.6f}.")
    return one


def projection_test(one):
    """Keep vacuum and weight one coherently, forgetting no marker label."""
    width = len(A) * L
    # Each column is either the vacuum or a uniform replica superposition.
    embedding = np.zeros((2**width, 1 + len(A)))
    embedding[0, 0] = 1
    for j in range(len(A)):
        for r in range(L):
            embedding[1 << (width - 1 - j * L - r), 1 + j] = 1 / sqrt(L)
    close(embedding.T @ embedding, np.eye(1 + len(A)))
    projected = embedding.T @ one
    coarse = np.array([amp if i.bit_count() <= 1 else 0
                       for i, amp in enumerate(one)])
    close(embedding @ projected, coarse)

    z = sqrt(L) * np.tan(B * Y)
    success = projected @ projected
    close(success, np.prod(np.cos(B * Y)**(2 * L)) * (1 + z @ z))
    check(success >= exp(-2), "coarse projection success is too small")
    check(np.all(np.abs(z) <= np.abs(Y) + TOL), "lost contraction")
    check(np.linalg.norm(z - Y) <= 1 / (3 * L) + TOL, "tangent error")
    state = projected / sqrt(success)
    close(state, np.r_[1, -z] / sqrt(1 + z @ z))
    print(f"Vacuum and weight-one projection succeeds with probability "
          f"{success:.6f}. Column error {np.linalg.norm(z - Y):.6f} "
          f"is at most {1 / (3 * L):.6f}.")

    reflection = np.eye(len(state)) - 2 * np.outer(state, state)
    q = state[0]**2
    scale = 1 / (2 * q)
    close(scale * reflection[1:, 0], z)
    for estimate in [q - 0.01, q + 0.01]:
        scale_estimate = 1 / (2 * np.clip(estimate, 0.5, 1.0))
        error = np.linalg.norm(scale_estimate * reflection[1:, 0] - z)
        check(error <= 2 * abs(estimate - q) + TOL, "attenuation error")
    print("Reflection recovers the column after attenuation. "
          "Both perturbed estimates satisfy the error bound.")
    return state


def occupation_test(state):
    copies = 8
    cutoff = 2 * copies
    mass = mean = tail = 0.0
    kept = total = 0
    for counts in product(range(copies + 1), repeat=len(A)):
        if sum(counts) > copies:
            continue
        occupation = (copies - sum(counts), *counts)
        multiplicity = factorial(copies) // prod(map(factorial, occupation))
        probability = multiplicity * np.prod((state**2)**occupation)
        weight = np.dot(counts, 1 / A**2)
        mass += probability
        mean += weight * probability
        total += 1
        if weight > cutoff + TOL:
            tail += probability
        else:
            kept += 1
    close(mass, 1)
    close(mean, copies * np.dot(state[1:]**2, 1 / A**2))
    check(mean <= copies + TOL, "occupation mean exceeds copy count")
    check(0 < tail <= mean / cutoff + TOL, "occupation tail bound")
    check(0 < kept < total, "the cutoff must exclude some occupations")
    print(f"For {copies} copies, mean weighted occupation is {mean:.6f}. "
          f"The cutoff keeps {kept}/{total} occupations and discards "
          f"probability {tail:.3e}.")


if __name__ == "__main__":
    occupation_test(projection_test(phase_test()))
    print("All finite checks passed.")
