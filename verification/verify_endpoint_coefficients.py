"""Exact integer checks for comparison words, the reverse sweep and capacity.
No floating-point evaluation or circuit simulation is used in this script.
"""
from math import comb
import itertools

import numpy as np


def powers(a, degree):
    out = [np.eye(len(a), dtype=object)]
    for _ in range(degree):
        out.append(out[-1] @ a)
    return out


def derivatives(generators, degree):
    """Derivatives at zero of the product of exp(t A), including factorials."""
    n = len(generators[0])
    current = powers(np.zeros((n, n), dtype=object), degree)
    for a in generators:
        e = powers(a, degree)
        current = [sum(comb(r, j) * (current[j] @ e[r-j]) for j in range(r+1))
                   for r in range(degree+1)]
    return current


def check_comparison():
    # Five bin indices, four occupied. Earlier inputs reappear in different batches.
    labels = [0, 0, 1, 3, 3, 4]
    n = len(labels)
    matrices = [np.zeros((n, n), dtype=object) for _ in range(5)]
    for i, j in itertools.combinations(range(n), 2):
        k = max(labels[i], labels[j])
        matrices[k][i, j] = (-1)**(i+j)*(1+(2*i+j) % 5)
        matrices[k][j, i] = -matrices[k][i, j]
    full = sum(matrices)
    A = abs(full)
    degree = 7
    envelope = powers(A, degree)
    count = 0
    # Every assignment of five bins to three named batches.
    for schedule in itertools.product(range(3), repeat=5):
        batches = [np.zeros_like(full) for _ in range(3)]
        for place, block in zip(schedule, matrices):
            batches[place] += block
        assert np.array_equal(sum(map(abs, batches)), A)
        assert sum(np.sum(f*f) for f in batches) == np.sum(full*full)
        coeff = derivatives(batches, degree)
        assert np.array_equal(coeff[1], full)
        factorial = 1
        for r in range(2, degree+1):
            factorial *= r
            assert np.all(abs(coeff[r]) <= factorial*envelope[r])
        count += 1
    # A split retaining only pairs inside a batch omits necessary entries.
    diagonal = full.copy()
    for i in range(n):
        for j in range(n):
            if labels[i]//2 != labels[j]//2:
                diagonal[i, j] = 0
    assert np.any(diagonal != full)
    print(f"{count} exact assignments: entrywise envelope through degree {degree} passed.")


def check_symmetric():
    # Nonparallel root rotations with nested supports, clearing factors of 1/2.
    mats = []
    for v in ([0, 2, 0, 0], [0, 1, -3, 0], [0, 3, -2, 1]):
        a = np.zeros((4, 4), dtype=object)
        a[:, 0] = v
        mats.append(a-a.T)
    ref = powers(2*sum(mats), 3)
    for perm in itertools.permutations(mats):
        sym = derivatives(perm+perm[::-1], 3)
        one_way = derivatives([2*a for a in perm], 3)
        for r in (0, 1, 2):
            assert np.array_equal(sym[r], ref[r])
        assert np.any(one_way[2] != ref[2])
        # Cubic error can be genuine, even when the quadratic term cancels.
        assert np.any(sym[3] != ref[3])
    print("All six anchor orders passed. One-way sweeps had nonzero quadratic error.")


def check_capacity():
    count = 0
    for B, C, a in itertools.product(
            [1, 2, 5, 64, 1025, 2**70+3], [1, 7, 129, 2**35+1], range(115)):
        dim = 2**a
        if dim < C:
            # Zero-helper fallback: O(B) <= O(C B/dim).
            assert B*dim < C*B
        else:
            b = min(B, dim//C)
            batches = (B+b-1)//b
            assert 1 <= b <= B and C*b <= dim
            assert (batches-1)*dim <= 2*C*B
        count += 1
    print(f"{count} integer capacity choices passed.")


if __name__ == "__main__":
    check_comparison()
    check_symmetric()
    check_capacity()
