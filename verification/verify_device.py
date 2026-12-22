"""Finite checks of the sealed sign device. Run with Python 3 and NumPy.

The dilation tests trace out the program and flags on entangled inputs.
They use ideal matrices and do not estimate a diamond norm or a gate count.
"""
from itertools import product
from math import cos, sin, sqrt

import numpy as np
from numpy.linalg import norm
from verify_hopf_update import tree


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=2e-12)


def routed_labels(n):
    """Check the parity/XOR encoder on every word in the physical register."""
    labels = [0] + [1 << (n-1-j) for j in range(n)]
    for word in range(2**n):
        parity, index = 0, 0
        for j, mask in enumerate(labels[1:]):
            if word & mask:
                parity ^= 1
                index ^= j
        candidate = labels[index+1] if parity else 0
        residual = word ^ candidate
        assert (residual == 0) == (word.bit_count() <= 1)
        assert residual ^ candidate == word
        if not residual:
            assert labels.index(word) == (index+1 if parity else 0)
    return labels


def check_reflection(n, labels, signs):
    """Apply the splitter circuit on all columns, including multiple excitations."""
    circuit = np.eye(2**n)
    width = 1
    while width < n:
        for j in range(width):
            left, right = labels[1+j], labels[1+j+width]
            words = np.arange(2**n)
            i = words[((words & left) != 0) & ((words & right) == 0)]
            k = i ^ left ^ right
            circuit[i], circuit[k] = ((circuit[i]+circuit[k])/sqrt(2),
                                      (circuit[i]-circuit[k])/sqrt(2))
        width *= 2
    for mask, sign in zip(labels[1:], signs):
        circuit[(np.arange(2**n) & mask) != 0] *= sign
    swapped = circuit.copy()
    swapped[:, [0, labels[1]]] = swapped[:, [labels[1], 0]]
    difference = np.zeros(2**n)
    difference[labels] = np.r_[1., -np.array(signs)/sqrt(n)]
    close(swapped @ circuit.T, np.eye(2**n)-np.outer(difference, difference))


def frame(y, beta):
    """Evaluate the closed form on the vacuum and all single excitations."""
    n = len(y)
    a, c = sin(beta/sqrt(n)), cos(beta/sqrt(n))
    j = np.arange(n)
    gap = j[:, None] - j[None, :]
    lower = (gap > 0) * c**np.maximum(gap-1, 0)
    u = np.empty((n+1, n+1))
    u[0, 0] = c**n
    u[1:, 0] = -sqrt(n)*a*c**j*y
    u[0, 1:] = sqrt(n)*a*c**j[::-1]*y
    u[1:, 1:] = c*np.eye(n) - n*a*a*lower*np.outer(y, y)
    return u


def prepare(oracle, beta, target):
    """One controlled call, parity erasure, then the three-call construction."""
    d = len(oracle)
    n = d-1
    prep = np.block([[np.eye(d), np.eye(d)], [oracle, -oracle]])/sqrt(2)
    rows = np.arange(2*d)
    rows[1:d], rows[d+1:] = np.arange(d+1, 2*d), np.arange(1, d)
    prep = prep[rows]
    optimum = prep[:, d]
    close(optimum[d:], 0)
    close(optimum[:d] @ oracle @ optimum[:d], -1.)

    a, c = sin(beta/sqrt(n)), cos(beta/sqrt(n))
    weights = np.r_[c**n, -sqrt(n)*a*c**np.arange(n)]/sqrt(2)
    good = np.diag(np.tile(weights, 2))
    bad = np.diag(np.sqrt(1-np.diag(good)**2))
    unitary = np.block([[good, -bad], [bad, good]]) @ np.kron(np.eye(2), prep)
    state = unitary[:, 0].copy()
    close(state[:d], target/2)
    close(state[d:2*d], 0)
    state[:2*d] *= -1
    state = unitary.T @ state
    state[1:] *= -1
    state = unitary @ state
    close(state[d:], 0)
    close(state[:d], target)


def device_suite(rng):
    count = 0
    for n in (4, 8, 32):
        if n <= 8:
            labels = routed_labels(n)
            _, _, _, tangents, incoming = tree(n, np.zeros(2**n-1))
        patterns = product((-1, 1), repeat=n) if n == 4 else rng.choice([-1, 1], (3, n))
        for signs, sigma, beta in product(patterns, (-1, 1), (1/64, 1/8)):
            w = np.r_[1., -np.asarray(signs)/sqrt(n)]
            oracle = sigma*(np.eye(n+1)-np.outer(w, w))
            close(oracle @ oracle, np.eye(n+1))
            y = oracle[1:, 0]
            u = frame(y, beta)
            ordered = np.eye(n+1)
            for j, angle in enumerate(-beta*y, 1):
                c, a = cos(angle), sin(angle)
                ordered[[0, j]] = np.array([[c, -a], [a, c]]) @ ordered[[0, j]]
            close(ordered, u)
            if n <= 8:
                if sigma == 1 and beta == 1/8:
                    check_reflection(n, labels, signs)
                response = np.zeros(2**n)
                response[labels] = oracle[:, 0]
                angles = -beta*incoming*(tangents.T @ response)
                routed = np.eye(2**n)
                routed[np.ix_(labels, labels)] = u
                close(tree(n, angles)[0], routed)
                count += 1
            psi = u[:, 0]
            assert psi @ oracle @ psi <= -1.8*beta
            assert min(abs(psi[0]*psi[1:])) >= .97*beta/sqrt(n)
            prepare(oracle, beta, psi)
    print(f'{count} full physical frames, routing and one- and three-call tests passed')


def processor(y, beta, m, rng):
    """Construct the normalized signal block on data and m program copies."""
    n = len(y)
    d, size = n+1, (n+1)**m
    a, c = sin(beta/sqrt(n)), cos(beta/sqrt(n))
    chi = np.r_[1., y]/sqrt(2)
    program = np.ones(1)
    for _ in range(m):
        program = np.kron(program, chi)
    embed = np.kron(np.eye(d), program[:, None])
    block = np.kron(np.diag([c**n]+[c]*n), np.eye(size))/2
    v = []
    for j in range(n):
        lowering = np.zeros((d, d))
        lowering[0, j+1] = 1
        v.append(sum(np.kron(np.kron(np.eye(d**r), lowering), np.eye(d**(m-1-r)))
                     for r in range(m))/m)
        row = slice((j+1)*size, (j+2)*size)
        block[row, :size] = -sqrt(n)*a*c**j*v[j]
        block[:size, row] = sqrt(n)*a*c**(n-1-j)*v[j].T
        for l in range(j):
            col = slice((l+1)*size, (l+2)*size)
            block[row, col] = -2*n*a*a*c**(j-l-1)*(v[l].T @ v[j])
    target = frame(y, beta)
    # Same-slot contraction contributes twice a distinct-slot mean. Reversal loses it.
    close((embed.T @ block @ embed)[2, 1], (1+1/m)*target[2, 1]/2)
    delta = block - np.kron(target/2, np.eye(size))
    assert max(norm(delta @ embed, 2), norm(delta.T @ embed, 2)) <= (2*beta+4*beta**2)/sqrt(m)
    assert norm(embed.T @ delta @ embed, 2) <= 2*beta**2/m

    left, values, right = np.linalg.svd(block)
    complement = np.sqrt(1-values**2)
    dilation = np.block([[block, (left*complement) @ left.T],
                         [(right.T*complement) @ right, -block.T]])
    close(dilation.T @ dilation, np.eye(len(dilation)))
    flip = np.diag(np.repeat([1, -1], d*size))
    amplified = -dilation @ flip @ dilation.T @ flip @ dilation
    close(amplified[:d*size, :d*size], 3*block-4*block @ block.T @ block)
    output = amplified[:, :d*size] @ embed
    assert norm(embed.T @ output[:d*size] - target, 2) <= 62*beta**2/m

    probe = rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))
    probe /= norm(probe)
    joint = (output @ probe).reshape(2, d, size, d)  # flag, data, program, reference
    reduced = joint.transpose(1, 3, 0, 2).reshape(d*d, -1)
    ideal = (target @ probe).reshape(-1, 1)
    error = norm(reduced @ reduced.conj().T - ideal @ ideal.conj().T, 'nuc')
    assert error <= 248*beta**2/m
    return m*error/beta**2


if __name__ == '__main__':
    rng = np.random.default_rng(84910)
    device_suite(rng)
    errors = [processor(rng.choice([-1, 1], n)/sqrt(n), beta, m, rng)
              for n, m in [(4, 1), (4, 2), (8, 1)] for beta in (1/8, 1/16, 1/64)
              for _ in range(4)]
    print(f'{len(errors)} amplified dilations, max scaled probe trace norm {max(errors):.4f}')
