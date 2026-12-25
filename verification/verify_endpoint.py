"""Finite identities behind the live threshold nonattainment proof.

Use the invariant span of the root and the leftmost path markers. A lifted
input has one column per borrowed basis state. The final unitary can leak
out of the clean subspace. No finite example certifies a resource scaling.
"""
from fractions import Fraction
from itertools import product
from math import atan, sqrt, tan

from verify_chain import critical, phase
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq

RNG = np.random.default_rng(20391)
TOL = 3e-12


def probes(beta, amplitude, count):
    """Keep the original optimal middle while reducing the weak energy."""
    z_star, p = critical(beta)
    b = atan(sqrt(z_star*p))
    h = beta**2/4
    energy = h*amplitude**2-b*b
    assert b*b < .004*h and energy > .24*beta**2
    limit = brentq(lambda z: energy/z + atan(tan(b)**2/z) - phase(z),
                   .15*beta**2, .17*beta**2, xtol=1e-19)
    assert limit >= z_star*energy/(h-b*b) - 1e-16

    weak = np.full(count, sqrt(energy/count))
    angles = 2*np.insert(weak, count//2, b)
    t = np.tan(angles/2)
    z = brentq(lambda x: np.arctan(t*t/x).sum() - phase(x),
               .15*beta**2, .17*beta**2, xtol=1e-19)
    assert abs(z-limit) < beta**2/count
    alpha = np.arctan(t*t/z)
    # Sum phases from each end, independently of the chain check.
    phi = np.cumsum(alpha) - np.cumsum(alpha[::-1])[::-1]
    y = t*np.cos(alpha)*np.exp(1j*phi)/sqrt(z)
    scale = np.linalg.norm(y.imag)
    c, s = (1-z*z)/(1+z*z), 2*z/(1+z*z)
    rho = sqrt(z/(1+z*z))/scale
    assert s*rho > .08*beta**3 and c > .99
    assert abs(scale**2 - y.real@y.real - z/(1+z*z)) < TOL
    return angles, y.imag/scale, y.real/scale, c, s, rho


def rotate(frame, slot, angle):
    c, s = np.cos(angle), np.sin(angle)
    frame[[0, slot]] = np.array([[c, -s], [s, c]]) @ frame[[0, slot]]


def columns(rows, count):
    shape = rows, count
    return np.linalg.qr(RNG.normal(size=shape) + 1j*RNG.normal(size=shape))[0]


def inner(x, y):
    return np.vdot(x, y).real/x.shape[1]


def mixed_test(beta, calls, helpers):
    """Select the block using only the prefix rows and clean output."""
    borrowed, count = 2, 8
    side = (2**helpers)*borrowed
    blocks = 4*(calls*2**helpers+1)
    old = 1 + np.arange(blocks)*(1+2*count)
    size = 1 + blocks*(1+2*count)
    basis = np.eye(size)
    identity = np.eye(borrowed)
    clean = np.eye(side)[:, :borrowed]

    def lift(p):
        return np.kron(p[:, None], clean)

    markers = np.kron(basis[:, old], clean)

    # Each root row block extends to a unitary prefix. The final identity
    # circuit is I + L on the whole space with norm(L) below .004.
    roots = [columns(size*side, side).conj().T for _ in range(calls)]
    q = columns(size*side, 13)

    def change(x):
        return np.expm1(.004j)*(q@(q.conj().T@x))

    constraints = np.vstack([row@markers for row in roots] +
                            [change(markers)[:borrowed]])
    kernel = null_space(constraints)
    assert kernel.shape[1] >= 3*blocks*borrowed//4
    projected = markers@kernel@kernel.conj().T
    distances = np.linalg.norm((markers-projected).reshape(
        size*side, blocks, borrowed), axis=(0, 2))/sqrt(borrowed)
    assert distances@distances <= blocks/4 + TOL
    k = np.flatnonzero(distances <= .5+TOL)[-1]
    Z = projected[:, k*borrowed:(k+1)*borrowed]
    assert all(np.linalg.norm(row@Z) < TOL for row in roots)
    assert np.linalg.norm(change(Z)[:borrowed]) < TOL

    delta = beta/16 * np.exp2(np.arange(1, blocks+1)-blocks)
    A = np.cumprod(np.sqrt(1-delta**2))
    u = A[k]*basis[0]
    u[old[:k+1]] = -delta[:k+1]*(A[k]/A[:k+1])
    gamma = inner(lift(u), Z)
    assert gamma <= -.4*delta[k]
    angles, P, f, c, s, rho = probes(beta, A[k], count)
    even = old[k] + np.arange(2, 2*count+1, 2)
    slots = np.insert(even, count//2, even[count//2]-1)
    W, updated = basis.copy(), basis.copy()
    for j, marker in enumerate(old):
        rotate(W, marker, np.arcsin(delta[j]))
        rotate(updated, marker, np.arcsin(delta[j]))
        if j == k:
            for slot, angle in zip(slots, angles):
                rotate(updated, slot, -angle)
    U = W.T@updated
    p, cosine = basis[:, slots]@P, basis[:, slots]@f
    assert np.linalg.norm(U@p-c*p-s*(cosine+rho*u)) < TOL
    assert np.linalg.norm(U.T@p-c*p+s*(cosine-rho*u)) < TOL
    T = U-basis
    assert abs((T@p)@(T@u)+2*s*rho) < TOL

    # Conjugating U by marker signs gives the physical signed products.
    # Average all signs, keeping the same circuit and the same Z throughout.
    TZ = (T@Z.reshape(size, -1)).reshape(Z.shape)
    LZ = change(Z)
    diagonal = np.array([inner(change(lift(basis[i])), lift(basis[i])) for i in slots])
    correction = (P*((U@p)[slots]-c*P))@diagonal
    samples = []
    for signs in product((-1., 1.), repeat=count+1):
        labels = np.ones(size)
        labels[slots] = signs
        LP = change(lift(labels*p))
        TP = lift(labels*(T@p))
        signed_TZ = np.repeat(labels, side)[:, None]*TZ
        DP, DZ = LP-TP, LZ-signed_TZ
        samples.append([inner(TP, signed_TZ), inner(TP, LZ), inner(LP, LZ),
                        inner(DP, DP)-c*inner(LP, LP), inner(LP, LP), inner(DP, DZ)])
    target, output, fixed, cost, R2, mixed = np.mean(samples, axis=0)
    assert abs(target+2*s*rho*gamma) < TOL
    assert abs(output-s*rho*inner(lift(u), LZ)) < TOL
    assert abs(fixed) < TOL and abs(cost-2*(1-c)+2*correction) < TOL
    assert mixed >= (.78*s*rho-1.16*beta*sqrt(R2))*delta[k]-TOL
    return len(samples)


def dyadic_test():
    """Check the interval covariance identity and middle-slot probabilities."""
    m = 14
    levels = m//2
    rows = RNG.normal(size=(2**m, 3))
    rows /= np.linalg.norm(rows, axis=1, keepdims=True)
    weights = np.zeros(2**(m+1))
    for level in range(levels):
        count = 2**(m-level)
        angles, P, f, _, s, _ = probes(1/8, .99999, count)
        v = angles/np.linalg.norm(angles)
        for j in range(2**level):
            even = 2*(j*count + np.arange(count))+1
            slots = np.insert(even, count//2, even[count//2]-1)
            weights[slots] += v*v/(levels*2**level)
        blocks = rows.reshape(2**level, count, 3)
        for profile in (sqrt(count)*P, count*s*P*f):
            h = np.delete(profile, count//2)
            assert abs(h.mean()) < TOL
            direct = np.einsum('i,bij->bj', h, blocks)/count
            total = np.zeros_like(direct)
            for depth in range(m-level):
                nodes = 2**depth
                a = h.reshape(nodes, 2, -1).mean(axis=2)
                b = blocks.reshape(2**level, nodes, 2, -1, 3).mean(axis=3)
                total += np.einsum('i,bij->bj', a[:, 0]-a[:, 1],
                                   b[:, :, 0]-b[:, :, 1])/(4*nodes)
            assert np.max(abs(total-direct)) < TOL
    assert abs(weights.sum()-1) < TOL
    assert weights.max() <= 1/levels and weights[1::2].max() <= 2**(-m)
    return 2**levels-1


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    # After division by beta^3 use beta <= 1/8 and delta <= beta/16.
    F = Fraction
    assert F('2.32')**2/(4*F('.99')) < F('1.37')
    assert F('1.56')*F('.08')-4*F('.32')**2/8-F('1.37')/(8*256) > F('.07')
    draws = sum(mixed_test(*case) for case in [(1/8, 1, 1), (1/16, 2, 0)])
    print(f"{draws} signed interference tests and {dyadic_test()} dyadic intervals passed.")


if __name__ == '__main__':
    main()
