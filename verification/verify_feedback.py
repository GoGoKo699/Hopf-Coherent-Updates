"""Exact phase-test certificate and exhaustive small ideal-circuit checks.

Run with OPENBLAS_NUM_THREADS=1 python3 verification/verify_feedback.py.
Finite matrix checks do not prove the asymptotic resource bounds.
"""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, sqrt, tan

import numpy as np

from verify_hopf_update import tree


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-12, rtol=3e-12)


def certificate():
    """Lower Taylor polynomials on [0, pi/2], rounding down after each step."""
    def down(value):
        return Q((100000*value)//1, 100000)

    a, g = Q(0), Q('0.70710')
    assert 2*g*g < 1 < 2*(g+Q('0.00001'))**2
    bounds = []
    for t in range(17):
        assert 0 <= a < Q('0.785') and 0 <= g <= 1
        x = 2*a
        s = x - x**3/6 + x**5/120 - x**7/5040
        c = 1 - x**2/2 + x**4/24 - x**6/720
        assert 0 <= s <= 1 and 0 <= c <= 1
        bounds.append(down((1+g*s)/2))
        if t < 16:
            a, g = down(a+g*c/8), down(g+Q(15, 256)*s*(1-Q(t*t, 512))*(1-g*g))
    assert (a, g) == (Q('0.75411'), Q('0.89716'))
    assert (bounds[8], bounds[16]) == (Q('0.86839'), Q('0.94765'))
    print('Rational win bounds at steps 8 and 16: 0.86839, 0.94765')
    return np.array(bounds, dtype=float)


def trajectory(m):
    """Compute the sign-independent path and its partial derivatives."""
    alpha, phi = 0., np.zeros(m)
    for t in range(17):
        assert np.all(phi >= 0) and max(phi) <= t/(16*sqrt(2*m))+1e-12
        c, s = np.cos(phi), np.sin(phi)
        prefix = np.r_[1., np.cumprod(c)]
        g, dg = 1/sqrt(2), np.empty(m)
        for i in reversed(range(m)):
            dg[i] = prefix[i]*(c[i]/sqrt(2*m)-s[i]*g)
            g = c[i]*g+s[i]/sqrt(2*m)
        yield (cos(alpha)*prefix[-1], -sin(alpha), cos(alpha)*prefix[:-1]*s,
               2*cos(2*alpha)*g, -sin(2*alpha)*dg)
        if t < 16:
            phi += sin(2*alpha)*dg/16
            alpha += cos(2*alpha)*g/8


def prepare(oracle, address, data, c0, ca, ci, target):
    """After the address read, use one call directly or three with amplification."""
    d = len(oracle)
    eye = np.eye(d)
    prep = np.block([[eye, eye], [oracle, -oracle]])/sqrt(2)
    rows = np.arange(2*d)
    rows[rows % d != address] ^= d  # erase the branch on the supported input
    prep = prep[rows]
    direct = prep[:, d+address]
    close(direct[d:], 0)
    close(direct[:d], (eye[address]-oracle[:, address])/sqrt(2))
    weights = np.zeros(d)
    weights[0], weights[address], weights[data] = c0, ca/sqrt(2), sqrt(len(data))*ci
    assert max(abs(weights)) <= 1
    keep = np.diag(np.tile(weights, 2))
    reject = np.diag(np.sqrt(1-np.diag(keep)**2))
    unitary = np.block([[keep, -reject], [reject, keep]]) @ np.kron(np.eye(2), prep)
    state = unitary[:, address].copy()
    close(state[:2*d], np.r_[target/2, np.zeros(d)])
    state[:2*d] *= -1
    state = -unitary.T @ state
    state[address] *= -1
    close(unitary @ state, np.r_[target, np.zeros(3*d)])
    return direct[:d]


def exhaustive(m, bounds):
    n = 3*m
    eye = np.eye(2**n)
    ad, data, spectator = np.split(1 << np.arange(n-1, -1, -1), 3)
    z = np.array([(-1)**(k >> (n-m)).bit_count() for k in range(2**n)])
    path, scores = list(trajectory(m)), []
    p0 = (1+1/sqrt(2))/2
    for j, address in enumerate(ad):
        x, a, b = eye[0], eye[address], eye[spectator[j]]
        p, q = (a+b)/sqrt(2), (a-b)/sqrt(2)
        mean_loss = np.zeros_like(eye)
        for signs in product((-1, 1), repeat=m):
            v = signs @ eye[data]/sqrt(m)
            oracle = eye-np.outer(x-p, x-p)-np.outer(v-q, v-q)
            close(oracle.T @ oracle, eye)
            close(oracle @ x, p)
            close(-z*(oracle @ (z*x)), q)
            loss = (oracle-z[:, None]*oracle*z[None, :])/2
            close(loss, (np.outer(a, x+v)+np.outer(x+v, a))/sqrt(2))
            mean_loss += loss/2**m
            angles = np.zeros(2**n-1)
            for t, (c0, ca, ci, ga, gi) in enumerate(path):
                frame, _, _, tangents, incoming = tree(n, angles)
                root = frame[:, 0]
                close(root, c0*x+ca*a+(ci*signs) @ eye[data])
                grad = 2*incoming*(tangents.T @ (loss @ root))
                expected = np.zeros_like(grad)
                expected[2**j-1] = ga
                expected[2**np.arange(m, 2*m)-1] = gi*signs
                close(grad, expected)
                win = (2-root @ oracle @ root+(z*root) @ oracle @ (z*root))/4
                assert win >= bounds[t]
                if t == 1:
                    first = frame
                if t < 16:
                    angles -= grad/16
            scores.append(win)
            direct = prepare(oracle, address, data, c0, ca, ci, root)
            close(loss @ direct, -direct)
            if signs != signs[::-1]:  # reversing data signs must fail the test
                wrong = c0*x+ca*a+(ci*signs[::-1]) @ eye[data]
                assert (1-wrong @ loss @ wrong)/2 < p0
            # Only the first updated frame supplies the filtered responses.
            alpha = 1/(8*sqrt(2))
            response = oracle @ first[:, 0]
            close(response, cos(alpha)*p-sin(alpha)*(x+v)/sqrt(2))
            block = tan(alpha)*np.outer(c0*x+ca*a, p)
            block[data, data] = -sqrt(2*m)*ci
            assert np.linalg.norm(block, 2) <= 1+1e-12
            close(block @ response, sin(alpha)*root)
            record = np.r_[x, first.T @ response]/sqrt(2)
            close(block @ (first @ record[len(x):]), sin(alpha)*root/sqrt(2))
            fallback = (x-a)/sqrt(2)
            close((1-fallback @ loss @ fallback)/2, p0)
            # Direct calls always give the response. A record gives it half the time.
            for reads, tries, branch, budget in [(1, 400, 1., 401), (12, 800, .5, 812)]:
                found = 1-(1-branch)**reads
                miss = (1-branch*sin(alpha)**2)**tries
                assert miss < .05 and reads+tries == budget
                assert found*((1-miss)*bounds[-1]+miss*p0) > .94
        close(np.linalg.eigvalsh(mean_loss)[0], -1/sqrt(2))
    close(scores, scores[0])
    print(f'm={m}, {len(scores)} full instances, final win {min(scores):.9f}')


if __name__ == '__main__':
    lower = certificate()
    for size in (1, 2):
        exhaustive(size, lower)
    print('Full gradients, four- and two-call states, 401 calls and 812 records passed.')
