"""Finite checks of the shared-program compiler. Run with Python 3 and NumPy."""
from math import comb, factorial

import numpy as np
from numpy.linalg import norm


BETA, KAPPA, ALPHA = 1/8, 9/8, 1/np.sin(np.pi/14)
Y = np.array([.6, -.8])


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-12)


def direct(m):
    """Occupations of two markers and m-i-j reference symbols. Here ||y||=1."""
    basis = [(i, j) for i in range(m+1) for j in range(m+1-i)]
    index = {x: r for r, x in enumerate(basis)}
    psi = np.zeros(len(basis))
    c = np.zeros((2, len(basis), len(basis)))
    for r, (i, j) in enumerate(basis):
        psi[r] = np.sqrt(comb(m, i)*comb(m-i, j)/2**m) * Y[0]**i * Y[1]**j
        for a, count in enumerate((i, j)):
            if count:
                dest = (i-1, j) if a == 0 else (i, j-1)
                c[a, index[dest], r] = 2*np.sqrt(count*(m-i-j+1))/m
    close(psi @ psi, 1)
    close(psi @ c @ psi, Y)
    size = norm(np.vstack(c), 2)
    close(size, 2*np.sqrt(((m+1)//2)*((m+2)//2))/m)
    assert size <= KAPPA
    centered = c - Y[:, None, None]*np.eye(len(basis))
    close(norm(centered @ psi)**2, 1/m)
    adj = psi @ centered
    close(adj @ adj.T, (2*np.eye(2)-np.outer(Y, Y))/m)
    return psi, c


def block(c, degree=10):
    """Old zero tree on the root and two all-left markers. BE=0 and THT=0."""
    v, w = c/KAPPA
    eye = np.eye(len(v))
    z = np.zeros_like(v)
    left = np.block([[v.conj().T, w.conj().T, z, z], [z, z, eye, z], [z, z, z, eye]])
    t = np.zeros((4*len(v),)*2, dtype=c.dtype)
    t[len(v):2*len(v), :len(v)] = v.conj().T @ w  # append j, then remove k
    d = np.block([[v, z], [z, w]])
    zero = np.zeros_like(d)
    terms = []
    for k in range(1, degree+1):
        coeff = (-BETA*KAPPA)**k * (-1)**(k//2) / factorial(k)
        p = coeff*np.linalg.matrix_power(d, k-1 if k % 2 else k-2)
        terms.append(np.block([[zero, -p], [p, zero]]) if k % 2 else
                     np.block([[p, zero], [zero, p @ d @ d]]))
    middle = sum(terms)
    for i, term in enumerate(terms[:-1], 1):
        middle += term @ t @ sum(terms[:-i])  # H + HTH through total degree
    return (np.eye(len(left)) + left @ middle @ left.conj().T)/ALPHA


def polynomial(a, gram):
    eye = np.eye(len(a))
    return (7*eye + gram @ (-56*eye + gram @ (112*eye - 64*gram))) @ a


def check_amplification():
    # Distinct noncommuting components, with a complex phase to exercise adjoints.
    c = np.array([[[0, .6j], [.6j, 0]], [[.5, 0], [0, -.5]]])
    a = block(c)
    # The 2 <- 1 block uses only HTH. Here C_1^2=-.36 I and C_2^2=.25 I.
    factor = -np.sinh(.6*BETA)*np.sin(.5*BETA)/(.6*.5*ALPHA)
    close(a[4:, 2:4], factor * c[0].conj().T @ c[1])
    n = len(a)
    x, y = a @ a.conj().T, a.conj().T @ a

    def defect(gram):
        vals, vecs = np.linalg.eigh(np.eye(n)-gram)
        return (vecs*np.sqrt(vals)) @ vecs.conj().T

    u = np.block([[a, defect(x)], [defect(y), -a.conj().T]])
    close(u.conj().T @ u, np.eye(2*n))
    s = np.diag(np.repeat([-1, 1], n))
    actual = (np.linalg.matrix_power(-u @ s @ u.conj().T @ s, 3) @ u)[:n, :n]
    close(actual, polynomial(a, x))
    wrong = norm(actual-polynomial(a, y), 2)
    assert wrong > 1e-5
    print(f'Explicit amplification agrees, reversed Gram order error {wrong:.3g}')


def check_reuse():
    target = np.eye(3)
    for j, theta in enumerate(-BETA*Y, 1):
        c, s = np.cos(theta), np.sin(theta)
        target[[0, j]] = np.array([[c, -s], [s, c]]) @ target[[0, j]]
    close(ALPHA*block(Y[:, None, None]), target)
    for m in (8, 11):
        psi, c = direct(m)
        a = block(c)
        b = polynomial(a, a @ a.T)
        j = np.kron(np.eye(3), psi[:, None])
        one = j.T @ b @ j
        shared = j.T @ b @ b @ b @ j
        err = norm(shared - target @ target @ target, 2)
        gap = norm(shared - one @ one @ one, 2)
        assert err < .2/m and gap > .001/m
        print(f'm={m}, three-use projected error {err:.3g}, reset gap {gap:.3g}')


if __name__ == '__main__':
    check_amplification()
    check_reuse()
