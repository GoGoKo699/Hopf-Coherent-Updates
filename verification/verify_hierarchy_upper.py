"""Finite checks of the signed tree cuts, conjugate exchange and stored columns."""
from functools import reduce
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.linalg import norm

from verify_hopf_update import tree

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")


rng = np.random.default_rng(152186)


def random_array(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def cells(mass, limit):
    """Pack whole atoms, keeping every heavy atom alone."""
    start, total = 0, 0.
    for i, p in enumerate(mass):
        if total+p > limit and i > start:
            yield slice(start, i)
            start, total = i, 0.
        total += p
    yield slice(start, len(mass))


def signed_trees():
    cases = zero = negative = 0
    worst = loss = 0.
    beta = 1/8
    for n in range(1, 6):
        d = 1 << n
        nodes = np.arange(1, d)
        levels = np.floor(np.log2(nodes)).astype(int)
        width = d >> levels
        below = (np.arange(d)//width[:, None]) == (nodes-(1 << levels))[:, None]
        for trial in range(24):
            theta = rng.uniform(-np.pi, np.pi, d-1)
            if trial % 4 == 0:
                theta[::3] = 0.
            W, P, S, E, a = tree(n, theta)
            zero += np.count_nonzero(a == 0)
            negative += np.count_nonzero(a < 0)
            # A compressed Hermitian reflection need not be real or unitary.
            Q = np.linalg.qr(random_array((2*d, 2*d)))[0][:d]
            U = (Q*np.tile([1, -1], d))@Q.conj().T
            psi = W[:, 0]
            r = E.T@U.real@psi
            r[rng.integers(0, 2, size=d-1) == 0] = 0
            y = a*r
            target = tree(n, theta-beta*y)[0]
            B = np.outer(r, psi)*below
            assert norm(B-y[:, None]*S.T) < 1e-12
            gram = B@B.T
            R = gram*(levels[:, None] > levels)
            f = -beta*np.sinc(beta*y/np.pi)
            h = -.5*beta**2*np.sinc(.5*beta*y/np.pi)**2
            H = np.block([[np.diag(h), -np.diag(f)], [np.diag(f), np.diag(h*y*y)]])
            T = np.zeros_like(H)
            T[:d-1] = np.hstack([R, B@E])
            assert norm(T@H, 2) <= np.sqrt(2)*(beta + beta**2/2)+1e-12
            G = np.vstack([B@W, P])
            got = W + np.hstack([B.T, E])@H@np.linalg.solve(np.eye(len(T))-T@H, G)
            assert norm(got-target) < 1e-12
            worst = max(worst, norm(got-target))
            for gamma in (.02, .11, .4):
                C = np.zeros_like(B)
                for cell in cells(psi**2, gamma):
                    # Only cells entirely contained in each row's leaf interval survive.
                    C[:, cell] = np.outer(r*below[:, cell].all(axis=1), psi[cell])
                rank = np.zeros(n, int)
                for j, cell in enumerate(cells(np.bincount(levels, r*r), gamma)):
                    rank[cell] = j
                cut = gram*(rank[levels, None] > rank[levels])
                assert norm(C-B)**2 <= 2*gamma*(r@r)+1e-12
                assert norm(cut-R)**2 <= gamma*(r@r)+1e-12
                loss = max(loss, norm(cut-R), norm(C-B))
            cases += 1
    assert zero and negative and loss > .001
    print(f"{cases} signed trees with {zero} zero and {negative} negative arrivals, "
          f"max frame residual {worst:.3g}. {3*cases} cut pairs passed.")


def exchange():
    cases = 0
    for d, t, m in ((2, 2, 1), (2, 2, 2), (3, 1, 1)):
        # Include junk on the source sites and fresh reference labels at both ends.
        dims = [d+2]*t + [d+1]*m

        def unit(i, a, b):
            ops = [np.eye(k) for k in dims]
            ops[i] = np.zeros_like(ops[i])
            ops[i][a, b] = 1
            return reduce(np.kron, ops)

        A = [sum(unit(i, 0, b+1) for i in range(t))*2/t for b in range(d)]
        B = [sum(unit(t+j, a+1, 0) for j in range(m)) for a in range(d)]
        row, col = np.hstack(A), np.vstack(B)
        assert norm(row, 2)**2 <= 4*(d+t-1)/t+1e-12
        assert norm(col, 2)**2 <= m*(d+m-1)+1e-12
        for _ in range(4):
            P = np.linalg.qr(random_array((2*d, 2*d)))[0][:d, :d]
            target = sum(P[a, b].conjugate()*(B[a]@A[b]) for a, b in np.ndindex(d, d))
            got = row@np.kron(P.conj().T, np.eye(len(A[0])))@col
            wrong = row@np.kron(P.conj(), np.eye(len(A[0])))@col
            assert norm(got-target) < 1e-12 and norm(wrong-target) > 1e-3
            cases += 1
    print(f"{cases} adjoint exchanges, all reversed index orders detected.")


def sine_windows():
    count = 0
    for M in (2, 3, 11, 32, 97):
        k = np.arange(M)
        w = np.sqrt(2/M)*np.sin(np.pi*k/M)
        x = 2*np.pi*k/M
        for theta in rng.random(23)*2*np.pi:
            v = np.fft.fft(w*np.exp(1j*k*theta))/np.sqrt(M)
            second = abs(v)**2 @ abs(np.exp(1j*theta)-np.exp(1j*x))**2
            assert abs(second-2*(1-np.cos(np.pi/M))) < 1e-12
            for u in (.1, 2., 11.):
                err = norm(v*(np.exp(-1j*u*np.cos(theta))-np.exp(-1j*u*np.cos(x))))
                assert err <= u*np.pi/M+1e-12
                count += 1
    print(f"{count} sine-window simulations passed.")


def cyclic_program():
    cases = 0
    for d in (3, 4, 6):
        for _ in range(3):
            # One reference, d-2 signal coordinates and one junk coordinate.
            b = random_array(d-1)
            b /= norm(b)
            alpha = np.r_[1, b]/np.sqrt(2)
            p = np.outer(alpha, alpha.conj())
            R = np.eye(d)-2*p
            assert norm(-R[1:-1, 0]-b[:-1]) < 1e-12
            pack = np.ones(1)
            for m in range(1, 6):
                pack = np.kron(pack, alpha)
                J = np.kron(np.eye(d), pack[:, None])
                # Rotate the m+1 physical axes, leaving the input column index fixed.
                tensor = J.reshape((d,)*(m+2))
                projected = tensor.copy()
                for k in range(1, m+1):
                    axes = (*range(k, m+1), *range(k), m+1)
                    projected += tensor.transpose(axes)
                error = J-2*projected.reshape(J.shape)/(m+1)-J@R
                assert norm(error.conj().T@error-4*(np.eye(d)-p)/(m+1)) < 1e-12
                cases += 1
    print(f"{cases} cyclic programs passed the full error Gram matrix test.")


if __name__ == "__main__":
    signed_trees()
    exchange()
    sine_windows()
    cyclic_program()
