"""Finite checks of the tree update, examples and trajectory. Requires Python 3 and NumPy.
Run with OPENBLAS_NUM_THREADS=1 python3 verification/verify_hopf_update.py.
Checks matrices and test families, not a gate simulator or proof of query bounds.
"""
import math
import numpy as np
from numpy.linalg import norm

rng = np.random.default_rng(80315)


def tree(n, angles):
    """Return the frame, marker readout, subtree states, tangents and incoming weights."""
    size = 2**n
    frame = np.eye(size)
    subtrees = np.zeros((size, size - 1))
    markers = np.zeros_like(subtrees.T)
    incoming = np.zeros(size - 1)
    for j, angle in enumerate(angles):
        depth = (j+1).bit_length()-1
        left = (j+1-2**depth)*2**(n-depth)
        right = left+2**(n-depth-1)
        markers[j, right] = 1.
        subtrees[left, j] = 1.
        incoming[j] = frame[left, 0]
        c, s = np.cos(angle), np.sin(angle)
        rot = np.array([[c, -s], [s, c]])
        pair = [left, right]
        frame[pair] = rot @ frame[pair]
        subtrees[pair] = rot @ subtrees[pair]
    return frame, markers, subtrees, frame @ markers.T, incoming


def check_frame(n, theta, oracle, beta, degree=10):
    W, P, S, E, a = tree(n, theta)
    response = oracle @ W[:, 0]
    y = a * (E.T @ response).real
    depth = np.floor(np.log2(np.arange(1, 2**n)))
    deeper = depth[:, None] > depth[None, :]
    delta = -beta*y
    target = tree(n, theta+delta)[0]
    B = y[:, None] * S.T
    R = (B @ B.T)*deeper
    assert norm((1-deeper)*(S.T @ E)) < 1e-12
    L = np.hstack([B.T, E])
    G = np.vstack([B @ W, P])
    T = np.zeros((2*len(y), 2*len(y)))
    T[:len(y)] = np.hstack([R, B @ E])
    f = -beta * np.sinc(delta/np.pi)
    h = -0.5*(beta * np.sinc(delta/(2*np.pi)))**2
    H = np.block([[np.diag(h), -np.diag(f)], [np.diag(f), np.diag(h*y*y)]])
    solved = W + L @ H @ np.linalg.solve(np.eye(len(T))-T@H, G)
    residual = norm(solved-target)
    assert residual < 1e-11
    partial, A, series, errors = W.copy(), [G], [], []
    for k in range(1, degree+1):
        c = (-beta)**k * (-1)**(k//2) / math.factorial(k)
        if k % 2:
            F = np.diag(c*y**(k-1))
            zero = np.zeros_like(F)
            series.append(np.block([[zero, -F], [F, zero]]))
        else:
            Hk = np.diag(c*y**(k-2))
            zero = np.zeros_like(Hk)
            series.append(np.block([[Hk, zero], [zero, Hk @ np.diag(y**2)]]))
        q = sum(series[i] @ A[k-i-1] for i in range(k))
        A.append(T @ q)
        assert norm(L@q, 2) <= np.sqrt(2)*(6*np.e*beta**2/k)**(k/2)+1e-12
        partial += L @ q
        errors.append(norm(partial-target, 2))
    if beta <= 1/8:
        old = np.vdot(W[:, 0], response).real
        new = np.vdot(target[:, 0], oracle @ target[:, 0]).real
        eta = beta/2
        assert new <= old-eta*(1-(2+np.sqrt(2))*eta)*4*norm(y)**2+1e-12
        assert errors[7] < 1e-10
    return np.r_[residual, errors]


def frame_suite():
    for beta in (1/8, 1., 3., 9.):
        worst = np.zeros(11)
        for n in range(1, 7):
            for trial in range(12):
                theta = rng.uniform(-np.pi, np.pi, 2**n-1) if trial % 3 else np.zeros(2**n-1)
                w = rng.normal(size=2**n)
                if trial % 2:
                    w = w + 1j*rng.normal(size=2**n)
                w /= norm(w)
                O = np.eye(2**n)-2*np.outer(w, w.conj())
                if trial == 2:
                    O = np.eye(2**n)
                if trial == 3:
                    theta[:1] = np.pi/4
                    O = np.diag(np.tile([1., -1.], 2**(n-1)))
                worst = np.maximum(worst, check_frame(n, theta, O, beta))
        print(f'beta={beta:g}, 72 frames, max identity residual {worst[0]:.3g}, '
              f'max degree-8 residual {worst[8]:.3g}')


def path_suite():
    worst = 0.
    for n in range(1, 9):
        for _ in range(16):
            theta = rng.uniform(-np.pi, np.pi, 2**n-1)
            change = rng.normal(size=len(theta)) * rng.uniform(.01, .5)
            weights = change**2
            for j in range(1, len(theta)):
                weights[j] += weights[(j-1)//2]
            path_max = np.sqrt(max(weights))
            difference = norm(tree(n, theta+change)[0]-tree(n, theta)[0], 2)
            worst = max(worst, difference/path_max)
            assert difference <= 2*path_max+1e-12
    print(f'128 path checks, max norm ratio {worst:.6f} <= 2')


def gradient_suite():
    """Differentiate the objective itself, independently of the marker formula."""
    random = np.random.default_rng(437)
    step, worst, count = 1e-5, 0., 0
    for n in range(1, 6):
        size = 2**n
        for trial in range(10):
            theta = random.uniform(-np.pi, np.pi, size-1)
            if trial < 2:
                theta.fill(0)
            w = random.normal(size=size)
            if trial % 2:
                w = w + 1j*random.normal(size=size)
            w /= norm(w)
            oracle = np.eye(size) - 2*np.outer(w, w.conj())
            frame, _, _, tangents, incoming = tree(n, theta)
            gradient = 2*incoming*(tangents.T @ oracle @ frame[:, 0]).real

            def objective(t):
                psi = tree(n, t)[0][:, 0]
                return np.vdot(psi, oracle @ psi).real

            for j, direction in enumerate(np.eye(size-1)):
                diff = objective(theta+step*direction) - objective(theta-step*direction)
                worst = max(worst, abs(diff/(2*step) - gradient[j]))
                count += 1
    assert count == 570 and worst < 1e-8
    print(f'{count} objective derivatives, max central difference error {worst:.3g}')


def sign_suite():
    max_err = 0.
    plus, tangent = np.array([1., 1.])/np.sqrt(2), np.array([-1., 1.])/np.sqrt(2)
    for K in [2, 4, 8]:
        for code in range(2**K):
            signs = 1.-2*((code >> np.arange(K)) & 1)
            p = rng.uniform(.2, 1, size=K) if code % 2 else np.ones(K)
            p /= p.sum()
            A = np.kron(np.sqrt(p), plus)
            B = np.kron(signs*np.sqrt(p), tangent)
            w = (A-B)/np.sqrt(2)
            O = np.eye(2*K)-2*np.outer(w,w)
            g = 2*np.sqrt(p)*((O@A).reshape(K,2) @ tangent)
            angles = np.pi/4 - np.pi/8*g/p
            out = (np.sqrt(p)[:,None]*np.column_stack([np.cos(angles),np.sin(angles)])).ravel()
            max_err = max(max_err, norm(O@A-B), norm(g-2*p*signs), norm(out-w), abs(out@O@out+1))
    assert max_err < 1e-12
    print(f'276 sign tables, max error {max_err:.3g}')


def trajectory_suite():
    beta, c = 1/8, .25
    lam = 1 + 2*beta
    for steps in [8, 32, 64, 128]:
        initial = c
        for _ in range(steps):
            lo, hi = 0., initial
            for _ in range(65):
                mid = (lo+hi)/2
                if mid+beta*math.sin(2*mid) < initial:
                    lo = mid
                else:
                    hi = mid
            initial = (lo+hi)/2
        x, angle = -2*initial, 0.
        for _ in range(steps):
            angle += beta*math.sin(2*angle-x)
        assert abs(angle-(c-initial)) < 1e-12
        assert 2*c-.0001 <= abs(x)*lam**steps <= .55
        print(f'{steps} steps, |x|={abs(x):.4g}, scaled |x|={abs(x)*lam**steps:.6f}, '
              f'state distance {abs(math.sin(angle)):.6f}')


def fourier_suite():
    # For a spine, average the single-coordinate forbidden Fourier coefficient.
    beta = 1/8
    z = np.exp(2j*np.pi*np.arange(2048)/2048)
    for n in [2, 8, 32, 128]:
        delta = -beta*z.real/math.sqrt(n)
        coeff = np.mean(np.sin(delta)*z)*np.mean(np.cos(delta))**np.arange(n)
        assert norm(coeff) >= beta/3
        print(f'spine depth {n}, negative-frequency norm {norm(coeff):.6f}')


if __name__ == '__main__':
    gradient_suite()
    frame_suite()
    sign_suite()
    trajectory_suite()
    fourier_suite()
    path_suite()
    print('All finite checks passed.')
