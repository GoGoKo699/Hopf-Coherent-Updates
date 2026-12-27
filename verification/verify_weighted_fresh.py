"""Finite checks for the two-device weighted half-gradient obstruction."""
from itertools import product
from math import cos, sin, sqrt

import numpy as np
from numpy.linalg import norm

from verify_hopf_update import tree

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")


SIGNS = tuple(product((-1., 1.), repeat=3))


def locations(n):
    """Marker labels at the three depths, including the right turn."""
    m = n//3
    for k, h, ell in product(range(1, m+1), range(m+1, 2*m+1), range(2*m+1, 3*m+1)):
        high = 1 << (n-k)
        turn = 1 << (n-h)
        yield high, turn, turn+(1 << (n-ell))


def tree_test():
    n = 6
    eye = np.eye(2**n)
    x = eye[0]
    angles = np.zeros(2**n-1)
    old, labels, _, tangent, incoming = tree(n, angles)
    assert norm(old-eye) < 1e-13
    markers = labels.argmax(axis=1)
    index = {label: j for j, label in enumerate(markers)}
    cases = 0
    for beta in (1/8, 1/16, 1/64):
        s = sin(beta)
        c = 1/sqrt(1+s*s)
        b = s*c
        assert sqrt(1+s*s)-1-sqrt(2)*beta**2/8 > .30*beta**2
        for high, turn, side in locations(n):
            k, h, j = map(index.get, (high, turn, side))
            assert incoming[k] == incoming[h] == 1 and incoming[j] == 0
            for tau, omega, lam in SIGNS:
                first = x-omega*eye[turn]
                old_probe = eye-np.outer(first, first)
                step = -beta*incoming*(tangent.T@old_probe@x)
                assert norm(step+beta*omega*labels[:, turn]) < 1e-13
                frame, _, _, updated, weights = tree(n, angles+step)
                y = frame[:, 0]
                assert norm(y-cos(beta)*x+omega*s*eye[turn]) < 1e-13
                assert weights[k] == 1 and abs(weights[j]+omega*s) < 1e-13
                target = c*tau*eye[high]-b*lam*eye[side]
                second = y-target
                new_probe = eye-np.outer(second, second)
                assert norm(old_probe@old_probe-eye) < 1e-13
                assert norm(new_probe@new_probe-eye) < 1e-13
                assert norm(frame.T@new_probe@y-target) < 1e-13
                gradient = weights*(updated.T@new_probe@y)
                expected = c*tau*labels[:, high]+b*s*omega*lam*labels[:, side]
                assert norm(gradient-expected) < 1e-13
                assert abs(tau*gradient[k]+omega*lam*gradient[j]-sqrt(1+s*s)) < 1e-13
                cases += 1
    print(f"{cases} signed tree updates and paired reflections passed.")


def sector_test(projectors=None):
    """Check the proof on complex gate prefixes, controls and borrowed columns."""
    n, q, borrowed = 6, 4, 2
    placements = tuple(locations(n))
    labels = sorted({0} | {label for a in placements for label in a})
    m = n//3
    if projectors is None:
        beta = 1/8
        s = sin(beta)
        c = 1/sqrt(1+s*s)
        coeff = np.array([[1., 0., -1., 0.], [cos(beta), -c, -s, s*c]])/sqrt(2)
        assert np.max(abs(np.sum(coeff**2, axis=1)-1)) < 1e-14
    else:
        for p in projectors:
            assert norm(p-p.T) < 1e-13 and norm(p@p-p) < 1e-13
            assert abs(np.trace(p)-2) < 1e-13
    rng = np.random.default_rng(103847)

    def isometry(rows, cols):
        z = rng.normal(size=(rows, cols))+1j*rng.normal(size=(rows, cols))
        return np.linalg.qr(z)[0]

    def square(a):
        return norm(a, 'fro')**2/borrowed

    for initialized in (1, 2):
        d = initialized*borrowed
        full = 2**n*d
        start = np.eye(full, borrowed, dtype=complex)
        # Only the named columns of each inverse known prefix are needed.
        ports, controls = [], []
        for t in range(q):
            u = isometry(full, len(labels)*d)
            ports.append({label: u[:, i*d:(i+1)*d] for i, label in enumerate(labels)})
            proj = isometry(d, d if t%2 == 0 else d//2)
            controls.append(proj@proj.conj().T)
        obs = {i: rng.choice([-1., 1.], (full, 1)) for i in labels}
        mean_losses = np.zeros((q, 3))
        error2 = 0.
        for high, turn, side in placements:
            names = (0, high, turn, side)
            raw = np.array([[port[i] for i in names] for port in ports])
            modified = raw.copy()
            # Build four mutually orthogonal ranges, without normalizing the
            # projected columns used in the comparison queries.
            basis = np.linalg.qr(np.hstack([start, *raw[:, 0]]))[0]
            spaces = [basis]
            for i in (1, 2, 3):
                for t in range(q):
                    lost = basis@(basis.conj().T@raw[t, i])
                    modified[t, i] -= lost
                    mean_losses[t, i-1] += square(lost)/len(placements)
                spaces.append(np.linalg.qr(np.hstack(modified[:, i]))[0])
                basis = np.hstack(spaces)
            assert norm(basis.conj().T@basis-np.eye(basis.shape[1])) < 1e-12

            def output(slots, signs):
                f = start.copy()
                sign = np.array((1., *signs))
                for t in range(q):
                    if projectors is None:
                        insert = np.einsum('i,ijk->jk', coeff[t%2]*sign, slots[t])
                        enabled = controls[t]
                    else:
                        # One call for the entire signed negative projector.
                        insert = np.hstack(slots[t])
                        p = sign[:, None]*projectors[t%2]*sign
                        enabled = np.kron(p, controls[t])
                    assert norm(insert, 2) <= 1+1e-12
                    f -= 2*insert@enabled@(insert.conj().T@f)
                return f

            positive = output(modified, (1., 1., 1.))
            terms = [v@(v.conj().T@positive) for v in spaces]
            assert norm(sum(terms)-positive) < 1e-12
            assert sum(map(square, terms)) <= 1+1e-12

            def pair(a, z, b):
                return np.vdot(a, z*b).real/borrowed

            def score(f, signs):
                tau, omega, lam = signs
                return tau*pair(f, obs[high], f)+omega*lam*pair(f, obs[side], f)

            total = 0.
            for signs in SIGNS:
                f = output(raw, signs)
                approx = output(modified, signs)
                assert abs(square(f)-1) < 1e-12 and square(approx) <= 1+1e-12
                assert norm(approx-sum(z*v for z, v in zip((1., *signs), terms))) < 1e-12
                dist = sqrt(square(f-approx))
                assert abs(score(f, signs)-score(approx, signs)) <= 4*dist+1e-12
                total += score(approx, signs)/len(SIGNS)
                error2 += dist**2/(len(placements)*len(SIGNS))
            cross = pair(terms[0], obs[high], terms[1])+pair(terms[2], obs[side], terms[3])
            assert abs(total-2*cross) < 1e-12 and abs(total) <= 1+1e-12
        assert np.max(mean_losses) <= (1+3*q*initialized)/m
        assert sqrt(error2) <= 4*q*sqrt(3*(1+3*q*initialized)/m)
        print(f"A={initialized}, B={borrowed}, {len(placements)*len(SIGNS)} signed cases, "
              f"orthogonal sector identities passed, RMS displacement {sqrt(error2):.6g}.")


if __name__ == "__main__":
    tree_test()
    sector_test()
