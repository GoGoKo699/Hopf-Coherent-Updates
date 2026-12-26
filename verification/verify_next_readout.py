"""Check the zero-flag QBP readout on all joint input columns at N = 4."""
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")


def close(a, b):
    assert np.max(np.abs(a-b)) < 3e-13


def adj(a):
    return a.conj().T


def readout():
    """Use three Clifford qubits and the last borrowed bit as control."""
    n, b = 4, 16
    bit = np.array([[0., 1.], [1., 0.]])
    z = np.diag([1., -1.])
    h = (bit+z)/sqrt(2)
    ib, eye = np.eye(b), np.eye(n*b)
    flip = np.kron(np.eye(b//2), bit)
    zb = np.kron(np.eye(b//2), z)
    gammas = []
    for i in range(n-1):
        g = np.eye(1)
        for j in range(n-1):
            g = np.kron(g, z if j < i else bit if j == i else np.eye(2))
        gammas.append(np.kron(g, np.eye(2)))
    for i, g in enumerate(gammas):
        close(g, g.T)
        close(g@zb, zb@g)
        for j, f in enumerate(gammas):
            close(g@f+f@g, 2*(i == j)*ib)

    x = eye[:, :b]
    ref = np.vstack([np.zeros_like(ib), *gammas])/sqrt(n-1)
    close(ref.T@ref, ib)
    close(x.T@ref, 0)
    px, pj = x@x.T, ref@ref.T
    p = eye-px-pj
    swap = p+x@ref.T+ref@x.T
    phase = eye-pj+1j*ref@zb@ref.T
    root_flip = eye-px+x@flip@x.T
    # On the two control sectors, map Z and -Z respectively to Pauli Y.
    rotate = p+(px+x@ref.T+1j*ref@zb@(x.T-ref.T))/sqrt(2)
    for v in (swap, phase, root_flip, rotate):
        close(adj(v)@v, eye)
    close(swap@x, ref)
    sx, sp = eye-2*px, eye-2*p

    # The extra outcome bit enters only through the terminal isometry.
    dilation = np.vstack([x@ref.T, eye-pj])
    close(dilation.T@dilation, eye)
    walsh = np.kron(np.kron(h, np.kron(h, h)), ib)
    instrument = walsh@dilation
    kraus = instrument.reshape(2*n, b, n*b)
    effects = kraus.transpose(0, 2, 1)@kraus
    close(effects.sum(axis=0), eye)

    # A signed two-qubit frame, including both descendant rotations.
    frame = np.eye(n)
    for i, j, c, s in ((0, 2, .6, -.8), (0, 1, -.8, .6), (2, 3, .8, .6)):
        frame[[i, j]] = np.array([[c, -s], [s, c]])@frame[[i, j]]
    normal = np.array([2., -1., 1., 1.])/sqrt(7)
    probes = (np.eye(n), -np.eye(n), np.kron(bit, np.eye(2)),
              np.kron(h, h), np.eye(n)-2*np.outer(normal, normal))
    worst = 0.
    for m in probes:
        q = frame@m@frame.T
        close(q@q, np.eye(n))
        close(frame.T@q@frame, m)
        r = m[:, 0]
        response = np.kron(r[:, None], ib)
        g = ref.T@response
        close(g, sum(r[i+1]*a for i, a in enumerate(gammas))/sqrt(n-1))
        close(g.T@g, (1-r[0]**2)/(n-1)*ib)
        c = (eye-pj)@response
        s = sqrt(1-(1-r[0]**2)/(n-1))
        close(c.T@c, s*s*ib)
        k = c@ref.T-ref@c.T

        # Conjugating a controlled Q by the frame gives controlled M.
        controlled = np.kron(np.eye(n), (ib+zb)/2)+np.kron(q, (ib-zb)/2)
        u = np.kron(frame, ib)
        hb = np.kron(np.eye(n*b//2), h)
        t = hb@u.T@controlled@u@hb
        hermitian = np.kron(m, zb)
        close(t@t, eye)
        close(t@np.kron(np.eye(n), zb)@t, hermitian)
        time = .371
        evolution = t@np.kron(np.eye(n), cos(time)*ib+1j*sin(time)*zb)@t
        for parity in (0, 1):
            sector = eye[:, parity::2]
            expected = np.kron(expm(1j*(-1)**parity*time*m), np.eye(b//2))
            close(evolution@sector, sector@expected)

        def conj(v, a):
            return v@a@adj(v)

        cross = (hermitian-conj(sp, hermitian)-conj(sx, hermitian)
                 +conj(sp@sx, hermitian))/4
        close(cross, p@hermitian@px+px@hermitian@p)
        nonroot = 1j*conj(phase@swap, cross)
        close(nonroot, p@response@ref.T-ref@response.T@p)
        average = (hermitian+conj(sx, hermitian))/2
        diagonal = (average-conj(root_flip, average))/2
        close(diagonal, r[0]*x@zb@x.T)
        root = 1j*conj(rotate, diagonal-conj(swap, diagonal))
        close(root, r[0]*(x@ref.T-ref@x.T))
        close(nonroot+root, k)

        rotated = expm(pi*(nonroot+root)/4)@ref
        close(rotated, cos(pi*s/4)*ref+sin(pi*s/4)*c/s)
        ideal = np.vstack([x, response])/sqrt(2)
        difference = dilation@rotated-ideal
        err2 = 2-sqrt(2)*(cos(pi*s/4)+s*sin(pi*s/4))
        # The Gram matrix checks all borrowed inputs, including purifications.
        close(adj(difference)@difference, err2*ib)
        worst = max(worst, np.linalg.norm(difference, ord=2))
        measured = (instrument@rotated).reshape(2*n, b, b)
        target = (walsh@ideal).reshape(2*n, b, b)
        diffs = (measured.conj().transpose(0, 2, 1)@measured
                 - target.transpose(0, 2, 1)@target)
        close(diffs.sum(axis=0), 0)
        # All events, with the borrowed density matrix optimized by eigenvalue.
        masks = (np.arange(1 << (2*n))[:, None] >> np.arange(2*n)) & 1
        events = np.einsum("eo,oij->eij", masks, diffs)
        assert np.max(np.linalg.eigvalsh(events)) <= sqrt(max(0., err2))+1e-12

    print(f"Zero-flag readout: {len(probes)} reflections, both control sectors, "
          f"{len(masks)} events each. Maximum joint error {worst:.9f}")


if __name__ == "__main__":
    readout()
