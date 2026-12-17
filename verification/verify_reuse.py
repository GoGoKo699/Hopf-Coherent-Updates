"""Finite tests for program reuse. Run with Python 3.11+ and NumPy.

The matrices are small independent witnesses. Query counts, asymptotic
lower bounds and diamond-distance guarantees require the analytic proofs.
"""
import itertools
import math
import numpy as np

NORM = np.linalg.norm


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def rotate(angles, data):
    """One all-left sweep, omitting the idle orthogonal complement."""
    data = data.copy()
    for j, angle in enumerate(angles, 1):
        c, s = np.cos(angle), np.sin(angle)
        data[0], data[j] = c*data[0]-s*data[j], s*data[0]+c*data[j]
    return data


def address_test():
    # k and the tilt obey the proof's inequalities, even at the largest m.
    worst, missed, count = 1., 0, 0
    for m in (1, 2, 4, 6):
        k = int(math.ceil(800*np.sqrt(m)))
        t = np.pi/(4*k)
        for signs in itertools.product([-1, 1], repeat=m):
            angles = -np.array(signs)*t
            U = np.column_stack([rotate(angles, x) for x in np.eye(m+1)])
            for j in range(1, m+1):
                mask = -np.ones(m+1)
                mask[[0, j]] = 1
                output = np.linalg.matrix_power(U*mask, k)[:, 0]
                wanted = np.eye(m+1)[0] - signs[j-1]*np.eye(m+1)[j]
                wanted /= np.sqrt(2)
                overlap = wanted @ output
                worst = min(worst, overlap**2)
                require(NORM(wanted-output) < .06, "address echo")
                # The unselected sweep has a known fixed vector after the flip.
                active = angles.copy()
                active[j-1] = 0
                q = np.r_[1., np.tan(active/2)]
                np.testing.assert_allclose(rotate(active, mask*q), q, atol=1e-13)
                wrong = np.linalg.matrix_power(U, k)[:, 0]
                missed += int((wanted @ wrong)**2 < .8)
                count += 1
    require(missed > 0, "removing the mask had no visible effect")
    print(f"{count} late choices, minimum success {worst:.8f}, "
          f"{missed} unmasked controls below 0.8")


def classical_repeats():
    # Actual k-fold sweep used in the classical converse.
    beta, eps = 1/8, 1e-6
    smallest = 1.
    for n, k in itertools.product((2, 5, 15), (1, 4, 23, 100)):
        lam = 10*np.sqrt(eps)/(beta*k)
        t = beta*lam/np.sqrt(n)
        signs = np.where(np.arange(n) % 3 == 0, -1, 1)
        x = np.eye(n+1)[0]
        for _ in range(k):
            x = rotate(-t*signs, x)
        margin = np.min(-signs*x[1:]*x[0])/(k*t)
        smallest = min(smallest, margin)
        require(margin > .9, "classical decoder lost coherence")
    print(f"12 repeated sweeps, minimum scaled coherence {smallest:.8f}")


def clock_test():
    rng = np.random.default_rng(15)
    worst, alias = 0., 0.
    probe = np.eye(2).ravel()/np.sqrt(2)
    witness = None
    repeated = 0
    for m in (2, 5, 8, 19):
        l = np.arange(m)
        amplitude = np.sqrt(2/(m+1))*np.sin(np.pi*(l+1)/(m+1))
        gamma = np.cos(np.pi/(m+1))
        for phase in np.linspace(-.12, .12, 13):
            for grid in (m, m+1, 2*m+1):
                e = phase - 2*np.pi*np.arange(grid)/grid
                prob = abs(np.exp(-1j*np.outer(e, l)) @ amplitude)**2/grid
                np.testing.assert_allclose(prob.sum(), 1., atol=1e-13)
                residual = abs(prob @ np.exp(1j*e)-gamma)
                if grid == m:
                    alias = max(alias, residual)
                    continue
                worst = max(worst, residual)
                if m == 5 and grid == 11 and abs(phase) < 1e-12:
                    # On |0>, two aligned rotations give sin²(e1+e2).
                    shared = prob @ np.sin(2*e)**2
                    fresh = prob @ (np.sin(e[:, None]+e[None, :])**2) @ prob
                    witness = shared, fresh
                    np.testing.assert_allclose(witness, (11/24, 95/288),
                                               rtol=0, atol=1e-13)
                # A real two-dimensional QR mixer can be a reflection,
                # cancelling the same rotation error on every second use.
                # Use complex gates coupling the qubit to retained memory.
                for k in (1, 2, 6):
                    mixer = [np.linalg.qr(rng.normal(size=(4, 4))
                                         + 1j*rng.normal(size=(4, 4)))[0]
                             for _ in range(k)]

                    def interaction(error):
                        c, s = np.cos(error), np.sin(error)
                        R = np.kron([[c, -s], [s, c]], np.eye(2))
                        A = np.eye(4)
                        for gate in mixer:
                            A = R @ gate @ A
                        return A

                    ideal = interaction(0)
                    paths = np.stack([interaction(x) for x in e])
                    mean = np.einsum('i,ijk->jk', prob, paths)
                    bias = NORM(mean-ideal, 2)
                    require(bias <= k*k*(1-gamma)+1e-12, "correlated clock bound")
                    actual = paths @ probe
                    target = ideal @ probe
                    diff = (actual.T*prob) @ actual.conj() - np.outer(target, target.conj())
                    error = np.abs(np.linalg.eigvalsh(diff)).sum()
                    require(error <= 4*k*k*(1-gamma)+1e-12, "joint trace norm")
                    if k > 1:
                        require(min(bias, error) > 1e-10, "repeated error cancelled")
                        repeated += 1
    require(witness is not None and repeated == 208, "missing reuse cases")
    print(f"{repeated} repeated clock tests, shared vs fresh outcome probabilities "
          f"{witness[0]:.6f} vs {witness[1]:.6f}")
    require(worst < 1e-12 and alias > .1, "clock moment or alias control")
    print(f"Sine clock error {worst:.2g}, undersized grid error {alias:.3f}")


def symmetric_test():
    # Dicke basis gives an explicit symmetric projector on m+1 qubits.
    xi = np.array([.6, .8])
    other = np.array([.8, -.6])
    for m in range(1, 9):
        weights = np.array([i.bit_count() for i in range(2**(m+1))])
        dim = np.bincount(weights)
        dicke = np.eye(m+2)[weights]/np.sqrt(dim)
        bank = xi
        for _ in range(1, m):
            bank = np.kron(bank, xi)
        for query, phase in ((xi, -1), (other, 1)):
            joint = np.kron(query, bank)
            actual = joint - 2*dicke @ (dicke.T @ joint)
            target = 0. if phase == -1 else 2/np.sqrt(m+1)
            np.testing.assert_allclose(NORM(actual-phase*joint), target, atol=1e-13)
    print("Symmetric reflection, 8 bank sizes, both directions verified")


def compression_test():
    rng = np.random.default_rng(39)
    worst = 0.
    for n in range(2, 8):
        a = np.concatenate([np.full(2**d, 2.**(-d/2)) for d in range(n)])
        for tau in (.1, .3, .5):
            r = rng.normal(size=len(a)+1)
            r /= NORM(r)
            kept = abs(a) > tau
            r_h = r[1:]*kept
            p = (1+r_h@r_h)/2
            zeta = np.r_[1., -r_h]/np.sqrt(2*p)
            column = -2*zeta[0]*zeta[1:]
            np.testing.assert_allclose(p*column, r_h, atol=1e-13)
            require(NORM(column) <= 1.+1e-12, "column contraction")
            for p_hat in (0., p, 1.):
                difference = NORM(a*(r[1:]-p_hat*column))
                worst = max(worst, difference/(tau+abs(p-p_hat)))
                require(difference <= tau+abs(p-p_hat)+1e-12, "compression error")
    print(f"54 compressed columns, largest error/budget {worst:.5f}")


if __name__ == "__main__":
    address_test()
    classical_repeats()
    clock_test()
    symmetric_test()
    compression_test()
    print("Reuse checks passed.")
