"""Finite checks for the grouped signed sketch and its two circuit identities."""
from math import comb, sqrt

import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def sketch(rng):
    # The last group can contain additional response entries used for padding.
    beta = 1/8
    for groups, d in ((3, 4), (4, 3), (1, 8)):
        n = groups*d
        signs = 1.-2*((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)
        for k in (1, 8, 4096):
            v = rng.normal(size=(groups, d))
            v[-1] *= .01
            v /= norm(v)
            m = np.sum(v*v, axis=1)
            f = 1-(1-m)**k
            x = np.sum(signs.reshape(-1, groups, d)*v, axis=2)
            z = x@f
            mean = signs.T@z/len(z)
            assert norm(mean-(f[:, None]*v).ravel()) < 1e-13
            clipped = signs.T@np.clip(beta*z, -1, 1)/len(z)
            bias = beta/np.sqrt(2*np.e*k)+2*beta**2*np.exp(-1/(2*beta**2))
            assert max(abs(clipped-beta*v.ravel())) <= bias+1e-13

    # Equal entries give a nonempty clipping event. Sum its small contribution
    # directly by the number of positive signs, avoiding cancellation.
    n = 125
    values = np.arange(-n, n+1, 2)
    prob = np.array([comb(n, j)/2**n for j in range(n+1)])
    z = (1-(1-1/5)**256)*values/sqrt(n)
    tail = beta*z-np.clip(beta*z, -1, 1)
    assert 0 < abs(prob@(tail*values/n)) <= prob@abs(tail) <= 2*beta**2*np.exp(-1/(2*beta**2))


def amplify(rng):
    count = 0
    for groups in (4, 12, 24):
        d = groups**2
        # Last coordinate represents the unselected subspace.
        v = rng.normal(size=groups*d+1)
        v /= norm(v)
        for _ in range(16):
            s = rng.choice([-1., 1.], (groups, d))/sqrt(d)

            def project(y):
                return np.sum(y[:-1].reshape(groups, d)*s, axis=1)

            x = sqrt(d)*project(v)
            rho = norm(x)/sqrt(d)
            y = v.copy()
            for t in range(1+groups//2):
                k = 2*t+1
                observed = project(y)
                expected = np.sin(k*np.arcsin(rho))*x/norm(x)
                assert norm(observed-expected) < 1e-13
                if k > 1 and k*rho <= .9:
                    r = norm(observed)
                    recovered = sqrt(d)*np.sin(np.arcsin(r)/k)*observed/r
                    assert norm(recovered-x) < 1e-12
                    count += 1
                # One product of the signed-group and input-state reflections.
                y[:-1] -= 2*(observed[:, None]*s).ravel()
                y = 2*(v@y)*v-y
    assert count > 0
    return count


def bridges(rng):
    worst = 0.
    for groups in (1, 3, 8, 16):
        eye = np.eye(2*groups+2)
        a, b = eye[-2:]
        bridge = np.outer(b, a)-np.outer(a, b)
        v = np.r_[rng.normal(size=(groups, 2)).ravel(), 0., 0.]
        if groups > 1:
            v[:2] *= 1e-3
        v /= norm(v)
        for t in (.1, -.05, .025):
            total = 0.
            for j in range(groups):
                flipped = v.copy()
                flipped[2*j:2*j+2] *= -1
                mass = norm(v-flipped)**2/4

                def word(anchor):
                    def skew(z):
                        return np.outer(z, anchor)-np.outer(anchor, z)
                    return expm(t*skew(v))@expm(-t*skew(flipped))

                u, w = word(a), word(b)
                error = norm(u@w@u.T@w.T-eye-4*t*t*mass*bridge, 2)
                assert error <= 20*abs(t)**3*mass+1e-14
                total += error
            worst = max(worst, total/abs(t)**3)
            assert total <= 20*abs(t)**3+groups*1e-14
    return worst


def joint_checks():
    """Cross-check both the ordered-product columns and the one-shot means."""
    rng = np.random.default_rng(46219)
    for n in (1, 2, 5, 11, 21):
        for _ in range(8):
            # The exact proxy word can be complex in a borrowed-bit sector.
            u = rng.normal(size=n)+1j*rng.normal(size=n)
            v = rng.normal(size=n)
            u, v = u/norm(u), v/norm(v)
            d = rng.uniform(size=n)/64
            for weak in (False, True):
                rows = 2*np.arange(n)+int(weak)
                cols = 2*np.arange(n)+1-int(weak)
                z = np.empty(2*n, complex)
                z[rows], z[cols] = u/sqrt(2), v/sqrt(2)
                signs = np.sign(np.subtract.outer(np.arange(2*n), np.arange(2*n)))
                ordered = np.outer(z, z.conj())*signs
                block = ordered[np.ix_(rows, cols)]+np.outer(u, v)/2
                prefix = np.cumsum(d*v*v)
                if not weak:
                    prefix = np.r_[0., prefix[:-1]]
                assert norm(block@(d*v)-u*prefix) < 1e-13

    for n in (2, 4, 7):
        signs = 1.-2*((np.arange(1 << (n+1))[:, None] >> np.arange(n+1)) & 1)
        for length in (0., .2, .99, 1., 1.0001, 1.4):
            direction = rng.normal(size=n)
            direction /= norm(direction)
            g = length*direction
            phi = .5 if not length else np.arcsin(min(1., length))/(2*length)
            skew = np.zeros((n+1, n+1))
            skew[1:, 0], skew[0, 1:] = g, -g
            state = expm(phi*skew)[:, 0]
            weights = (signs@state)**2/len(signs)
            means = weights@(signs[:, :1]*signs[:, 1:])
            assert abs(weights.sum()-1) < 1e-13
            assert norm(means-g/max(1., length)) < 1e-13
    print("80 complex prefix columns and 18 projected joint readouts passed.")


if __name__ == "__main__":
    joint_checks()
    random = np.random.default_rng(38916)
    sketch(random)
    print("Exact sign averages and coordinate clipping checks passed.")
    print(f"{amplify(random)} inverse radial checks passed.")
    print(f"Maximum sum of bridge errors divided by |t|^3 = {bridges(random):.6g}.")
