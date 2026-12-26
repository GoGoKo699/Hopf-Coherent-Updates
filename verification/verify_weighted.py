"""Check hidden weights and a common sign measurement for a repeated loss."""
from math import fsum

import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from verify_hopf_update import tree

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def paths(theta):
    """Return exact signed chains and low nodes indexed by their opener."""
    high, low = [], []

    def visit(i, chain=None, opener=None, factor=1.):
        if i >= len(theta):
            return
        c, s = np.cos(theta[i]), np.sin(theta[i])
        edges = (c, s)
        if opener is not None:
            low.append((i, opener, factor))
            for j in (0, 1):
                visit(2*i+1+j, opener=opener, factor=factor*edges[j])
            return
        if chain is None:
            chain = []
            high.append(chain)
        chain.append(i)
        # d/d(-theta) of the left and right edge factors.
        tangents = (s, -c)
        if min(abs(c), abs(s)) < 1e-12:
            off = int(abs(c) > abs(s))
            visit(2*i+1+off, opener=i, factor=tangents[off])
            visit(2*i+2-off, chain=chain)
        else:
            assert len(chain) == 1
            visit(2*i+1)
            visit(2*i+2)

    visit(0)
    assert sorted([i for group in high for i in group]+[k for k, _, _ in low]) == list(range(len(theta)))
    return high, low


def check(n, theta, oracle, beta, enumerate_signs=False):
    w, markers, downstream, _, a = tree(n, theta)
    v = markers @ w.T @ oracle @ w[:, 0]
    shift = beta*a*v
    u, _, _, _, new = tree(n, theta-shift)
    r = markers @ u.T @ oracle @ u[:, 0]
    target = new*r
    # Differentiate in old coordinates, freezing the generator at the start.
    lower = markers.T @ ((a*v)[:, None]*(downstream.T @ w))
    frozen = w @ expm(-beta*(lower-lower.T))
    r0 = markers @ frozen.T @ oracle @ frozen[:, 0]
    assert norm(r0-r) <= .8*beta**2 + 1e-13

    chains, low = paths(theta)
    h, b = np.zeros_like(a), np.zeros_like(a)
    for group in chains:
        top = group[0]
        prefix = 0.
        prod = 1.
        for i in group:
            assert abs(a[i]) > 1e-12
            incoming = new[top]*np.sign(a[i]*a[top])
            assert abs(new[i]-incoming*prod) < 2e-14
            h[i] = incoming*(r[i]-prefix*r0[i]/2)
            b[i] = incoming*v[i]*(1-prefix/2-shift[i]**2/6)
            prod *= np.cos(shift[i])
            prefix += shift[i]**2

    # The prepared column includes a correction label for every heavy split.
    high = [i for group in chains for i in group]
    aux = {i: 1+len(a)+j for j, i in enumerate(high)}
    alpha = beta/(1-beta)
    primary = h.copy()
    for k, i, t in low:
        assert abs(a[k]) < 1e-13
        assert abs(new[k]-t*new[i]*np.sin(shift[i])) < 2e-14
        primary[k] = r[k]
        assert beta*abs(a[i]*t)*(1+1/alpha) <= 1+1e-14
    column = np.r_[1., primary, alpha*(b[high]-h[high])]
    budget = 2+7*beta**4
    unused = budget-column@column
    assert unused > -1e-13
    state = np.r_[column, np.sqrt(max(0., unused))]/np.sqrt(budget)
    assert abs(state@state-1) < 2e-14

    # Orthogonality of sign monomials gives these means for all dimensions.
    means = 2*h/budget
    for k, i, t in low:
        means[k] = 2*beta*a[i]*t*state[k+1]*(state[i+1]+state[aux[i]]/alpha)
        assert abs(means[k]-2*beta*a[i]*t*b[i]*r[k]/budget) < 1e-14
    if enumerate_signs:
        size = len(column)
        assert size <= 13
        signs = 1.-2*((np.arange(1 << size)[:, None] >> np.arange(size)) & 1)
        # The spare label is a separate outcome with zero output.
        prob = (signs@state[:-1])**2/len(signs)
        assert abs(prob.sum()+state[-1]**2-1) < 2e-14
        outputs = signs[:, :1]*signs[:, 1:1+len(a)]
        for k, i, t in low:
            outputs[:, k] = beta*a[i]*t*signs[:, k+1]*(signs[:, i+1]+signs[:, aux[i]]/alpha)
        assert np.max(abs(outputs)) <= 1+1e-14
        # Avoid losing small correlations when summing up to 8192 outcomes.
        readout = np.array([fsum(prob*y) for y in outputs.T])
        assert norm(readout-means) < 2e-14
    bias = norm(means-target)
    assert bias <= 5*beta**4 + 1e-13
    return bias/beta**4, (column@column-2)/beta**4, norm([target[k] for k, _, _ in low])


def suite():
    rng = np.random.default_rng(64037)
    stats, enumerated = [], 0
    for n in (3, 4, 5, 6):
        N = 1 << n
        for style in range(5):
            theta = np.zeros(N-1)
            if style:
                theta = rng.integers(-2, 3, N-1)*np.pi/2
            if style >= 2:
                theta[0] = (-.61, 2.37, -1.91)[style-2]
            chains, low = paths(theta)
            if style == 4:
                # A genuinely splitting low subtree under each deterministic exit.
                for k, _, _ in low:
                    theta[k] = rng.uniform(-np.pi, np.pi)
                chains, low = paths(theta)
            w, p, _, _, _ = tree(n, theta)
            high = [i for group in chains for i in group]
            # Interfere with an offshoot deliberately opened by an earlier split.
            k, i, _ = max(low, key=lambda item: abs(item[2]))
            vectors = [(p[i]+sign*p[k])/np.sqrt(2) for sign in (-1., 1.)]
            vectors += [p[high[0]], -p[high[-1]]]
            vectors += [p.T @ rng.normal(size=N-1) for _ in range(3)]
            devices = []
            for response in vectors:
                d = w[:, 0]-w@(response/norm(response))
                devices.append(np.eye(N)-np.outer(d, d))
            q, _ = np.linalg.qr(rng.normal(size=(N, N)))
            devices.append((q*rng.choice([-1., 1.], N))@q.T)
            for beta in (1/8, 1/16, 1/32):
                trials = list(devices)
                if style < 2:
                    # Near saturation, tune the old loss so the new one is zero.
                    t = 1.
                    for _ in range(20):
                        t = np.cos(2*beta*t)
                    z = w[:, 0]*(1-np.sin(2*beta*t))-t*(w@p[0])
                    trials.append(np.eye(N)-2*np.outer(z, z)/(z@z))
                for j, oracle in enumerate(trials):
                    literal = n == 3 and j in (0, 1, 7)
                    stats.append(check(n, theta, oracle, beta, literal))
                    enumerated += int(literal)
    bias, excess, opened = np.max(stats, axis=0)
    assert opened > .05 and excess > 0
    print(f"{len(stats)} signed repeated-loss cases, {enumerated} sign enumerations")
    print(f"Maximum bias / beta^4 = {bias:.9f}, energy excess / beta^4 = {excess:.9f}")
    print(f"Maximum half-gradient norm on formerly empty branches = {opened:.9f}")


def geometry_suite():
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    rng = np.random.default_rng(58317)
    xi, width, tol = .2, .00031, 2e-13
    assert 0 < width < xi**4/4
    leak = np.sqrt(width)/xi
    masks, discarded, side, terminal = 0, 0, 0, 0
    for trial in range(24):
        n, beta = 5+trial%2, (1/8, 1/16, 1/32)[trial%3]
        theta = rng.uniform(-np.pi, np.pi, 2**n-1)
        # Two leaky continuations, then a low child at a change of label.
        i = 0
        for depth in range(3):
            quadrant = (trial+depth) % 4
            theta[i] = quadrant*np.pi/2 + (.12 if depth == 2 else rng.uniform(.004, .008))
            i = 2*i+1+quadrant%2
        w, markers, s, _, a = tree(n, theta)
        v = rng.normal(size=len(a))  # Any unit marker vector is a reflection response.
        v[0] += (-1)**trial * np.sqrt(len(a))
        shift = beta*a*v/norm(v)
        _, _, shifted_s, _, new = tree(n, theta-shift)
        high = abs(a) >= xi
        label = np.floor(a*a/width)
        estimate, loss = np.zeros_like(a), np.zeros_like(a)
        targets = set()
        for k in np.flatnonzero(high):
            i = (k-1)//2
            if k == 0 or label[k] != label[i]:
                targets.add(k)
                estimate[k] = new[k]
            else:
                f = (np.cos(theta[i]), np.sin(theta[i]))[(k-1)%2]
                estimate[k] = estimate[i]*np.sign(f)*np.cos(shift[i])
                loss[k] = loss[i] + 1-f*f
                assert loss[k] <= leak**2 + tol
                assert abs(new[k]-estimate[k]) <= loss[k]+beta*np.sqrt(max(loss[k], 0))+tol
            assert abs(new[k]-estimate[k]) <= leak**2 + beta*leak + tol

        for k in np.flatnonzero(~high):
            d = k
            while not high[(d-1)//2]:
                d = (d-1)//2
            # Overlap of nested subtree states gives the relative amplitude.
            c, cp = s[:, d] @ s[:, k], shifted_s[:, d] @ shifted_s[:, k]
            assert abs(new[k]-new[d]*cp) < tol and abs(cp-c) <= beta*xi+tol
            if abs(c) < xi:
                assert abs(new[k]) <= (1+beta)*xi+tol
                discarded += 1
                continue
            i, edge = (d-1)//2, (d-1)%2
            sibling = 2*i+2-edge
            if high[sibling] and label[sibling] == label[i]:
                l = (np.cos(theta[i]), np.sin(theta[i]))[edge]
                t = (np.sin(theta[i]), -np.cos(theta[i]))[edge]*c
                assert abs(l) <= leak+tol
                exact = new[i]*(l*c*np.cos(shift[i]) + t*np.sin(shift[i]))
                assert abs(new[d]*c-exact) < tol
                approx = t*estimate[i]*np.sin(shift[i])
                bound = beta*xi + abs(l) + abs(np.sin(shift[i]))*abs(new[i]-estimate[i])
                assert abs(new[k]-approx) <= bound+tol
                side += int(k != d and abs(l) > 1e-5 and abs(cp-c) > 1e-10)
            else:
                targets.add(d)
                assert abs(new[k]-new[d]*c) <= beta*xi+tol
                terminal += int(k != d and abs(cp-c) > 1e-10)

        for d in targets:
            strict = np.zeros(len(a), dtype=bool)
            i = d
            while i:
                i = (i-1)//2
                strict[i] = True
            relative = w.T @ tree(n, theta-strict*shift)[0]
            cd = w.T @ s[:, d]
            assert abs(cd @ relative[:, 0]-new[d]) < tol
            other = markers[~strict].T
            assert norm(other.T @ cd) < tol and norm(relative @ other-other) < tol
            masks += 1
    assert min(side, terminal, discarded) > 0
    print(f"{masks} masked scalars, {side} leaky side and {terminal} terminal descendants, "
          f"{discarded} discarded coordinates")


def classical_estimate_suite():
    """Check both the raw column measurement and the classical decoding loss."""
    rng = np.random.default_rng(96122)
    for n in (2, 3):
        N = 2**n
        # Branch zero contains a single active reference. The unwanted data
        # input in this branch has no overlap with that reference.
        S = 1.-2*((np.arange(1 << (N+1))[:, None] >> np.arange(N+1)) & 1)
        reports = 2*S[:, :1]*S[:, 1:]
        B = 2
        for _ in range(8):
            dims = (N*B, N*B)
            word = np.linalg.qr(rng.normal(size=dims)+1j*rng.normal(size=dims))[0]
            V = word.reshape(N, B, N, B)
            prob = np.zeros(len(S))
            for j in (0, N//2):
                for b in range(B):
                    amplitudes = S[:, 1:] @ V[:, :, j, b]
                    if j == 0:
                        amplitudes[:, b] += S[:, 0]
                    prob += (abs(amplitudes)**2).sum(axis=1)/(4*B*len(S))
            # The missing quarter is reported as zero.
            assert abs(prob.sum()-.75) < 1e-12
            z = np.trace(V[:, :, 0, :], axis1=1, axis2=2).real/B
            assert norm(prob @ reports-z) < 1e-12
            moment = reports.T @ (prob[:, None]*reports)
            assert np.linalg.eigvalsh(moment)[-1] <= 12+1e-12
            theta = rng.uniform(-np.pi, np.pi, N-1)
            delta = .01*rng.normal(size=N-1)
            w, p, _, _, a = tree(n, theta)
            u, _, _, _, b = tree(n, theta+delta)
            old = a[:, None]*(p @ w.T)
            new = b[:, None]*(p @ u.T)
            assert norm(old-new, 2) <= 2*norm(delta)+1e-12
            assert abs(norm(new)**2-n) < 1e-12
            assert np.trace(new @ moment @ new.T) <= 12*n+1e-12
    for n in range(2, 7):
        N, beta = 2**n, 1/8
        theta = np.zeros(N-1)
        _, p, _, _, a = tree(n, theta)
        for bits in range(1 << n):
            v = np.zeros(N)
            v[2**np.arange(n)] = (1.-2*((bits >> np.arange(n)) & 1))/np.sqrt(n)
            o = np.eye(N)-np.outer(np.eye(N)[0]-v, np.eye(N)[0]-v)
            y = a*(p @ v)
            assert norm(y-p @ v) < 1e-12
            u, _, _, _, b = tree(n, theta-beta*y)
            g = b*(p @ (u.T @ (o @ u[:, 0])))
            assert norm(g-y) <= 3*beta
    assert (3*beta+beta**2/8)**2 < .15
    def entropy(t):
        return -t*np.log2(t)-(1-t)*np.log2(1-t)
    assert entropy(.15)+entropy(1/16) < 1
    print("16 complex column measurements and 124 repeated-loss sign cases passed.")



if __name__ == "__main__":
    suite()
    geometry_suite()
    classical_estimate_suite()
