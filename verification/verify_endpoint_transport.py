"""Seeded checks of the geometric bins, critical derivative and phase echo.

Requires Python 3 and NumPy. These finite examples test signs and matrix
identities. They do not establish the analytic error bounds for all depths.
"""
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

SEED = 20260519
RNG = np.random.default_rng(SEED)
BETA = 1 / 8


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def close(left, right, tol=4e-12):
    np.testing.assert_allclose(left, right, atol=tol, rtol=0)


def wedge(a, b):
    return np.outer(a, b) - np.outer(b, a)


def rotation(a, b, theta):
    """The first row is (cos theta, sin theta) in the (a,b) basis."""
    projector = np.outer(a, a) + np.outer(b, b)
    return np.eye(a.size) + np.sin(theta) * wedge(a, b) - 2 * np.sin(theta/2)**2 * projector


def path(angles, rho):
    """Compare physical updates with pullback along a signed high path."""
    basis = np.eye(len(angles) + 1)
    root = basis[0]
    old = basis.copy()
    new = basis.copy()
    target = basis.copy()
    active = 0
    incoming, masks, increments = [], [], []
    for i, (theta, r) in enumerate(zip(angles, rho), 1):
        direction, marker = basis[active], basis[i]
        amplitude = old[active, 0]
        incoming.append(amplitude * old[active])
        masks.append([active] + list(range(i, len(basis))))
        target = rotation(old[active], marker, BETA*r*amplitude) @ target
        split = rotation(direction, marker, theta)
        new = rotation(direction, marker, theta + BETA*r*amplitude) @ new
        old = split @ old
        if abs(split[i, active]) > abs(split[active, active]):
            active = i
        increments.append(split[active, i] / old[active, 0])

    close(old.T @ new, target)
    incoming = np.stack(incoming)
    prob = np.sum(incoming**2, axis=1)
    q = np.array(increments[:-1])
    close(q*q, np.diff(1/prob))
    close(incoming / prob[:, None],
          root + np.tril(np.ones((len(q)+1, len(q))), -1) @ (q[:, None]*basis[1:-1]))
    for i, mask in enumerate(masks):
        close(incoming[i], old[mask].T @ (old[mask] @ root))
    return incoming, prob, q


def critical(a, markers, u):
    """Use the exact phase root of this finite chain and test both signs."""
    t = np.tan(BETA * u/2)
    lo, hi = 0., 1.
    for _ in range(80):
        z = (lo + hi)/2
        if np.arctan(t*t/z).sum() > np.pi/2 + np.arctan(z):
            lo = z
        else:
            hi = z
    r = t / np.sqrt(z)
    alpha = np.arctan(r*r)
    phi = 2*np.cumsum(alpha) - alpha - alpha.sum()
    y = r*np.cos(alpha)*np.exp(1j*phi)
    close(t @ y, np.sqrt(z)*np.sin(alpha.sum()))
    p = y @ markers - a*(t @ y)
    b = y @ markers + a*(t @ y)
    scale = np.linalg.norm(p)
    p, b = p/scale, b/scale
    angle = 2*np.arctan(z)
    ident = np.eye(len(a))
    star = wedge(a, t @ markers)
    bare = np.linalg.solve(ident - star, ident + star)
    ordered = ident.copy()
    for e, weight in zip(markers, u):
        ordered = rotation(a, e, BETA*weight) @ ordered
    for sign, v, w in ((1, p, b), (-1, p.conj(), b.conj())):
        close(bare @ v, w)
        close(ordered @ v, np.exp(1j*sign*angle)*w)
    return p, b, angle, bare, ordered


def interpolated(t, initial, change, markers, rho):
    """Evaluate the product and its derivative using the body derivative."""
    product = np.eye(len(initial))
    body = np.zeros_like(product)
    for e, delta, weight in zip(markers, change, rho):
        v = initial + t*delta
        length = np.linalg.norm(v)
        direction = v / length
        speed = direction @ delta
        tangent = (delta - speed*direction) / length
        theta = BETA*weight*length
        local = (BETA*weight*speed*wedge(direction, e)
                 + np.sin(theta)*wedge(tangent, e)
                 + (np.cos(theta)-1)*wedge(tangent, direction))
        body += product.T @ local @ product
        product = rotation(direction, e, theta) @ product
    return product, product @ body


def drift_check():
    """Include signs, exchanges of the high child and repeated probabilities."""
    n = 19
    width_ratios, remainder, derivative_errors = [], [], []
    projected = []
    rho = RNG.normal(size=n)
    rho[0] = 0
    rho /= np.linalg.norm(rho)
    base = RNG.integers(-2, 3, size=n) * (np.pi/2)
    base[0] = np.pi/2
    tilt = RNG.normal(size=n)
    tilt[1::4] = 0
    tilt /= np.linalg.norm(tilt)
    for scale in (.08, .04, .02, .01):
        angles = base + scale*tilt
        angles[0] = base[0] + .07
        incoming, prob, q = path(angles, rho)
        check(prob.min() > .5, "path left the high region")
        # The first split precedes the group, tilting its anchor away from x.
        rows, prob, q = incoming[1:], prob[1:], q[1:]
        markers = np.eye(n+1)[2:]
        a = rows[0]/np.sqrt(prob[0])
        u = np.sqrt(prob[0])*rho[1:]
        x = u*u
        p, b, _, _, rounded = critical(a, markers, u)
        coord = 1/prob - 1
        width = 1.1*(coord[-1] - coord[0])
        distance = np.maximum(np.subtract.outer(coord, coord), 0.) / width
        spread = x @ np.sqrt(distance) @ x
        weighted_sum = 0.
        for i in range(len(rows)):
            # Repeated old probabilities make zero distances possible.
            positive = distance[i, :i] > 1e-13
            cost = np.sum(q[:i][positive]**2 / np.sqrt(distance[i, :i][positive]))
            check(cost <= 2*width + 2e-13, "discrete integral bound")
            weighted_sum += x[i] * np.sum(abs(q[:i]*u[:i]))
            close(rows[i]/prob[i], rows[0]/prob[0] + q[:i] @ markers[:i])
        width_ratios.append(weighted_sum / np.sqrt(2*width*spread))
        check(width_ratios[-1] <= 1 + 2e-12, "weighted drift bound")

        def sample(t):
            return interpolated(t, rows[0], rows-rows[0], markers, rho[1:])

        zero, tangent = sample(0.)
        close(zero, rounded)
        for t in (0., .43):
            value, derivative = sample(t)
            close(value.T @ derivative + derivative.T @ value, np.zeros_like(value))
            eps = 3e-4
            numeric = (sample(t+eps)[0] - sample(t-eps)[0]) / (2*eps)
            derivative_errors.append(np.linalg.norm(numeric - derivative, 2))
            close(numeric, derivative, 2e-10)
            for v, w in ((p, b), (p.conj(), b.conj())):
                close(np.vdot(w, numeric @ v), np.vdot(w, derivative @ v), 2e-10)
        remainder.append(np.linalg.norm(sample(1.)[0] - zero - tangent, 2))
        projected.append(abs(np.vdot(b, tangent @ p)) / np.sqrt(width*spread))
    ratios = np.array(remainder[:-1]) / remainder[1:]
    check(np.min(ratios) > 3.5 and np.max(ratios) < 4.5, "quadratic drift remainder")
    check(min(projected) > 1e-6, "degenerate projection example")
    print("Signed-path checks, weighted bound ratios", np.round(width_ratios, 5))
    print("Maximum derivative error", f"{max(derivative_errors):.3e}",
          "projected drift divided by sqrt(width * spread)", np.round(projected, 6))
    print("Drift remainder ratios at halved tilts", np.round(ratios, 5))


def quadrature_check():
    """Test square-root scaling above cutoff and the envelope on both sides."""
    cutoff = .0125
    gaps = np.geomspace(cutoff**2, 1, 31)
    test = np.r_[0., gaps[:5]*1e-5, gaps]
    # The integral of t^(-3/2) sin(t) on (0,infinity) is sqrt(2*pi).
    lo, hi = np.log(1e-6), np.log(1e5/cutoff**2)
    grid = np.exp(np.linspace(lo, hi, int(np.ceil((hi-lo)/.0005))+1))
    weights = -2*np.diff(1/np.sqrt(grid))/np.sqrt(2*np.pi)
    estimates = np.zeros_like(test)
    envelope = np.zeros_like(test)
    for start in range(0, len(weights), 2048):
        c = weights[start:start+2048]
        values = np.sin(np.outer(grid[start:start+len(c)], test))
        estimates += c @ values
        envelope += c @ abs(values)
    rel = max(abs(estimates[-len(gaps):]/np.sqrt(gaps) - 1))
    check(rel < .01, "square-root quadrature tolerance")
    check(np.all(envelope <= 2*np.sqrt(test)), "absolute sine envelope")
    print("Maximum sampled relative quadrature error", f"{rel:.3e}")


def echo_check():
    """Use a short product of exact rank-one phases with a nonzero root."""
    n = 17
    ident = np.eye(n+1)
    root, markers = ident[0], ident[1:]
    response = RNG.uniform(.65, 1.35, n) * RNG.choice([-1., 1.], size=n)
    response *= np.sqrt(1 - .11**2)/np.linalg.norm(response)
    v = np.r_[.11, response]
    normal = root - v
    objective = ident - 2*np.outer(normal, normal)/(normal @ normal)
    close(objective @ root, v)
    p, b, angle, bare, target = critical(root, markers, response)
    Z = ident - 2*np.outer(root, root)
    coords = np.r_[0., np.sort(RNG.uniform(.02, .99, n))]
    # Test phase products independently of the quadrature accuracy above.
    terms = [(0.45, .37), (1.3, .29), (2.55, .11), (3.1, .04)]
    delta = np.subtract.outer(coords, coords)
    kernel = sum(weight*np.sin(freq*delta) for freq, weight in terms)
    skew = np.outer(v, v) * kernel
    first = -2 * skew
    expected = first + Z @ first @ Z
    check(np.linalg.norm(first[0]) > .01, "missing pre-echo root interference")
    close(expected[0], np.zeros(n+1))
    close(expected[:, 0], np.zeros(n+1))
    close(expected[1:, 1:], -4*skew[1:, 1:])

    def phases(time):
        result = ident.astype(complex)
        for freq, weight in terms:
            pair = ident
            projectors = []
            for sign in (1, -1):
                tag = np.diag(np.exp(1j*sign*freq*coords))
                phase = ident.astype(complex)
                phase[0, 0] = np.exp(1j*sign*weight*time)
                pair = pair @ tag @ objective @ phase @ objective @ tag.conj().T
                state = tag @ v
                projectors.append(np.outer(state, state.conj()))
            xi = np.expm1(1j*time*weight)
            plus, minus = projectors
            close(pair-ident, xi*(plus-minus) @ (ident + xi.conjugate()*minus))
            result = result @ pair
        return result, result @ Z @ result @ Z

    eps = 2e-5
    plus, echo_plus = phases(eps)
    minus, echo_minus = phases(-eps)
    close((plus-minus)/(2*eps), first, 4e-10)
    close((echo_plus-echo_minus)/(2*eps), expected, 4e-10)
    derivative = ((echo_plus @ bare).conj().T - (echo_minus @ bare).conj().T) @ target/(2*eps)
    gain = np.vdot(b[1:], 1j*skew[1:, 1:] @ b[1:]).real
    check(gain > .01, "degenerate signed comparison")
    signs = []
    for sign, test in ((1, p), (-1, p.conj())):
        signed_derivative = sign*np.vdot(test, derivative @ test).imag
        close(signed_derivative, -4*np.cos(angle)*gain, 6e-10)
        check(signed_derivative < 0, "comparison moves toward the wrong phase")
        signs.append(signed_derivative)
    remainders = []
    for time in (.02, .01, .005):
        _, echo = phases(time)
        close(echo.conj().T @ echo, ident)
        remainders.append(np.linalg.norm(echo-ident-time*expected, 2))
    check(min(np.array(remainders[:-1])/remainders[1:]) > 3.8, "echo remainder")
    print("Root derivative norms before and after cancellation",
          np.round([np.linalg.norm(first[0]), np.linalg.norm(expected[0])], 6))
    print("Signed imaginary derivatives at both critical inputs", np.round(signs, 8))


def outside_check():
    """Check exterior compression and cyclic order even with a leaking bin."""
    size = 13
    basis = np.eye(size)

    def random_unitary():
        z = RNG.normal(size=(size, size)) + 1j*RNG.normal(size=(size, size))
        return np.linalg.qr(z)[0]

    # Root, earlier, dominant and later coordinates, including low markers.
    support = [0, 4, 5, 6, 7]

    def outside_product(time, labels, actual):
        product = basis.copy()
        for i in labels:
            a = basis[0] + .12*basis[i-1]
            if actual:
                a = a + .04*basis[i-2]
            a /= np.linalg.norm(a)
            product = rotation(a, basis[i], time*(.31 if i % 2 else -.23)) @ product
        return product

    early = [2, 3]
    late = [8, 9, 10, 11, 12]
    errors = []
    for time in (.1, .05, .025):
        before = outside_product(time, early, False)
        after = outside_product(time, late, False)
        true_before = outside_product(time, early, True)
        true_after = outside_product(time, late, True)
        residuals = [true_before @ before.T - basis, after.T @ true_after - basis]
        errors.append([np.linalg.norm(d[np.ix_(support, support)], 2) for d in residuals])
    # The first-order discrepancy involves an outside marker and vanishes
    # under compression, leaving quadratic error on both sides.
    ratios = np.array(errors[:-1])/np.array(errors[1:])
    check(np.all(ratios > 3.8), "outside compression retained linear error")
    circuit, active, echo, correction = [random_unitary() for _ in range(4)]
    desired = true_after @ active @ true_before
    implementation = correction @ echo @ after @ circuit @ before
    relative = implementation.conj().T @ desired
    regrouped = (circuit.conj().T @ after.T @ echo.conj().T @ correction.conj().T
                 @ true_after @ active @ true_before @ before.T)
    close(before @ relative @ before.T, regrouped)
    print("Minimum outside compression remainder ratio", f"{np.min(ratios):.5f}")


def cutoff_check():
    """Use the mesh with no index offset, including repeated coordinates."""
    delta = 1/8
    beta = 1/8
    angle = 2*np.arctan(.159*beta**2)
    threshold = 2*np.sin(angle/2)
    steps = []
    for exponent in (5, 10, 20, 40):
        slack = 2.**(-exponent)
        loss = 3.
        cutoff = slack/(2 + 2*loss)
        start = 0.
        widths = []
        positions = np.r_[0., 0., cutoff**2, cutoff, .2, .2, .9]
        assigned = np.zeros(len(positions), dtype=int)
        while start < 1:
            width = delta*(start+cutoff)
            assigned += (positions >= start) & (positions < start+width)
            widths.append(width)
            start += width
        check(np.all(assigned == 1), "repeated or unassigned path coordinate")
        steps.append(len(widths))
        expected = np.log1p(1/cutoff)/np.log1p(delta)
        check(len(widths) == int(np.ceil(expected)), "geometric cutoff cost")
        # Distances too small for the relative sine quadrature bound.
        mass = np.arange(1., 8.)
        mass /= mass.sum()
        coords = cutoff**2 * positions
        gaps = np.abs(np.subtract.outer(coords, coords))
        check(mass @ np.sqrt(gaps) @ mass <= cutoff, "unpaid unresolved pairs")
        # Convert both signed sine bounds back into literal chord error.
        theta = np.arcsin(np.sin(angle)+loss*cutoff)
        check(theta < np.pi/3, "lost principal branch")
        for sign in (-1, 1):
            check(abs(np.exp(1j*sign*theta)-1) <= threshold+slack,
                  "uniform slack conversion")
    print("Variable-cutoff mesh sizes", steps)


if __name__ == "__main__":
    print(f"seed={SEED}")
    drift_check()
    quadrature_check()
    cutoff_check()
    echo_check()
    outside_check()
    print("All finite transport checks passed.")
