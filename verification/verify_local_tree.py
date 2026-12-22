"""Finite checks of the two local-probe examples. Run with python3 and NumPy."""

from math import cos, pi, sin, sqrt

import numpy as np
from numpy.linalg import norm

SQRT2 = sqrt(2)
TOL = 3e-12


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)


def unit(vector):
    return vector / norm(vector)


def anchors(size):
    """Pair left and right subtree anchors at each depth. The right label names the split."""
    stride = size // 2
    while stride:
        left = np.arange(0, size, 2 * stride)
        yield left, left + stride
        stride //= 2


def rotate(data, left, right, theta):
    c, s = np.cos(theta), np.sin(theta)
    a, b = data[left], data[right]
    data[left], data[right] = c * a - s * b, s * a + c * b


def state(theta):
    result = np.zeros_like(theta)
    result[0] = 1
    for left, right in anchors(len(theta)):
        rotate(result, left, right, theta[right])
    return result


def gradient(theta, output, adjoint):
    """Reverse the actual rotations, differentiating all angles including inactive nodes."""
    y, z = output.copy(), adjoint.copy()
    result = np.zeros_like(theta)
    for left, right in reversed(list(anchors(len(theta)))):
        result[right] = y[left] * z[right] - y[right] * z[left]
        rotate(y, left, right, -theta[right])
        rotate(z, left, right, -theta[right])
    return result


def probes(rng, base, step, active, balanced):
    radius = norm(step)
    yield np.zeros_like(base)
    yield step
    yield -step
    for k in range(1, len(active) + 1):
        h = np.zeros_like(base)
        h[active[:k]] = step[active[:k]]
        yield radius * unit(h)
    if balanced:
        # Two deeper rotations can expose B even with all first suffix angles fixed.
        h = np.zeros_like(base)
        h[[4, 6]] = radius / SQRT2
        yield h
    for _ in range(48):
        d = rng.normal(size=len(base))
        d[0] = 0
        yield radius * rng.random() * unit(d)
        # Sparse and dense perturbations, including angles below the vacuum path.
        d[active] = 0
        d[rng.random(len(base)) < 0.85] = 0
        subset = rng.choice(active, size=rng.integers(1, len(active) + 1), replace=False)
        d[subset] = rng.normal(size=len(subset))
        yield radius * unit(d)
        # Tangential perturbations on the boundary, down to small angular offsets.
        d -= (d @ step) * step / radius**2
        if norm(d) > 1e-10:
            angle = 10 ** rng.uniform(-5, 0)
            yield cos(angle) * step + radius * sin(angle) * unit(d)


def route_responses(oracle, loss, x, target, axis, v, signal, calls):
    """Run both possible physical responses through the same routing isometry."""
    responses = np.array([oracle(target, tau) for tau in (1, -1)])
    old = oracle(x, 1)
    pair = np.array([[1., 0.], [1., 0.]])
    for _ in range(calls):
        joint = np.hstack([pair[:, :1]*responses, pair[:, 1:]*old])
        common, diff = np.array([[1., 1.], [1., -1.]]) @ joint
        basis = np.array([unit(common), unit(diff)])
        assert abs(basis[0] @ basis[1]) < TOL
        pair = joint @ basis.T
    t = sqrt(1-(1-signal**2)**calls)
    b = (sqrt(8-7*t*t)-t)/4
    a = sqrt(1-b*b-t*t)
    close(pair, [[sqrt(1-t*t), t], [sqrt(1-t*t), -t]])
    submitted = pair @ np.array([unit(b*x-a*axis), v])
    for tau, y in zip((1, -1), submitted):
        win = (1-y @ loss(y, tau))/2
        close(win, .5+a*(b+t)/SQRT2)
        assert .9424 < win < .9426


def check(balanced, m, row, rng):
    signs = np.array([(-1) ** (i & row).bit_count() for i in range(m)])
    size = 16 * m if balanced else 1 << (m + 3)
    base = np.zeros(size)  # label zero is reserved for the input
    if balanced:
        base[16::16] = pi / 4
        active = 16 * np.arange(m) + 8
        z = np.where(np.arange(size) & 8, -1, 1)
        radius = 1 / (8 * sqrt(2 * m))
        b_labels, v_labels = active - 2, active - 3
    else:
        active = 1 << np.arange(m + 2, 2, -1)
        z = np.array([(-1) ** (i >> 2).bit_count() for i in range(size)])
        radius = 1 / (8 * SQRT2)
        b_labels, v_labels = active + 6, active + 5
    x = state(base)
    a, b, v = np.zeros((3, size))
    a[active] = b[b_labels] = signs / sqrt(m)
    v[v_labels] = 1 / sqrt(m)
    p, q = (a + b) / SQRT2, (a - b) / SQRT2
    delta = radius / sqrt(m)
    step = np.zeros_like(base)
    step[active] = -signs * delta
    weights = np.ones(m) if balanced else cos(delta) ** np.arange(m)
    t_star = sin(delta) * sum(weights) / sqrt(2 * m * (m if balanced else 1))
    target = state(base + step)
    close(abs(q @ target), t_star)
    close(v @ target, 0)
    slope = gradient(base + step, target, -q)
    # The signed direction is best to first order. On the path it need not
    # maximize the finite-radius signal, even within the m active coordinates.
    if not balanced and m > 1:
        tangent = slope-(slope @ step)*step/radius**2
        nearby = cos(.0001)*step+radius*sin(.0001)*unit(tangent)
        trial = state(base+nearby)
        assert a @ trial < 0 and abs(q @ trial) > t_star+1e-10
    if not balanced:
        scaled = state(base+.97*step)
        assert abs(q @ scaled) >= .97*.0623779
    reverse = state(base-step)
    assert a @ reverse > 0
    close(abs(q @ reverse), t_star)
    c = cos(delta)
    # Differentiate the ordered product independently of the reverse sweep.
    if balanced:
        weights = np.full(m, c)
    else:
        weights = np.array([c**i-sin(delta)**2*sum(c**(j-2) for j in range(i+1,m+1))
                            for i in range(1, m+1)])
        close(np.diff(weights), c**np.arange(m-1)*(1-c))
        assert min(weights) >= 1-radius**2 and max(weights) <= 1
        assert max(weights)-min(weights) <= radius**2/2
        assert (1-radius**2/4)/16 <= t_star <= 1/16
    predicted = 8*step
    predicted[active] *= weights
    close(predicted, slope)
    midpoint = (min(weights)+max(weights))/2
    assert norm(slope-8*midpoint*step) <= (0 if balanced else .001382)+TOL

    def oracle(y, tau):
        u, w = x - p, q - tau * v
        return y - (u @ y) * u - (w @ y) * w

    def loss_operator(y, tau):
        return (oracle(y, tau) - z * oracle(z * y, tau)) / 2

    # The first response is a Walsh row tensored with a fixed suffix state.
    walsh = np.array([[(-1)**(i & j).bit_count() for j in range(m)]
                      for i in range(m)])/sqrt(m)
    close(walsh @ np.stack([p[active], p[b_labels]], axis=1),
          np.outer(np.eye(m)[row], [1., 1.])/SQRT2)
    bypass = []
    for tau in (-1, 1):
        d = (x + tau * v) / SQRT2
        for _ in range(3):
            y = unit(rng.normal(size=size) + 1j * rng.normal(size=size))
            close(oracle(oracle(y, tau), tau), y)
            close(loss_operator(y, tau), a * (d @ y) + d * (a @ y))
        close(oracle(x, tau), p)
        close(oracle(q, tau), tau * v)
        bypass.append(oracle((x+q)/SQRT2, tau))
        perfect = (a-d)/SQRT2
        close(loss_operator(perfect, tau), -perfect)
        close(x @ loss_operator(x, tau), 0)
        g = gradient(base, x, 2 * loss_operator(x, tau))
        close(g, -16 * step)
        scores = []
        for fraction in np.linspace(0, 1, 11):
            y = state(base + fraction * step)
            scores.append(y @ loss_operator(y, tau))
        assert np.all(np.diff(scores) < 0)
        close(scores[-1], -2 * (x @ target) * t_star)

    close(bypass[0] @ bypass[1], 0.)
    route_responses(oracle, loss_operator, x, target, a, v, t_star, 11*m*m if balanced else 11)
    total = allowed = 0
    for h in probes(rng, base, step, active, balanced):
        total += 1
        assert norm(h) <= radius + TOL
        y = state(base + h)
        t = np.hypot(q @ y, v @ y)
        close(oracle(y, 1) @ oracle(y, -1), 1 - 2 * t**2)
        if not balanced:
            k = np.count_nonzero(h[active])
            assert t <= (1/SQRT2+radius**2)*radius*sqrt(k/m)+TOL
        losses = [y @ loss_operator(y, tau) for tau in (-1, 1)]
        assert (losses[0] <= TOL) == (losses[1] <= TOL)
        if max(losses) <= TOL:
            allowed += 1
            distance = norm(h - step)
            bound = t_star + (0 if balanced else .001382) * distance
            bound -= (2.77 if balanced else 2.76) * distance**2
            assert t <= bound + TOL, (m, row, distance, t, bound)
    return total, allowed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    rng = np.random.default_rng(2371)
    for balanced in (True, False):
        for m in (1, 2, 4, 8):
            counts = [check(balanced, m, row, rng) for row in range(m)]
            total, allowed = np.sum(counts, axis=0)
            name = "balanced" if balanced else "path"
            print(f"{name:8s} m={m}   Walsh rows={m}   probes={total}   nonincreasing={allowed}")
    print("All model checks passed.")
