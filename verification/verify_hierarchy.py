"""Repeated complex updates. Test the physical embedding and the alternating signal."""
from itertools import product
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.linalg import norm

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")


def haar(rng, d):
    q, r = np.linalg.qr(rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)))
    return q * (r.diagonal() / abs(r.diagonal()))


def reflection(u, length, arms, lam):
    """One path or two interleaved paths with a common root."""
    width = 2*len(u)
    size = width*(1 + length*len(arms))
    eye = np.eye(size)
    A = np.zeros((size, size), complex)
    edges = []
    for i, initial in enumerate(arms):
        source = slice(0, width)
        for j in range(length):
            first = width*(1 + j*len(arms) + i)
            target = slice(first, first+width)
            sign = initial*(-1)**j
            p = np.array([[1, 1j*sign], [-1j*sign, 1]])/2
            A[target, source] = np.kron(p, np.eye(len(u)))
            edges.append((target, source, sign))
            source = target
    F, G = A.conj().T@A, A@A.conj().T
    H = A + A.conj().T
    assert norm(F@G) + norm(F@F-F) + norm(G@G-G) < 1e-12
    assert norm(H@H-F-G) < 1e-12
    if len(arms) == 2:
        assert norm(F[:width, :width]-np.eye(width)) < 1e-12
    B = eye + (np.sqrt(1-lam**2)-1)*(F+G)
    known = np.block([[lam*H, B], [B, -lam*H]])
    # W acts on both copies with one masked direct call. Its inverse costs one adjoint.
    W = eye-G + G@np.kron(np.eye(size//len(u)), u)
    W = np.kron(np.eye(2), W)
    O = W@known@W.conj().T
    assert norm(O-O.conj().T) + norm(O@O-np.eye(2*size)) < 1e-12
    for target, source, sign in edges:
        z = u if sign == 1 else u.conj()
        expected = lam/2*np.block([[z.real, -z.imag], [z.imag, z.real]])
        assert norm(O[target, source].real-expected) < 1e-12
    return O, np.r_[0, width:size]


def trajectory(O, selected, steps, depth=0, bad_label=False):
    """Use every split at positive depth. Otherwise retain just the spine."""
    n = len(selected)-1
    if depth:
        markers = np.array([1 << k for k in reversed(range(depth))])[:n]
        hidden = [i for i in range(1 << depth) if i.bit_count() >= 3]
        labels = np.empty(len(O), int)
        labels[selected] = np.r_[0, markers]
        labels[np.setdiff1d(np.arange(len(O)), selected)] = hidden[:len(O)-len(selected)]
        if bad_label:
            labels[len(O)//2] = markers[0] | markers[1]
        assert len(np.unique(labels)) == len(labels)
        theta = np.zeros(1 << depth)
        levels = []
        for k in reversed(range(depth)):
            left = np.arange(0, 1 << depth, 2 << k)
            levels.append((left, left+(1 << k)))
    else:
        markers = np.arange(1, n+1)
        theta = np.zeros(n+1)
        levels = [(0, i) for i in markers]
        O = O[np.ix_(selected, selected)]
        labels = np.arange(n+1)

    def forward():
        x, arrival = np.zeros_like(theta), np.zeros_like(theta)
        x[0] = 1
        for a, b in levels:
            arrival[b] = x[a]
            c, s = np.cos(theta[b]), np.sin(theta[b])
            x[a], x[b] = c*x[a]-s*x[b], s*x[a]+c*x[b]
        return x, arrival

    x, arrival = forward()
    off = np.ones(len(x), bool)
    off[markers] = False
    for beta in steps:
        v = x.astype(complex)
        v[labels] = O@x[labels]
        for a, b in reversed(levels):
            c, s = np.cos(theta[b]), np.sin(theta[b])
            v[a], v[b] = c*v[a]+s*v[b], -s*v[a]+c*v[b]
        gradient = arrival*v.real
        theta -= beta*gradient
        x, arrival = forward()
        assert abs(norm(x)-1) < 1e-12
        yield x[np.r_[0, markers]], norm(theta), norm(gradient[off])


def check_path(u, steps, lam, arms, depth=0):
    d, stride = len(u), 2*len(u)*len(arms)
    O, selected = reflection(u, len(steps), arms, lam)
    rows = []
    words = [np.eye(d)[:, 0] for _ in arms]
    peak = 0.
    for j, (x, angle, leak) in enumerate(trajectory(O, selected, steps, depth), 1):
        assert leak < 1e-13 and norm(x[1+j*stride:]) < 1e-13
        assert angle <= lam*sum(steps[:j])+1e-13
        rows.append(x)
        scale = np.prod(-lam*steps[:j]/2)
        delta = (j+.5)*(lam*sum(steps[:j]))**2
        assert delta <= .5+1e-13
        fresh = x[1+(j-1)*stride:1+j*stride].reshape(len(arms), 2, d)
        for i, initial in enumerate(arms):
            sign = initial*(-1)**(j-1)
            words[i] = (u if sign == 1 else u.conj())@words[i]
            value = fresh[i, 0] + 1j*fresh[i, 1]
            ratio = norm(x[0]*value/scale-words[i])/delta
            assert ratio <= 1+1e-9
            peak = max(peak, ratio)
            if sign == -1:
                # Mix in a failed output at trace error <= eps. Drop its nonnegative score.
                eps = abs(scale)/4
                score = (1-eps/2)*abs(np.vdot(words[i], value))**2/2
                bound = (abs(scale)*(1-delta)-eps)**2/2
                assert score >= bound-1e-10*scale**2 and score >= scale**2/32
    return np.array(rows), peak


def haar_checks():
    rng = np.random.default_rng(20261228)
    cases = prefixes = full = 0
    peak = 0.
    for s, d in ((1, 3), (2, 2), (2, 3), (3, 2)):
        steps = np.linspace(1/8, 1/12, s)
        for _ in range(6):
            u = haar(rng, d)
            for lam in (.5, .25):
                _, ratio = check_path(u, steps, lam, ((-1)**s,), max(7, 2*d*s))
                peak = max(peak, ratio)
                cases += 1
    print(f"{cases} single paths on full trees, max error/bound {peak:.5g}.")

    peak = 0.
    rng = np.random.default_rng(281226)
    for s, d in ((1, 3), (2, 2), (3, 3), (4, 4), (5, 5), (6, 4)):
        for _ in range(6):
            u = haar(rng, d)
            steps = rng.uniform(.07, .125, size=s)
            lam = min(1., 1/(np.sqrt(2*s+1)*sum(steps)))
            rows, ratio = check_path(u, steps, lam, (1, -1))
            peak = max(peak, ratio)
            prefixes += s
            if 4*d*s <= 16:
                physical, _ = check_path(u, steps, lam, (1, -1), 4*d*s)
                assert norm(physical-rows) < 1e-12
                full += s
    print(f"{prefixes} two-path prefixes, {full} full-tree comparisons, max error/bound {peak:.5g}.")

    # Check the common tolerance example with unit coupling.
    steps = np.full(3, 1/8)
    assert np.prod(steps/2)/4 == 1/16384
    check_path(haar(rng, 3), steps, 1., (1, -1))

    O, selected = reflection(np.eye(2), 2, (1,), .5)
    leak = list(trajectory(O, selected, [1/8]*2, 8, bad_label=True))[-1][2]
    assert leak > .01
    # Two identical first projections destroy idempotence. On successive
    # edges they make the adjacency norm exceed one.
    p = np.array([[1, 1j], [-1j, 1]])/2
    F = 2*p
    assert norm(F@F-F, 2) > 1
    H = np.kron([[0, 1, 0], [1, 0, 1], [0, 1, 0]], p)
    assert norm(H, 2) > 1.4
    print(f"Weight-two reserve leaks {leak:.5g}. Both projector controls detected.")


def tagged_path(edges, tags, lam, gaussian):
    """Use the Gaussian matrix sine with all jumps or the tagged linear path."""
    s, d = len(edges), len(edges[0])
    size = 1+s*d
    T = np.zeros((size, size), complex)
    rows = [slice(0, 1)] + [slice(1+i*d, 1+(i+1)*d) for i in range(s)]
    for i, (edge, tag) in enumerate(zip(edges, tags, strict=True)):
        T[rows[i+1], rows[i]] = edge*tag
    x, v = np.linalg.eigh(T + T.conj().T)
    x *= lam
    top, side = (np.sin(x), np.cos(x)) if gaussian else (x, np.sqrt(1-x*x))
    C, B = (v*top)@v.conj().T, (v*side)@v.conj().T
    O = np.block([[C, B], [B, -C]])
    assert norm(O@O-np.eye(2*size)) < 1e-12
    state, _, _ = list(trajectory(O, np.arange(size), [1/8]*s))[-1]
    return state[0]*state[rows[-1]]


def tag_checks():
    d = 3
    for gaussian in (True, False):
        rng = np.random.default_rng(128822)
        worst = 0.
        for s in range(1, 6):
            if gaussian:
                edges = []
                for i in range(s):
                    shape = (d, d if i else 1)
                    edges.append((rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2*d))
            else:
                u = haar(rng, d)
                edges = [u[:, :1]] + [u]*(s-1)
            signs = [(-1)**(s-i) for i in range(s)]
            y = np.ones(1)
            for edge, sign in zip(edges, signs, strict=True):
                y = (edge if sign == 1 else edge.conj())@y
            signal, shared = np.zeros(d, complex), np.zeros(d, complex)
            scales = (.2, .1, .05)
            observed = np.zeros((3, d), complex)
            for tags in product((1, 1j), repeat=s):
                chi = np.prod(np.power(np.asarray(tags, complex), signs))
                x = np.ones(1)
                for edge, tag in zip(edges, tags, strict=True):
                    x = (edge*tag).real@x
                signal += chi.conjugate()*x
                if len(set(tags)) == 1:
                    shared += chi.conjugate()*x
                for k, lam in enumerate(scales):
                    observed[k] += chi.conjugate()*tagged_path(edges, tags, lam, gaussian)/(-lam/8)**s
            assert norm(signal-y) < 1e-12
            if s == 2:
                # The common phase has only two settings instead of four.
                assert norm(2*shared-y) > 1e-4
            errors = norm(observed-y, axis=1)/norm(y)
            assert np.all((.18 < errors[1:]/errors[:-1]) & (errors[1:]/errors[:-1] < .34))
            worst = max(worst, errors[-1])
        model = "Gaussian sine" if gaussian else "Tagged Haar"
        print(f"{model}, lengths 1 to 5, max relative error at 0.05 is {worst:.5g}.")


if __name__ == "__main__":
    haar_checks()
    tag_checks()
