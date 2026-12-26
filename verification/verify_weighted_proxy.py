"""Check the Cayley proxy and ordered correction for signed, masked chains."""
import numpy as np
from numpy.linalg import norm

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def ordered(v):
    i = np.arange(len(v))
    return np.sign(np.subtract.outer(i, i))*np.outer(v, v)


def cayley(g):
    eye = np.eye(len(g))
    return np.linalg.solve(eye-g, eye+g)


def check_frame(beta, v, chains, rng):
    """Each anchor may overlap the root and all earlier marker sets."""
    eye = np.eye(len(v)+1)
    x = eye[0]
    u, b, relative = eye.copy(), eye.copy(), eye.copy()
    k = np.zeros_like(eye)
    assert norm(v) <= 1+1e-14
    for indices, anchor, weight in chains:
        markers = eye[1+indices].T
        angles = beta*weight*v[indices]
        # Apply the original rotations in chronological order.
        for e, angle in zip(markers.T, angles):
            c, s = np.cos(angle), np.sin(angle)
            left, right = anchor@u, e@u
            u += np.outer(anchor, (c-1)*left+s*right)
            u += np.outer(e, -s*left+(c-1)*right)

        t = np.tan(angles/2)
        mass = t@t
        skew = ordered(t)
        # Integrating a squared linear profile gives the midpoint identity.
        assert abs(3*norm(skew@t)**2-(mass**3-np.sum(t**6))) <= 1e-13*mass**3
        # Relative Cayley factor conjugated by the preceding proxy.
        lift = markers-np.outer(b.T@anchor+markers@t, t)/(1+mass)
        transported = lift@skew@lift.T
        plain = markers@skew@markers.T
        assert norm(transported-plain, 2) <= norm(skew@t)+2e-15
        relative = cayley(-transported)@relative

        h = np.outer(anchor, markers@t)
        b = cayley(h-h.T)@b
        k += markers@ordered(angles)@markers.T/2
        assert norm(b.T@u-relative, 2) < 5e-14

    forward = norm(u@x-b@x)
    assert forward <= .146*beta**3+5e-14
    assert norm(u.T@b-eye-k, 2) <= .146*beta**3+.00142*beta**2+.064*beta**4+5e-14

    # Reflect about the proxy root to expose the two first-column errors.
    # Also send that root to a signed marker direction to test the skew sign.
    axis = b@x
    direction = np.r_[0., v/norm(v)] if norm(v) else eye[1]
    swap = axis-b@direction
    swap /= norm(swap)
    basis, _ = np.linalg.qr(rng.normal(size=eye.shape))
    random_q = (basis*rng.choice([-1., 1.], len(eye)))@basis.T
    errors = []
    for q in (eye-2*np.outer(axis, axis), eye-2*np.outer(swap, swap), random_q):
        r = u.T@q@u@x
        z = b.T@q@b@x
        errors.append(norm(r-z-k@z))
    assert max(errors) <= .041*beta**2+1e-13
    return forward/beta**3, max(errors)/beta**2


def main():
    rng = np.random.default_rng(51409)
    results = []
    for beta in (1/8, 1/16, 1/64):
        n = 48
        chain = [(np.arange(n), np.eye(n+1)[0], 1.)]
        signs = rng.choice([-1., 1.], n)
        for profile in (np.ones(n), 1/np.sqrt(abs(np.arange(n)-23.5)),
                        np.arange(n) == 5, np.arange(n) % 47 == 0):
            v = signs*profile/norm(profile)
            results.append(check_frame(beta, v, chain, rng))

        for _ in range(16):
            lengths = rng.integers(1, 7, size=5)
            n = sum(lengths)
            groups = []
            start = 0
            for length in lengths:
                a = np.zeros(n+1)
                a[:start+1] = rng.normal(size=start+1)
                indices = np.arange(start, start+length)
                groups.append((indices, a/norm(a), rng.uniform(.1, 1.)))
                start += length
            v = rng.normal(size=n)
            v /= norm(v)
            # Mask strict ancestors or arbitrary subsets without renormalizing.
            for mask in (np.ones(n), np.arange(n) < rng.integers(n),
                         rng.integers(2, size=n), np.zeros(n)):
                results.append(check_frame(beta, v*mask, groups, rng))

    forward, response = np.max(results, axis=0)
    # Ensure the diffuse case comes close to the forward estimate.
    assert forward > .144 and response > .035
    print(f"{len(results)} signed chain tests passed with three reflections each.")
    print(f"Max forward error / beta^3 = {forward:.6g}, response error / beta^2 = {response:.6g}.")


if __name__ == "__main__":
    main()
