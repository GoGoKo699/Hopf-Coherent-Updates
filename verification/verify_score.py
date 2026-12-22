"""One-reflection comparisons. Full trees for small sizes, path coordinates for large n."""
from math import asin, ceil, cos, log, pi, sin, sqrt

import numpy as np

from verify_hopf_update import tree


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-11, rtol=0)


def single_score():
    # Mean of a uniform number of Grover rotations, including endpoints.
    theta = np.linspace(0,np.pi/2,10001)
    p = np.sin(theta)**2
    for k in (1,2,3,4,8,13,37,64,100):
        success = sum(np.sin((2*i+1)*theta)**2 for i in range(k))/k
        z = np.minimum(1,k*k*p)
        assert min(success-z/4) >= -1e-14
        assert max((1-success)**3-(1-9*z/16)) <= 1e-14


def schedule(x, oracle, proj, steps):
    """Average the random searches directly on the old state, counting all misses."""
    rotation = (2*np.outer(x, x)-np.eye(len(x))) @ oracle
    miss = max(0., 1-np.linalg.norm(proj @ x)**2)
    cost = 0
    yield miss
    for stage in range(steps):
        length = ceil(1.25**stage)
        probe = x
        hits = []
        for _ in range(length):
            hits.append(np.linalg.norm(proj @ probe)**2)
            probe = rotation @ probe
        miss *= max(0., 1-np.mean(hits))**3
        cost += 3*length
        assert cost <= 12*(1.25**(stage+1)-1)+3*(stage+1)
        yield miss


def full_trees(rng):
    tests = 0
    for n in range(2, 6):
        d = 2**n
        for rank in (0, 1, d//2, d-1, d):
            u = np.linalg.qr(rng.normal(size=(d, d)))[0][:, :rank]
            proj = u @ u.T
            oracle = np.eye(d)-2*proj
            for beta in (1/32, 1/8):
                angles = rng.uniform(-pi, pi, d-1)
                for step in range(9):
                    frame, _, _, markers, incoming = tree(n, angles)
                    state = frame[:, 0]
                    response = oracle @ state
                    p = np.linalg.norm(proj @ state)**2
                    if step == 0:
                        initial = min(1., p)
                        failures = schedule(state, oracle, proj, 8)
                        minus = (state-response)/2
                        submitted = np.outer(minus, minus)+(1-initial)*np.outer(state, state)
                        close(np.trace(submitted), 1.)
                        close(np.trace(proj @ submitted), 1-(1-initial)**2)
                        # Act on the branch only on the orthogonal complement of state.
                        record = np.array([state, response])/sqrt(2)
                        along = np.outer(record @ state, state)
                        hz = np.array([[1., -1.], [1., 1.]])/sqrt(2)
                        out = along+hz @ (record-along)
                        r = 1-initial
                        two = np.linalg.norm(out @ proj)**2
                        close(two, initial*(r*r+(initial+sqrt(2)*r)**2))
                    assert next(failures) <= 1-p+2e-11
                    if step <= 2:
                        assert p <= two+2e-11
                    assert 1-p >= (1-initial)**((1+2*beta)**(2*step))-2e-11
                    angles -= beta*incoming*(markers.T @ response)
                    tests += 1
    print(f'{tests} full-tree scores, both branch strategies and randomized searches passed.')


def path(t):
    prefix = np.r_[1., np.cumprod(np.cos(t))]
    return np.r_[prefix[-1], prefix[:-1]*np.sin(t)]


def direction(t, w):
    x = path(t)
    tail = np.cumsum(np.r_[w[1:]*x[1:], x[0]*w[0]][::-1])[::-1][1:]
    return np.cumprod(np.cos(t))*w[1:] - np.tan(t)*tail


def iterate(n, w, signs, a, steps, rng):
    t = np.zeros(n)
    for k in range(steps+1):
        x = path(t)
        z, g, d = w @ x, direction(t, w), a*1.25**k
        assert 0 < z <= d+1e-11
        assert np.linalg.norm(t) <= d-a+1e-11
        assert (1-d*d)**2-1e-11 <= g @ g <= 1+1e-11
        assert min(t*signs) >= -1e-11 and sqrt(n)*max(abs(t)) <= d-a+1e-11
        if n <= 64:
            probe = rng.normal(size=n)
            probe /= np.linalg.norm(probe)
            fd = (path(t+1e-5*probe)-path(t-1e-5*probe))/(2e-5)
            assert abs(fd @ w-g @ probe) < 1e-9
        if k < steps:
            t = t+.25*z*g
            new = path(t) @ w
            assert new >= 1.25*z*(1-.05*d-.4*d*d)-1e-11
            assert 1-new**2 >= (1-z*z)**(1.25**2)-1e-11
    assert z >= 163/720
    return x


def sign_readout(w, a):
    """Test actual products with a known reference and partly learned signs."""
    n = len(w)-1
    for size in range(ceil(n/8)):
        h = np.zeros(n+1)
        if size:
            h[1:size+1] = np.sign(w[1:size+1])/sqrt(size)
        else:
            h[0] = 1.
        ref = w.copy()
        ref[size+1:] = abs(ref[size+1:])
        alpha = asin(h @ ref)
        branches = np.array([h, h])/sqrt(2)
        for b, target in zip(branches, (w, ref)):
            for _ in range(round(pi/(4*alpha))):
                b -= 2*target*(target @ b)
                b[:] = 2*h*(h @ b)-b
        data = np.array([[1., 1.], [1., -1.]]) @ branches[:, size+1:]/sqrt(2)
        close(data[0, w[size+1:] < 0], 0.)
        close(data[1, w[size+1:] > 0], 0.)
        assert np.linalg.norm(data)**2 >= (1-size/n)*cos(a)**2-1e-11


def growing(rng):
    for n in (2, 4, 8, 16, 32, 64, 128, 1024, 16384):
        steps = ceil(log(sqrt(n))/log(1.25))
        a = 1.25**(-steps)/4
        signs = rng.choice([-1, 1], n)
        known = np.r_[sin(a), np.full(n, cos(a)/sqrt(n))]
        w = known*np.r_[1, signs]
        coeff = iterate(n, known, np.ones(n), a, steps, rng)
        x = iterate(n, w, signs, a, steps, rng)
        close(x, coeff*np.r_[1, signs])
        k = round(pi/(4*a))
        lam = sin(2*k*a)
        vector = np.array([sin(a), cos(a)])
        double = np.diag([1., -1.]) @ (np.eye(2)-2*np.outer(vector, vector))
        close(np.linalg.matrix_power(double, k)[:, 0], [cos(2*k*a), lam])
        source = np.r_[1., cos(2*k*a), lam*signs/sqrt(n)]/sqrt(2)
        weights = np.r_[coeff[0], 0., sqrt(n)*coeff[1:]/lam]/sqrt(2)
        assert max(abs(weights)) <= 1
        # Reflect about the prepared state after flipping the successful flag.
        prepared = np.r_[source*weights, source*np.sqrt(1-weights**2)]
        close(prepared[:n+2], np.insert(x/2, 1, 0.))
        flipped = prepared.copy()
        flipped[:n+2] *= -1
        amplified = 2*prepared*(prepared @ flipped)-flipped
        close(amplified, np.r_[np.insert(x, 1, 0.), np.zeros(n+2)])
        budget = ceil(1.25**(2*steps))-1
        assert (1-w[0]**2)**(budget+1) <= 1-(w @ x)**2+1e-10
        if n <= 128:
            sign_readout(w, a)
        print(f'n={n:5d}, steps={steps:2d}, final p={(w @ x)**2:.7f}, '
              f'copy budget={budget}, compiled calls={3*k}')


if __name__ == '__main__':
    random = np.random.default_rng(174)
    single_score()
    full_trees(random)
    growing(random)
