"""Finite checks for comparisons on hidden transfers and distance bands.

These check identities on concrete inputs. The uniform query and operator
estimates use the analytic proofs in science/.
"""
from itertools import combinations, product
import numpy as np

rng = np.random.default_rng(571302)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=4.e-12, rtol=4.e-12)


def bit_sums():
    # Every address and both pair alignments. A small clipping threshold
    # exercises saturation as well as the strictly linear region.
    length = 10
    addresses = np.array(list(product([-1., 1.], repeat=length)))
    count = 0
    for height in (2, 6):
        values = np.clip(addresses.sum(axis=1)/height, -1., 1.)
        mean = [values.reshape(2**j, -1).mean(axis=1)
                for j in range(length+1)]
        for i, h in enumerate(addresses):
            a, gains = [], []
            for j in range(length):
                node = i >> (length-j-1)
                slope = height*(mean[j+1][node | 1]-mean[j+1][node & ~1])/2
                assert -.0000001 <= slope <= 1.0000001
                a.append(slope)
                gains.append(height*h[j]*(values[i]-mean[j+1][node ^ 1]))
            for offset in (0, 1):
                active = [j for j in range(offset, length-1, 2)
                          if h[j] != h[j+1]]
                direct = sum(gains[j]+gains[j+1] for j in active)
                folded = sum(2*a[j]+a[j+1] for j in active)
                close(direct, folded)
                assert folded >= 0
                count += 1
    print(count, "address, alignment and clipping cases passed.")


def suffixes():
    # Conditioning on even parity changes the joint law, while retaining
    # the low moments used in both tests.
    length = 8
    all_bits = np.array(list(product([-1, 1], repeat=length)))
    suffix = all_bits[all_bits.prod(axis=1) == 1]
    for k in range(1, 5):
        for js in combinations(range(length), k):
            close(suffix[:, js].prod(axis=1).mean(), 0.)
    for t in range(1, length+1):
        _, size = np.unique(suffix[:, :t], axis=0, return_counts=True)
        assert size.max()/len(suffix) <= 3/t**2
        z = suffix[:, :t].sum(axis=1)
        close(np.mean(z**4), 3*t*t-2*t)
        for offset in (0, 1):
            end = offset+2*((t-offset)//2)
            x = suffix[:, offset:end:2] != suffix[:, offset+1:end:2]
            close(x.sum(axis=1).var(), x.shape[1]/4)
    print("Four-wise suffix moments, prefixes and both pair counts passed.")


def clifford():
    # Three generators suffice to distinguish commutators from the dot.
    x = np.array([[0., 1.], [1., 0.]])
    z = np.diag([1., -1.])
    gammas = np.array([np.kron(x, np.eye(2)), np.kron(z, x),
                       np.kron(z, z)])

    def gamma(v):
        return np.einsum("i,ijk->jk", v, gammas)

    eye = np.eye(4)
    for _ in range(50):
        real, sine, b = rng.normal(size=(3, 3))
        model = rng.normal(size=3)
        center, radius = rng.normal(size=(2, 3))
        pred = np.sin(model)+np.cos(model)*(radius-model)
        true = np.sin(radius)*np.cos(center)
        assert np.all(np.abs(true-pred) <=
                      .5*((radius-model)**2+center**2)+1.e-13)
        a = gamma(real-pred)
        r = gamma(b)
        commutator = a@r-r@a
        close(np.trace(commutator), 0.)
        for sign in (1, -1):
            col = (gamma(real)-1j*sign*gamma(sine)-gamma(pred))@r
            test = sign*1j*(col-col.conj().T)
            close(test, 2*(sine@b)*eye+sign*1j*commutator)
            close(np.trace(test)/4, 2*(sine@b))
    print("100 signed Clifford cancellations and Taylor bounds passed.")


def radial():
    # Equal total in each band, with opposite side transfers at the ends.
    bits = 15
    d = np.arange(16, 1024)
    band = np.floor(np.log2(d)).astype(int)
    w = .075
    p = (w/d)/np.bincount(band, weights=1./d)[band]
    drift = np.where(band == 4, .13, np.where(band == 9, -.13, 0.))
    close(p@drift, 0.)
    mid = 1-2*p.sum()
    theta = mid+2*np.cumsum(p)-p
    psi = 2*np.cumsum(p*drift)-p*drift
    for side in (-1, 1):
        for f in (np.sin, np.cos):
            samples = [(1+side*nu*drift)*f(side*theta+nu*psi)
                       for nu in (1, -1)]
            even = (samples[0]+samples[1])/2
            odd = (samples[0]-samples[1])/2
            if f is np.sin:
                close(even, side*(np.sin(theta)*np.cos(psi)
                                  + drift*np.cos(theta)*np.sin(psi)))
                close(odd, np.cos(theta)*np.sin(psi)
                      + drift*np.sin(theta)*np.cos(psi))
            else:
                close(even, np.cos(theta)*np.cos(psi)
                      - drift*np.sin(theta)*np.sin(psi))
                close(odd, side*(drift*np.cos(theta)*np.cos(psi)
                                 - np.sin(theta)*np.sin(psi)))

    for h in (8192, 8193, 10923, 16383, 16384, 18411, 20480):
        labels = np.r_[h-d, h, h+d]
        mass = np.r_[p*(1-drift), mid, p*(1+drift)]
        close(mass.sum(), 1.)
        total = 0.
        for depth in range(1, bits+1):
            width = 2**(bits-depth)
            key = labels//width
            groups = np.bincount(key, weights=mass)
            kept = groups[h//width]
            groups[h//width] = 0
            energy = groups@groups
            total += energy
            missing = mid+2*p[d < width].sum()-kept
            assert -1.e-12 <= missing <= np.sqrt(2*energy)+1.e-12
            if width in 2**np.unique(band):
                assert energy >= w*w-1.e-12
        assert total >= len(np.unique(band))*w*w
    print("Opposite transfers, seven centers and 105 prefix boundaries passed.")


def power_series():
    # Use a nonnormal contraction to check multiplication order. The exit
    # at degree j is taken before applying the next power.
    from math import factorial
    m = 14
    t = rng.normal(size=(3, 3))
    t /= 1.2*np.linalg.norm(t, 2)
    coef = [rng.normal(size=(3, 3)) for _ in range(m+1)]
    weights = np.array([3.**j/factorial(j) for j in range(m+1)])
    remaining = np.cumsum(weights[::-1])[::-1]
    feed, out = np.eye(3), np.zeros((3, 3))
    for j, (u, c, s) in enumerate(zip(coef, weights, remaining)):
        exit_block = np.sqrt(c/s)*feed
        close(exit_block, np.sqrt(c/remaining[0])*np.linalg.matrix_power(t, j))
        out += np.sqrt(c/remaining[0])*u@exit_block
        if j < m:
            feed = np.sqrt(remaining[j+1]/s)*t@feed
    close(out, sum(c*u@np.linalg.matrix_power(t, j)
                   for j, (u, c) in enumerate(zip(coef, weights)))/remaining[0])

    theta, omega = .81, .74
    for j in range(2, 12, 2):
        grid = np.linspace(-.5, .5, j+1)
        close(np.diff(grid**(j-1), n=j)[0], 0.)
        diff = np.diff(np.sin(theta+omega*grid), n=j)[0]
        close(diff, (-1)**(j//2)*np.sin(theta)*(2*np.sin(omega/(2*j)))**j)
    print("Shared powers, exit amplitudes and even sine differences passed.")


if __name__ == "__main__":
    bit_sums()
    suffixes()
    clifford()
    radial()
    power_series()
