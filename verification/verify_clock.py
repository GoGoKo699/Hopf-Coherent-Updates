"""Check the signed real frame reduction on all columns, including a live helper.

The short frame compilers are modeled by unitary extensions. This checks the
clock and cancellation identities, not the cost of native synthesis.
"""
import numpy as np
from verify_hopf_update import tree


def translated_clock(c):
    """Translate the nonzero orbit of multiplication by x to start at zero."""
    assert c in (3, 4)  # x^c + x + 1 is primitive for both sizes.
    size = 1 << c
    companion = np.eye(c, k=-1, dtype=int)
    companion[:2, -1] = 1
    powers = 1 << np.arange(c)
    bits = ((np.arange(size)[:, None] ^ 1) & powers) != 0
    advance = ((bits @ companion.T % 2) @ powers) ^ 1
    orbit = [0]
    for _ in range(size - 2):
        orbit.append(advance[orbit[-1]])
    assert set(orbit) == set(range(size)) - {1}
    assert advance[orbit[-1]] == 0 and advance[1] == 1

    # Test the swap-conjugated shift for every initial borrowed word.
    x, y = np.indices((size, size))
    inverse = np.argsort(advance)
    for enabled in (False, True):
        u, v = x, inverse[y]
        if enabled:
            u, v = v, u
        v = advance[v]
        if enabled:
            u, v = v, u
        assert np.array_equal(u, advance[x] if enabled else x)
        assert np.array_equal(v, inverse[y] if enabled else y)
    return advance, orbit


def check_strip(n, m, rng):
    """Compare a complete n-bit strip against the original tree in wire order."""
    c = m.bit_length()
    t, prefix = m - c - 1, n - m
    assert t > 0
    size, width = 1 << n, n - c - 1
    angles = np.zeros(size - 1)
    start, stop = (1 << prefix) - 1, (1 << width) - 1
    angles[start:stop] = rng.uniform(-2*np.pi, 2*np.pi, stop-start)
    target = tree(n, angles)[0]
    advance, orbit = translated_clock(c)
    # The embedded frames put the clock first and preserve the original
    # prefix by setting its rotation angles to zero on every clock branch.
    v = np.zeros(size//2 - 1)
    r = np.zeros_like(v)
    sign = np.ones(size)
    data = np.arange(1 << width)
    shift = np.arange(size)
    for j, x in enumerate(orbit):
        indices = (data << (c+1)) | (x << 1)
        shift[indices] = (data << (c+1)) | (advance[x] << 1)
        for layer in range(1, min(j, t)+1):
            count = 1 << (prefix + layer - 1)
            offset = ((1 << c) + x)*count - 1
            v[offset:offset+count] = angles[count-1:2*count-1]
            if layer == j:
                r[offset:offset+count] = v[offset:offset+count]/2
                sign[indices] = 1 - 2*((data >> (t-j)) & 1)

    def extend(params):
        # Dense, unrelated completions may mix every clock label at h=1.
        half = size//2
        order = np.arange(half).reshape(1 << width, 1 << c).T.ravel()*2
        out = np.zeros((size, size), complex)
        out[np.ix_(order, order)] = tree(n-1, params)[0]
        noise = rng.normal(size=(half, half)) + 1j*rng.normal(size=(half, half))
        out[1::2, 1::2] = np.linalg.qr(noise)[0]
        return out

    D = np.diag(sign)
    V, R = extend(v), extend(r)
    errors = []
    for tilt in (0., 1e-4):
        # A small rotation across the helper sectors tests actual inverse use.
        turn = np.array([[np.cos(tilt), -np.sin(tilt)], [np.sin(tilt), np.cos(tilt)]])
        mix = np.kron(np.eye(size//2), turn)
        A, B = mix @ V, mix.T @ R
        correction = B @ D @ B.conj().T @ D
        # The borrowed inverse shift cancels exactly at zero tilt. With
        # leakage, test every eigenvalue of that shift on the h=0 sector.
        error = 0.
        for k in range(len(orbit) if tilt else 1):
            S = np.eye(size, dtype=complex)[:, shift]
            S[:, ::2] *= np.exp(-2j*np.pi*k/len(orbit))
            C = A @ S @ A.conj().T @ S.conj().T
            result = C.conj().T @ correction
            error = max(error, np.linalg.norm(result-target, 2))
        assert error <= 8*(2*np.sin(tilt/2)) + 1e-11
        errors.append(error)
    return errors


if __name__ == "__main__":
    rng = np.random.default_rng(80317)
    tests = [check_strip(n, m, rng) for n in range(5, 9) for m in range(5, n+1)]
    ideal, perturbed = np.max(tests, axis=0)
    print(f"{len(tests)} full strips, maximum errors {ideal:.3g} with exact blocks "
          f"and {perturbed:.3g} with tilted helpers")
