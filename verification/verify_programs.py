"""Finite checks for the clock and detached reflection constructions.

Run with Python 3 and NumPy. The quantum check simulates one controlled
column reflection on a reference-entangled input. The classical check uses
exact diagonal phases on one clock and integrates the finite position POVM.
These experiments do not implement qubitization or a full frame compiler,
compute a diamond norm, or establish asymptotic query bounds.
"""

import numpy as np


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-11)


def rotation(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s], [s, c]])


def projector(ket):
    return np.outer(ket, ket.conj())


def distance(a, b):
    """Trace distance of two density operators (half the trace norm)."""
    close(a, a.conj().T)
    close(b, b.conj().T)
    return np.abs(np.linalg.eigvalsh(a - b)).sum() / 2


def partial_swap_kraus(program, angle):
    """K_b = <b|exp(-i angle SWAP)|program>, with the copy in slot two."""
    d = len(program)
    identity = np.eye(d * d)
    swap = identity.reshape(d, d, d, d).swapaxes(0, 1).reshape(d*d, d*d)
    unitary = np.cos(angle) * identity - 1j * np.sin(angle) * swap
    joint = unitary @ np.kron(np.eye(d), program[:, None])
    kraus = joint.reshape(d, d, d).transpose(1, 0, 2)
    close(sum(k.conj().T @ k for k in kraus), np.eye(d))
    return kraus


def check_consumable():
    """Use the slot order (outer control, padded column, reference)."""
    frame = rotation(0.23)
    oracle = rotation(1.17) @ np.diag([1., -1.])
    close(oracle @ oracle, np.eye(2))
    r = frame.T @ oracle @ frame[:, 0]
    perp = np.array([1., 0., 0.])
    padded = np.r_[0., r]
    xi = (perp - padded) / np.sqrt(2)
    zero, one = np.eye(2)
    program = np.kron(one, xi)
    p = projector(program)
    d = len(program)
    target = np.eye(d) - 2 * p
    close(target @ np.kron(one, perp), np.kron(one, padded))
    close(target @ np.kron(one, padded), np.kron(one, perp))
    close(target[:3, :3], np.eye(3))
    close(target @ target, np.eye(d))

    # A maximally entangled probe keeps both control sectors coherent.
    probe = np.eye(d).ravel() / np.sqrt(d)
    initial = projector(probe)
    ideal = projector(np.kron(target, np.eye(d)) @ probe)
    previous = np.inf
    for copies in (16, 64, 256, 1024):
        angle = np.pi / copies
        kraus = partial_swap_kraus(program, angle)
        extended = [np.kron(k, np.eye(d)) for k in kraus]
        rho = initial
        for step in range(copies):
            # Tracing the program after each use requires a fresh copy next time.
            rho = sum(k @ rho @ k.conj().T for k in extended)
            if step == 0:
                # Check the sign of the commutator before accumulating a pi phase.
                c, s = np.cos(angle), np.sin(angle)
                pref = np.kron(p, np.eye(d))
                close(rho, c*c*initial + s*s*pref/d
                      - 1j*c*s*(pref @ initial - initial @ pref))
        close(np.trace(rho), 1)
        close(np.trace(rho.reshape(d, d, d, d), axis1=0, axis2=2), np.eye(d)/d)
        check(np.linalg.eigvalsh(rho).min() > -1e-11, "nonpositive output")
        error = distance(rho, ideal)
        check(0 < error < previous, "reference error did not decrease")
        previous = error
        print(f"{copies:4d} copies   reference trace distance {error:.8f}   "
              f"copies x distance {copies*error:.5f}")
    check(previous < 0.01, "poor reflection at 1024 copies")

    # Flipping the phase on the active branch alone should be detectable.
    wrong = np.kron(np.diag([1., -1.]), np.eye(3)) @ target
    bad = projector(np.kron(wrong, np.eye(d)) @ probe)
    close(distance(bad, ideal), 1)
    print("Negative control, active-branch phase error   trace distance 1")


def bin_probabilities(coefficients, bins):
    """Integrate the Fourier density over equal bins on [-L/2,L/2).

    For h = k-l, integrate exp(2 pi i h u/L)/L over bin b. This gives
    sinc(h/B) exp(2 pi i h (-1/2 + (b+1/2)/B)) / B. The autocorrelation
    sums c_k conj(c_l) for each h. Zero padding prevents circular overlap.
    Only after integration may frequencies be folded modulo B.
    """
    size = len(coefficients)
    length = 1 << (2*size - 2).bit_length()
    power = np.abs(np.fft.fft(coefficients, n=length))**2
    h = np.arange(1-size, size)
    correlation = np.fft.ifft(power)[h]
    center = -0.5 + 0.5/bins
    terms = correlation * np.sinc(h/bins) * np.exp(2j*np.pi*h*center)
    folded = np.zeros(bins, dtype=complex)
    np.add.at(folded, h % bins, terms)
    probabilities = np.fft.ifft(folded)
    close(probabilities.imag, 0)
    close(probabilities.real.sum(), 1)
    check(probabilities.real.min() >= -2e-11, "negative bin probability")
    return probabilities.real


def check_small_povm():
    """Compare the FFT calculation with every dense effect on 11 modes."""
    modes = np.arange(-5, 6)
    bins = 7
    state = (1 + modes**2) * np.exp(0.3j*modes**2 + 0.8j*modes)
    state /= np.linalg.norm(state)
    h = modes[None, :] - modes[:, None]
    effects = []
    for b in range(bins):
        center = (b + 0.5)/bins - 0.5
        effect = np.sinc(h/bins) * np.exp(2j*np.pi*h*center) / bins
        close(effect, effect.conj().T)
        check(np.linalg.eigvalsh(effect).min() >= -1e-12, "nonpositive effect")
        effects.append(effect)
    close(sum(effects), np.eye(len(modes)))
    dense = [state.conj() @ effect @ state for effect in effects]
    close(bin_probabilities(state, bins), dense)
    print("11 modes, 7 bins   dense POVM complete and positive, FFT agrees")


def check_classical():
    """One real split, n=1, so a=w=1. Use the individual description precision budget."""
    theta, beta, weight = 0.23, 1/8, 1.
    epsilon = beta/50
    delta = epsilon/(4*beta)
    period = 4*weight
    cutoff = 16*np.pi*weight/delta
    # w * omega_k = pi*k/2. The closed form below avoids rounding the cutoff.
    kmax = int(np.floor(32*weight/delta))
    k = np.arange(-kmax, kmax+1)
    omega = 2*np.pi*k/period
    bins = int(np.ceil(2*period/delta))
    centers = period*((np.arange(bins)+0.5)/bins - 0.5)
    check(period/bins <= delta/2, "bin width exceeds the budget")

    # Exact coefficients of sqrt(2/delta) cos(pi u/delta) on |u|<=delta/2.
    t = k*delta/period
    packet = np.sqrt(delta/(2*period)) * (np.sinc(t-0.5) + np.sinc(t+0.5))
    retained = np.vdot(packet, packet).real
    loss = 1 - retained
    check(0 < loss <= 1/256, "packet truncation exceeds its budget")
    packet /= np.sqrt(retained)
    print(f"{len(k)} modes, {bins} bins   discarded mass {loss:.3e}   "
          f"pure-state trace distance {np.sqrt(loss):.3e}")

    frame = rotation(theta)
    a, tangent = frame.T
    scale = weight*omega/cutoff
    check(np.max(np.abs(scale)) <= 1+1e-14, "invalid padded amplitude")
    padding = np.sqrt(np.maximum(0., 1 - scale**2))
    probes = np.column_stack((scale[:, None]*tangent, padding))
    close(np.linalg.norm(probes, axis=1), 1)
    min_clock, min_frame = 1., 1.
    for overlap in (-1., -0.77, -0.1039, 0., 0.36, 0.78125, 1.):
        diag = np.sqrt(1-overlap**2)
        oracle = frame @ np.array([[diag, overlap], [overlap, -diag]]) @ frame.T
        close(oracle @ oracle, np.eye(2))
        x = weight*overlap
        block = probes @ np.r_[oracle @ a, 0.]
        close(block, omega*x/cutoff)
        # Ideal simulation of the diagonal block for time Lambda.
        phase = np.exp(-1j*cutoff*block)
        probs = bin_probabilities(packet*phase, bins)
        good = np.abs(centers-x) <= delta
        clock_success = probs[good].sum()
        check(clock_success > 5/6, "insufficient clock success")

        # Round the printed rotation to the nearest epsilon/2 grid point.
        printed = np.round((theta-beta*centers)/(epsilon/2)) * (epsilon/2)
        target = theta - beta*x
        errors = 2*np.abs(np.sin((printed-target)/2))  # operator norm for R
        check(np.all(errors[good] <= epsilon), "good bin yielded a bad frame")
        min_clock = min(min_clock, clock_success)
        min_frame = min(min_frame, probs[errors <= epsilon].sum())
        if overlap == 0.36:
            reversed_probs = bin_probabilities(packet*phase.conj(), bins)
            bad_success = reversed_probs[good].sum()
            check(bad_success < 0.01, "reversed translation went undetected")
            print(f"Negative control, reversed phase   clock success {bad_success:.3e}")
    print(f"7 scalar signals   minimum clock success {min_clock:.9f}   "
          f"minimum rounded-frame success {min_frame:.9f}")


if __name__ == "__main__":
    check_consumable()
    check_small_povm()
    check_classical()
    print("Finite program checks passed.")
