"""Finite checks for the weighted half-gradient with a drifting objective."""
from math import cos, sin, sqrt

import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm

from verify_hopf_update import tree
from verify_weighted import paths
from verify_weighted_fresh import SIGNS, locations, sector_test
from verify_weighted_pairs import signs

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def chord(t):
    """Evaluate J(t) without cancellation near zero."""
    return t*sqrt(2/(1+sqrt(1-t*t)))


def parameters(beta, d):
    D0 = d*sqrt(1+4*beta**2)+5*beta**2
    return D0, beta*D0/(1-6*beta**2)


def bands(beta, eps):
    w = sqrt(eps)/beta
    B = sqrt(2*sqrt(2)*(eps-.256*beta**4))/beta
    low = ((1-6*beta**2)*B-5*beta**2)/sqrt(1+4*beta**2)
    high = w*sqrt(2*sqrt(2)+2*eps)/(1-13*beta**2/6)
    return low, high


def radius_test():
    count = 0
    for beta in np.geomspace(1/4096, 1/8, 80):
        for eps in np.geomspace(beta**3, beta**2/8, 41):
            w = sqrt(eps)/beta
            low, high = bands(beta, eps)
            assert 1.24*w < low < 2**.75*w < high < 1.742*w
            assert high < .62 and chord(high) < 1.85*w
            if beta <= 1/256:
                assert chord(low) > 2**.75*w
            # Substitute both boundaries back into the corresponding bias laws.
            _, a = parameters(beta, low)
            assert abs((a*a/(2*sqrt(2))+.256*beta**4)/eps-1) < 1e-12
            s = beta*high*(1-13*beta**2/6)
            assert abs(s*s/((sqrt(1+s*s)+1)*eps)-sqrt(2)) < 1e-12
            count += 1
    print(f"{count} pairs of drift boundaries passed.")


def update_frame(K, H):
    """Rotate the root first toward k, then toward h, with angles -K, -H."""
    u = np.eye(4)
    for i, angle in ((1, K), (2, H)):
        c, s = cos(angle), sin(angle)
        u[[0, i]] = np.array([[c, s], [-s, c]])@u[[0, i]]
    return u


def hard_pair(beta, t):
    """Solve for two reflections in the fixed coordinate order (x,k,h,j)."""
    x, ek, eh, ej = np.eye(4)
    p = sqrt(1-t*t)
    C = np.array([[p, -t], [t, p]])
    zero, eye = np.zeros((2, 2)), np.eye(2)
    O0 = np.block([[zero, C.T], [C, zero]])
    Q0 = np.block([[zero, eye], [eye, zero]])
    K = H = 0.
    for iteration in range(1, 101):
        u = update_frame(K, H)
        s = cos(K)*sin(H)
        f = 1/sqrt(1+s*s)
        basis = u@np.column_stack([x, f*(s*ek+ej), f*(ek-s*ej), eh])
        O = basis@O0@basis.T
        Kn, Hn = beta*O[1:3, 0]
        assert 0 <= Kn <= beta*p+1e-14 and .94*beta*t <= Hn <= beta*t+1e-14
        if max(abs(Kn-K), abs(Hn-H)) < 2e-16:
            assert s/(beta*t) >= 1-13*beta**2/6-2e-13
            return O, basis@Q0@basis.T, u, s, iteration
        K, H = Kn, Hn
    raise AssertionError(f"Fixed point failed for beta={beta}, t={t}")


def pair_test():
    eye = np.eye(4)
    residual, worst, steps, count = 0., 1., 0, 0
    for beta in (1/8, 1/10, 1/16, 1/24, 1/32, 1/64, 1/128, 1/256, 1/512, 1/1024):
        for t in np.r_[np.linspace(.0003, 1., 161), .62, .99999999, bands(beta, beta**3)[1]]:
            O, Q, u, s, iterations = hard_pair(beta, t)
            steps = max(steps, iterations)
            worst = min(worst, s/(beta*t))
            for tau, omega, lam in SIGNS:
                S = np.diag([1., tau, omega, lam])
                old, new = S@O@S, S@Q@S
                # Recompute the signed update directly from the old device.
                K, H = beta*old[1:3, 0]
                frame = update_frame(K, H)
                y = frame[:, 0]
                r = frame.T@new@y
                target = (tau*eye[1]-s*lam*eye[3])/sqrt(1+s*s)
                score = tau*r[1]+omega*lam*y[2]*r[3]
                residual = max(residual, norm(old-old.T), norm(new-new.T),
                               norm(old@old-eye), norm(new@new-eye),
                               abs(norm(old-new, 2)-chord(t)),
                               abs(norm((old-new)@y)-chord(t)),
                               norm(frame-S@u@S), norm(r-target), abs(score-sqrt(1+s*s)))
                count += 1
    assert residual < 1e-12
    print(f"{count} signed rank-two pairs, max residual {residual:.3g}, "
          f"min s/(beta*t) {worst:.9g}, max iterations {steps}.")


def tree_test():
    """Embed the four labels into all six-qubit placements, including t=1."""
    n = 6
    eye = np.eye(2**n)
    angles = np.zeros(2**n-1)
    _, markers, _, tangent, incoming = tree(n, angles)
    count = 0
    for beta, t in ((1/8, .62), (1/16, .3), (1/64, 1.)):
        O, Q, u, s, _ = hard_pair(beta, t)
        for high, turn, side in locations(n):
            names = [0, high, turn, side]
            block = np.ix_(names, names)
            k, h, j = markers[:, [high, turn, side]].argmax(axis=0)
            assert incoming[k] == incoming[h] == 1 and incoming[j] == 0
            for tau, omega, lam in SIGNS:
                S = np.diag([1., tau, omega, lam])
                old, new = eye.copy(), eye.copy()
                old[block], new[block] = S@O@S, S@Q@S
                step = -beta*incoming*(tangent.T@old[:, 0])
                frame, _, _, updated, weights = tree(n, angles+step)
                assert norm(frame[block]-S@u@S) < 1e-13
                assert weights[k] == 1 and abs(weights[j]+omega*s) < 1e-13
                gradient = weights*(updated.T@new@frame[:, 0])
                target = (tau*markers[:, high]+omega*lam*s*s*markers[:, side])/sqrt(1+s*s)
                assert norm(gradient-target) < 1e-13
                assert abs(tau*gradient[k]+omega*lam*gradient[j]-sqrt(1+s*s)) < 1e-13
                count += 1
    print(f"{count} signed rank-two tree updates passed.")


def attenuation(a, beta, T, D):
    return max(0, 1-a*a/(4*beta*T*D)) if T else 0.


def measurement_test():
    # Reference, two heavy labels, one terminal, three sides, two partners.
    draws = signs(9)
    main, side, partner = draws[:, 1:4], draws[:, 4:7], draws[:, 7:]
    opener = np.array([0, 0, 1])
    factor = np.array([-.63, 1., .94])
    old = np.array([1., -.81])
    reports = np.column_stack((draws[:, :1]*main, partner[:, opener]*side*factor))
    assert np.max(abs(reports)) <= 1
    rng = np.random.default_rng(3992)

    def vector(n, radius):
        v = rng.normal(size=n)
        return radius*v/norm(v)

    residual, count = 0., 0
    for beta in (1/8, 1/16, 1/64):
        for d in (0., .12, .4, .6, .72, .94, 1.):
            D0, a = parameters(beta, d)
            p, z, c = 1/sqrt(1+a*a/2), sqrt(3)/2, sqrt(1-d*d)
            lam = beta*old*c/(z*p*p)
            root = np.sqrt(1-lam*lam)
            assert np.min(p**4*(1-lam*lam)) >= (1-beta**2)**2
            law = np.prod(1+lam*main[:, :2]*partner, axis=1)/len(draws)
            frame = draws.copy()
            frame[:, 7:] = (partner-lam*main[:, :2])/root
            assert min(law) >= 0 and abs(law.sum()-1) < 1e-13
            residual = max(residual, norm(frame.T@(law[:, None]*frame)-np.eye(9)))
            for T in (0., a/10, a/4, a, 2*a, 3*a, .24, .9, 1.):
                D = D0+2*beta*T
                rho = attenuation(a, beta, T, D)
                h, u, e = vector(3, sqrt(1-T*T)), vector(3, T), vector(2, D)
                F = np.r_[1., p*h, p*z*u, beta*rho*e/(p*z*root)]
                assert F@F <= 2+1e-14
                prob = law*(frame@F)**2/2  # The spare outcome reports zero.
                observed = prob@reports
                desired = np.r_[p*h, beta*factor*u*(old*c*h[:2]+rho*e)[opener]]
                target = np.r_[h, beta*factor*u*(old*c*h[:2]+e)[opener]]
                residual = max(residual, norm(observed-desired), abs(prob.sum()-F@F/2))
                assert norm(observed[:3]-target[:3]) <= a*a/4+1e-13
                assert norm(observed[3:]-target[3:]) <= a*a/4+1e-13
                assert norm(observed-target) <= a*a/(2*sqrt(2))+1e-13
                count += 1
    assert residual < 1e-12
    print(f"{count} correlated measurements with {len(draws)} sign tuples each, "
          f"max residual {residual:.3g}.")


def spine_test(beta, d, Q, markers, v, r, updated):
    """On the zero tree every heavy weight is one and all cuts are exact."""
    (high,), sides = paths(np.zeros_like(updated))
    v, r = markers@v, markers@r
    steps = beta*v[high]
    # The frozen generator couples the root to the entire spine at once.
    generator = np.zeros_like(Q)
    generator[0] = steps@markers[high]
    frozen = expm(generator-generator.T)
    r0 = markers@frozen.T@Q@frozen[:, 0]
    assert norm(r0-r) <= beta**2/sqrt(2)+1e-13

    prefix = np.r_[0., np.cumsum(steps**2)[:-1]]
    slope = .5-beta**2/16
    column = r.copy()
    column[high] = ((1-slope*beta**2/2)*r[high]
                    -slope*(prefix-beta**2/2)*r0[high])
    target = updated*r
    assert norm(column[high]-target[high]) <= .24*beta**4+1e-13
    # The cutoff discards descendants with zero old relative amplitude.
    for k, _, factor in sides:
        if factor == 0:
            assert target[k] == 0
            column[k] = 0.
    length = norm(column)
    column /= max(1., length)
    assert abs(norm(column)-min(1., length)) < 1e-13
    b = np.zeros_like(v)
    b[high] = v[high]*(1-prefix/2-steps**2/6)
    exact = updated[high]*v[high]*np.sinc(steps/np.pi)
    assert norm(b[high]-exact) <= beta**4/8+1e-13

    D0, a = parameters(beta, d)
    T = sqrt(max(0., 1-norm(column[high])**2))
    D = D0+2*beta*T
    c = sqrt(1-d*d)
    correction = b-c*column
    assert norm(correction[high]) <= D+1e-13
    rho = attenuation(a, beta, T, D)
    working, means = column.copy(), column/sqrt(1+a*a/2)
    for k, i, factor in sides:
        working[k] = beta*factor*column[k]*b[i]
        means[k] = beta*factor*column[k]*(c*column[i]+rho*correction[i])
    assert norm(working-target) <= .256*beta**4+1e-13
    assert norm(means-target) <= a*a/(2*sqrt(2))+.256*beta**4+1e-13
    return length


def motion_test():
    """Check marker motion on signed trees with rank-eight reflections."""
    rng = np.random.default_rng(72693)
    eye = np.eye(16)
    _, markers, _, _, _ = tree(4, np.zeros(15))
    count = spines = 0
    for beta in (1/8, 1/16, 1/64, 1/128):
        for d in (0., .05, .3, .6, .85, 1.):
            c = sqrt(1-d*d)
            D0, _ = parameters(beta, d)
            for trial in range(40):
                basis = np.linalg.qr(rng.normal(size=eye.shape))[0]
                A, B = basis[:, :8], basis[:, 8:]
                O = eye-2*A@A.T
                R = A*sqrt((1+c)/2)+B*sqrt((1-c)/2)
                Q = eye-2*R@R.T
                assert abs(norm(O-Q, 2)-chord(d)) < 2e-14
                angles = markers@rng.normal(size=16)*(0., .02, .4, 2.)[trial%4]
                w, _, _, _, incoming = tree(4, angles)
                v = w.T@O@w[:, 0]
                u, _, _, _, updated = tree(4, angles-beta*incoming*(markers@v))
                y, r = u.T@O@u[:, 0], u.T@Q@u[:, 0]
                a = markers.T@incoming  # Zero at the root.
                e = norm(np.sqrt(np.maximum(0, 1-a*a))*(y-c*r))
                T = sqrt(max(0, 1-norm(updated*(markers@r))**2))
                assert e <= d+1e-13
                assert norm((y-v)[1:]) <= 2*beta*(e+c*T+sqrt(5)*beta)+1e-13
                assert norm(a*(v-c*r)) <= D0+2*beta*T+1e-13
                if trial%4 == 0:
                    spine_test(beta, d, Q, markers, v, r, updated)
                    spines += 1
                count += 1
    print(f"{count} signed four-qubit motion checks including {spines} centered readouts.")

    # Force the radial projection to act. The old device swaps the root
    # with v, the next one sends the new root to a main/side superposition.
    beta = 1/8
    v = (markers[0]+markers[1])/sqrt(2)
    u, _, _, _, updated = tree(4, -beta*(markers@v))
    diff = u@(eye[0]-(markers[0]+markers[2])/sqrt(2))
    Q = eye-np.outer(diff, diff)
    r = u.T@Q@u[:, 0]
    length = spine_test(beta, 1., Q, markers, v, r, updated)
    assert length > 1+1e-8
    print(f"Additional radial projection reduced norm {length:.9f} to one.")


if __name__ == "__main__":
    radius_test()
    motion_test()
    measurement_test()
    pair_test()
    tree_test()
    O, Q, _, _, _ = hard_pair(1/8, .62)
    sector_test(((np.eye(4)-O)/2, (np.eye(4)-Q)/2))
