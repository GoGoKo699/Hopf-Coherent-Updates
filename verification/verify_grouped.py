"""Integer cuts, error margins and all-column checks of grouped live calls."""
from fractions import Fraction as F
from math import asin, cos, sin, sqrt

import numpy as np
from verify_hopf_update import tree


rng = np.random.default_rng(20261223)
beta, tau, tol = 1/8, .01525, 1e-11


def cuts_and_constants():
    D, T = 10**6, 15250
    k = [0, T]
    while k[-1] <= D:
        x = k[-1]
        good = lambda y: 704*D*(y-x) + 5*y*y <= 640*D*T
        lo, hi = x, x+T
        assert good(lo) and not good(hi)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if good(mid):
                lo = mid
            else:
                hi = mid
        assert good(lo) and not good(lo+1)
        k.append(lo)
    assert len(k) == 92 and k[2] == 29107 and k[-2:] == [994261, 1001008]
    assert min(2*x-a-b for a, x, b in zip(k, k[1:], k[2:])) == 7
    assert F(T-1, D) > F(1, 66) and F(65*T, D) < 1
    assert 4*(90+65-1) == 616
    h = F(T, D)
    for x, y in zip(k[1:], k[2:]):
        assert F(11, 10)*F(y-x, D)+F(y, D)**2/128 <= h
    # Upper trapezoidal bound for the convex function x^2/(1.1-x).
    f = lambda x: x*x/(F(11, 10)-x)
    integ = sum(f(F(i, 20))+f(F(i+1, 20)) for i in range(20))/40
    assert integ == F(12470947, 9405760) < F(4, 3)
    B, eps = F(1, 8), F(1, 64)
    assert 1-B*B/4 > F(998, 1000)**2
    assert F(1, 4)/(1+F(998, 1000)) < F(1255, 10000)
    C = B**3/24+(F(1, 24)+2*F(126, 1000)**2)*B**4
    L = (F(126, 1000)*B+F(251, 1000))*B**2
    assert L**2 < B**4/2
    upper = F(15585, 10**6)
    rest = upper-C-(C+L)*L-F(1, 32768)
    assert rest > 0 and rest**2 > B*B*h and upper < eps
    print("Cuts", k[90:], "groups <=154, stages <=90")
    print("Total certified bound including synthesis <", float(upper))
    # Universal call law and fourth-order error margins.
    assert F(383, 384)**2*F(3, 2) > F(6, 5)**2
    assert (9**5+2**5) < 500*120
    assert F(130*500, 16**4 * 8) < F(124, 1000)
    assert (1-F(1, 8)-F(124, 1000)-F(4, 100))**2 > F(1, 2)
    # An allowed sample shift. Inputs in these tests have no cut ties.
    return np.array([0]+[(y-0.43)/D for y in k[1:]])


def op(A):
    return np.linalg.norm(A, 2)


def pulse_tests():
    for t in [0, beta, *rng.uniform(0, beta, 100)]:
        for a in [0, 1, *rng.random(10)]:
            c = sqrt(1-a*a)
            k = 1-sqrt(1-t*t/4)
            def turn(sign):
                v = np.array([0, a, sign*c])
                e = np.array([1., 0, 0])
                return (np.eye(3)-k*(np.outer(v, v)+np.outer(e, e))
                        +t/2*(np.outer(e, v)-np.outer(v, e)))
            R = turn(-1) @ turn(1)
            exact = np.array([[1-(t*a)**2/2, t*a*(1-k*a*a)],
                              [-t*a*(1-k*a*a), 1-(t*a)**2/2-2*k*k*a*a*c*c],
                              [-t*k*a*a*c, 2*k*a*c*(1-k*a*a)]])
            assert op(R[:, :2]-exact) < tol
            C, S = cos(t*a), sin(t*a)
            bound = (t*a)**3/24+(t*a)**4/24+2*k*k*a*a*c*c
            assert op(R[:2, :2]-np.array([[C, S], [-S, C]])) <= bound+tol
    print("Two-rotation identity and clean block estimates passed.")


def frame(angle):
    W, M, _, _, amp = tree(len(angle).bit_length(), angle)
    return W, amp, M.argmax(axis=1)


def schedule(mass):
    labels = np.searchsorted(cuts, mass, side="right")-1
    assert np.min(abs(mass[:, None]-cuts[None, 1:])) > 1e-13
    def group(i):
        top = i
        G = [i]
        while True:
            kids = [j for j in (2*i+1, 2*i+2)
                    if j < len(labels) and labels[j] > 0]
            if not kids or max(labels[kids]) < labels[i]:
                break
            assert len(kids) == 1 and labels[kids[0]] == labels[i]
            i = kids[0]
            G.append(i)
        out = [[G]]
        children = [group(j) for j in kids]
        if len(children) == 1:
            out += children[0]
        if len(children) == 2:
            a, b = children
            out += [a[0]+b[0]]+a[1:]+b[1:]
        assert len(out) <= labels[top]
        return out
    groups = group(0)
    assert len(groups) <= 90 and sum(map(len, groups)) <= 154
    return groups


def rotate(Y, u, v, angle):
    """Left multiply by a plane rotation, leaving all other axes fixed."""
    assert abs(u @ v) < tol and abs(u @ u-1) < tol and abs(v @ v-1) < tol
    c, s = cos(angle)-1, sin(angle)
    a, b = u @ Y, v @ Y
    Y += np.outer(u, c*a-s*b)+np.outer(v, s*a+c*b)


def run(angle, O, helpers):
    W, amp, marks = frame(angle)
    N = len(W)
    B = 2**helpers
    H = W.T @ O @ W
    response = H[marks, 0]
    target = frame(angle-beta*amp*response)[0]
    stages = schedule(amp**2)
    if helpers == 1:
        stages = [[g] for pair in stages for g in pair]
    ideal = np.eye(N)
    physical = np.eye(B*N, N)
    S = 0.
    calls = 0
    for packet in stages:
        perm = np.arange(B*N)
        signs = np.ones(B*N)
        turns = []
        for tag, G in enumerate(packet):
            top = G[0]
            p = amp[top]**2
            assert 1.1*(p-amp[G[-1]]**2)+p*p/128 <= tau+tol
            M = marks[G]
            hi = marks[top]
            lo = hi - (hi & -hi)
            rows = W[lo:2*hi-lo]
            u = rows.T @ rows[:, 0]/sqrt(p)
            a = np.linalg.norm(response[G])
            S += p*p*a*a*(1-a*a)
            if a > 1e-12:
                b = np.zeros(N)
                b[M] = response[G]/a
                rotate(ideal, u, b, -beta*sqrt(p)*a)
            base = (B//2+tag)*N
            perm[M], perm[base+M] = base+M, M
            signs[base:base+N] = -1
            signs[base+M] = 1
            e = np.zeros(B*N)
            e[:N] = u
            v = np.zeros(B*N)
            v[base] = 1
            turns.append((e, v, -asin(beta*sqrt(p)/2)))
        # Actual flag-controlled H. No clean projections between queries.
        def query():
            nonlocal calls
            calls += 1
            for slot in range(B//2, B):
                ix = slice(slot*N, (slot+1)*N)
                physical[ix] = W.T @ (O @ (W @ physical[ix]))
        physical = physical[perm]
        for _ in range(2):
            query()
            for turn in turns:
                rotate(physical, *turn)
            query()
            physical *= signs[:, None]
        physical = physical[perm]
    for slot in range(B):
        ix = slice(slot*N, (slot+1)*N)
        physical[ix] = W @ physical[ix]
    err_group = op(W @ ideal-target)
    err_joint = op(physical-np.eye(B*N, N) @ target)
    assert op(physical.T @ physical-np.eye(N)) < tol
    assert err_group**2 <= beta**2*tau-beta**4*S/2+tol
    assert err_joint <= beta*sqrt(tau)+0.000118+tol
    assert calls <= (616 if helpers == 1 else 360)
    return err_joint, err_group, op(physical[N:]), calls


def circuit_tests():
    results = []
    for n in range(1, 7):
        N = 1 << n
        for kind in range(10):
            angle = rng.uniform(-np.pi, np.pi, N-1)
            if kind == 0:
                angle *= 0
            if kind == 1:
                angle = np.pi/2*rng.integers(-2, 3, N-1)
            if kind == 2:
                angle = np.pi/2*rng.integers(-2, 3, N-1)+asin(sqrt(.00665/n))
            if kind == 3:
                angle.fill(np.pi/4)
            if kind == 4:
                angle.fill(asin(sqrt(.0067)))
            if kind == 5 and n > 1:
                angle[0] = asin(sqrt(.015249))
            W, amp, marks = frame(angle)
            # Reflections with unknown completions, plus signed response tests.
            Q = np.linalg.qr(rng.normal(size=(N, N)))[0]
            O = (Q*rng.choice([-1, 1], N)) @ Q.T
            j = np.argmin(abs(amp**2-.015249))
            vec = W[:, 0]-W[:, marks[j]]
            swap = np.eye(N)-np.outer(vec, vec)
            direction = rng.normal(size=N)
            direction /= np.linalg.norm(direction)
            vec = W[:, 0]-W @ direction
            mixed = np.eye(N)-2*np.outer(vec, vec)/(vec @ vec)
            objectives = (O, swap, -swap, mixed, np.eye(N))
            for obj in objectives:
                for helpers in [1, 2]:
                    results.append(run(angle, obj, helpers))
    # Seven-qubit examples with 31 equal branches and a zero root split.
    n = 7
    angle = np.zeros((1 << n)-1)
    for d in range(1, 6):
        for i in range(2**(d-1)):
            h = 32 >> d
            a = i*2*h
            left = min(h, 31-a)
            right = max(0, min(h, 31-a-h))
            angle[(1 << d)-1+i] = np.arctan2(sqrt(right), sqrt(left))
    W, amp, m = frame(angle)
    assert np.allclose(W[0:62:2, 0], 1/sqrt(31))
    for j in (0, 63, 93):
        v = W[:, 0]-W[:, m[j]]
        O = np.eye(len(W))-np.outer(v, v)
        for h in [1, 2]:
            results.append(run(angle, O, h))
    # Near-threshold discarded update with nonzero magnitude.
    angle = np.zeros(127)
    angle[0] = asin(sqrt(.015249))
    W, amp, m = frame(angle)
    v = W[:, 0]-W[:, m[2]]
    for h in [1, 2]:
        results.append(run(angle, np.eye(128)-np.outer(v, v), h))
    assert len(results) == 608
    print(len(results), "all-column simulations through 7 qubits passed")
    print("Max observed joint, grouped, leakage, calls:", np.max(results, axis=0))


def chain_stress():
    # Direct ordered plane products on long almost deterministic paths.
    # Use old incoming directions recursively. Compare exact product with
    # the single exponential even when the response signs reinforce.
    peak = 0.
    m = 96
    I = np.eye(m+1)
    for level in range(1, 91):
        p = min(1., cuts[level+1]-1e-9)
        loss = p-cuts[level]-1e-9
        for sign in [-1, 1]:
            masses = p-np.r_[0., loss*np.cumsum(rng.dirichlet(np.full(m-1, .7)))]
            r = np.sqrt(rng.dirichlet(np.ones(m)))
            if sign < 0:
                r *= -rng.random()
            a = np.linalg.norm(r)
            u = I[0].copy()
            exact = I.copy()
            for i in range(m):
                rotate(exact, u, I[i+1], -beta*sqrt(masses[i])*r[i])
                if i+1 < m:
                    ratio = masses[i+1]/masses[i]
                    u = sqrt(ratio)*u-sqrt(1-ratio)*I[i+1]
            ideal = I.copy()
            rotate(ideal, I[0], np.r_[0., r/a], -beta*sqrt(p)*a)
            err = op(ideal-exact)
            assert err**2 <= (beta*a)**2*(tau-beta**2*p*p*(1-a*a)/2)+tol
            peak = max(peak, err)
    print("180 length-96 chain tests passed. Max observed group error:", peak)


if __name__ == "__main__":
    cuts = cuts_and_constants()
    pulse_tests()
    circuit_tests()
    chain_stress()
