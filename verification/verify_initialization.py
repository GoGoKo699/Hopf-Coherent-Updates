"""Finite checks for the clean-work lower bound with live and detached sign probes.

Run with Python 3.11+ and NumPy. The active data basis consists of the root
and n path markers. The random unitaries extend by identity to all other
basis states. The dirty register is maximally entangled with a reference.
These checks test the identities, not the asymptotic quantifiers.
"""
from math import acos, cos, expm1, floor, log1p, pi, sin, sqrt
from itertools import product
import numpy as np

TOL = 3e-12
RNG = np.random.default_rng(20261223)


def check(condition, name):
    if not np.all(condition):
        raise AssertionError(name)


def close(a, b, name):
    check(np.abs(a-b) < TOL, name)


def random_unitary(size):
    z = RNG.normal(size=(size, size)) + 1j*RNG.normal(size=(size, size))
    q, r = np.linalg.qr(z)
    return q * (r.diagonal()/np.abs(r.diagonal()))


def norm2(a):
    """One squared norm per batch, flattening every other axis."""
    return np.sum(np.abs(a.reshape(len(a), -1))**2, axis=1)


def apply(u, states):
    """The reference axis on the right is untouched."""
    batch, rows, side, ref = states.shape
    return (u @ states.reshape(batch, rows*side, ref)).reshape(states.shape)


def signed_probes(n, start, size):
    signs = np.array(list(product((-1., 1.), repeat=size)))
    v = np.zeros((len(signs), n+1))
    v[:, start:start+size] = signs/sqrt(size)
    p = v.copy()
    p[:, start+size//2:start+size] *= -1
    d = -v
    d[:, 0] = 1
    return v, p, d


def target(size, beta, signs):
    """Direct ordered path rotations and the geometric sum formula."""
    t = beta/sqrt(size)
    c, s = cos(t), sin(t)
    v = signs/sqrt(size)
    p = v.copy()
    p[size//2:] *= -1
    root, y = 0., np.empty(size)
    for j, sign in enumerate(signs):
        y[j] = c*p[j] - sign*s*root
        root = c*root + sign*s*p[j]
    close(root*root + y@y, 1., 'ordered target is normalized')
    # Stable evaluation of 1-c and 1-c**(size/2).
    gap = 2*sin(t/2)**2
    geom = -expm1((size//2)*log1p(-gap))/gap
    value = -(s*geom)**2/size
    close(v@y, value, 'exact cross amplitude and orientation')
    check(-value >= size*s*s*c**size/4 - TOL, 'geometric lower bound')
    check(-value >= beta**2/4*(1-beta**2/8)**2-TOL, 'ordered signal')
    return value


def check_prefixes(n, clean, dirty, prefixes, xi):
    """b[i,j] is the vector-valued block B[i,j] applied to xi."""
    blocks = []
    for u in prefixes:
        b = np.einsum('iwjz,zd->ijwd', u.reshape(n+1, len(xi), n+1, len(xi)), xi)
        sq = np.sum(abs(b)**2, axis=(2, 3))
        close(sq.sum(axis=0), 1, 'column mass')
        check(sq.sum(axis=1) <= clean+TOL, 'row mass')
        check(b.shape[-1] == dirty, 'reference dimension')
        blocks.append(b)
    return blocks


def interval(n, start, size, beta, xi, blocks, gates, enables, clean):
    """Exhaust all signs on one dyadic interval with equal-size halves."""
    v, p, d = signed_probes(n, start, size)
    input_state = p[:, :, None, None] * xi
    actual = apply(gates[0], input_state)
    hybrid = np.zeros(len(v))
    gaps = []
    indices = np.arange(start, start+size)
    for k, b in enumerate(blocks):
        ideal = np.einsum('ijwd,bj->biwd', b, p)
        z = ideal[:, 0]
        a = np.einsum('bi,biwd->bwd', v, ideal)
        diff = z-a
        # Orthogonal sign monomials, with (i,j) and (j,i) sharing one monomial.
        local = b[indices[:, None], indices]
        slopes = np.repeat([1., -1.], size//2)
        coeff = local * slopes[None, :, None, None] / size
        mean = np.trace(coeff, axis1=0, axis2=1)
        i, j = np.triu_indices(size, 1)
        variance = np.sum(abs(coeff[i, j]+coeff[j, i])**2)
        root_var = np.sum(abs(b[0, indices])**2)/size
        close(a.mean(axis=0), mean, 'diagonal half-mean difference')
        close(norm2(a-mean).mean(), variance, 'off-diagonal sign variance')
        close(norm2(z).mean(), root_var, 'root sign variance')
        gap = np.sum(abs(mean)**2)
        close(norm2(diff).mean(), root_var+variance+gap, 'odd/even orthogonality')
        check(root_var <= clean/size+TOL, 'root variance bound')
        check(variance <= 2/size+TOL, 'off-diagonal variance bound')
        gaps.append(gap)
        if k == len(enables):
            break
        # Hybrid estimate uses the identity-oracle prefix. The simulated
        # circuit instead applies each controlled reflection to the actual state.
        e = enables[k]
        hybrid += np.sqrt(2*norm2(e @ diff))
        arm = e @ np.einsum('bi,biwd->bwd', d, actual)
        actual = apply(gates[k+1], actual-d[:, :, None, None]*arm[:, None])
    close(norm2(actual), 1, 'physical circuit normalization')
    close(ideal, apply(np.linalg.multi_dot(gates[::-1]) if len(gates)>1
                       else gates[0], input_state), 'identity-oracle prefix')
    check(np.sqrt(norm2(actual-ideal)) <= hybrid+TOL, 'hybrid state error')
    projected = np.einsum('bi,biwd->bwd', v, actual)
    bound = hybrid + np.sqrt(norm2(a))
    check(np.sqrt(norm2(projected)) <= bound+TOL, 'projected hybrid estimate')
    exact = target(size, beta, np.ones(size))
    error = np.sqrt(norm2(projected-exact*xi))
    check(-exact <= error + bound + TOL, 'finite target obstruction')
    return np.array(gaps), bound.mean(), len(v)


def trial(n, clean, dirty, q, beta=1/8):
    """clean and dirty count dimensions, not qubits."""
    side = clean*dirty
    xi = np.zeros((side, dirty))
    xi[:dirty] = np.eye(dirty)/sqrt(dirty)
    close(xi.T @ xi, np.eye(dirty)/dirty, 'purification of maximally mixed dirty input')
    gates = [random_unitary((n+1)*side) for _ in range(q+1)]
    prefixes = [gates[0]]
    for u in gates[1:]:
        prefixes.append(u @ prefixes[-1])
    enables = []
    for k in range(q):
        u = random_unitary(side)
        p = u[:, :max(side//2, 1)]
        enables.append(p @ p.conj().T if k%2 == 0 else np.eye(side))
    blocks = check_prefixes(n, clean, dirty, prefixes, xi)
    diag = np.array([b[np.arange(1, n+1), np.arange(1, n+1)] for b in blocks])
    initial = np.sum(abs(diag.mean(axis=1))**2, axis=(1, 2))
    energy, avg, probes = np.zeros(q+1), 0., 0
    for level in range(n.bit_length()-1):
        size = n >> level
        count = 1 << level
        for start in range(1, n+1, size):
            gaps, cost, trials = interval(n, start, size, beta, xi, blocks, gates, enables, clean)
            energy += gaps/count
            avg += cost/count
            probes += trials
        levels = level+1
        leaves = diag.reshape(q+1, 2*count, size//2, side, dirty).mean(axis=2)
        current = np.sum(abs(leaves)**2, axis=(2, 3)).mean(axis=1)
        close(energy, current-initial, 'dyadic telescoping variance')
        check(energy <= 1+TOL, 'dyadic energy cap')
        rhs = sqrt(2)*q*sqrt((clean+2)/size + 1/levels) + sqrt(2/size + 1/levels)
        check(avg/levels <= rhs+TOL, 'averaged hybrid bound')
        if levels == (n//clean).bit_length()-1:
            check(avg/levels <= (sqrt(3)+2*sqrt(2)*q)/sqrt(levels)+TOL, 'live obstruction')
    return probes


def near(x, y, atol=2e-11):
    np.testing.assert_allclose(x, y, rtol=0, atol=atol)


def moments(n):
    """Removing repeated indices changes the largest moment eigenvalue."""
    signs = np.array(list(product((-1., 1.), repeat=n)))
    pairs = (signs[:, :, None]*signs[:, None, :]).reshape(len(signs), -1)/n
    near(np.linalg.eigvalsh(pairs.T @ pairs/len(signs))[-1], 1/n)
    pairs[:, ::n+1] = 0.
    moment = pairs.T @ pairs/len(signs)
    expected = np.zeros_like(moment)
    for i in range(n):
        for j in range(n):
            if i != j:
                expected[n*i+j, [n*i+j, n*j+i]] = 1/n**2
    near(moment, expected)
    near(np.linalg.eigvalsh(moment)[-1], 2/n**2)


def extraction(signs, beta):
    """Alternate the processor and its inverse on two fresh root inputs."""
    n, d = len(signs), len(signs)+1
    c, t = cos(beta/sqrt(n)), sin(beta/sqrt(n))
    U = np.eye(d)
    for j, s in enumerate(signs, 1):
        U[[0, j]] = np.array([[c, s*t], [-s*t, c]]) @ U[[0, j]]
    powers = c**np.arange(n)
    near(U[:, 0], np.r_[c**n, -t*signs*powers])
    near(U[0], np.r_[c**n, t*signs*powers[::-1]])
    alpha = acos(c**n)
    assert alpha >= beta/sqrt(2)
    L = 2*floor(pi/(4*alpha))+1
    eps = beta**2/10**4
    assert 2*L*sqrt(eps) < .047
    marker = np.r_[0., signs/sqrt(n)]
    test = np.outer(marker, marker)
    np.fill_diagonal(test, 0.)
    # The processor carries work |0> to |1>. Its other input sector is free.
    I, Z = np.eye(d), np.zeros((d, d))
    proc = np.block([[Z, I], [U, Z]])
    flip = np.kron(np.eye(2), np.diag([-1.]+[1.]*n))
    scores = []
    for delta in (0., .9*sqrt(eps)):
        noise = np.array([[cos(delta), -sin(delta)], [sin(delta), cos(delta)]])
        A = np.kron(noise, I) @ proc
        amp = np.linalg.matrix_power(A @ flip @ A.T @ flip, (L-1)//2) @ A
        first = amp[:, 0].reshape(2, d)
        # Use the same work output for inverse amplification on the second input.
        pair = (amp.T[:, ::d] @ first).reshape(2, d, d).transpose(0, 2, 1)
        near(np.linalg.norm(pair), 1.)
        if delta == 0.:
            target = pair
            near(first[0], 0.)
            near(pair[1], 0.)
            near(first[1, 0], cos(L*alpha), atol=5e-10)
            assert abs(marker @ pair[0] @ marker) >= (1-beta**2/2)**4-1e-10
        else:
            assert np.linalg.norm(pair-target) <= 2*L*sqrt(eps)
        score = np.linalg.norm(np.einsum('wij,ij->w', pair, test))**2
        assert score > .4
        scores.append(score)
    return min(scores)


def common_support(rng):
    """Test the union of output supports of a fixed query circuit over all signs."""
    n, a, b, q = 5, 5, 1, 2
    N, B, D = 2**n, 2**b, 2**(a+b)
    root = np.eye(N)[0]
    marks = np.eye(N)[1 << np.arange(n)]
    gates = [np.linalg.qr(rng.normal(size=(D, D))+1j*rng.normal(size=(D, D)))[0]
             for _ in range(q+1)]
    initial = np.eye(D)[:, :B]
    outputs = []
    for signs in product((-1., 1.), repeat=n):
        diff = root - np.array(signs) @ marks/sqrt(n)
        query = np.kron(np.eye(N)-np.outer(diff, diff), np.eye(D//N))
        out = gates[0] @ initial
        for gate in gates[1:]:
            out = gate @ query @ out
        near(out.conj().T @ out, np.eye(B))
        outputs.append(out)
    rank = np.linalg.matrix_rank(np.hstack(outputs), tol=1e-10)
    cap = B+q*(n+1)*(D//N)
    assert rank <= cap < D
    return rank, cap


if __name__ == '__main__':
    total, circuits = 0, 0
    for clean, dirty in ((1, 1), (1, 4), (2, 2), (2, 4), (4, 2)):
        for queries in range(4):
            total += trial(8, clean, dirty, queries)
            circuits += 1
    print(f'{circuits} complex circuits, {total} signed probes, all dyadic levels passed.')
    values = []
    for power in range(1, 17):
        size = 2**power
        for beta in (1/8, 1/16, 1/64):
            signs = RNG.choice([-1., 1.], size=size)
            values.append(-target(size, beta, signs)/beta**2)
    print(f'{len(values)} signed target tests through {size} markers passed.')
    print(f'Absolute target amplitude / beta^2 ranged from {min(values):.9f} to {max(values):.9f}.')
    rng = np.random.default_rng(41023)
    for n in range(2, 9):
        moments(n)
    scores = [extraction(rng.choice([-1., 1.], size=n), beta)
              for n in (16, 24, 32) for beta in (1/8, 1/10, 1/31, 1/128) for _ in range(4)]
    print(f'7 sign moments, {len(scores)} extraction pairs, minimum test value {min(scores):.8f}')
    rank, cap = common_support(rng)
    print(f'Common support rank {rank}, cap {cap}. Detached checks passed.')
