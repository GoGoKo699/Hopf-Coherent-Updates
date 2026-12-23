"""Dense checks of the live multi-group construction, including helper leakage."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm, null_space, orth


def frame(angles):
    """Read each incoming row just before its rotation, in breadth-first order."""
    size = len(angles)+1
    W = np.eye(size)
    markers, rows = [], []
    for j, angle in enumerate(angles, 1):
        level = 1 << (j.bit_length()-1)
        left = (j-level)*size//level
        right = left + size//(2*level)
        markers.append(right)
        rows.append(W[left].copy())
        c, s = np.cos(angle), np.sin(angle)
        W[[left, right]] = np.array([[c, -s], [s, c]]) @ W[[left, right]]
    return W, np.array(markers), np.array(rows)


def fourth_order(A, B, h, check_series):
    alpha = 1/(2-2**(1/3))
    stages = [(t/2, A) if i != 1 else (t, B)
              for t in (alpha, 1-2*alpha, alpha) for i in range(3)]
    if check_series:
        # Multiply truncated matrix series, retaining the actual factor order.
        def coefficients(G):
            terms = [np.eye(len(G))]
            for k in range(1, 5):
                terms.append(G @ terms[-1]/k)
            return terms

        series = coefficients(0*A)
        for t, G in stages:
            terms = coefficients(t*G)
            series = [sum(series[j] @ terms[k-j] for j in range(k+1))
                      for k in range(5)]
        assert norm(np.array(series)-coefficients(A+B)) < 1e-11
        assert norm(A @ B - B @ A) > 1e-4
    step = np.eye(len(A))
    for t, G in stages:
        step = step @ expm(t*h*G)
    return step


def batch(H, rows, capacity, beta, check_series):
    """rows[j] is the group-top vector for marker j, zero outside this batch."""
    size = len(H)
    U = orth(rows.T)
    tags = np.arange(U.shape[1])
    assert len(tags) <= capacity
    # Disabled tags first, then enabled. Reserve two unused disabled tags.
    half = 2*capacity*size
    V = np.zeros((2*half, size))
    V[tags*size] = U.T
    V[half + tags[:, None]*size + np.arange(size), np.arange(size)] = U.T @ rows.T
    start = capacity*size
    V[start:start+size] = np.eye(size)-U @ U.T
    defect = np.maximum(0, 1-np.sum(rows**2, axis=1))
    V[start+size:start+2*size] = np.diag(np.sqrt(defect))
    V /= np.sqrt(2)
    assert norm(V.T @ V-np.eye(size)) < 1e-12

    # Conjugate the fixed root-pair generator by the physical controlled call.
    I = np.eye(2*half)
    call = I.copy()
    call[half:, half:] = np.kron(np.eye(2*capacity), H)
    X, Y = I[:, tags*size], I[:, half+tags*size]
    A = call @ (Y @ X.T-X @ Y.T) @ call
    D = 2*V @ V.T-I
    B = D @ A @ D
    M = H[:, :1]*rows
    K = M-M.T
    assert norm(2*V.T @ A @ V-K) < 1e-12
    assert norm((A+B) @ V-V @ K) < 1e-12
    ideal = expm(-beta*K)
    h = -beta/16
    step = fourth_order(A, B, h, check_series)
    assert norm(step-expm(h*(A+B)), 2) <= 500*abs(h)**5+1e-13
    circuit = np.linalg.matrix_power(step, 16)
    assert norm(circuit @ V-V @ ideal, 2) <= 16*500*abs(h)**5+1e-12
    encode = np.column_stack((V, null_space(V.T)))
    return K, ideal, encode.T @ circuit @ encode


def trial(angles, helpers, beta, epsilon, rng):
    W, markers, anchors = frame(angles)
    size, capacity = len(W), 2**(helpers-2)
    basis = np.linalg.qr(rng.normal(size=W.shape))[0]
    O = (basis * (-1.)**np.arange(size)) @ basis.T
    H = W.T @ O @ W
    incoming = anchors[:, 0]
    delta = -beta*incoming*(W[:, markers].T @ O @ W[:, 0])
    target = frame(angles+delta)[0]
    width = (epsilon/beta)**2/(64+np.sqrt(.5))
    labels = np.floor(incoming**2/width)
    groups = {}
    top = {}
    for j, label in enumerate(labels):
        if label:
            parent = (j-1)//2
            top[j] = top[parent] if j and labels[parent] == label else j
            groups.setdefault(top[j], []).append(markers[j])

    # Compose on all initialized columns. Never reinitialize a leaked helper.
    J = np.eye(4*capacity*size, size)
    actual, product = J, np.eye(size)
    total = np.zeros_like(W)
    roots = list(groups)
    for start in range(0, len(roots), capacity):
        rows = np.zeros_like(W)
        for g in roots[start:start+capacity]:
            rows[groups[g]] = incoming[g]*anchors[g]
        K, ideal, circuit = batch(H, rows, capacity, beta, start == 0)
        total += K
        product = ideal @ product
        actual = circuit @ actual

    M = np.zeros_like(W)
    M[markers] = -delta[:, None]*anchors/beta
    frozen = M-M.T
    limit = beta**2/(2*np.sqrt(2))
    assert norm(W @ expm(-beta*frozen)-target, 2) <= limit+1e-12
    assert norm(frozen-total, 2) <= np.sqrt(width)+1e-12
    assert norm(product-expm(-beta*total), 2) <= limit+1e-12
    count = (len(roots)+capacity-1)//capacity
    assert norm(actual-J @ product, 2) <= count*500*beta**5/16**4+1e-11
    error = norm(actual-J @ W.T @ target, 2)
    assert error <= epsilon
    return count, error


if __name__ == "__main__":
    rng = np.random.default_rng(91705)
    # A merged chain and a discarded sibling, then dependent group-top vectors.
    mixed = np.array([-.7, .004, 1.2, -.3, .5, -.8, .4])
    tests = [trial(mixed, 3, 1/8, 1/64, rng),
             trial(np.full(7, np.pi/4), 4, 1/8, 1/32, rng),
             trial(rng.uniform(-2, 2, 15), 3, 1/16, 1/256, rng)]
    assert all(n >= 2 for n, _ in tests)
    print(f'{sum(n for n, _ in tests)} batches, maximum full isometry error '
          f'{max(e for _, e in tests):.6g}')
