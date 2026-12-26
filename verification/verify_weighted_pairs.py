"""Exhaust the signs in two compressed comparisons on a single chain."""
import numpy as np
from numpy.linalg import norm

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def signs(n):
    return 1.-2*((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)


def comparison(v, z, d, beta, fine):
    """Use common compression signs for v and z, and fresh group signs."""
    n = len(v)
    group, residue = divmod(np.arange(n), d)
    if fine:
        # Separate buckets sharing one residue when there are more than d groups.
        keys, bucket = residue, residue+d*(group//d)
        draws = signs(n+group[-1]+1)
        tau = draws[:, n+group]
    else:
        keys, bucket = group, group
        draws = signs(n)
        tau = np.ones_like(draws)
    labels, first, rows, sizes = np.unique(
        bucket, return_index=True, return_inverse=True, return_counts=True)
    assert max(sizes) <= d
    assign = (np.arange(len(labels))[:, None] == rows)
    gap = keys[None, :]-keys[first, None]
    s = draws[:, :n]
    ref = (s*v)@assign.T
    sv, sz = (s*tau*v)@assign.T, (s*tau*z)@assign.T
    base = ref[:, :, None]*z
    correction = beta**2*tau[:, None, :]*(
        sz[:, :, None]*v*np.sign(gap)-sv[:, :, None]*z*(gap > 0))
    result = base+correction
    mean = np.mean(np.einsum("ar,ari->ai", ref, result), axis=0)

    # Independent direct calculation, without buckets or random signs.
    order = np.subtract.outer(np.arange(n), np.arange(n))
    order *= (group[:, None] == group) == fine
    exact = v*(np.sign(order)@(v*z))-z*((order > 0)@(v*v))
    assert norm(mean-z-beta**2*exact) < 2e-13
    cross = np.sum(base*correction)/len(s)
    assert abs(cross-beta**2*(z@exact)) < 2e-13 and cross < 2e-13
    # In the squared norm, fine tags cancel even for different groups.
    # Each strict key order includes at most one orientation of each pair.
    later = keys[:, None] > keys
    pair = np.outer(v, z)
    energy = norm((pair-pair.T)[later])**2+norm(pair[later.T])**2
    assert energy <= 2+2e-13
    assert abs(np.sum(correction**2)/len(s)-beta**4*energy) < 2e-13
    assert abs(np.sum(ref**2)/len(s)-1) < 2e-13

    if n <= 5:
        # Stack equally weighted copies, then enumerate row and terminal signs.
        ref = ref.ravel()/np.sqrt(len(s))
        result = result.reshape(-1, n)/np.sqrt(len(s))
        den = max(2+2*beta**4, ref@ref+norm(result)**2)
        state = np.column_stack((ref, result))/np.sqrt(den)
        terminal = signs(n+1)
        prob = np.sum((state@terminal.T)**2, axis=0)/len(terminal)
        assert abs(prob.sum()-norm(state)**2) < 2e-13
        assert prob.sum() <= 1+2e-13  # Remaining outcome reports zero.
        observed = prob@(terminal[:, :1]*terminal[:, 1:])
        assert norm(observed-2*mean/den) < 2e-13
        assert norm(observed-mean) <= beta**4+2e-13
    return mean


def main():
    rng = np.random.default_rng(56124)
    count = 0
    for n, d in ((1, 1), (4, 1), (4, 2), (5, 2), (5, 7), (7, 3), (8, 2)):
        for beta in (1/8, 1/23):
            for v, z in ((rng.normal(size=n), rng.normal(size=n)),
                         (np.ones(n), np.ones(n)), (np.eye(n)[0], np.eye(n)[-1])):
                v, z = v/norm(v), z/norm(z)
                coarse, fine = (comparison(v, z, d, beta, flag) for flag in (False, True))
                skew = np.sign(np.subtract.outer(np.arange(n), np.arange(n)))*np.outer(v, v)
                prefix = np.r_[0., np.cumsum(v*v)[:-1]]
                goal = z+beta**2/2*(skew@z-prefix*z)
                assert norm((coarse+fine)/2-goal) < 2e-13
                count += 1
    print(f"{count} coarse/fine pairs passed with exhaustive signs and energy checks.")


if __name__ == "__main__":
    main()
