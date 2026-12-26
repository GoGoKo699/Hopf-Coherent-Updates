"""Finite checks for the batched tensor lift and the clean mass column."""

import numpy as np
from numpy.linalg import norm

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def tensor_lift():
    rng = np.random.default_rng(37605)
    # Five groups share two addresses. The final batch has one unused address.
    groups, slots, port = 5, 2, 32
    selected = np.array([1, 4, 7, 21])
    width = len(selected)
    # Prep includes one auxiliary bit. Its one-sector stays in the residual.
    prep = np.linalg.qr(rng.normal(size=(2*port, 2*port)))[0]
    z = prep[:, 0].copy()
    u = z[selected]
    z[selected] = 0.
    clean = groups*(1+width)
    eye = np.eye(clean+slots*len(z))  # suppress idle labels
    work = np.arange(clean, len(eye)).reshape(slots, len(z))
    target = np.kron(np.eye(groups), u[:, None])

    def circuit(tagged):
        images = eye[:, :groups]
        expected = np.zeros_like(images)
        expected[groups:clean] = target
        for b, start in enumerate(range(0, groups, slots)):
            # Z on earlier bits and X on bit b, with the auxiliary bit intact.
            tag = np.eye(1)
            for bit in range(port.bit_length()-1):
                gate = np.diag([1., -1.]) if bit < b else np.eye(2)
                tag = np.kron(tag, np.fliplr(np.eye(2)) if bit == b else gate)
            tag = np.kron(np.eye(2), tag) if tagged else np.eye(len(z))
            rotation, route = eye.copy(), eye.copy()
            route[clean:, clean:] = np.kron(np.eye(slots), prep)
            for r, g in enumerate(range(start, min(start+slots, groups))):
                pair = [g, work[r, 0]]
                rotation[np.ix_(pair, pair)] = [[0., -1.], [1., 0.]]
                dst = groups+g*width+np.arange(width)
                src = work[r, selected]
                route[dst], route[src] = route[src], route[dst]
                expected[work[r], g] = tag@z
            route[clean:] = np.kron(np.eye(slots), tag)@route[clean:]
            images = route@(rotation@(route.T@images))
        if tagged:
            junk = images[clean:]
            assert norm(junk.T@junk-(z@z)*np.eye(groups)) < 1e-13
            assert norm(images-expected, 2) < 1e-13
            # Complex superpositions and a known mask after the lift.
            x = rng.normal(size=groups)+1j*rng.normal(size=groups)
            x /= norm(x)
            mask = rng.uniform(-1, 1, size=target.shape[0])
            out = mask*(images[groups:clean]@x)
            assert norm(out-mask*np.kron(x, u)) < 1e-13
        return norm(images[groups:clean]-target, 2)

    good, reused = circuit(True), circuit(False)
    assert good < 1e-13 and reused > .01
    print(f"Tensor lift error {good:.3g}, with identical tags {reused:.3g}.")


def mass_column():
    rng = np.random.default_rng(841)
    h = np.linalg.qr(rng.normal(size=(16, 16)))[0]
    v = h[:, 0]
    # Address zero means rejection. Tag each response label, then unprepare.
    labels = np.array([0, 1, 1, 0, 2, 1, 0, 2, 0, 3, 3, 3, 3, 0, 1, 1])
    tagged = v[:, None]*np.eye(4)[labels]
    block = (h.T@tagged)[0, 1:]
    assert norm(block-np.bincount(labels, weights=v*v)[1:]) < 1e-13


if __name__ == "__main__":
    tensor_lift()
    mass_column()
