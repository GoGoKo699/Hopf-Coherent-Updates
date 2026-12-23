# What survives an update?

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

A model builder knows the old circuit and can interrogate an unknown device. A user will later supply an input, possibly entangled with a reference. Can the builder disconnect the device and leave enough information to apply the updated circuit to that input?

## The old model

For a tree of depth $`n`$ write $`N=2^n`$. Use the real signed Hopf chart with $`N-1`$ splits. A node $`j`$ rotates its two anchors by

```math
R(\theta)=\begin{pmatrix}\cos\theta&-\sin\theta\\ \sin\theta&\cos\theta\end{pmatrix}.
```

The anchors are the leftmost leaves of its two children. Apply parent rotations before descendants. Write $`W=W(\theta)`$ for the whole frame, $`\psi=W|0\rangle`$, and $`P`$ for the map selecting the nonzero input markers, one right anchor per node. Let $`E=WP^\dagger`$ have columns $`e_j`$. Write $`S=[s_j]`$ for the normalized states obtained by starting at the node's left anchor and applying its split and all descendants. The signed amplitude arriving at that split from the original root input is $`a_j`$. Then $`\partial_j\psi=a_je_j`$ and $`\sum_{j\text{ at depth }d} a_j^2=1`$.

**Two-qubit example.** With leaves in binary order, the three rotations act on pairs $`(0,2)`$, $`(0,1)`$ and $`(2,3)`$ in that order. The markers are $`2,1,3`$. The incoming weights are $`1,\cos\theta_1,\sin\theta_1`$. The first output column is the state. Each other column starts at the right anchor of its own split. That split sends it into the orthogonal complement of the local incoming column. Descendant rotations then propagate it within that subtree, with zero amplitude outside. This is why a circuit preparing just the first column need not implement the frame.

For arbitrary depth the marker at depth $`d`$, offset $`r`$ from the left, is $`(2r+1)2^{n-d-1}`$. These markers partition the nonzero input labels by trailing zeros. Previously applied rotations leave a fresh marker untouched. Differentiating the local rotation exchanges the incoming column with its complement, giving the derivative above even for negative or zero incoming weights.

## The update

The unknown device is a calibrated controlled Hermitian reflection $`O`$, so $`O^2=I`$. Each call, controlled call or inverse counts. The scalar objective and ordinary gradient update are

```math
\begin{gathered}
F=\langle\psi|O|\psi\rangle,\qquad v=E^\dagger O\psi,\\
y_j=a_j\mathrm{Re}\,v_j,\qquad
\theta'=\theta-\beta y,\quad \beta=2\eta.
\end{gathered}
```

Here $`\eta`$ is the learning rate and $`\nabla F=2y`$. The supplied controls are known. The goal is to implement $`W(\theta')`$ on every input, with clean-work isometry error at most $`\epsilon`$ in operator norm. The circuit can call $`O`$ while running. It need not write out $`\theta'`$.

This uses the [existing Hopf frame and decoder](https://arxiv.org/abs/2610.14177), especially Eqs. 18–20 and 47. The new output is a circuit for the next frame. Ordinary step results here use unconstrained angles without clipping or chart resets. The [lookup experiment](lookup.md) specifies its own step.

## Resource accounting

For real $`O`$, the state $`v`$ is obtained as a projected column of $`W^\dagger OW`$, using the nonzero markers. A controlled prefix preparation projected onto its designated anchor supplies the signed factor $`a_j`$. This yields a unitary with successful column $`y`$ of norm at most one, with no division by a small success probability. If the entrywise conjugate oracle $`O^*`$ is separately available, a coherent average of the two responses gives the same column.

Each tree traversal can use $`O(n)`$ reads of a supplied angle table, plus reversible address logic, conditional rotations and uncomputation. With a compiled table of per-level read costs $`C_d`$, charge the sum of those costs on every traversal. An explicit tree circuit with controlled prefix or suffix selection works too. For one fixed-accuracy use the [native gate bound](gates.md) compiles the old frame and accounts separately for the correction. A simple implementation scans up to $`N-1`$ locations per traversal. Near-zero error in physical gates costs additional precision. Neither free QRAM nor a constant-cost implementation of the old model follows. In particular a circuit that calls the objective each time is a poor substitute for independent memory if that objective will go away.

**What the builder is given.** The [copy experiment](records.md) supplies only independent copies of the interference state, each obtainable in one controlled call. The [device experiment](device.md) permits programmable calls and charges the internal gates of a particular sealed reflection. Both require hidden objective information to be unavailable at execution. If the receiver already knows a gate list that rebuilds the objective, the original-device query lower bounds no longer apply. Rebuilding still costs gates.

## When is a program successful?

All comparisons use worst-case calls to the unknown objective over the indicated family. Any processing independent of that objective is allowed. Preparations, conjugate access if explicitly furnished, controlled uses and inverse uses of the unknown device are never free. Unknown classical advice is excluded. The cost of control synthesis, register dimensions, lookup tables, routing, classical computation and arbitrary precision is outside this query count.

1. **Live circuit.** The device remains connected. For the zero-work inclusion $`J`$, a literal implementation $`U`$ must obey $`\|UJ-JW(\theta')\|_{\rm op}\le\epsilon`$. This also controls leakage and relative phase.
2. **Detached program.** All calls finish before any user input arrives. A fixed processor receives a quantum register or an ordinary random classical string. The latter can specify any quantum circuit, including ancillas and internal randomness. Neither program is shown to the tester. Only that program and objective-independent resources cross the cutoff. In particular the classical option cannot keep correlated quantum side information. Both may be consumed.
3. **Accurate classical description.** With probability at least $`2/3`$ over construction, the description itself implements a good frame, with operator error at most $`\epsilon`$. This stronger demand has a separate precision bound.

For a detached program the operational error is the supremum of the trace norm of the difference of the final states over all testers, **after averaging over private construction outcomes**. There is no factor $`1/2`$ here. At one use this is the diamond norm of a channel difference. At $`k`$ uses a tester may retain a reference, run arbitrary operations between forward calls and choose later inputs adaptively. It cannot access private work. The ideal device applies the same frame on every use. The approximation concerns the entire interaction. A new training step instead changes the frame.

We use $`n\ge2`$, a fixed $`0\lt \beta\le1/8`$ and joint error $`0\lt\epsilon\le\beta^2/10^4`$ for the detached query laws. We specify when the objective may be complex. The tree always stays real. The [reuse theorem](reuse.md) covers both oracle classes. A constant error always means sufficiently small relative to that fixed step. The guarantee covers every input. Some lower bounds already use the root alone. Repeated-use testers may feed outputs back into the circuit. A check on the root alone cannot certify the entire frame.

See [the live circuit](compiler.md), [detached programs](programs.md) and [repeated use](reuse.md).
