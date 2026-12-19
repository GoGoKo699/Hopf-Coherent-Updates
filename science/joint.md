# Preparing many program copies together

[Science guide](README.md) · [Repeated use](reuse.md) · [Storage](storage.md) · [Sources](../references/README.md)

A program for $`k`$ later runs can use $`m`$ copies with $`m`$ of order $`k^2`$ at fixed error. Preparing each copy separately takes order $`m`$ calls for a real objective. We can prepare the bank with **$`O(\sqrt{mn})`$ objective calls** for real or complex objectives. The saving comes from the norm of a sum of independent signs. The builder has coherent access to the device throughout preparation.

## Which column is needed?

Use the [model](model.md) with $`v_j=\langle e_j|O|\psi\rangle`$ and $`y_j=a_j\mathrm{Re}\,v_j`$. The known weights satisfy $`\sum_j a_j^2=n`$ and $`\|y\|_2\le1`$. The [compiler](compiler.md) needs a projected column for the half-gradient. For a real vector $`w`$ of norm at most one, write

```math
|\zeta_w\rangle=
\frac{|\perp\rangle-\sum_j w_j|j\rangle}
{\sqrt{1+\|w\|_2^2}},
\qquad p=\frac{1+\|w\|_2^2}{2}.
```

Here the reference $`|\perp\rangle`$ is a fresh symbol. Reflecting it with $`I-2|\zeta_w\rangle\langle\zeta_w|`$ and projecting onto the markers gives $`w/p`$. This is a contraction since $`\|w\|_2\le p`$. A known rotation with successful amplitude $`p`$ would recover $`w`$. We will estimate this single number. The marker projection and attenuation inside the compiler are blocks of unitaries.

For real objectives a direct alternative costs one call per attempt. Prepare $`(|\perp\rangle-W^\dagger O|\psi\rangle)/\sqrt{2}`$. In a single success flag keep the reference, reject the root, and give marker $`j`$ the signed success amplitude $`a_j`$. Success has probability at least one half and gives $`\zeta_y`$. This version is cheaper in order when $`k`$ is small compared with $`\sqrt n`$.

## A phase for a known vector

Let a register carry a label $`s`$ and a known real vector $`b(s)`$ with $`\|b(s)\|_2\le R`$. Keep the label. Prepare the vector $`\sum_j b_j(s)e_j/R`$ padded to norm one in an orthogonal flag. Its overlap with $`O|\psi\rangle`$ in the unpadded sector encodes $`\sum_j b_j(s)v_j/R`$ as a diagonal block. Average the block with its adjoint using one control qubit. The Hermitian block then has entries $`\sum_j b_j(s)\mathrm{Re}\,v_j/R`$.

[Qubitization](../references/README.md) for time $`R`$ implements either sign of the phase

```math
\exp\!\left(i\sum_j b_j(s)\mathrm{Re}\,v_j\right)
```

with $`O(R+\log(1/\delta))`$ calls to trace error $`\delta`$. Targeting block accuracy a sufficiently small multiple of $`\delta^2`$ also covers clean-work leakage. The adjoint uses the same Hermitian reflection, so this works without entrywise conjugation. Building the known controls may be expensive.

## Put all candidates in one phase

Choose $`m=\lceil C k^2\rceil`$ as required by the [shared bank](reuse.md#quantum-upper-bound-from-a-program-that-nearly-returns). Take $`M`$ a large constant multiple of $`m`$, and $`L\ge2`$ a large integer multiple of $`k`$. All constants here can depend on the fixed step and target error. Write $`\gamma=\arctan(1/\sqrt L)`$.

Use one qubit for each candidate $`c\le M`$, marker $`j`$ and replica $`r\le L`$. The all-zero input in the Pauli $`Y`$ eigenbasis has uniform independent sign labels $`s_{cjr}`$. Set

```math
b_j(s)=\gamma a_j\sum_{c,r}s_{cjr},
\qquad
\mathbb E_s\|b(s)\|_2^2=ML\gamma^2 n\le Mn.
```

Replace $`b`$ by zero when its norm exceeds $`R=C_0\sqrt{Mn}`$. The omitted sectors have squared mass at most $`1/C_0^2`$. Changing their phases changes the vector by at most $`2/C_0`$ and the state by at most $`4/C_0`$ in trace norm. This costs $`O(k\sqrt n)`$ calls at fixed error.

Analyze the *unclipped* phase first. It is a product of $`\exp(i\gamma y_j Y)`$ rotations. Each qubit becomes

```math
\cos(\gamma y_j)|0\rangle-\sin(\gamma y_j)|1\rangle .
```

For each candidate accept the vacuum and the uniform one-excitation vector of each marker **as a single subspace**. Measuring which of these vectors occurred would destroy coherence. Relabel the vacuum as the reference and the uniform excitation over the replicas of marker $`j`$ as $`|j\rangle`$. On the ideal state this accepts all of Hamming weights zero and one. Factoring out the vacuum amplitude gives $`\zeta_w`$ with

```math
w_j=\sqrt L\tan(\gamma y_j),\qquad
P_{\rm success}=(1+\|w\|_2^2)\prod_j\cos^{2L}(\gamma y_j).
```

Since $`\cos x\ge e^{-x^2}`$ on $`|x|\le\pi/4`$, the vacuum probability alone is at least $`e^{-2}`$. Monotonicity of $`\tan x/x`$ for positive arguments up to $`\pi/4`$ gives the upper estimate below. For the lower estimate use $`\arctan x\ge x-x^3/3`$ for nonnegative $`x`$.

```math
(1-1/(3L))|y_j|\le |w_j|\le |y_j|,
\qquad \|w-y\|_2\le1/(3L).
```

The signs agree, including at zero. In particular $`|w_j|\le |a_j v_j|`$, which will control [storage](storage.md).

## Estimate one scale and run the processor

Conditioned on the ideal success flags the accepted states are identical and independent. Keep $`m`$ copies untouched. On a separate fixed number of successful copies of order $`k^2`$, estimate the reference probability $`q=1/(2p)`$. Clip its frequency to $`[1/2,1]`$ and use $`\hat p=1/(2\hat q)`$. The map on this interval is 2-Lipschitz. The compiler receives

```math
\widetilde y=\hat p w/p,\qquad
\|\widetilde y-y\|_2\le 2|\hat q-q|+1/(3L).
```

Use this column directly. The incoming weights are already included. Hoeffding's inequality for the success count and the separate frequency estimate makes the error at most $`c/k`$ except with arbitrarily small fixed probability, for any fixed $`c\gt0`$. Choose $`L`$ and the sample sizes first and then $`M`$ to supply them. Too few successes give a default program. Every trial counts.

By the [path bound](programs.md#converting-angle-accuracy-to-frame-accuracy), replacing $`y`$ by $`\widetilde y`$ costs at most $`2\beta c/k`$ in operator norm per use, hence at most $`4\beta c`$ in joint trace norm. Allocate a quarter of the trace budget each to phase preparation including clipping, failures including bad estimates, column error, and the shared bank including compiler truncation. A bad event costs at most twice its probability. Apply the bank argument at the allocated tolerance. Charge phase preparation error **once** by contractivity of the full subsequent procedure with all flags and default outputs. Independence is never assumed after clipping.

This proof gives the fixed-error upper bounds. [Varying the error](precision.md) requires a different analysis because the constants for clipping and estimating the scale depend on the tolerance.
