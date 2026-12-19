# The role of conjugate access

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

Keep the tree real. The [one-step proof](compiler.md) needs the real part of a vector as a coherent column. With a complex objective, undoing the objective and conjugating it are different operations. The distinction concerns what access the oracle supplies.

For fixed $`0\lt \beta\le1/8`$ and sufficiently small fixed error depending on $`\beta`$, the worst-case clean full-frame cost changes to $`\Theta_\beta(\sqrt{n})`$ if the objective is an arbitrary complex Hermitian reflection accessible only by controlled calls and its adjoint. Here $`n`$ is tree depth. Conjugate access restores [the one-step construction](compiler.md). If a gate list can be conjugated, the black-box restriction may have little practical relevance.

## When the objective is disconnected

In the [detached experiment](reuse.md), a hidden program must supply $`k`$ uses of one fixed frame. Put $`K=k/\sqrt{\epsilon}`$ for joint trace error $`0\lt\epsilon\le\beta^2/10^4`$. Without conjugate access the worst-case quantum cost is $`\Theta_\beta(K\sqrt n)`$. The [upper bound](precision.md#joint-phase-program-for-either-objective) takes the Hermitian part of a diagonal overlap. The [lower bound](precision-lower.md#complex-objectives) compares the work vectors at a marker and the root even when the processor discards private work. This extra argument matters because the clean proof below fixes the output phase.

Supplying the controlled conjugate restores the real bound. Coherently select between $`O`$ and $`O^*`$ with an equal superposition and project back onto that superposition in the success block. With a real tree this supplies $`\mathrm{Re}\,v`$ at constant query overhead. Real instances still give the matching lower bound.

## Live clean implementation

**Upper bound.** Prepare the signed vector of incoming weights $`a/\sqrt{n}`$ by superposing depths and running the corresponding old prefixes. A projected diagonal block for $`v`$ and its adjoint, averaged coherently, implements $`\mathrm{diag}(\mathrm{Re}\,v)`$. This gives $`y/\sqrt{n}`$. Take the smallest odd $`l\ge\max(3,\sqrt{n})`$, attenuate to $`y/l`$ and perform $`(l-1)/2`$ amplification iterations. The successful column $`b`$ is in the direction of $`y`$, with norm $`u=\sin(l\arcsin(\|y\|/l))\le23/27`$. At $`y=0`$ use the zero column.

To undo the amplification, expand the inverse function $`l\sin(\arcsin(u)/l)=\sum_{k\ge0}c_k u^{2k+1}`$. Starting from $`c_0=1`$, the coefficients satisfy

```math
\frac{c_{k+1}}{c_k}=\frac{(2k+1)^2-l^{-2}}{(2k+2)(2k+3)}.
```

The coefficients are positive and sum to $`l\sin(\pi/(2l))\le\pi/2`$. Implement the truncated sum using $`b(b^\dagger b)^k`$ as projected columns, normalized by $`\pi/2`$. This yields $`2y/\pi`$ to any fixed accuracy in $`O(\sqrt{n})`$ calls. Use [the one-step construction](compiler.md) with $`\beta'=\pi\beta/2`$ and the rescaled column. The geometric series still converges since $`\beta'\lt \log(5/4)`$. Choose a larger fixed amplification normalization if needed. The complex-angle norm estimate of [the one-step construction](compiler.md) applied to any real unit direction bounds the first derivative uniformly, so constant column accuracy suffices at fixed frame accuracy.

**Lower bound.** Start at all zero angles in the signed chart. Along the $`n`$ successive left branches the incoming weights are one. Let $`|j\rangle`$ denote their distinct marker states, $`z_j`$ independent unit complex phases and $`v_z=n^{-1/2}\sum_j z_j|j\rangle`$. Use the reflection

```math
O_z=I-(|0\rangle-|v_z\rangle)(\langle0|-\langle v_z|).
```

For the updated root input, marker $`j`$ has amplitude $`\sin\Delta_j\prod_{k\lt j}\cos\Delta_k`$ where $`\Delta_j=-\beta\mathrm{Re}\,(z_j)/\sqrt{n}`$. In its Fourier expansion the coefficient at $`z_j^{-1}`$ has magnitude at least $`\beta/(3\sqrt{n})`$. Indeed the coefficient of the sine has leading magnitude $`\beta/(2\sqrt{n})`$ with remainder at most $`\beta^3/(6n^{3/2})`$, and the other cosine averages multiply to at least $`1-\beta^2/2`$.

Project vector-valued functions on the phase torus onto modes with some negative exponent. Starting from nonnegative modes, only the bra $`\langle v_z|`$ can introduce such a mode. A crossing occurs on coordinate $`j`$ only when its exponent was zero. Different crossing coordinates give orthogonal Fourier supports. The crossing norm is therefore at most $`1/\sqrt{n}`$ times the input norm, and the remaining ket factor costs at most $`\sqrt{2}`$ and adds no negative exponents to nonnegative terms. Previously negative mass cannot grow in norm under a unitary. After $`q`$ calls the negative part has norm at most $`q\sqrt{2/n}`$. The target needs at least $`\beta/3`$. Uniform clean error below $`\beta/6`$ forces $`q=\Omega_\beta(\sqrt{n})`$. This argument uses the literal clean output convention.

The upper argument scales a projected amplitude, without conditioning the input on a measurement outcome. For the lower bound the norm of the negative modes is the $`L^2`$ norm on the phase torus with vector-valued coefficients, by Parseval. The comparison assumes phase-calibrated clean outputs throughout. The [detached proof](precision-lower.md#keep-the-discarded-registers) handles arbitrary discarded work separately.

See the [reflection and conjugate-query antecedents](../references/README.md).
