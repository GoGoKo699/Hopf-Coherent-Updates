# How many later uses can the program supply?

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

Use the [signed tree model](model.md) with $`n\ge2`$, fixed $`0\lt\beta\le1/8`$, $`k\ge1`$ and $`0\lt\epsilon\le\beta^2/10^4`$. Update the parameters **once** and disconnect the objective. The tester may choose later inputs based on earlier outputs and retain a reference. The builder cannot see the tester or its inputs. The program may change during the interaction.

## Query bounds

Count the worst-case controlled objective calls **before** disconnection. Average over hidden randomness before taking the trace norm of the difference of final states, with no factor of one half. The error budget $`\epsilon`$ covers the entire interaction. Write $`K=k/\sqrt{\epsilon}`$.

| Objective access | Quantum program | Classical program |
|---|---|---|
| Real reflection | $`\Theta_\beta(\min\{K^2,K\sqrt n\})`$ | $`\Theta_\beta(nK)`$ |
| Arbitrary complex reflection without its conjugate | $`\Theta_\beta(K\sqrt n)`$ | $`\Theta_\beta(nK)`$ |

For real objectives and fixed error the quantum cost grows quadratically until $`k`$ is of order $`\sqrt n`$ and linearly thereafter. The ratio of classical to quantum costs stays of order $`\sqrt n`$ for large $`k`$. A classical file may specify an arbitrary quantum processor.

- **Fixed error.** The shared bank below needs order $`k^2`$ copies. [Joint preparation](joint.md) supplies them in order $`k\sqrt n`$ calls, or order $`k^2`$ by direct real preparation. The late-address argument below matches the better bound on real instances.
- **Variable error.** The [operator construction](precision.md) and [matching lower bounds](precision-lower.md) prove both quantum rows uniformly in the stated error range. The complex lower bound also covers the fixed-error case. Supplying a separate calibrated conjugate oracle restores the real order by coherent averaging.
- **Classical records.** The last two sections below give the uniform classical order. [Storage](storage.md) counts qubits instead of calls and fixes the error.

## Quantum upper bound from a program that nearly returns

For any pure state $`\xi`$, let the bank contain $`m`$ identical copies. In the one-use construction $`\xi`$ encodes the response $`W^\dagger O|\psi\rangle`$. In [joint preparation](joint.md) it is $`\zeta_w`$, which supplies the weighted column directly after attenuation. Both require the same primitive, a controlled reflection $`I-2|\xi\rangle\langle\xi|`$.

Use $`I-2\Pi_{\rm sym}`$ on a query and all copies, where the projector selects the totally symmetric subspace. The ideal operation acts on the query alone. The two coincide on its parallel component. For any orthogonal component, the $`m+1`$ possible locations of that component are mutually orthogonal. Its symmetric projection has norm $`1/\sqrt{m+1}`$, so the joint vector error is at most $`2/\sqrt{m+1}`$. This also holds with a reference or an enable flag. This is the simulation of [Ji, Liu and Song](../references/README.md).

A uniform error allowance on every call would introduce a degree-dependent overhead. Instead use the distribution of branch lengths in the [live compiler](compiler.md).

1. Truncate at total degree $`D=O(\log(k+1))`$, choosing constants so the clean error per run is at most $`\epsilon/(8k)`$. This suffices by the geometric majorant. Here use the [seven-traversal schedule](precision.md#summing-the-products-and-reusing-the-program) with weight $`\csc(\pi/14)`$, padding with cancelling terms.
2. A branch of degree $`d`$ has at most $`a(d+1)`$ column calls for a numerical $`a`$. In the prepared label state, let $`p_i`$ be the total probability of branches with an $`i`$th column call. Since the sum of absolute weights times $`(3/2)^d`$ is bounded, $`p_i\le C\rho^i`$ with $`0\lt \rho\lt 1`$, uniformly in the truncation. Include any padding in degree zero. Use one shared bank for every nonempty slot.
3. In the prepared branch basis, a controlled product or its inverse preserves every label sector. A clean reflection between traversals has its reflecting range in the prepared label state tensored with other registers. It can add at most $`2\sqrt{p_i}`$ to the norm on labels using slot $`i`$. The starting norm there is $`\sqrt{p_i}`$. Throughout the seven ideal traversals it is at most $`13\sqrt{p_i}`$. For the adjoint traversal label slots by their original positions and visit them in reverse.
4. Telescope from an ideal prefix. At every replacement the bank is still ideal on that prefix. In each traversal the error of slot $`i`$ is at most $`26\sqrt{p_i}/\sqrt{m+1}`$. Thus the total per run is bounded by

```math
\frac{182}{\sqrt{m+1}}\sum_i\sqrt{p_i}.
```

The sum is bounded independently of $`D`$. Choose $`m=\lceil C_1 k^2\rceil`$ for a large enough constant to reach $`\epsilon/(8k)`$. The estimate includes the bank. Telescoping against the ideal updated frame with clean work and unchanged bank gives total vector error at most $`\epsilon/4`$. Purify any adaptive tester. Trace norm increases this error by at most a factor of two. For a smaller allocation within a larger construction, run the argument with that allocation in place of $`\epsilon`$.

## Quantum lower bound by selecting a late address

Use $`m\le n`$ chosen all-left markers in the [sign construction](programs.md#lower-bound-even-when-the-classical-record-is-hidden), replacing $`n`$ by $`m`$ in the signal normalization. The new frame $`U`$ is a sequence of rotations between the root and the chosen markers with angles $`t_i=-s_i t`$, $`t=\beta\lambda/\sqrt{m}`$. Only after cutoff choose $`j`$. Set $`F`$ to negate the other active markers while fixing the root and $`j`$. Repeat $`UF`$ exactly $`k`$ times. All uses are forward.

Write $`U=A R_j(t_j) B`$ in tree order, suppressing the root in the two-level rotation notation. The product $`ABF`$ fixes both $`|j\rangle`$ and the normalized vector

```math
q\ \propto\ |0\rangle+\sum_{i\ne j}\tan(t_i/2)|i\rangle .
```

Indeed the flip negates those marker amplitudes. Each remaining rotation maps $`(1,-\tan(t_i/2))`$ to $`(1,\tan(t_i/2))`$, restoring the marker while preserving the root. Moreover $`UF=(A R_j(t_j)A^\dagger)(ABF)`$. The conjugated rotation pairs $`j`$ with $`A|0\rangle`$. Replace this axis by $`q`$ for the analysis. The root is within $`\beta\lambda`$ of $`q`$ and within $`2\beta\lambda`$ of $`A|0\rangle`$ by the [path bound](programs.md#converting-angle-accuracy-to-frame-accuracy). Changing the axis perturbs a rotation by at most $`2|t|`$ times the axis distance, by integrating the difference of the skew generators. Telescoping and replacing the initial and final axis gives

```math
\begin{gathered}
\|(UF)^k|0\rangle-\cos(kt)|0\rangle+s_j\sin(kt)|j\rangle\|\\
\le (2+6k|t|)\beta\lambda.
\end{gathered}
```

Choose $`m=\min(n,\lfloor10^{-4}\beta^2 k^2\rfloor)`$ and $`\lambda=\pi\sqrt{m}/(4\beta k)`$ when the floor is positive. Then $`kt=\pi/4`$, $`\beta\lambda\le\pi/400`$ and the right side is below $`0.06`$. Measuring in the root-marker plus/minus basis decodes the chosen sign with constant bias even with the allowed joint error. The [address progress bound](lookup.md#progress-under-one-reflection) requires $`\Omega(m/\lambda)=\Omega_\beta(\min\{k^2,k\sqrt{n}\})`$ builder calls. When the floor vanishes, $`k`$ is bounded in terms of fixed $`\beta`$ and the one-use lower bound suffices. The auxiliary inactive marker exists even for $`m=n`$ since $`n\ge2`$.

## Classical upper bound with correlated uses

Use the [sine clocks](programs.md#a-randomized-classical-program) once with $`m`$ a sufficiently large multiple of $`k\sqrt{n/\epsilon}`$. For complex reflections take the Hermitian part of the clock overlap block as in [joint preparation](joint.md). This supplies exactly the real parts used in the update. The same errors recur in every call. Treat each depth as one random block and replace depths one at a time. In the ideal clock construction the blocks at different depths are independent.

Condition on the other depths and purify the tester. Let $`A`$ be its final isometry and $`A_0`$ the one with this depth corrected throughout. Write $`\Delta_i=V_i-I`$ for the error at occurrence $`i`$. With $`q_0=1-\gamma`$ the first and both second moments have norms bounded by $`q_0`$ and $`2q_0`$ respectively. Expand $`A-A_0`$ by the earliest and latest errors. The $`k`$ single-error terms each have a mean operator of norm at most $`q_0`$. Each pair of endpoints has a possibly random unitary product between them and deterministic outer factors. For deterministic unit vectors on the outside, Cauchy–Schwarz on the two endpoint errors bounds its mean matrix element by $`2q_0`$. Thus $`\|\mathbb{E}(A-A_0)\|\le k^2q_0`$. Isometry implies

```math
\|\mathbb{E}[(A-A_0)^\dagger(A-A_0)]\|\le2k^2q_0.
```

The same channel expansion as for one use bounds joint error by $`4nk^2q_0`$. The simulation error is paid once when creating the classical record. This proves the upper rate even though the tester can learn from earlier outputs.

## Classical lower bound by repeating on the same system

Use all $`n`$ spine signs with $`\lambda=10\sqrt\epsilon/(\beta k)`$. For each classical record run the processor on the root, feeding each output back as the next input. This is a fixed tester. Its ideal final state is $`U^k|0\rangle`$. Any prefix of these rotations stays within $`2k\beta\lambda`$ of the initial state by the path bound and telescoping. In particular each root amplitude stays at least $`0.98`$. Marker $`j`$ receives a contribution of the same sign on every sweep. Subsequent visits attenuate each contribution by at most the factor loss $`1-\cos^{k-1}(t)\le kt^2/2`$, where $`t=\beta\lambda/\sqrt{n}`$. The real root-marker coherences have magnitude at least $`0.9 k\beta\lambda/\sqrt{n}`$.

As in the one-use argument, the conditional output density matrix can be computed from a classical record alone. The averaged joint guarantee bounds its mean squared trace error by $`4\epsilon`$. The mean fraction of wrong signs is therefore at most $`4/81`$. The overlap bound requires $`\Omega(n/\lambda)`$ calls. This proof allows arbitrary internal memory created by the processor after the cutoff.

For the cost of saving this one update see [program storage](storage.md). For changing the model at each iteration see [training trajectories](trajectories.md).
