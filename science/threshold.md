# The live initialization threshold

[Science guide](README.md) · [Initialization and call budgets](initialization.md) · [Chain estimate](chain.md) · [Borrowed comparisons](order.md)

How accurately can a live circuit update the whole frame with a bounded number of objective calls and no initialized helpers? A long sequence of weak rotations makes order hard to detect. One stronger rotation in the middle increases the unavoidable error. Above that error, comparing selected pairs of markers suffices. At equality, small rotations in the known tree let a second input expose a further error.

## The sharp infimum

Use the [real ordinary step](model.md#the-update) at fixed $`0\lt\beta\le1/8`$. The known tree is arbitrary. A measurement-free circuit can make calibrated controlled calls to the unknown real reflection, interleaved with arbitrary known unitaries. There are no resets or extra sources of purity. Write $`J`$ for inclusion with $`a`$ initialized zeros beyond the input and $`B`$ for the arbitrary borrowed dimension. The error is

```math
\sup_O\|C_OJ-J(W'_O\otimes I_B)\|_{\rm op}.
```

This includes literal phase, leakage and joint return on every input, even with a reference. The circuit for each tree is fixed before the reflection is specified.

For $`0\lt g\le\beta`$ set $`h=g^2/4`$ and $`F(z)=\pi/2+\arctan z`$. Define $`z(g)`$ as the unique positive solution of

```math
\max_{0\le b\le\sqrt h}
\left(\frac{h-b^2}{z}+\arctan\frac{\tan^2 b}{z}\right)
=F(z).
```

Write $`A(g)=2\arctan z(g)`$, $`d(z)=2z/\sqrt{1+z^2}`$ and $`A(0)=z(0)=0`$.

**Theorem.** The infimum worst-case error over families with zero initialized helpers and a call cap independent of $`n`$ is $`\epsilon_*=d(z(\beta))`$. No such family attains it.

- For fixed $`0\lt\epsilon\lt\epsilon_*`$ and cap $`q`$, even arbitrary enabling projectors on the wires outside the port require $`a\ge\log_2 n-O_{\beta,\epsilon,q}(1)`$ in the worst case. The [compact circuit](gates.md) achieves $`a=\log_2 n+O_{\beta,\epsilon}(1)`$ with bounded calls. The [full call law](live-law.md) gives matching rates for every helper budget, including $`\Theta_{\beta,\epsilon}(\log^2 n)`$ calls with zero initialization.
- For fixed $`\epsilon\gt\epsilon_*`$, zero initialized helpers suffice with $`O_{\beta,\epsilon}(1)`$ controlled calls. The cap can depend on the slack. This is a query result. The [explicit gate and call budgets](initialization.md#live-call-budgets) at $`1/64`$ use simpler circuits.
- At [equality](endpoint.md), put $`\theta_\beta=\pi\tan(\pi\beta^2/8)`$. The lower limit of $`q2^a/\log_2\log_2 n`$ is at least $`(\ln 2)/\theta_\beta`$. For any sufficiently large fixed call cap $`q`$, the [minimum initialization](endpoint-helpers.md) is $`\log_2\log_2\log_2 n+O_{\beta,q}(1)`$ qubits. With [zero initialized helpers](endpoint-rate.md) the worst-case call count is $`\Theta_\beta(\log\log n)`$. The [full call count](endpoint-tradeoff.md) is $`\Theta_\beta(\max\{1,(\ln L)/2^a\})`$. This order also achieves error $`\epsilon_*-c_\beta/L^3`$ for $`L=\lceil\log_2(n+2)\rceil`$ sufficiently large.

Every fixed pair of budgets leaves a [positive asymptotic error gap](endpoint.md#consequences-for-resource-budgets). For a [tolerance $`\epsilon_*+\nu`$ uniform in depth](endpoint.md#a-uniform-tolerance-above-the-threshold), the lower limit of $`q2^a/\log_2(1/\nu)`$ is at least $`(\ln 2)/(2\theta_\beta)`$ as $`\nu\downarrow0`$. The [matching order for every helper budget](endpoint-tradeoff.md#positive-slack) is $`\Theta_\beta(\max\{1,\ln(1/\nu)/2^a\})`$ calls.

At $`\beta=1/8`$, the [scalar check](../verification/verify_threshold.py) gives $`\epsilon_*\approx0.004965727623836702`$. The maximizing $`b`$ is about $`0.00286696732235`$. The middle marker carries just $`b^2/h\approx0.00210419`$ of the squared response. The threshold concerns the live circuit. The [detached builder](initialization.md#the-builder-before-disconnection) has a different input and error test.

## Why the maximum has one exceptional position

For $`p=\tan^2 b/z`$ the phase gained by concentrating mass at one position is

```math
f_z(p)=\arctan p-\frac{(\arctan\sqrt{zp})^2}{z}.
```

The maximum in the defining equation decreases continuously and strictly from infinity to zero. At the root, $`h/z\le F(z)\le h/(z\cos^2(1/16))`$, so $`0\lt z\lt0.0025`$. For any list $`\sum b_i^2=h`$, the numbers $`p_i=\tan^2 b_i/z`$ satisfy $`\sum p_i\lt1.58`$.

Write $`\delta_*=\max f_z(p)`$ on $`[0,\tan^2(\sqrt h)/z]`$. The right endpoint exceeds $`1.56`$. Then $`h=z(F(z)-\delta_*)`$, and

```math
\begin{aligned}
f_z(p)&\le \tfrac23 zp^2-\frac{p^3}{3(1+p^2)},\\
0.394z^3&\lt\delta_*\le0.40z^3.
\end{aligned}
```

For the first line integrate $`1/(1+x^2)`$ and use $`\arctan x\ge x-x^3/3`$ in the squared term. The bound is negative for $`2.1z\le p\le1.58`$, since $`p/(1+p^2)\gt2z`$ there. Below $`2.1z`$ maximize the cubic with denominator $`3(1+(2.1z)^2)`$. For the lower estimate take $`p=4z/3`$ and use $`(\arctan x)^2\le x^2-2x^4/3+x^6`$ for $`0\le x\le0.01`$ by the alternating series.

The positive stationary equation is

```math
\begin{aligned}
\frac p{1+p^2}&=z\frac{1-L(zp)}{zp},\\
L(t)&=\frac{\arctan\sqrt t}{\sqrt t(1+t)}\\
&=\int_0^1\frac{du}{(1+t)(1+tu^2)}.
\end{aligned}
```

On $`0\lt p\lt1`$ the left side increases. The integrand for $`(1-L(t))/t`$ is $`(1+u^2+tu^2)/[(1+t)(1+tu^2)]`$ and decreases. Thus there is a unique maximizer $`p_*\in(0,2.1z)`$. Equivalently, for $`t=\tan b`$ the stationary value obeys $`z^2=bt^4/(t+t^3-b)`$. It increases with $`b`$ since the reciprocal of this expression is

```math
\frac{1+\int_0^1 u^2/(1+t^2u^2)\,du}{t\arctan t}.
```

This permits bisection with interval signs.

**Combining scales.** Increasing $`g`$ increases the maximum at fixed $`z`$, so $`z(g)`$ increases. For fixed $`p`$, $`f_z(p)`$ is nondecreasing in $`z`$ because $`\arctan x/x`$ decreases. Differentiate at the simple interior maximum. The logarithmic derivative of $`g`$ with respect to $`z`$ is at most $`(1+z/(F-\delta_*))/2\lt0.502`$. That of $`A`$ is at least $`1/(1+z^2)\gt0.999`$. Thus $`A(g)/g`$ increases.

**Size of the effect.** A purely diffuse chain gives $`lF(l)=h`$. Expanding the stationary equation gives $`p_*=4z/3+O(z^3)`$ and $`\delta_*=(32/81)z^3+O(z^5)`$. Subtract the equations for $`z`$ and $`l`$ and use $`l\sim g^2/(2\pi)`$. At $`g=\beta`$,

```math
\begin{aligned}
\epsilon_*&=\beta^2/\pi-\beta^4/\pi^3+O(\beta^6),\\
\epsilon_*-d(l)&=\frac{8\beta^8}{81\pi^5}+O(\beta^{10}).
\end{aligned}
```

## A hard input with a middle marker

Set all old angles to zero. The active markers are the $`n`$ single excitations on the root path. Let $`x`$ be the root. Take $`g=\beta`$, the maximizing $`b`$ and $`w=b^2/h`$. Among the first $`2^{m+1}`$ markers for $`m=\lfloor\log_2(n/2)\rfloor`$, reserve even slots for weak rotations and odd slots for the possible middle marker.

Suppose $`L=m-a\to\infty`$ along a sequence. Choose a uniform level from $`0,\ldots,L-1`$ of the dyadic partition of the $`2^m`$ even slots, then a uniform block of size $`M`$ there. Thus $`\mathbb E(1/M)\lt2^{-a}/L`$ and $`M\to\infty`$ in probability. Use the odd slot between the two halves as the middle. Give all $`M+1`$ entries independent uniform signs $`\sigma_j`$. The vector $`v`$ has signed magnitudes $`\sqrt w`$ at the middle and $`\sqrt{(1-w)/M}`$ on the block, zero elsewhere.

The reflection $`I-(x-v)(x-v)^T`$ swaps $`x`$ and $`v`$. Its target is the [ordered chain](chain.md#exact-factorization) $`U`$ with root rows $`(\cos\theta_j,\sin\theta_j)`$ for $`\theta_j=\beta v_j`$. This sign incorporates the negative gradient step.

Choose $`z_M`$ by the [phase equation](chain.md#phase-and-critical-plane) $`R=F(z_M)`$ for this list. Its weak part is

```math
M\arctan\!\left(
 \frac{\tan^2\sqrt{(h-b^2)/M}}{z_M}
\right).
```

At fixed positive argument $`z`$ this part tends to $`(h-b^2)/z`$. The middle contributes $`\arctan(\tan^2 b/z)`$. Strict monotonicity therefore gives $`z_M\to z(\beta)`$.

Take the real input $`P`$ with zero root and normalized marker part $`\operatorname{Im}u/\|\operatorname{Im}u\|`$ from the phase equation. The middle entry vanishes by symmetry. Since $`t^TP=0`$ on markers, the half-rotation $`H`$ fixes $`P`$ and $`D^{-1}`$ fixes its marker part. The critical plane gives

```math
\begin{aligned}
\|UP-P\|&=d(z_M),\\
c_M=\langle P,UP\rangle&=1-d(z_M)^2/2\gt0.
\end{aligned}
```

Indeed $`z_M\le h/[(\pi/2)\cos^2(1/16)]`$. The weak entries of $`P`$ are $`\sigma_j F_j/\sqrt M`$. Removing the signs leaves an antisymmetric sine profile sampled at equal phase increments on each half. Its mean is zero, its values are uniformly bounded and adjacent differences are $`O(1/M)`$ within each half. The unnormalized sine has mean square converging to a positive integral.

## What fixed query prefixes can detect

Use the [purified borrowed input](initialization.md#averaging-the-identity-prefixes) with the zeros included in $`\xi`$. For any identity-query prefix $`V`$, including known routing or the final output, set $`b_{ij}=(\langle i|V|j\rangle)\xi`$. The squared column sums are one and squared row sums at most $`2^a`$, since the side density is bounded by $`I/B`$ on $`2^a B`$ dimensions.

Sign averaging bounds each mean squared projection of $`V(P\otimes\xi)`$ onto the root and the middle by $`O(2^a\mathbb E(1/M))`$. In the weak part of the projection onto $`v`$, pairing the off-diagonal indices with their transposes and using the column bound gives second moment $`O(\mathbb E(1/M))`$.

The diagonal requires a weighted version of the dyadic estimate. For any sign-independent, uniformly bounded, zero-mean weights $`f_j`$ with adjacent differences $`O(1/M)`$ within each half,

```math
\mathbb E\left\|\frac1M\sum_j f_j b_{jj}\right\|^2
=O(1/L).
```

For each parent interval take the half-difference of its two child averages. The mean of a product equals the product of the means plus the sum over relative depths of the mean products of corresponding half-differences, by iterating the two-child identity. The product of means here vanishes. At depth $`k`$ the weight half-differences are $`O(2^{-k})`$, allowing a jump at the first split. Jensen bounds the squared contribution by $`O(4^{-k})`$ times the mean squared half-difference of $`b_{jj}`$ there. Averaging the starting level makes that energy at most $`1/L`$ since the increases in squared means telescope to at most one. Use zero for depths beyond the block. Summing the root-mean-square bounds proves the estimate.

Apply it to $`F`$. Restoring one reflection costs at most $`\sqrt2`$ times the sum of the projection norms onto $`x`$ and $`v`$, even with an enable. Telescope with identity prefixes and actual suffixes at mean cost $`O(q/\sqrt L)`$. All slots use the same block, signs and test input. This input may depend on the reflection since the guarantee holds on every input for each reflection.

The weak entries of $`UP`$ are $`\sigma_j G_j/\sqrt M`$. The root changes by $`O(1/M)`$ per weak rotation, so $`G`$ is bounded with differences $`O(1/M)`$ within each half. The root output is independent of signs and the middle carries its own sign. In the overlap with the identity-query output, sign averaging removes both and all off-diagonals. Apply the diagonal estimate to $`F_jG_j-c_M`$. The remaining real overlap is at most $`\mathbb E c_M`$ by $`\|b_{jj}\|\le1`$. Consequently

```math
\epsilon^2\ge\mathbb E\,d(z_M)^2
-O_\beta((q+1)/\sqrt L).
```

Bounded convergence proves the necessary side. For fixed $`\epsilon\lt\epsilon_*`$ this also gives $`q=\Omega_{\beta,\epsilon}(\sqrt L)`$ when $`L\to\infty`$. The [sharp rate](live-law.md#centers-and-scales) uses a reciprocal-distance mass profile in place of the dyadic test.

## From one chain to the full tree

Write $`\rho_j=\langle m_j|W^TOW|x\rangle`$ and $`v_j=W^T\Pi_jWx`$, with $`\Pi_j`$ projecting onto descendant leaves. The full target is $`W`$ times the product in tree order of exponentials with generators

```math
\beta\rho_j(v_jm_j^T-m_jv_j^T).
```

Indeed, factor the old rotations to the left. The old prefix at split $`j`$ fixes its fresh marker $`m_j`$ and pulls the left anchor back to a unit vector $`c_j`$ on the root and strict ancestors. Propagation gives $`\Pi_jWx=a_jWc_j`$, so $`v_j=a_jc_j`$ even at zero incoming amplitude. Incomparable nodes commute in the original tree.

**Group while preserving order.** Fix $`w_0\in(0,1)`$ by the desired slack. Apply the [positive-label grouping](initialization.md#group-markers-with-similar-incoming-vectors) at a width $`w\in(w_0/2,w_0)`$ avoiding label ties at positive multiples. Order the groups consecutively, ancestors first. There are fewer than $`4/w_0`$ chains. Replace each $`v_j`$ by the vector $`v_G`$ at its group top, or zero in discarded rows. Nesting gives error at most $`\sqrt w`$ per vector.

Scale the increments by $`t\in[0,1]`$. Let $`e(t)`$ be the maximum operator discrepancy over prefixes. In the derivative $`U(t)^TU'(t)`$ of a product each incoming vector is pulled back by its preceding prefix, which fixes the fresh marker. Before weighting, the pulled-back vectors differ by at most $`\sqrt w+e(t)`$. They give distinct strictly lower rows before skew symmetrization. A real skew matrix has norm at most its Frobenius norm divided by $`\sqrt2`$. Since $`\sum\rho_j^2\le1`$, differentiating one prefix times the inverse of its comparison gives

```math
\begin{aligned}
e(t)&\le\beta\int_0^t(\sqrt w+e(s))\,ds,\\
e(1)&\le(e^\beta-1)\sqrt w.
\end{aligned}
```

Now group $`G`$ has anchor $`v_G/\|v_G\|`$ and angles $`\theta_i=\gamma_G\rho_i`$ with $`\gamma_G=\beta\|v_G\|`$. The group norms $`g_G=\|\theta_G\|_2`$ satisfy $`\sum_G g_G^2\le\beta^2`$.

**Approximate each chain.** For any fixed $`\delta\gt0`$ the [chain estimate](chain.md) supplies a real orthogonal approximation with maximum absolute relative eigenangle at most $`A(g_G)+\delta`$. The [borrowed comparison circuit](order.md) realizes that approximation to arbitrarily small fixed joint error with a bounded number of calls. Its coefficients depend on the unknown response only through coherent operations.

**Combine the angles.** Join each ideal approximation to its chain by the exponential of the relative principal logarithm. In the product path the body generator of each group is conjugated by earlier groups. Its support consists of its own markers and one direction in earlier coordinates. Every basis pair in the exterior square of this support has its larger index in the group. These exterior-square subspaces are therefore mutually orthogonal, even for overlapping anchors.

For a real orthonormal pair, the matrix element of each generator is bounded by its norm times the area of the projected pair, by orthogonalizing the projections. The squared areas sum to at most one. The real skew norm is attained on a real orthonormal pair. Write $`b_G=A(g_G)`$. Cauchy–Schwarz bounds the speed by

```math
\begin{aligned}
\sqrt{\sum_G(b_G+\delta)^2}
&\le \sqrt{\sum_G b_G^2}+2\delta/\sqrt{w_0}\\
&\le A(\beta)+2\delta/\sqrt{w_0}.
\end{aligned}
```

The last step uses $`\sum_G g_G^2\le\beta^2`$ and monotonicity of $`A(g)/g`$. Every real unit vector travels at most this length on the sphere. The chord bound gives operator error at most $`d(z(\beta))+2\delta/\sqrt{w_0}`$, also on complex inputs because both matrices are real.

Choose $`w_0`$ first, then $`\delta`$, then the simulation errors within the fixed positive slack. Telescope the joint operator errors and apply the known $`W`$. The group count and all call bounds are uniform in $`n`$. This proves sufficiency.

## What equality would force

This section concerns the [all-zero old tree](#a-hard-input-with-a-middle-marker) alone. It applies even along sequences with $`\log_2 n-a\to\infty`$. The [worst-case nonattainment proof](endpoint.md) varies the known tree and uses two inputs together.

For the all-zero tree suppose a fixed-cap circuit $`C`$ has error at most $`\epsilon_n=\epsilon_*+o(1)`$ with $`L\to\infty`$. Let $`o_2(1)`$ denote a vector tending to zero in mean square over blocks and signs. Suppress reference identities and tensor the maximally entangled borrowed input onto all data vectors before applying $`J`$. Write $`V`$ for the final identity-query circuit and $`b_j=\operatorname{Re}\langle Jm_j,VJm_j\rangle`$.

The overlap calculation gave

```math
\begin{aligned}
&\mathbb E\operatorname{Re}\langle JUP,CJP\rangle\\
&=\mathbb E\left[c_M\frac1M\sum_{j\ {\rm weak}} b_j\right]+o(1).
\end{aligned}
```

The error bound forces the limit to be $`1-\epsilon_*^2/2=\lim\mathbb E c_M`$. Since $`c_M`$ stays bounded away from zero, the expected block average of $`1-b_j`$ vanishes. For any real profile $`f`$ as in the dyadic estimate, define $`P_f=M^{-1/2}\sum_{j\ {\rm weak}}\sigma_j f_j m_j`$. Then

```math
CJP_f=JP_f+o_2(1).
```

For $`V`$ the squared difference averages to $`2\mathbb E[M^{-1}\sum f_j^2(1-b_j)]`$. The query restoration argument applies to these profiles too. This includes $`P`$.

Put $`K=CJ-JU`$ and $`T_0=\epsilon_n^2 I-K^\dagger K`$. The overlap limit gives $`\mathbb E\langle P,T_0P\rangle\to0`$. Since $`0\preceq T_0^2\preceq\epsilon_n^2T_0`$, we get $`T_0P=o_2(1)`$. Expanding gives

```math
J^\dagger C^\dagger JUP=2c_M P-U^TP+o_2(1).
```

The leading vector on the right has norm one. Taking the squared distance yields $`CJ(2c_M P-U^TP)=JUP+o_2(1)`$, even allowing leakage. Subtract the fixed part $`c_M P`$ and divide by $`s_M=\sqrt{1-c_M^2}`$, which tends in probability to a positive constant. The normalized vectors are bounded even on the exceptional events. Hence

```math
\begin{aligned}
q_-&=(c_M P-U^TP)/s_M,\\
q_+&=(UP-c_M P)/s_M,\\
CJq_-&=Jq_++o_2(1).
\end{aligned}
```

By the [critical plane](chain.md#phase-and-critical-plane), $`q_\pm=(\pm t^T\operatorname{Re}u,\operatorname{Re}u)/\|\operatorname{Im}u\|`$. Apply $`H`$ and $`H^T`$ to the normalized real part of $`D^{-1}u`$. Its real and imaginary parts have equal norm and are orthogonal, as for any eigenvector of a real skew matrix at nonzero frequency.

Subtract the common centered weak profile of $`q_\pm`$, which meets the dyadic bounds by the cosine formula. This leaves one prescribed input-output relation in the span of the root, the signed middle marker and the uniform signed weak vector. Only the root coefficient changes sign. This relation leaves the rest of the span unconstrained. The [common-anchor circuit](endpoint-chain.md#the-all-zero-tree) attains equality on this restricted tree with zero initialized helpers and bounded calls. The impossibility for all trees uses [varying incoming directions](endpoint.md#one-tree-with-many-incoming-directions).
