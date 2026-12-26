# A test using two critical directions on diffuse extensions

[Centered response test](margin-leverage.md#a-test-on-the-update-itself) · [Critical vectors](live-law.md#the-real-test-and-its-profile) · [Stratified construction](margin-strata.md)

A large response to adding amplitude at empty markers forces an observable change in the circuit's action on two critical directions. It suffices to test a family in which the extra amplitude is spread over much larger distances than the original shells. The estimates use both directions to account for the circuit with identity queries.

## Statement

Use the [model and scales](margin-leverage.md#model-and-scales) with $`n=2^L-2`$, $`1\le Q\le C_0\ln L`$ calls, $`B`$ borrowed dimensions and no initialized helpers. Fix $`0\lt \theta\lt 1`$, let $`H=\lfloor L^\theta\rfloor`$ and use the same profiles $`v`$ with random center $`h`$, subset $`S`$ and signs $`\sigma`$. The notation $`|X|_p`$ uses the Schatten norm normalized by $`B^{1/p}`$, including on rectangular matrices.

Let $`\mathcal R`$ consist of the integer distances in $`[2^{.55L},2^{.9L}]`$. Put $`H_f=\sum_{r\in\mathcal R}1/r`$. At the previously empty markers $`i=h\pm r`$, $`r\in\mathcal R`$, use fresh independent uniform signs $`\tau_i`$ and put

```math
w_i=\frac{1-x_*}{2rH_f},\qquad u_i=\tau_i\sqrt{w_i}.
```

Take $`w_i=u_i=0`$ elsewhere. Define the real unit response

```math
v_t=v_h|h\rangle+\cos t\,(v-v_h|h\rangle)+\sin t\,u,\qquad |t|\le1/10 .
```

Use the actual signed swapping reflections and write $`C_t=C_{v_t}`$. With the [real critical vectors](live-law.md#the-real-test-and-its-profile) at this response let $`P_t`$ be the normalized imaginary direction, $`F_t=f_t+\rho_t x`$ and $`R_t=f_t-\rho_t x`$. Put

```math
\mathfrak D^2=\mathbb E_{h,S,\sigma,\tau,t}
 \left[ |P_t^\dagger(C_t-I)|_2^2+
             |F_t^\dagger C_t-R_t^\dagger|_2^2\right]
```

with $`t`$ uniform on the displayed interval. By unitarity these two norms equal $`|(C_t-I)P_t|_2`$ and $`|C_tR_t-F_t|_2`$, respectively.

**Theorem.** For every fixed $`0\lt \eta\lt 1/2`$, with probability at least $`1-\eta`$ over $`h,S`$, the horizontal matrix of [centered derivatives](margin-leverage.md#a-test-on-the-update-itself) satisfies

```math
\boxed{\quad
s_{\lceil(1-\eta)B\rceil}(\mathcal J)
\le C_\eta(\ln L)^5(\mathfrak D+L^{-30}).
\quad}                                                        \tag{1}
```

Constants can also depend on the fixed test parameters and $`C_0,\beta`$. No error guarantee is needed for (1). In particular for $`\theta=3/4`$ any power saving on $`L^{-9/8}`$ in this two-direction test implies a power saving in the corresponding singular value. A large value of $`\mathfrak D`$ by itself does not prove a large centered response.

## Differentiate the two rows

Let $`V`$ denote the circuit with identity queries and $`I_i`$ the marker embedding. Put

```math
A_i=I_i^\dagger(V-I)I_i .
```

Use the fixed stacked $`QB`$ by $`B`$ matrices $`B_i`$ and projection matrices $`\Pi,T`$ at $`v`$ of the [query calculation](margin-leverage.md#model-and-scales). For $`Z=P,F`$ evaluated at $`v`$ put

```math
W_Z^\dagger=\mathbb E_\sigma[Z^\dagger V\Pi^\dagger T^{-1}\mid h,S] .
```

Their operator norms are $`O(\sqrt Q)`$. The following two estimates hold simultaneously for the same matrices $`A_i,B_i`$. For constants $`a\gt 0`$ and $`c`$ defined below, write

```math
\begin{aligned}
U_i(h,S)&=a\operatorname{sgn}(i-h) A_i+W_P^\dagger B_i,\\
Z_i(h,S)&=c A_i+W_F^\dagger B_i,\qquad
e=(\ln L)^3(\mathfrak D+L^{-30}).
\end{aligned}
```

We claim

```math
\mathbb E_{h,S}\sum_i w_i\left(|U_i(h,S)|_2^2+|Z_i(h,S)|_2^2\right)
\le C e^2 .                                                    \tag{2}
```

### Derivative bounds from an interval average

Use an exponentially accurate analytic approximation for the test vectors. Write $`\alpha_*=\arctan(\tan^2(\beta\sqrt{x_*}/2)/z_*)`$, $`\kappa=\beta^2/(4z_*)`$ and $`\Phi_*=\alpha_*+\kappa(1-x_*)`$. For the complex vector $`y`$ of the real critical test use cell angles $`\widetilde\alpha_h=\alpha_*`$ and $`\widetilde\alpha_i=\kappa(v_t)_i^2`$ for $`i\ne h`$. Set $`\widetilde\phi_i=\sum_j\operatorname{sgn}(i-j)\widetilde\alpha_j`$. Use the real and imaginary coordinates obtained by multiplying $`\cos\widetilde\phi_i`$ and $`\sin\widetilde\phi_i`$ respectively by

```math
\begin{cases}
 \tan(\beta v_h/2)\cos\alpha_*/\sqrt{z_*} & i=h,\\
 \beta(v_t)_i/(2\sqrt{z_*}) & i\ne h .
\end{cases}
```

For $`D_y=\|\operatorname{Im}y\|`$ and $`\rho`$ use

```math
D_*^2=\tfrac12\left(\sin\alpha_*\cos\alpha_*+
             \kappa(1-x_*)+z_*\sin^2\Phi_*\right),\qquad
\rho_*=\sqrt{z_*}\sin\Phi_*/D_* .
```

These formulas give $`\widetilde P_t,\widetilde F_t,\widetilde R_t`$ by dividing the marker coordinates by $`D_*`$ and using the indicated root components. For real $`t`$ their errors in Euclidean norm are $`O(e^{-c_1 L})`$ for some $`c_1\gt 0`$. Indeed each weak squared amplitude is exponentially small uniformly, so their fourth powers sum to exponentially little. Weak linearization in the [scalar phase equation](live-law.md#the-phase-root) gives the same bound on the root error and the summed angle errors. The stated normalization then follows from $`2D_y^2=\|y\|^2+z\sin^2\Phi`$ at the actual root $`z`$ and total angle $`\Phi`$. Here and below the positive exponential rate may decrease.

The two approximate rows in $`\mathfrak D`$ are analytic in $`t`$ by extending their real vector coefficients without conjugating the complex variable. On $`|t|\le1`$ the approximate kets are bounded since the sum of absolute cell angles is bounded and $`\sum_i|(v_t)_i|^2=O(1)`$. Each query extends by transpose in the reflection formula and has bounded operator norm there. Thus the rows have normalized Hilbert–Schmidt norm at most $`C^{Q+1}`$ on the disk. Their Taylor polynomials at zero of degree $`m_0=\lceil C_2\ln L\rceil`$ approximate them to $`O(L^{-40})`$ on the real interval by the geometric tail bound for sufficiently large $`C_2`$, and preserve the derivative at zero.

On this fixed interval the derivative at zero of a Hilbert-space polynomial of degree $`m_0`$ is bounded by $`C m_0^3`$ times its root mean square. Indeed Markov's polynomial inequality gives the bound $`C m_0^2`$ times the supremum by testing against unit vectors. This also forces at least half the supremum on an interval of length $`\gtrsim m_0^{-2}`$ next to a maximum. Therefore the derivatives of the two approximate rows have root mean square $`O(e)`$ in normalized Hilbert–Schmidt norm over all remaining draws.

### Extract individual coefficients

At zero the cell angles have zero derivative. The existing marker amplitudes also have zero derivative. On the new markers the phases at zero are $`\operatorname{sgn}(i-h)\Phi_*`$. Thus

```math
\dot{\widetilde P}_0=a\sum_i\operatorname{sgn}(i-h)u_i |i\rangle,\qquad
\dot{\widetilde F}_0=\dot{\widetilde R}_0=c u,\qquad
(a,c)=\frac{\beta}{2\sqrt{z_*}D_*}(\sin\Phi_*,\cos\Phi_*).
```

For each new $`i`$ take the coefficient of $`\tau_i`$ in the row derivative by multiplying by $`\tau_i`$ and averaging over $`\tau`$. Restrict that row to input $`I_i`$ and average over $`\sigma`$. The sum over $`i`$ of the squared normalized norms of these blocks costs at most the mean squared row norm by sign orthogonality, restriction and Jensen's inequality. The vector derivative terms give precisely the first terms in $`\sqrt{w_i} U_i`$ and $`\sqrt{w_i} Z_i`$.

The query derivative is linear in the tangent $`u`$. Its coefficient at $`\tau_i`$ is $`\sqrt{w_i}`$ times the derivative along $`v\cos t+|i\rangle\sin t`$ at zero. In this term alone the approximate outside vector may be replaced by the exact one at exponentially small total cost, by the product-rule bound $`O(Q)`$ on each directional derivative. By the [calculation at an unoccupied marker](margin-common.md#reading-an-unoccupied-marker), valid for either bounded outside vector, the corresponding block after sign averaging is $`W_Z^\dagger B_i`$ plus a remainder. Before averaging its normalized Hilbert–Schmidt norm is bounded by a polynomial in $`Q`$ times $`|\Pi I_i|_2`$. The sum of the squared remainders with weights $`w_i`$ is exponentially small since $`\max_i w_i`$ is exponentially small and $`\sum_i|\Pi I_i|_2^2\le2Q`$. This proves (2).

## Account for the identity-query rows

We first pass from (2) to blocks of nearby markers. For each integer $`d`$ in $`[.6L,.8L]`$ partition the middle eighth of possible centers into intervals $`I`$ of length $`M=2^d`$. The end points align since this eighth has length $`2^{L-3}`$. Some such choice of $`d`$ has

```math
\mathbb E_I e_I^2\le C e^2,\qquad
 e_I^2=\frac{1}{M^2}\sum_{h,i\in I}\mathbb E_S
          (|U_i(h,S)|_2^2+|Z_i(h,S)|_2^2),                         \tag{3}
```

where $`I`$ is uniform over the intervals. In fact, average over $`d`$. For each fixed $`h`$, the weight of $`i`$ with $`r=|i-h|\ge2^{.55L}`$ is bounded by $`C L^{-1}\sum_{d:2^d\gt r}2^{-d}\le C/(Lr)`$ and vanishes for $`r\gt 2^{.8L}`$. It is at most $`C_\beta w_i`$. Nearer markers have exponentially small total weight and both terms are bounded by a polynomial in $`Q`$. This proves (3).

In one such $`I`$ let $`m=\lceil(\ln L)^3\rceil`$. Split $`I`$ into $`2m`$ consecutive bins of lengths differing by at most one. From each even bin choose one center $`h_j`$ in order, $`1\le j\le m`$, so that

```math
\sum_{j=1}^m\sum_{i\in I}|\overline U_i(h_j)|_2^2\le C mM e_I^2 ,
```

where a bar averages over $`S`$. Such choices follow from uniform sampling within those bins and Jensen's inequality. Consecutive chosen centers have distance between $`M/(3m)`$ and $`2M/m`$ for large $`L`$.

For $`1\le j\lt m`$ let $`J_j`$ be the open interval of integer markers strictly between $`h_j`$ and $`h_{j+1}`$. In a block matrix with $`m-1`$ block rows and one block column for each $`i\in I\setminus\{h_1,\ldots,h_m\}`$ put $`A_i`$ in block $`(j,i)`$ if $`i\in J_j`$, zero otherwise. This matrix differs in squared normalized Hilbert–Schmidt norm by at most $`C mM e_I^2`$ from a matrix of rank at most $`QB`$. Indeed take the differences of the two successive averaged $`U`$ rows at the chosen centers. Their sign terms give exactly $`2a`$ times the indicated matrix. All the other terms together factor through the same horizontal matrix $`[B_i]_i`$.

The indicated matrix times its adjoint is block diagonal in $`j`$. Its best rank-$`QB`$ approximation in Hilbert–Schmidt norm can therefore use left singular vectors supported in individual rows. To see optimality, any approximation of that rank has residual at least the norm outside its range, and projection captures the most squared norm on the leading eigenvectors of this block diagonal product. We obtain left projections $`P_j'`$ on borrowed space, keeping the remaining directions, with

```math
\sum_j\operatorname{rank}(I_B-P_j')\le QB,\qquad
\sum_j\sum_{i\in J_j}|P_j'A_i|_2^2\le C mM e_I^2.                 \tag{4}
```

This is where using the same $`A_i`$ with opposite signs on either side of a center is essential.

## From row estimates to the centered stack

For $`h\in J_j`$ use $`P'_h=P_j'`$. By (3), (4) and the definition of $`Z_i(h,S)`$,

```math
\frac1M\sum_j\sum_{h\in J_j}\mathbb E_S
   \frac{1}{|J_j|}\sum_{i\in J_j}|P'_h W_F^\dagger B_i|_2^2
   \le C m e_I^2.                                                \tag{5}
```

For the $`Z_i`$ term use $`|J_j|\gtrsim M/m`$. For the $`A_i`$ term summing over $`h\in J_j`$ cancels the denominator.

In each interval $`J=J_j`$ put

```math
G_J=|J|^{-1}\sum_{i\in J}B_iB_i^\dagger,\qquad
B'_i=G_J^{-1/2}B_i\quad(i\in J)
```

using zero for the inverse on the kernel. Extend $`B'_i`$ by zero outside $`J`$. Then $`B_i=G_J^{1/2}B'_i`$ within $`J`$, and

```math
|J|^{-1}\sum_{i\in J}|B'_i|_2^2=\operatorname{rank}G_J/B\le Q .
```

Let $`\mathcal A'_\Delta(h)`$ denote the horizontal stack of [differences of even tests](margin-leverage.md#centering-and-a-necessary-singular-value-bound) computed with $`B'_i`$. Then

```math
\sum_{h\in J}|\mathcal A'_\Delta(h)|_2^2\le C Q |J|.              \tag{6}
```

Indeed at frequency $`|\omega|\le\pi`$ the probability kernel $`k_d`$ satisfies $`|1-\widehat k_d|\le C 2^d|\omega|`$ by its support and $`|\widehat k_d|\le C/(2^d|\omega|)`$ for $`\omega\ne0`$ by summation by parts and its bounded first differences in summed absolute value. The sum over sampled grid indices $`d\in\mathcal D`$ of $`|\widehat k_d-\widehat k_{d+b}|^2`$ is uniformly bounded. At most one pair straddles the reciprocal frequency, the other terms sum geometrically on each side and the zero frequency cancels. Apply Parseval entrywise to obtain (6).

Keep centers $`h`$ in these open intervals farther than $`2^{\max\mathcal D+b}`$ from both ends. The discarded fraction is $`O(1/m)+o(1)`$, counting the two outer bins of unused space, the chosen centers and the exponentially small relative boundary widths. For every kept $`h`$,

```math
|P'_h W_F^\dagger\mathcal A_\Delta(h)|_1
 \le |P'_h W_F^\dagger G_J^{1/2}|_2\,|\mathcal A'_\Delta(h)|_2 .
```

The first factor squared is the inner average in (5). By Cauchy–Schwarz, (3), (5) and (6), the expectation of this trace norm times the indicator of keeping $`h`$ is at most $`C\sqrt{mQ}\,e`$. The stack may be replaced by $`P'_h\mathcal J`$ with exponentially small additive error in normalized trace norm by the [derivative identity](margin-leverage.md#a-test-on-the-update-itself). The normalized Hilbert–Schmidt errors there suffice because there are at most $`B`$ output rows.

By (4) and $`|J_j|\le2M/m`$, the mean discarded rank fraction on the kept set, weighted by its probability, is at most $`2Q/m=o(1)`$. With probability at least $`1-\eta`$ the center is kept, the discarded rank is at most $`\eta B/2`$ and $`|P'_h\mathcal J|_1\le C_\eta\sqrt{mQ}\,e`$ by Markov's inequality. If $`k=\lceil(1-\eta)B\rceil`$, summing the first $`k`$ singular values of $`\mathcal J`$ after a rank loss of at most $`\eta B/2`$ bounds $`s_k(\mathcal J)`$ by $`2|P'_h\mathcal J|_1/\eta`$. Indeed intersect the leading $`k`$ right singular subspace with the kernel of $`(I_B-P'_h)\mathcal J`$. Since $`\sqrt{mQ}=O((\ln L)^2)`$, this proves (1).

## The stratified construction passes this test

For the [stratified circuit](margin-strata.md) we have

```math
\mathfrak D^2\le L^{-2+.16+o(1)}/H .                             \tag{7}
```

In particular at $`H=\lfloor L^{3/4}\rfloor`$ the singular value in (1) is at most $`L^{-1.295+o(1)}`$ with the stated probability. This excludes that construction as a counterexample to the proposed stronger decay. The conclusion persists if the two tested actions change in root mean square by at most $`L^{-1.295+o(1)}`$, by the triangle inequality.

Here are the estimates for (7). The zero tree has one dominant list with constant incoming probability one and physical anchor $`x`$. The [drift term](endpoint-rate.md#drift-inside-the-dominant-bin) $`E`$ vanishes. The total marker mass is one, the exceptional squared amplitude is $`x_*`$ and every other squared amplitude is exponentially small. Thus the concentration error $`K`$ is exponentially small and the restricted rotations have zero substitution cost at unit mass. We use the stratified notation $`D_d`$ for the sum of squared masses in the off-path prefixes at depth $`d`$, and $`C_d`$ for the phase center of the prefix containing $`h`$.

For every fixed depth $`1\le d\le L`$ and every $`t`$ in the test,

```math
\mathbb E_{h,S}(D_d+C_d^2)\le C\frac{\ln L}{LH}.                  \tag{8}
```

To see this let $`2^j`$ be the cell length and decompose the weak mass into symmetric shells of distances comparable to $`2^\ell`$, each with total mass at most $`b_\ell`$ and individual mass at most $`C b_\ell 2^{-\ell}`$. Use $`b_\ell=C/H`$ on the original sampled scales and $`C/L`$ on the dyadic bands of the added distribution, zero otherwise. This follows from the [cosine increment formula](margin-leverage.md#choose-the-response-to-give-the-odd-block) and the harmonic weights. The bounds are independent of $`h`$ at fixed $`S`$.

For $`j\le\ell`$, the largest cell mass from this shell is at most $`C b_\ell 2^{j-\ell}`$, so its off-path mass vector has Euclidean norm at most $`C b_\ell 2^{(j-\ell)/2}`$. For $`j\gt \ell`$ that vector vanishes unless a boundary separates some part of the shell from $`h`$. This has probability at most $`C 2^{\ell-j}`$ by counting centers. The vector always has norm at most $`b_\ell`$. The shell contribution to the path center is a difference of the total phase angles removed on either side, of magnitude at most $`C b_\ell`$ since each weak angle is at most a constant times its mass. It vanishes both if the shell is entirely contained and if it is entirely excluded, by symmetry. In particular it vanishes when $`\ell\ge j+2`$, and for $`j\gt \ell`$ the same boundary estimate applies. Thus both contributions have root mean square over $`h`$ at most $`C b_\ell 2^{-|j-\ell|/2}`$. By the triangle inequality followed by weighted Cauchy–Schwarz, the expected sum of squares is at most $`C\sum_\ell b_\ell^2 2^{-|j-\ell|/2}`$. Now average over $`S`$ with inclusion probability $`H/|\mathcal D|=O(H\ln L/L)`$ to prove (8).

For each fixed group $`G`$ the [prefix sine weight](margin-strata.md#larger-groups-and-their-three-comparisons) $`V_G`$ is bounded by a constant times the group mean of $`D_d+C_d^2`$. The off-path entries are bounded by their masses times a constant before the group normalization, and the path entry is $`\sin A_d\sin C_d`$ by cell integration. The same argument gives (8) up to constants for the padded mean $`\sigma^2`$ in the [starting estimates](margin-digits.md#parameters-and-starting-point). On singleton copies the central phase is zero and the weak fourth moment is exponentially small. The [sibling weight](margin-small.md#siblings-locate-a-second-positive-signal) $`D_b`$ is at most a constant times the mean of $`D_d`$ since each sibling is off the path and its radius is bounded by its mass times a constant. Thus the expected starting weight $`Y`$ is at most $`L^{-2+o(1)}/H`$.

For the [digit comparisons](margin-strata.md#two-uses-of-the-digit-comparison), the weight $`P_G`$ on every sector is at most $`R^2`$ times the group mean of $`D_d`$, by its [definition](margin-digits.md#two-comparisons-in-a-group). The squared code bound is $`R^2\le4L^{.16}`$ and both times are $`L^{-1+o(1)}`$. For the other [combined weight](margin-strata.md#combined-weight-on-a-label) the center difference cost is at most $`C V_G`$, the [polynomial multiplier](margin-clip.md#a-polynomial-bounded-on-the-restricted-range) is at most one and all three times are $`L^{-1+o(1)}`$. All groups and row bases are fixed before sampling. Consequently the averaged weight $`h_\xi`$ in the [input-wise estimate](margin-strata.md#combine-the-estimates-on-arbitrary-inputs) satisfies $`\mathbb E_{h,S}h_\xi\le L^{-2+.16+o(1)}/H`$ for any fixed unit borrowed vector $`\xi`$, by (8) applied before averaging the quadratic forms.

The same input-wise estimate and the [starting actions](margin-small.md#starting-estimates) give squared action errors on $`p_s\xi`$ relative to $`b_s\xi`$ at most $`C(K+E+Y+L^{-4}+h_\xi)`$, $`s=\pm1`$. There is no preceding bin on this path. By the [common-anchor formulas](endpoint-rate.md#common-anchor-estimates) we may use $`p_s=(R_t+\mathrm i s P_t)/\sqrt2`$ and $`b_s=(F_t+\mathrm i s P_t)/\sqrt2`$ up to exponentially small errors. Indeed the scalar root changes by exponentially little and the angle derivatives with respect to that root are bounded by $`C_\beta(v_t)_i^2`$, with bounded sum. Adding and subtracting the two action estimates and averaging over a fixed orthonormal borrowed basis proves (7).

Equation (7) uses the specific displacement bounds of this construction. For example, a circuit differing from the stratified one by $`O(L^{-3/2})`$ uniformly in joint operator norm on this extended family still satisfies the same estimate by the triangle inequality. This excludes even objective-dependent perturbations of this size. The threshold error inequality alone has not supplied (7) for arbitrary circuits.
