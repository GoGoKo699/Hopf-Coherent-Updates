# How much can the optimal call order improve on equality?

[Full tradeoff at equality](endpoint-tradeoff.md) · [Necessary bounds](#how-far-below-the-threshold-can-a-circuit-go) · [Zero helpers](margin-strata.md) · [Few helpers](margin-small.md) · [Combined bound](#group-several-depths-in-each-branch) · [Larger registers](margin-levels.md) · [Checks](../verification/verify_endpoint_margin.py)

**Result.** The improvement is sharp when the initialized dimension is at least a fixed positive multiple of the logarithm of the depth. At smaller dimensions the bounds leave a gap, including at zero initialization.

Use the [ordinary real live model](threshold.md#the-sharp-infimum), with $`0\lt\beta\le1/8`$ fixed. The table concerns the worst case over general signed trees of depth $`n`$ and real reflections. Known unitaries and finite borrowed work are unrestricted. Count controlled, ordinary and inverse objective calls, with phase, leakage and all borrowed inputs included in joint operator error. Write

```math
L=\lceil\log_2(n+2)\rceil,\quad A=2^a,\quad Q=\lceil(\ln L)/A\rceil .
```

The [optimal order at equality](endpoint-tradeoff.md) is $`Q`$. To specify the otherwise ambiguous multiplicative constant, let $`\Delta_C(n,a)`$ be $`\epsilon_*(\beta)`$ minus the infimum worst-case error at at most $`\lceil C Q\rceil`$ calls and at most $`a`$ initialized helpers beyond the input. A different circuit is allowed for each known tree, fixed before learning the objective.

**Bounds.** For all sufficiently large fixed $`C`$ depending on $`\beta`$, the following estimates hold uniformly over the indicated budgets for large depths. The two improvement columns suppress constant factors depending only on $`\beta,C`$.

| Initialized dimension | Achievable improvement | Upper bound on improvement |
|---|---|---|
| $`A=1`$ | $`(\ln L)^{21/5}\ln\ln L/L^3`$ | $`(\ln L)/L^2`$ |
| $`1\lt A\le\ln L`$ | $`(\ln L)^4/(A L^3\ln\ln L)`$ | $`(\ln L)/L^2`$ |
| $`\ln L\lt A\lt L`$ | $`\min\{1/L^2, (A^2/L^3)(\ln L/\ln A)\}`$ | $`A/L^2`$ |
| $`L\le A\le n/L`$ | $`1/L`$ | $`1/L`$ |
| $`n/L\le A\le n`$ | $`A/n`$ | $`A/n`$ |
| $`A\ge n`$ | $`1`$ | $`1`$ |

The sharp $`1/L`$ rate extends to $`A\ge cL`$ for any fixed $`c\gt0`$, up to $`n/L`$, allowing the call constant and implicit constants to depend on $`c`$. The final row means that a fixed positive improvement is possible. It makes no assertion of exact implementation.

## Why the regimes differ

- [The obstruction](#use-the-circuit-displacement-as-a-test) applies already on the zero tree. Testing the adjoint expansion against the circuit's own displacement controls its squared size directly. A second estimate separates the part of the input that can reach the root.
- [With few helpers](margin-small.md), a phase on the root keeps the substitution error under control through repeated corrections. A second comparison uses the first bit at which a marker differs from the exceptional one.
- [With zero helpers](margin-strata.md), one label samples many depth intervals. A simultaneous sine calculation and comparisons between sampled centers control the error on that label. The [earlier construction](margin-digits.md) using a weighted code for their bits and mixing the labels in different bases improves the [one-depth bound](margin-zero.md) by a factor of order $`\ln L/\ln\ln L`$. A separate circuit matches the upper bound when a fixed amount of mass remains after dropping the $`\lceil L/\lceil\ln L\rceil\rceil`$ largest first-difference levels. This includes the entire upper-bound family. [Interval](margin-blocks.md), [center](margin-centers.md) and [address](margin-predict.md) tests treat other families. The [transfer test](margin-tilt.md) gives a necessary condition at equality. The [hidden signs example](margin-hidden.md) limits specific lower estimates. [Reading beyond a prefix](margin-lookahead.md) attains at least $`c_\beta kJ`$ on that family, with $`J=(\ln L)/L^2`$ and $`k\asymp(\ln L)/\ln\ln L`$. [Predicting the real component](margin-cosine.md) handles [opposite transfers on distance bands](margin-radial.md).
- [With a label for the level](margin-levels.md), the circuit cancels the prefix containing the exceptional marker separately at each depth. The gain includes a term linear in all other marker masses. [Short addresses](margin-levels.md#a-short-address-for-a-larger-improvement) give the final regime.

**Remaining question.** Can the upper bounds on improvement be attained when $`A=o(L)`$? At zero initialization the remaining ratio is $`L/((\ln L)^{16/5}\ln\ln L)`$. At bounded calls and $`A`$ of order $`\ln L`$ the ratio is $`L\ln\ln L/(\ln L)^2`$. Neither a matching construction nor a stronger obstruction is proved here. These are query results. No efficient native implementation or leading constant is claimed.

**Limit of the construction.** A [short interval of active depths](margin-ceiling.md) gives the matching worst-case upper bound on improvement for the revised stratified circuit. The proof also bounds a class of other corrections that have negligible action on labels missing the interval.

**Accessing all depths together.** On a [moving interval of equally weighted bands](margin-ramps.md) a linear filter handles an unknown location, giving at least $`c q/(L^2 M^{1/5})`$ improvement for interval length $`M\le L/q`$ under the stated density and distance conditions, and $`c q/L^2`$ for broad imbalances. A [Fourier filter](margin-ramps.md#remove-the-mean-distance-condition) keeps at least $`c q^{6/5}/L^{11/5}`$ over these lengths without the mean-distance condition. The [renewal argument](margin-ramps.md#a-known-shape-can-have-unequal-band-totals) also handles a known nonincreasing band profile at unknown location. On the same opposite transfers, [reweighting full-depth exterior products](margin-exterior.md) with independent Haar conjugations has a ceiling of $`\operatorname{poly}(q)/L^3`$ in the specified circuit class. A [two-marker width bound](margin-ordered.md) rules out obtaining both signed gains separately at every ordered pair with polynomial strength and only polylogarithmic width. None of these statements changes the unrestricted table.

**Unknown depth masses.** A [multiscale polynomial](margin-regular.md) gives $`c L^{-3+\eta}`$ for every fixed $`0\lt \eta\lt \min(2-1/s,2-b)/3`$ if each interval $`I`$ carries sibling mass at most $`C(q^b|I|/L)^s`$ in concentration, with $`1/2\lt s\le1`$, $`0\le b\lt 2`$ and $`q=\lceil\ln L\rceil`$. It uses [mixed-degree exterior products](margin-polynomial.md) without a supplied profile or window. For [unknown distance bands](margin-bands.md) with mass second moment at most $`Cq^2/L`$ the improvement is at least $`c_\varepsilon L^{-5/2-\varepsilon}`$ for $`0\lt \varepsilon\lt 1/2`$. With each weak marker in band $`j`$ bounded in mass by $`Cq^2/(L2^j)`$, the construction gives $`c_\varepsilon L^{-2-\varepsilon}`$ for every fixed $`0\lt \varepsilon\lt 1`$. For narrower intervals an [adaptive Clifford test](margin-adaptive.md) and a [combined test](margin-combined.md) limit the improvement to $`\operatorname{poly}(q)/L^3`$ for the specified mixture of all-depth Clifford and symmetric exterior corrections. The unrestricted exponent remains open.

**Testing the zero-helper gap.** Reaching order $`(\ln L)/L^2`$ requires a [response across scales](margin-leverage.md#a-test-on-the-update-itself) on almost all borrowed directions. A [scale-independent response](margin-common.md) can obscure this test. Two limits apply to proposed extensions of the construction. [Recovering the same phase information](margin-wide.md) on $`L^\gamma`$ sampled depths for fixed $`\gamma\gt 0`$ needs polynomially many calls, and [matrix tags](margin-masks.md) cannot suppress all earlier prefixes at the stated accuracy. Neither limit rules out a different update.

## Combining the two constructions below logarithmic dimension

For $`1\le A\le L`$ put $`R=QA`$. Using the [borrowed level comparison](margin-zero.md#general-guarantee) inside the [few-helper circuit](margin-small.md#keep-both-margins) gives the uniform achievable improvement

```math
\boxed{c_\beta\min\{L^{-2},\,Q R^2/L^3\}.}
```

At $`A=1`$ this recovers the one-depth result. The [grouped version](#group-several-depths-in-each-branch) gives the small-helper rows, with the [stronger stratified estimate](margin-strata.md) used at zero initialization. At $`A`$ of order $`\ln L`$ it gives order at least $`(\ln L)^2/L^3`$ with bounded calls. It is important to average squared errors on the same input before taking a worst case.

### Share the calls

Use the notation and starting circuit of the few-helper proof with $`q=Q`$. Its two corrections yield

```math
Y=t'\sigma^2+T D_b,\qquad t'\asymp Q/L,\qquad T\asymp QR/L .
```

In particular $`Y\ge c/L^3`$ in concentration. After these corrections apply the **mass words only** from the zero-helper proof. For the batched circuit place them immediately to the left of the corrections in the [candidate product](endpoint-helpers.md#the-candidate-product), before the outgoing anchor rotation. Use $`u_i=\sqrt{p_i}\rho_i`$ with [distinct rejected attenuation sectors](endpoint-helpers.md#one-chain-and-a-small-set-of-possible-anchors). Thus the physical list already equals $`u`$ and the unweighted restricted rotation has $`m_H(1-m_H)\le K`$. Below the fixed batching overhead keep the original zero-helper list and its $`O(\sqrt K)`$ discrepancy. Both give the [one-level estimate (4)](margin-zero.md#two-columns-for-one-level).

Prepare the uniform superposition of $`A`$ initialized labels. In each branch $`l`$ run $`r_0=\lceil C_0Q\rceil`$ mass words at time $`\kappa/r_0`$, with separate known changes of borrowed basis $`U_{lj}`$. Reverse the uniform preparation. Only the basis changes depend on the branch. All branches use the same query sequence, so this costs $`O_\beta(Q)`$ calls with no fresh initialized register. In [the subset estimate (2)](margin-zero.md#mixing-the-borrowed-labels) take all $`r=Ar_0`$ conjugates together and $`k=\lceil L/R\rceil`$. For $`p`$ the least power of two at least $`L`$ we have $`rk/p\ge C_0/2`$, as required.

### Keep the operator bound until the branches are averaged

Let $`\mathcal Q_l`$ be the relative unitary with the ideal mass product of branch $`l`$, in the common coordinates. Set

```math
\begin{aligned}
H_l&=r_0^{-1}\sum_j U_{lj}^T[D]U_{lj},\\
W_l&=(c_K K+c_E E+c_Y Y)I+c_M\kappa I_{\rm data}\otimes H_l,
\end{aligned}
```

where $`D_d`$ is the sum of squared masses off the exceptional prefix at depth $`d`$. Before invoking the subset estimate, [the proof of (6)](margin-zero.md#general-guarantee) applies separately in each branch. It uses only the direct-sum estimates, the chosen total time and the incoming endpoint errors of order $`\sqrt{K+E+\lambda+Y}`$. It gives, for both signs,

```math
\sin A_* I-s\operatorname{Im}\mathcal Q_l \succeq W_l .
```

Indeed $`W_l`$ commutes with the critical projector $`P_s`$. On $`P_s`$ use $`\langle\xi,H_l\xi\rangle`$ for each borrowed input $`\xi`$. The reserved complementary gap covers the other block after reducing the positive coefficients, since $`0\preceq H_l\preceq I`$. The cutoff $`O(L^{-4})`$ is absorbed by $`Y`$. Retain fixed fractions of the earlier scalar gains before choosing the new mass time $`\kappa`$ sufficiently small.

Split by the projections $`\Pi_\pm`$ of $`\mathcal Q_l`$ for nonnegative and negative angles. The angles lie in $`[-A_*,A_*]`$ by the two signs and the original open semicircle bound. For $`0\le v\le A_*`$,

```math
\cos v-\cos A_*=\tan((A_*+v)/2)(\sin A_*-\sin v).
```

Hence

```math
2(\operatorname{Re}\mathcal Q_l-\cos A_* I)
\succeq 2\tan(A_*/2)\sum_s\Pi_s W_l\Pi_s
\succeq \tan(A_*/2)W_l.
```

The second inequality follows by applying the squared triangle inequality to $`W_l^{1/2}\Pi_s`$ on a common input. This compares squared joint errors without assuming $`W_l`$ commutes with $`\mathcal Q_l`$.

Let $`J`$ insert the initialized zeros. Write the implemented product as $`P_+ M P_-`$ with the new superposition and reversal in $`M`$, and let $`V_\pm`$ be the ideal surrounding products. For target $`U`$,

```math
\|P_+ M P_- J-JU\|=\|M P_- J-P_+^\dagger JU\|.
```

We may replace each outside product on the right by its ideal action on clean inputs, since $`\|P_+^\dagger J-JV_+^\dagger\|=\|P_+J-JV_+\|`$. After reserving the uniform mass-word substitution error, the squared error on **each input** is the arithmetic mean of the ideal branch squared errors. Indeed undo the final basis change on both vectors and use orthogonality of the labels. This counts all leakage. The right coordinate change in the signed tests is common to all branches.

Consequently the averaged squared gap contains a positive multiple of $`\kappa A^{-1}\sum_l H_l`$. If the mass left after removing the $`k`$ largest $`w_d`$ is at least $`1/4`$, then (2) gives a uniform gain $`c/L^2`$ since $`D_d\ge w_d^2`$ and the remaining squares sum to at least $`1/(16L)`$. Otherwise $`\sum_d w_d^2\ge1/(4k)`$, hence $`D_b\ge cR/L^2`$ and $`Y\ge cQR^2/L^3`$. Here $`k\le2L/R`$ since $`R\le L`$ for large $`L`$. The same superposition handles both cases. Passing from squared error to error costs only a fixed factor at fixed $`\beta`$. Allow for these fixed factors when reserving the [earlier implementation errors](margin-small.md#keep-both-margins), and take $`\kappa`$ small enough for the mass substitutions of order $`\kappa K`$. Outside concentration the added cost is $`O(\kappa)`$ against fixed slack.

### Group several depths in each branch

The grouped proof strengthens the last result. In the notation of this page define

```math
k=\max\left\{1,\left\lfloor\frac{\ln L}{100\ln R}\right\rfloor\right\},\qquad R=QA .
```

The achievable improvement is at least

```math
\boxed{c_\beta\min\{L^{-2},\, k Q R^2/L^3\}} .
```

When $`1\le A\le\ln L`$, we have $`R\asymp\ln L`$, $`Q R^2\asymp(\ln L)^3/A`$ and $`k\asymp(\ln L)/\ln\ln L`$. For $`k=1`$ the preceding proof suffices.

For $`k\ge2`$ replace the single-depth mass rows by the [two comparisons in each group](margin-digits.md#two-comparisons-in-a-group). Use group size $`k`$, code parameter $`R^{-4}`$ and coefficient bound $`B_{\rm code}=2R^{4k}`$. The local prefix and digit times before the common strength are $`1/L`$ and $`T=R^6/L`$. The code bound replaces the symbol $`R`$ of the grouped proof. Indeed $`R\le L^{1/200}`$ in this case, so $`TB_{\rm code}^2\le4 L^{-.89}`$ and $`T R^{-8}=1/(LR^2)`$. Consequently the two per-group estimates apply. The center loss times $`T`$ is $`O(\sigma^2/(LR^2))`$ by the padded singleton bound and is paid by the earlier $`Q\sigma^2/L`$ term. Use the same list as in each of the two starting circuits above. Where the known attenuations $`\sqrt{p_i}`$ occur, include them in each marker column and hence in its internal sums, as in the one-level argument. The rotation throughout still uses the unattenuated high path.

In each initialized branch run $`r_0=\lceil C_0 Q\rceil`$ grouped rows, each at strength $`\kappa/r_0`$. The total number of distinct rows is $`r=A r_0`$. All partitions and basis changes may vary across these rows through known gates. The [quadratic form estimate](margin-digits.md#keep-both-comparisons-on-the-same-input) applies to each branch before any use of coverage. In the signed operator comparison above use $`H_l`$ equal to the average of its conjugated group weights $`[W]`$ in that branch. These weights are uniformly bounded, so the same complementary-gap reservation, conversion to squared error and averaging on a common input apply. This step needs no extra initialized register.

Use $`p`$ the least power of two at least $`L/k`$ and $`s_0=\lceil p/R\rceil`$. The [coverage proof](margin-digits.md#cover-arbitrary-sets-of-depths) works over all $`r`$ rows with $`R`$ replacing the row scale $`q`$. Indeed $`r\ge C_0 R`$, $`L/s_0\le kR`$, $`k\le R`$ and $`p/R`$ tends uniformly to infinity in this range. If the top $`s_0`$ masses sum to at least $`1/2`$, then $`D_b\ge c/(L s_0)`$, giving $`Y\ge c k Q R^2/L^3`$. Otherwise each hit group contributes at least $`T/(64k L^2)`$ in its weight. The averaged gain is at least $`cR^5/(k L^3)`$, sufficient because $`k^2 Q\le R^3`$. This proves the claim including all branch leakage.

## How far below the threshold can a circuit go?

Fix $`0\lt\beta\le1/8`$, $`A=2^a`$ and $`L=\lceil\log_2(n+2)\rceil`$. Even on the all-zero old tree, achieving joint error $`\epsilon_n\le\epsilon_*`$ with $`q`$ calls requires, for large $`n`$,

```math
\boxed{\epsilon_*^2-\epsilon_n^2\le C_\beta
\min\left\{\frac{qA}{L^2},\frac qL+\frac{qA}n\right\}.}
```

The same bound up to a constant holds for $`\epsilon_*-\epsilon_n`$ since $`\epsilon_*`$ is fixed and positive. Opposite responses on one marker force $`q\ge1`$.

### Subtract a fixed vector from the adjoint difference

Use the [random signs and centers](live-law.md#centers-and-scales) with $`N=n`$, $`g=\beta`$, anchor $`x`$, $`C\asymp n`$ centers and $`H\asymp L`$. Write $`\|X\|_2^2=\mathbb E\|X\|^2`$ using the normalized map norm. Set $`\Delta=C_v-V`$, $`D=\|\Delta JP\|_2`$, $`R_0=\|(V-I)JP\|_2`$ and

```math
Y=J^\dagger\Delta^\dagger JUP,\qquad
G=\mathbb E\operatorname{Re}\langle P,Y\rangle,\quad G_+=\max(G,0).
```

The [first-input identity](endpoint.md#how-much-gain-the-circuit-must-supply) at zero tilt gives

```math
\epsilon_*^2-\epsilon_n^2+cR_0^2\le 2G+O_\beta(H^{-4}).
```

Indeed the phase and baseline errors are $`O_\beta(1/(P_0H)+M_s/C)`$, and $`c\gt.99`$. This identity uses no bound on the budgets.

Let $`A_v=J^\dagger C_vJ`$, $`c_*=1-\epsilon_*^2/2`$ and $`\mathcal F_v=\operatorname{Re}(U^\dagger A_v)-c_*I`$. Here the real part of an operator is its Hermitian part. The anchor coefficient $`\mu=s_z\rho`$ is independent of the draw. The [saturation identity](endpoint.md#near-saturation-controls-the-accessible-matrix) gives

```math
\|A_v^\dagger UP-UP+2\mu x\|_2
\le C_\beta(\sqrt{G_+}+D+H^{-2}).
```

Indeed $`\|\mathcal F_vP\|_2^2\le2\mathbb E\langle P,\mathcal F_vP\rangle\le2G_++O_\beta(H^{-4})`$, $`|c-c_*|=O_\beta(H^{-4})`$ and $`\|(A_v-I)P\|_2\le R_0+D`$.

Put $`T=J^\dagger(V^\dagger-I)J`$ and $`W_m=UP-\mu x`$. Then $`\|TW_m\|_2^2\le R_0^2+O(M_s/C)`$. To see this, signs reduce the square to a weighted sum of $`\|T I_i\|^2\le\|(V-I)JI_i\|^2\le4`$ on marker embeddings $`I_i`$. For each middle offset the squared weights translate with the center, sum to at most one and are supported within $`M_s`$. Shifting the center average costs $`O(M_s/C)`$, as in the [baseline estimate](live-law.md#averaging-the-baseline). For $`P`$ the weights sum to one, so the unshifted average of $`\|(V-I)JI_i\|^2`$ is $`R_0^2+O(M_s/C)`$. Thus

```math
\widehat Y=Y+2\mu x+\mu Tx,\qquad
\|\widehat Y\|_2\le C_\beta(\sqrt{G_+}+D+H^{-2}).
```

The added map is fixed, so it contributes zero against each sign and against any fixed linear image of $`P`$ in expectation.

### Use the circuit displacement as a test

Assume $`qA\le10(\log_2 n)^2`$, since otherwise the first bound is immediate. For any possibly draw-dependent output map $`Z`$ with $`\|Z\|_{\rm op}\le2`$ put $`Y_Z=J^\dagger\Delta^\dagger Z`$. The [sliding-window estimate](live-law.md#slide-a-window-over-rows-and-columns) gives, for any fixed map $`F`$,

```math
|\mathbb E\operatorname{Re}\langle P,Y_Z\rangle|
\le C_\beta\frac{\sqrt{qA}}H\|Y_Z+F\|_2+o(H^{-3}).
```

The estimate allows $`Z`$ to depend on the entire circuit output. The telescoping factors on the left of each call use identity-query prefixes, so they are independent of the draw. The dependence of $`Z`$ enters only the right factors $`G_t`$. The [unmatched rows](live-law.md#discard-the-unmatched-terms) are bounded by orthogonality of the sign characters of those factors, which requires no independence from the signs.

Indeed replacing $`JUP`$ by $`Z`$ in the [adjoint expansion](live-law.md#a-low-rank-matrix-from-a-nonlinear-circuit) at most doubles the bound on each $`G_t`$. The rank bound remains $`qAB`$ and the [mismatch](live-law.md#a-rank-estimate-that-retains-small-gains) remains $`o(H^{-4})`$. The conditional sign coefficients are unchanged by adding $`F`$, so Jensen gives $`\sqrt{\mathcal B}\le\|Y_Z+F\|_2+o(H^{-4})`$.

Take $`Z=\Delta JP`$, $`F=0`$. The left side is $`D^2`$ and $`\|Y_Z\|_2\le2D`$, hence $`D=O_\beta(\sqrt{qA}/H)`$. Now take $`Z=JUP`$ and $`F=2\mu x+\mu Tx`$. The bound on $`\widehat Y`$ gives

```math
G_+\le C_\beta\frac{\sqrt{qA}}H
\left(\sqrt{G_+}+\frac{\sqrt{qA}}H\right)+o(H^{-3}).
```

Completing the square proves the first bound.

### Charge the root projection once

For arbitrary budgets use the [common kernel](live-law.md#remove-all-root-projections-at-once) $`\Pi`$ and put $`p=qA/C`$. Then $`\|(I-\Pi)P\|_2\le\sqrt p`$. The [response estimate](live-law.md#the-projection-onto-the-unknown-response) gives $`\|\Delta J\Pi P\|_2=O_\beta(q/H)`$, hence $`D=O_\beta(q/H+\sqrt p)`$. Split the gain at $`\Pi`$. Pair $`\Delta J\Pi P`$ with $`JUP`$ and $`(I-\Pi)P`$ with $`\widehat Y`$. This gives

```math
G_+\le C_\beta\left[\frac qH+
\sqrt p\left(\sqrt{G_+}+\frac qH+\sqrt p+H^{-2}\right)\right].
```

For $`p\ge1`$ the second bound is immediate. Otherwise absorb the mixed term in $`\sqrt{G_+}`$ and use $`q\ge1`$ to get $`G_+=O_\beta(q/H+p)`$. The first-input identity finishes the proof.
