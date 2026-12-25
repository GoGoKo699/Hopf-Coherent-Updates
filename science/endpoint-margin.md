# How much can the optimal call order improve on equality?

[Full tradeoff at equality](endpoint-tradeoff.md) · [Necessary bounds](#how-far-below-the-threshold-can-a-circuit-go) · [Zero helpers](margin-zero.md) · [Few helpers](margin-small.md) · [Larger registers](margin-levels.md) · [Checks](../verification/verify_endpoint_margin.py)

**Research result.** The improvement is sharp for initialized dimension at least logarithmic in the depth. For smaller dimensions there is still a gap, including at zero initialization.

Use the [ordinary real live model](threshold.md#the-sharp-infimum), with $`0\lt\beta\le1/8`$ fixed. All claims concern the worst case over general signed trees of depth $`n`$ and real reflections. Known unitaries and finite borrowed work are unrestricted. Count controlled, ordinary and inverse objective calls, with phase, leakage and all borrowed inputs included in joint operator error. Write

```math
L=\lceil\log_2(n+2)\rceil,\quad A=2^a,\quad Q=\lceil(\ln L)/A\rceil .
```

The [optimal order at equality](endpoint-tradeoff.md) is $`Q`$. To specify the otherwise ambiguous multiplicative constant, let $`\Delta_C(n,a)`$ be $`\epsilon_*(\beta)`$ minus the infimum worst-case error at at most $`\lceil C Q\rceil`$ calls and at most $`a`$ initialized helpers beyond the input. A different circuit is allowed for each known tree, fixed before learning the objective.

**Bounds.** For all sufficiently large fixed $`C`$ depending on $`\beta`$, the following estimates hold uniformly over the indicated budgets for large depths. Both columns suppress constant factors depending only on $`\beta,C`$.

| Initialized dimension | Achievable improvement | Upper bound on improvement |
|---|---|---|
| $`A=1`$ | $`(\ln L)^3/L^3`$ | $`(\ln L)/L^2`$ |
| $`1\lt A\le\ln L`$ | $`(\ln L)^2/(A L^3)`$ | $`(\ln L)/L^2`$ |
| $`\ln L\le A\lt L`$ | $`A/L^3`$ | $`A/L^2`$ |
| $`L\le A\le n/L`$ | $`1/L`$ | $`1/L`$ |
| $`n/L\le A\le n`$ | $`A/n`$ | $`A/n`$ |
| $`A\ge n`$ | $`1`$ | $`1`$ |

The fourth row extends to $`A\ge cL`$ for any fixed $`c\gt0`$, up to $`n/L`$, allowing the call constant and implicit constants to depend on $`c`$. The final row means that a fixed positive improvement is possible. It makes no assertion of exact implementation.

## Why the regimes differ

- [The obstruction](#use-the-circuit-displacement-as-a-test) applies already on the zero tree. Testing the adjoint expansion against the circuit's own displacement controls its squared size directly. A second estimate separates the part of the input that can reach the root.
- [With few helpers](margin-small.md), a phase on the root keeps the substitution error under control through repeated corrections. A second comparison uses the first bit at which a marker differs from the exceptional one.
- [With zero helpers](margin-zero.md), mixing a borrowed label over known bases adds another factor of order $`\ln L`$ to the margin. A separate circuit matches the upper bound when a fixed amount of mass remains after dropping the $`\lceil L/\lceil\ln L\rceil\rceil`$ largest first-difference levels. This includes the entire upper-bound family.
- [With a label for the level](margin-levels.md), the circuit cancels the prefix containing the exceptional marker separately at each depth. The gain includes a term linear in all other marker masses. [Short addresses](margin-levels.md#a-short-address-for-a-larger-improvement) give the final regime.

**Remaining question.** Can the upper bounds on improvement be attained when $`A=o(L)`$? At zero initialization the remaining ratio is $`L/(\ln L)^2`$. At bounded calls and $`A`$ of order $`\ln L`$ the ratio is $`L`$. Neither a matching construction nor a stronger obstruction is proved here. These are query results. No efficient native implementation or leading constant is claimed.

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
