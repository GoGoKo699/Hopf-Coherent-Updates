# Weighted gradients with hidden updated weights

[Project](../README.md) · [Next Hopf QBP step](next-qbp.md) · [Readout model](next-measurement.md#what-is-being-requested)

**Reusing the same loss changes the optimal order.** At the half-gradient bias target $`\beta^2/8`$, the hidden weights can be included at the cost of the next coherent response if the reflection is reused. If the next loss can be arbitrary, producing the weighted means costs polynomially more than producing the entire next response.

## Statement

Use the [ordinary signed update](model.md#the-update) on a known depth-$`n`$ tree. Fix $`0\lt \beta\le1/8`$. Write $`x=|0^n\rangle`$, $`W`$ for the old frame, $`a_i`$ for the signed amplitude arriving at split $`i`$ and $`m_i`$ for its marker ket. With calibrated controlled access to a hidden real reflection $`O`$, set

```math
v=W^T O W x,\qquad \theta_i'=\theta_i-\beta a_i\langle m_i,v\rangle,\qquad U=W(\theta').
```

The next loss uses a real reflection $`Q`$ with the same calibrated controlled access. The [fixed-decoder analysis in Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/QBP_APPROXIMATION.md) treats oriented weights as known classical data. The new signed incoming amplitudes $`a_i'`$ and the new angles are hidden. The output requirement for one common circuit is

```math
r=U^T Q U x,\qquad g_i=a_i'\langle m_i,r\rangle,\qquad
 |Y_i|\le1,\qquad \|\mathbb E Y-g\|_2\le\beta^2/8 .
```

Here $`g`$ is **half** the ordinary gradient. Doubling the outputs gives the full gradient with coordinate bound two and bias at most $`\beta^2/4`$.

The only supplied pure input is $`x`$. All helpers are borrowed, in arbitrary states possibly correlated with a reference. Count all calls, including controlled and inverse calls to either device, in the worst case. Allow arbitrary known gates and independent classical random choices before the circuit. Use one fixed terminal measurement and bounded postprocessing, with no intermediate measurement or reset. Expectation includes any independent circuit choices. The guarantee is uniform in the objectives and borrowed input. See [the shared circuit convention](next-measurement.md#what-is-being-requested).

**Theorem.** With zero initialized helpers, the following are optimal worst-case orders over known old trees and allowed objectives as $`n`$ grows.

| Promise | Calls at bias $`\beta^2/8`$ | Necessity | Sufficiency |
|---|---|---|---|
| $`Q=O`$ | $`\Theta_\beta(\log^2(n+2))`$ | [Repeated signed swaps](next-profile.md) and [bounded means](next-measurement.md) | [Joint sign measurement](weighted-repeat.md) and [circuit](weighted-circuit.md) |
| Arbitrary $`Q`$ | $`\Theta_\beta(n^{1/3})`$ | [Two disjoint sign tests](weighted-fresh.md) | [Grouped signed sums](weighted-groups.md) |

Both upper bounds supply **all coordinates from the same outcome**. The lower bounds even allow incompatible terminal observables on the common state and loss of all work. Both lower bounds use the zero-angle old tree. For the first row the earlier test has signal $`M_g\gt .14\beta^2\gt \beta^2/8`$. For the second row the stronger bound is $`q^3 A=\Omega_\beta(n)`$ with $`A`$ the initialized side dimension. Even with any constant number of initialized helpers the arbitrary-loss cost remains $`\Theta_\beta(n^{1/3})`$.

## Why the two costs differ

On a branch that had zero incoming amplitude, the updated weight can depend on a sign in the first loss. A second sign can be in the next response. Their product must be reported together with almost a full unit of unrelated signal elsewhere. For arbitrary losses, a short circuit has too little squared norm to supply both signals. The matching construction compresses the relevant $`O_\beta(n)`$ possible opening locations into order $`n^{1/3}`$ groups of size order $`n^{2/3}`$. One part of the circuit pays once per group and another amplifies by the square root of the group size. They are composed only after these two computations.

For the same loss, $`\|r-v\|_2\le2\beta`$. The readout can reuse its large response entries and encode just a small correction. Its proved bias is at most $`5\beta^4`$. A common random-sign measurement then supplies the products directly. The circuit uses ordered comparisons at the existing frame call order.

These are objective-call bounds for **bias of the mean vector**. They do not bound the number of samples needed to learn the vector to a given confidence, the cost of listing exponentially many coordinates or the native gates. The updated branch weights are never supplied as advice. The arbitrary-loss guarantee is for the mean over the independent choices of signs and the terminal measurement. It need not hold conditional on one choice of signs. For arbitrary next objectives the [full tradeoff with $`a`$ initialized helpers](weighted-space.md) is $`\Theta_\beta(\max\{1,(n/2^a)^{1/3}\})`$ at the stated bias. The sharp precision dependence below the displayed guarantees remains open.

## Reproducible checks

- [Repeated-loss readout and signed trees](../verification/verify_weighted.py) checks the normalization, sign moments, leakage and masked incoming scalars.
- [Two-device obstruction](../verification/verify_weighted_fresh.py) checks the signed tree examples, interaction-picture projections and correlation bounds.
- [Grouped construction](../verification/verify_weighted_groups.py) checks signed averages, clipping, amplification, complex prefix columns, radial projection and the mass-dependent error in the two-anchor commutator. The five-qubit examples combine the ideal group sums with a terminal measurement and average both random choices, including on the family used for the lower bound.

The finite examples test the identities used by the proofs. The asymptotic call orders follow from the uniform estimates above.

## Finite depths

The label counts and amplification estimates in the constructions apply above a fixed depth depending on $`\beta`$. For completeness the finitely many smaller depths $`n\ge2`$ also admit finite call caps. For fixed dimension any real matrix element of either reflection is available as a two-label skew generator. Conjugate a coupling from one borrowed-bit sector to the other by the controlled reflection, project onto the wanted output direction by sign averaging, move the two endpoints to distinct labels within one sector and add the bit-flipped duplicate. This is the same operation used for [the amplified column](weighted-groups.md#amplify-the-group-sums). With three distinct labels a commutator multiplies two scalar coefficients. Thus every fixed real polynomial in the entries is available at fixed accuracy.

The desired column $`g`$ has norm at most one and depends continuously on the two reflections and the old angles modulo $`2\pi`$. Approximate each entry of $`g\,\arcsin(\|g\|_2)/(2\|g\|_2)`$ uniformly by polynomials on this compact parameter set, extending the scalar continuously at zero. The known old sines and cosines can be used as coefficients. Exponentiate the resulting skew column from the root to the markers. The [reference sign products](weighted-groups.md#multiply-once-and-read-out) have mean arbitrarily close to $`g`$. This finite-dimensional argument gives no useful growing-depth rate.
