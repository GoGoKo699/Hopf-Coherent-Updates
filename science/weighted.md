# Weighted gradients with hidden updated weights

[Project](../README.md) · [Next Hopf QBP step](next-qbp.md) · [Readout model](next-measurement.md#what-is-being-requested)

**With zero initialized helpers, reusing the same loss changes the optimal order.** At the half-gradient bias target $`\beta^2/8`$, the hidden weights can be included at the cost of the next coherent response if the reflection is reused. If the next loss can be arbitrary, producing the weighted means costs polynomially more than producing the entire next response.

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

## Learning a classical vector

**Corollary.** To output a classical estimate $`\widehat g`$ with $`\Pr(\|\widehat g-g\|_2\le\beta^2/8)\ge2/3`$ takes $`\Theta_\beta(n)`$ total calls in the worst case, both for the same loss twice and for an arbitrary next loss.

Keep the same hidden devices throughout. Each run gets a fresh $`x`$, zero initialized helpers and arbitrary borrowed work. Only the terminal measurement can consume work. Both batches are fixed before seeing any outcomes. The final classical calculation combines them. Raw coordinates can reach $`\pm2`$. Classical processing and output length are unrestricted. This is a different task from producing bounded means in one run.

**Read a column.** To sample the real part of a column of a word $`V`$, independently Pauli-twirl all borrowed bits in every run and ignore the keys. This makes them independent and maximally mixed on average, even across correlated inputs. Swap one such bit with the first data bit. The bit now starts at zero and the data are an equal mixture of $`x`$ and $`|10\cdots0\rangle`$. Apply a Hadamard to the bit and use it to control $`V`$ on the data and remaining work. An extra control on a reflection costs at most two calls. Toggle a spare borrowed bit by the desired joint predicate between two calls controlled by that bit, then undo the toggle. The calls cancel if the predicate is false.

Use the [sign measurement](weighted-repeat.md#one-normalized-column-and-one-measurement) on $`R=(0,x)`$ and $`J_j=(1,j)`$ for **all** data labels. Report $`Z_j=2s_Rs_{J_j}`$, or zero on the complement. Write $`\rho`$ for the density on the control and data after tracing out the remaining work of dimension $`B`$. Then

```math
\mathbb E Z_j=4\mathrm{Re}\,\rho_{R,J_j}
=\mathrm{Re}\,\frac{\mathrm{tr}(\langle j|V|x\rangle)}B,
\qquad \mathbb E ZZ^T\preceq12 I .
```

Only the $`x`$ part of the mixture reaches the reference label. A joint column error $`\delta`$ changes the mean by at most $`\delta`$ in Euclidean norm by averaging the diagonal work blocks. For any real test vector $`c`$ padded by zero on $`R`$, uniform signs give $`\mathbb E_s[(c^Ts)^2ss^T]=\|c\|^2I+2cc^T-2\mathrm{diag}(c_j^2)`$. Tracing against the active part of $`\rho`$ and multiplying by four gives the moment bound.

**Two batches.** Write $`\overline Z_1,\overline Z_2`$ for the two sample means. Let $`P`$ select markers and $`D_b=\mathrm{diag}(b)`$. For any frame $`F`$ with incoming amplitudes $`b`$, the decoder $`D_bPF^T`$ has operator norm at most one and squared Frobenius norm $`n`$, one unit per depth.

1. Use $`V=W^T O W`$. Form $`\widehat y=D_aP\overline Z_1`$ to estimate $`y=D_aP v`$. Compute $`\widehat U,\widehat a`$ classically at angles $`\theta-\beta\widehat y`$.
2. Use $`V=Q C_O`$, where $`C_O`$ [prepares the updated state](state.md#a-short-proof-of-the-separation) to joint error $`\beta^2/12`$ in bounded calls. The displayed approximation error there divided by $`\beta^2`$ is at most $`1/(2\sqrt{63})\lt1/12`$, leaving fixed slack. This circuit uses no first-batch outcomes. Output $`\widehat g=D_{\widehat a}P\widehat U^T\overline Z_2`$.

The second mean estimates $`QUx`$ up to the state error, so the unknown inverse frame is used only through its classical estimate. After either linear map, averaging $`m`$ runs gives mean squared fluctuation at most $`12n/m`$, conditioning on the first batch for the second. By Markov's inequality and a union bound, $`m=O_\beta(n)`$ makes both fluctuations at most $`\beta^2/48`$ together with probability at least $`2/3`$. The [frame and prefix derivative bound](records.md#from-angle-error-to-joint-error) limits the change of the inverse frame and of each incoming amplitude to $`\beta\|\widehat y-y\|_2`$. Total error is at most $`\beta^2/12+(1+2\beta)\beta^2/48\lt\beta^2/8`$.

**Why linear cost is necessary.** On the zero-angle tree let $`u_s`$ have entries $`s_i/\sqrt n`$ on the $`n`$ left-path markers and zero elsewhere, with independent uniform signs. Reuse $`O_s=Q=I-(x-u_s)(x-u_s)^T`$, which swaps $`x,u_s`$. The old half-gradient is $`Pu_s`$. The angle change has norm $`\beta`$, so changing the forward frame, inverse and weights gives $`\|g-Pu_s\|_2\le3\beta`$. A successful estimate therefore recovers the signs with at most $`(3\beta+\beta^2/8)^2 n\lt .15n`$ errors by rounding.

Each query has degree at most two in the signs. Purify the computation and defer measurements. The final state lies in the span of the coefficient vectors of at most $`D=\sum_{j\le2q}\binom nj`$ multilinear monomials after $`q`$ calls. Compress the decoded sign POVM to this span. Each answer succeeds on at most $`\sum_{j\le .15n}\binom nj`$ strings. Its probability on each is at most the trace of its effect. The traces sum to at most $`D`$, so average success is at most

```math
2^{-n} D\sum_{j\le .15n}\binom nj .
```

This tends to zero for $`q\le n/32`$ since the binary entropies satisfy $`h_2(1/16)+h_2(.15)\lt1`$. The bound allows extra initialized space and adaptive strategies. It already holds for a single repeated loss.

## Reproducible checks

- [Repeated-loss readout and signed trees](../verification/verify_weighted.py) checks normalization, sign moments, leakage, masked incoming scalars, column readout and the classical estimate lower-bound family.
- [Two-device obstruction](../verification/verify_weighted_fresh.py) checks the signed tree examples, interaction-picture projections and correlation bounds.
- [Grouped construction](../verification/verify_weighted_groups.py) checks signed averages, clipping, amplification, complex prefix columns, radial projection and the mass-dependent error in the two-anchor commutator. The five-qubit examples combine the ideal group sums with a terminal measurement and average both random choices, including on the family used for the lower bound.

The [helper tradeoff](weighted-space.md) has separate checks for the [response approximation](../verification/verify_weighted_proxy.py), [comparisons](../verification/verify_weighted_pairs.py) and [batched circuit](../verification/verify_weighted_batches.py).

The finite examples test the identities used by the proofs. The asymptotic call orders follow from the uniform estimates above.

## Finite depths

The label counts and amplification estimates in the constructions apply above a fixed depth depending on $`\beta`$. For completeness the finitely many smaller depths $`n\ge2`$ also admit finite call caps. For fixed dimension any real matrix element of either reflection is available as a two-label skew generator. Conjugate a coupling from one borrowed-bit sector to the other by the controlled reflection, project onto the wanted output direction by sign averaging, move the two endpoints to distinct labels within one sector and add the bit-flipped duplicate. This is the same operation used for [the amplified column](weighted-groups.md#amplify-the-group-sums). With three distinct labels a commutator multiplies two scalar coefficients. Thus every fixed real polynomial in the entries is available at fixed accuracy.

The desired column $`g`$ has norm at most one and depends continuously on the two reflections and the old angles modulo $`2\pi`$. Approximate each entry of $`g\,\arcsin(\|g\|_2)/(2\|g\|_2)`$ uniformly by polynomials on this compact parameter set, extending the scalar continuously at zero. The known old sines and cosines can be used as coefficients. Exponentiate the resulting skew column from the root to the markers. The [reference sign products](weighted-groups.md#multiply-once-and-read-out) have mean arbitrarily close to $`g`$. This finite-dimensional argument gives no useful growing-depth rate.
