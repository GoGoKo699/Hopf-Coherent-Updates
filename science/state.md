# Preparing the updated state or implementing the updated frame?

[Project](../README.md) · [Ordinary step](model.md#the-update) · [Frame threshold](threshold.md) · [Numerical checks](../verification/verify_state.py)

A Hopf ansatz uses the first column to prepare a state. The fixed Hopf QBP decoder also uses the other columns. After one ordinary gradient step, how much does it cost to supply just the new state?

At error $`\beta^2/4`$, with no initialized helpers, preparing the state takes **boundedly many objective calls**. Implementing the updated frame takes **order $`\log^2 n`$**. Both statements use the same class of old trees, oracle access, phase convention and joint return guarantee. The input promise changes.

## State theorem

Fix $`0\lt \beta\le1/8`$ and use the [real live model](threshold.md#the-sharp-infimum). For each known old signed tree the circuit is fixed before the unknown calibrated real reflection $`O`$ is given. Write $`x=|0^n\rangle`$, $`W'_O`$ for the ordinary updated frame and $`J`$ for the inclusion appending the $`a`$ initialized zeros beyond the data. The promised state error is

```math
\sup_O\|C_O Jx-J W'_O x\|_{\rm op}.
```

Each ket denotes a map with the identity on the entire borrowed register. This tests literal phase and joint return with arbitrary reference entanglement. The input $`x`$ itself is supplied. There is one objective port, arbitrary known gates, arbitrary finite borrowed work and no measurement, reset or other source of purity. Every objective call, controlled call or inverse counts. All rates are worst case. No native gate or small borrowed-space bound is implied.

Let $`h=\beta^2/4`$, $`p(u)=\tan^2\sqrt u`$ and set

```math
\begin{aligned}
 c_u&=e^{-2(h-u)}(1-p(u))/(1+p(u)),\\
 R_*(h)&=\max_{0\le u\le h}\left(1-c_u^2-\frac{(1-c_u)^2}{h-u+p(u)}\right),\\
 \epsilon_{\rm st}&=\sqrt{2-2\sqrt{1-R_*(h)}}=\frac{\beta^3}{4\sqrt3}+O(\beta^5).
 \end{aligned}
```

The maximum is unique and interior. At $`\beta=1/8`$ the numerical value of $`\epsilon_{\rm st}`$ is about **0.000280810835**, compared with **0.004965727624** for the frame.

**Theorem.** With zero initialized helpers the infimum error over families with bounded call count is $`\epsilon_{\rm st}`$. No such family attains it. With $`L=\lceil\log_2(n+2)\rceil`$, the optimal number of calls is as follows.

| State tolerance | Calls with zero initialized helpers |
|---|---|
| $`\epsilon_{\rm st}+\nu`$, $`0\lt \nu\le\nu_0(\beta)`$ | $`\Theta_\beta(\min\{L,1/\nu\})`$ |
| $`\epsilon_{\rm st}`$ | $`\Theta_\beta(L)`$ |
| Fixed $`0\lt \epsilon\lt \epsilon_{\rm st}`$ | $`\Theta_{\beta,\epsilon}(L^2)`$ |

At budget $`q\le C_\beta L`$ with a sufficiently large fixed multiplier, the **largest improvement below the state threshold** is $`\Theta_\beta(1/L)`$. The rate is for the best circuit within the cap. The upper bound on improvement holds for every fixed multiplier with its own constant.

For every fixed positive $`\epsilon\lt \epsilon_{\rm st}`$ the full [four-range law](live-law.md#the-call-law) holds even on this promised input. Uniformly over $`A=2^a`$, the optimal cost is

```math
\Theta_{\beta,\epsilon}\big(\max\{1,\min\{L,n/A\},L^2/A\}\big).
```

All lower bounds already hold for the all-zero old tree. At equality we prove $`qA=\Omega_\beta(L)`$ and the matching order for $`A=1`$. We leave the general state tradeoff at equality open.

## A short proof of the separation

The example at $`\beta^2/4`$ has a simpler circuit needing only **one borrowed control** in the query model. This proof is independent of the exact state threshold.

[Round the incoming vectors](threshold.md#from-one-chain-to-the-full-tree) at fixed small width $`w`$. The operator error is at most $`(e^\beta-1)\sqrt w`$. There are boundedly many groups. On a group with common unit anchor $`a`$, fresh markers $`e_i`$, signed angles $`\theta_i`$ and $`g^2=\sum_i\theta_i^2`$, replace the ordered rotations by the exponential of the sum of their generators. On input $`a`$ the two marker columns are

```math
-\theta_i\operatorname{sinc}(\theta_i)\prod_{j\lt i}\cos\theta_j
 \qquad\text{and}\qquad -\theta_i\operatorname{sinc}(g) .
```

Both multipliers of $`-\theta_i`$ lie in $`[1-g^2/2,1]`$ by the cosine bound and integration. Hence the marker vectors differ by at most $`g^3/2`$. Their norms are at most $`g`$ and both anchor amplitudes are positive. Restoring the anchor coordinate multiplies this distance by at most $`1/\sqrt{1-g^2}`$ by the gradient bound on $`\sqrt{1-\|v\|^2}`$.

Each group acts on an input with fresh marker entries zero. Its error there is bounded by its error on the anchor. Telescope on the root and use $`\sum_G g_G^2\le\beta^2`$. The added error is at most

```math
\frac{\beta^3}{2\sqrt{1-\beta^2}}\lt \beta^2/4 .
```

Choose $`w`$ small and simulate the group exponentials in sequence by the [four conjugates](initialization.md#four-conjugates-per-group) to fit the remaining fixed slack. The borrowed control can be reused. The [frame call law](live-law.md#the-call-law) gives the other half of the separation. Opposite single-marker responses on the all-zero tree force at least one state call.

## Proof map

1. [One exceptional marker](state-chain.md) determines the scalar threshold. On a common anchor the target marker amplitudes contain ordered cosine products. Projecting them onto the vector of half-angle tangents loses squared length $`R`$. A correction comparing the larger rotations gives a uniform bound in terms of $`R_*(h)`$ with a quantitative gap off the maximizing configuration.
2. [First-column lower bounds](state-lower.md) balance two unequal tails of weak markers around the exceptional position and test the **output** of the circuit. Reversing the query argument needs no inverse guarantee on the circuit. Taking $`u=u_*`$ at the maximum gives the two growing lower bounds below threshold. Opposite single-marker responses force at least one call. The [full-frame construction](live-construction.md) supplies the matching upper bounds because $`\epsilon_{\rm st}\lt \beta^2/4\lt \epsilon_*(\beta)`$. The first inequality follows from $`R_*(h)\le1.36h^3`$ and the second from the [frame threshold equation](threshold.md#why-the-maximum-has-one-exceptional-position), which gives $`z\ge h/(\pi/2+.0025)`$.
3. [Resolving the exceptional position](state-lower.md#the-cost-of-treating-one-marker-differently) at the limiting error forces $`\epsilon^2\ge\epsilon_{\rm st}^2+c_\beta/(qA)-C_\beta qA/L^2`$ for $`q\ge1`$. The exceptional coordinate requires a different scale factor even after projecting away the order signal. Charging that difference on many intervals gives the positive term. At $`A=1`$ this proves the lower bounds at equality and for small positive slack, and caps improvement at $`O(1/L)`$ for $`q=O(L)`$.
4. [Averaging skew blocks](state-average.md) lets [physical rotations](state-implementation.md) implement the required coefficients with no known response profile. Real overlap loses only the second-order error from the skew part. All estimates are simultaneous on borrowed inputs.
5. [The general tree construction](state-tree.md) gives squared error at most $`\epsilon_{\rm st}^2-b/L+B\lambda`$ for $`1/L\le\lambda\le1`$, with $`0\lt B\lt b/2`$, in $`O_\beta(1/\lambda)`$ calls. Take $`\lambda=1/L`$ at equality and $`\lambda=\max\{1/L,c_\beta'\nu\}`$ for sufficiently small $`c_\beta'\gt 0`$ above it. These choices prove the stated rates and matching improvement. A fixed positive slack thus permits bounded calls. At the finitely many small depths without room for the column copies, simulate each individual update by the [four conjugates](initialization.md#four-conjugates-per-group) to total error below $`\epsilon_{\rm st}/2`$.

## Which part of Hopf QBP does this separate?

[Borrowed Qubit State Preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation) and [Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation) study synthesis with known data. Here the new angles are hidden in a live objective. A guarantee on $`W'_O x`$ suffices for a single forward preparation. It gives no bound on how the inverse acts on the orthogonal marker directions needed by the prescribed decoder. The frame guarantee supplies that action. The [next QBP step](next-qbp.md) has a matching lower bound for the response and even for sampling at fixed small error, allowing alternative decoders. The state theorem also leaves the [full-frame improvement problem](margin-zero.md#what-is-still-missing) open.
