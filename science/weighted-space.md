# Initialized helpers versus calls for the next weighted gradient

[Weighted gradients](weighted.md) · [Two-device lower bound](weighted-fresh.md) · [Next Hopf QBP step](next-qbp.md) · [Scientific guide](README.md)

In the cube-root range, three more initialized qubits halve the asymptotic call scale. The algorithm estimates comparisons in a common terminal measurement. It can cost less than coherently producing the unweighted response with the same initialized space.

## The full call law

Use [the hidden-weight task](weighted.md#statement) for a known signed Hopf tree of depth $`n`$ with arbitrary next real reflection $`Q`$. The first real reflection $`O`$ sets the ordinary step at fixed $`0\lt \beta\le1/8`$. Both calibrated devices remain live. The updated frame $`W'_O`$ and its signed incoming amplitudes $`a_i'`$ are hidden. For supplied data $`x=|0^n\rangle`$ write

```math
r=(W'_O)^T Q W'_O x,\qquad g_i=a_i'\langle e_i,r\rangle ,
```

where $`e_i`$ denotes the marker ket. The circuit may use $`a\ge0`$ initialized helper qubits besides $`x`$, with $`A=2^a`$, arbitrary finite borrowed space and arbitrary known gates. Count all calls to both devices, including controls and inverses. No intermediate measurement or reset is allowed. Independent classical randomness before the circuit is allowed. The requirement is a common terminal readout of all coordinates with

```math
|Y_i|\le1,\qquad \|\mathbb E Y-g\|_2\le\beta^2/8 .
```

Expectation includes the independent choices and the terminal outcome. Accuracy must hold on every pair of devices and every borrowed input. The call cap holds on every draw.

**Theorem.** For $`n\ge2`$, take the worst case over known signed old trees and both hidden reflections. Uniformly in $`a\ge0`$, the optimal number of calls as $`n`$ grows is

```math
\boxed{\displaystyle q_{\rm opt}(n,a)=
 \Theta_\beta\!\left(\max\{1,(n/2^a)^{1/3}\}\right).}
```

Equivalently the required number of initialized helpers is $`\max\{0,\log_2 n-3\log_2 q\}+O_\beta(1)`$ for call budgets above the fixed construction constant. The theorem does not set a minimum absolute constant for bounded-call algorithms.

| Initialized side dimension | Optimal calls for hidden weighted means |
|---|---|
| $`1`$ | $`\Theta_\beta(n^{1/3})`$ |
| $`\Theta(n^\alpha)`$ with $`0\lt \alpha\lt 1`$ | $`\Theta_\beta(n^{(1-\alpha)/3})`$ |
| $`\Theta(n/\log^6 n)`$ | $`\Theta_\beta(\log^2 n)`$ |
| $`\Theta(n/\log^3 n)`$ | $`\Theta_\beta(\log n)`$ |
| $`\Theta(n/\log n)`$ | $`\Theta_\beta((\log n)^{1/3})`$ |
| $`\Omega(n)`$ | $`\Theta_\beta(1)`$ |

The dimension multipliers in this table are fixed. In particular the minimum initialization for an order-$`\log^2 n`$ budget is $`\log_2 n-6\log_2\log_2 n+O_\beta(1)`$ qubits. At $`A`$ of order $`n/\log n`$, [producing the coherent response](next-profile.md#consequences-for-coherent-circuits) at vector error $`\beta^2/8`$ takes order $`\log n`$ calls. At $`A=1`$ the relative costs reverse. The readout task controls bias in the means. A [classical estimate](weighted.md#learning-a-classical-vector) with success probability $`2/3`$ at this tolerance costs order $`n`$ total calls. A coherent gradient state and the precision dependence for much smaller bias are separate questions.

## Proof

**Necessity.** The [disjoint sign tests](weighted-fresh.md#the-two-readouts-use-disjoint-pairs) give

```math
q^3 A\ge
 \frac{\lfloor n/3\rfloor}{3072}
 \left(\sqrt{1+\sin^2\beta}-1-\sqrt2\,\beta^2/8\right)^2 .
```

The bracket exceeds $`.30\beta^2`$. The all-zero old tree already forces at least one call and the stated order for $`n\ge3`$. It applies even to incompatible terminal observables on a common state.

**Sufficiency.** Put $`q_0=\max\{1,(n/A)^{1/3}\}`$, $`d=\lceil q_0^2\rceil`$ and $`L=\lceil\log_2(n+2)\rceil`$. Reserve a fixed number of initialized flags whenever available. The remaining address has $`\Theta_\beta(\min(A,n))`$ values. If the reservation does not fit, $`A`$ is bounded and [the zero-helper construction](weighted-groups.md) already suffices. Otherwise [batch the mass columns](weighted-batches.md#batched-group-weights) of $`O_\beta(1+n/d)`$ groups. This costs $`O_\beta(1+n/(dA))`$ calls, and amplifying the signed sums costs $`O_\beta(\sqrt d)`$. Both are $`O_\beta(q_0)`$.

- For $`A\lt n^{1/3}`$ keep the original [weighted construction](weighted-groups.md#multiply-once-and-read-out) with those two changes. Its remaining $`O_\beta(L^2)`$ calls fit since $`q_0\ge n^{2/9}`$. All estimates there use only upper bounds on group sizes and the signed-sum moments.
- For $`A\ge n^{1/3}`$ the full-frame cost could exceed our budget. Use the [bounded-cost proxy and ordered correction](weighted-proxy.md), the [two measured comparisons](weighted-pairs.md), and the [tensor circuit](weighted-batches.md#tensor-a-column-with-many-labels). Splitting each chain into groups and residues gives at most $`O_\beta(n/d+d)`$ buckets. The extra $`d`$ fits because $`q_0=O(A)`$. The tensor circuit applies each bounded-cost preparation across these labels using $`O_\beta(q_0)`$ calls. The amplified sums are prepared once outside that loop. The two costs add.

For clarity, the large-space error budget is as follows. The proxy and linearization cost at most $`.097\beta^2+O(\xi)`$ by [equation (3)](weighted-proxy.md#weight-the-proxy). The ideal measurement scaling costs at most $`\beta^4`$ and the side clipping tail at most $`2\beta^2e^{-1/(2\beta^2)}`$. The remaining terms can each be made at most $`.002\beta^2`$ in the following order.

1. Choose $`\xi\le\beta^2/1000`$ and $`0\lt w\lt \xi^4/4`$ to bound the $`O(\xi)`$ term. This fixes the maximum number of chains.
2. Choose the side weight polynomial degree $`J`$ to bound $`\beta/\sqrt{2eJ}`$. Every side entry carries $`z_k`$, so this pointwise multiplier loss is also a whole-vector bound.
3. Choose a fixed number of independent signed copies to bound the [normalization excess](weighted-pairs.md#bound-the-normalization-loss).
4. Approximate the active column to sufficiently small mean norm error to bound its contribution to the bias. Choose the proxy accuracy before amplification and use the actual bounded words inside the amplifiers. The [column estimates](weighted-batches.md#put-the-columns-together) give arbitrary fixed accuracy.
5. Choose the final rotation and block synthesis errors to bound the last contribution using the dimension-independent [readout estimate](weighted-pairs.md#a-single-terminal-measurement).

The sum is below $`\beta^2/8`$ because $`.097+1/64+2e^{-32}+.010\lt .125`$. This fixes every constant before the asymptotic depth and helper count vary. The address reservations can be made after these choices since all outer expressions have fixed size. All required data labels fit for sufficiently large $`n`$ uniformly in $`A`$, and [finite depths](weighted.md#finite-depths) admit finite caps. This proves the theorem.

The possible savings here depend on averaging the measurement results across the independent classical choices. The lower and upper bounds concern this same model. Neither requires the updated angle table.
