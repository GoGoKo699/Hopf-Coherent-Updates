# Reading a setting after the update

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

The [complete frame](model.md) and an individual numerical setting are different outputs. A single layer makes the difference explicit. The sign example uses a metric-adjusted update. The end of the example also gives the ordinary update.

## One step to the ground state

Consider just the final layer of $`K`$ equally likely parent addresses. Define $`|+\rangle=(|0\rangle+|1\rangle)/\sqrt{2}`$ and $`|t\rangle=(-|0\rangle+|1\rangle)/\sqrt{2}`$. For unknown signs $`s_j\in\{-1,1\}`$ let

```math
A=\frac1{\sqrt{K}}\sum_j|j,+\rangle,\quad
B_s=\frac1{\sqrt{K}}\sum_j s_j|j,t\rangle,\quad
w_s=(A-B_s)/\sqrt{2},\quad
O_s=I-2|w_s\rangle\langle w_s|.
```

All last splits start at $`\pi/4`$. The reflection swaps $`A`$ and $`B_s`$. The raw derivative is $`2s_j/K`$ and the diagonal metric is $`1/K`$. A **natural gradient** step of size $`\pi/8`$ therefore takes each angle to zero or $`\pi/2`$, giving exactly the unique ground state $`w_s`$ with energy $`-1`$. This specially chosen problem already contains the target in the objective reflection. It isolates output costs and supplies no generic optimization advantage.

With control in $`(|0\rangle-|1\rangle)/\sqrt{2}`$, one controlled call on $`A`$ gives $`(|0\rangle A-|1\rangle B_s)/\sqrt{2}`$. Erase the control by testing the known $`t`$ sector. The output is $`w_s`$ deterministically.

| Output wanted | Calls to the same controlled reflection |
|---|---:|
| One new state | $`1`$ exactly |
| Read a single setting with the objective available | $`\Theta(\sqrt{K})`$ |
| Store answers for $`r`$ specified possible addresses before losing the objective | $`\Theta(\sqrt{Kr})`$ |
| Store enough to answer one arbitrary address announced after losing access | $`\Theta(K)`$ |
| Serve $`B_0`$ successive batches of $`r`$ newly announced addresses with access retained | $`\Theta(\min\{K,B_0\sqrt{Kr}\})`$ |

Each requested batch must be correct jointly with probability at least $`2/3`$ for each fixed schedule, evaluated round by round. Addresses can repeat across rounds. In the detached cases it is enough to demand that a single later query succeed for each possible address.

**Construction.** For $`m`$ still wanted addresses, project the state $`w_s`$ onto those addresses. Its known probability is $`m/K`$. Exact amplitude amplification with a known final adjustment costs $`O(\sqrt{K/m})`$ preparations and inverses. Measuring gives one previously missing address together with its sign, since the last qubit is deterministic there. Remove it and repeat. Summing gives $`O(\sqrt{Kr})`$. One can store the entire string or serve each batch on arrival. A known address can also be queried coherently with the same square-root order by computing and uncomputing the result. The lower bounds allow arbitrary quantum memory.

## Progress under one reflection

Purify the algorithm and average over uniform signs. For a fixed request history write $`\xi_s`$ for its normalized joint state. Let

```math
h_j=1-\mathbb{E}_s \operatorname{Re}\langle\xi_s|\xi_{s^{(j)}}\rangle ,
```

where $`s^{(j)}`$ flips one bit. Initially $`h_j=0`$. To answer bit $`j`$ with error at most $`\delta\lt 1/2`$ for every input one needs $`h_j\ge c_\delta=1-2\sqrt{\delta(1-\delta)}`$, by binary distinguishability. The same applies just before any later decoder that has no objective access.

For a uniform random bit index and sign string, the same conclusion holds for the *mean* progress if the mean decoding error is below $`1/2`$. For a neighboring pair the trace distance between the two pure states is $`\sqrt{1-|\langle\xi_s|\xi_{s^{(j)}}\rangle|^2}`$. It bounds the achievable binary bias. Bound the real overlap by $`2\sqrt{p(1-p)}`$ for pair error $`p`$ using absolute bias, and average by concavity.

In one query the progress over any set $`R`$ increases by at most $`4\sqrt{2|R|/K}`$. Indeed $`d=w_s-w_{s^{(j)}}`$ has norm $`\sqrt{2/K}`$ and support $`|j,t\rangle`$, and the projector difference expands as $`|w_s\rangle\langle d|+|d\rangle\langle w_{s^{(j)}}|`$. In the change of overlap, the two terms each contain one projection onto that address, before or after the call. Sum over $`j`$ by orthogonality and Cauchy–Schwarz, reindexing the flipped signs. A query-enable register just restricts those projections. This proves the fixed-set and detached lower bounds. For classical variable stopping, retain the norms of both active branches in each product and apply Cauchy–Schwarz over signs and addresses. The bound is then multiplied by the mean active probability, so it sums against expected calls.

More generally let the normalized reflecting vector change by $`d_j`$ along an orthogonal address direction with $`\|d_j\|=\tau_j`$. The change of overlap equals an inner product of the first post-query state against the difference of the two oracles on the second input. Expanding the two rank-one terms and summing with weights $`b_j\ge0`$ bounds the change in weighted progress by

```math
4\sqrt{\sum_j b_j^2\tau_j^2}.
```

In each term reindex the flipped input if needed and use $`\sum_j\|\Pi_j\xi\|^2\le1`$ for the orthogonal address projections. This also gives the [program converses](programs.md) and the [repeated-use lower bound](reuse.md).

## Batches revealed on arrival

For batches, choose a fresh independent uniform $`r`$-subset for each round. Since all $`h_j`$ are nonnegative, prior work of expected cost at most $`Q`$ gives expected progress on the next subset at most $`4\sqrt{2} r Q/K`$. By the deadline its progress must be at least $`c_\delta r`$. Summing the necessary increases yields

```math
c_\delta B_0r\le4\sqrt{2r/K}\,Q+4\sqrt{2} B_0rQ/K.
```

This proves the stated worst-case order even with arbitrary preprocessing and quantum memory carried between batches. A worst-case guarantee includes those random schedules. The exact upper construction works even for adaptively selected batches.

**Ordinary gradient variant.** For the small ordinary step on this family the last angles are $`\pi/4-\beta s_j/K`$. All preceding derivatives vanish because $`B_s`$ has its final qubit in the tangent sector. Storing the angles to accuracy $`\beta/(3K)`$ still reveals the signs and costs order $`K`$ before a late arbitrary address.

In contrast, an exact live frame needs at most three objective calls here. Prepare $`B_s=O_s A`$ and project the prepared index onto a coherent address $`j`$ and the last qubit onto $`t`$. This encodes $`D_s/\sqrt{K}`$ for $`D_s=\operatorname{diag}(s_j)`$. The correction after the old frame is

```math
\cos(\beta/K)I-\sin(\beta/K)D_s\otimes R(\pi/2).
```

The sum of coefficient magnitudes for the normalized blocks is at most $`1+\beta\lt 2`$. Pad to 2 and use one oblivious amplification iteration, exact since $`\sin(3\arcsin(1/2))=1`$. At fixed coarse tolerance this small change could simply be ignored.

<a id="weights"></a>

## Unequal weights and arbitrary requests

Use the real setting and $`K`$ orthonormal known tangent directions $`e_j`$ orthogonal to a known $`A`$. For positive weights $`w_j`$ request numbers

```math
x_j=w_j\langle e_j|O|A\rangle,\qquad
D(R)=\sqrt{\sum_{j\in R}w_j^2}.
```

For a signed Hopf layer, put $`p_j=a_j^2\gt 0`$ and absorb the known sign of $`a_j`$ into the tangent direction used in this experiment. The positive weights are $`w_j=\sqrt{p_j}`$ for half the ordinary gradient and $`w_j=1/\sqrt{p_j}`$ for half the natural gradient. Fix a nonempty finite family of possible request sets $`\mathcal{F}`$ and $`B_0`$ rounds. Each set is announced just before its answers are due. Charge all objective calls, including preprocessing. Demand joint accuracy $`\epsilon`$ on each announced set with probability at least $`2/3`$ for every fixed schedule and each round separately. This does not promise simultaneous success over all rounds.

For $`\epsilon \sqrt{\sum_j w_j^{-2}}\le1/4`$, the worst-case query law is

```math
\boxed{\displaystyle
\Theta\!\left(\frac{1}{\epsilon}
\min_{C\subseteq[K]}\Big[D(C)+B_0\max_{R\in\mathcal{F}}D(R\setminus C)\Big]\right).}
```

This is the cost of choosing which coordinates to store once and which to estimate on arrival. The converse permits arbitrary quantum memory. The formula counts objective calls. Optimizing $`C`$, preparing the known probe and making the final measurement can cost substantial gates.

**One set.** The following upper bound requires only $`\epsilon\le\min_{j\in S} w_j`$ for a nonempty set. For a set $`S`$ use a clock of period $`L_j=4w_j`$ for each $`j\in S`$. On each circle start with the normalized packet $`\sqrt{2/\epsilon}\cos(\pi u/\epsilon)`$ on $`|u|\le\epsilon/2`$ and zero outside. Its derivative has squared norm $`\pi^2/\epsilon^2`$. The packet is continuous at the boundary and has a square-integrable weak derivative. In the product Fourier basis write $`\omega_j=2\pi k_j/L_j`$. By Parseval and Markov, discarding modes with $`\sum_j w_j^2\omega_j^2\gt \Lambda^2`$, $`\Lambda=16\pi D(S)/\epsilon`$, loses at most $`1/256`$ of squared norm. Renormalizing incurs trace distance at most $`1/16`$. Only a finite set remains.

At each frequency tuple prepare the known vector $`\sum_j w_j\omega_j e_j/\Lambda`$, padded to unit norm using an orthogonal flag. Its inner product with the unpadded $`OA`$ gives the real diagonal block $`\sum_j\omega_j x_j/\Lambda`$. Simulate it for time $`\Lambda`$ at small constant error using [qubitization](https://arxiv.org/abs/1610.06546). The cost is $`O(D(S)/\epsilon)`$ objective calls. Evolution with the negative exponential translates each original packet to $`x_j`$. Measure clock positions using the canonical position measurement compressed to the finite Fourier subspace, binned to width at most $`\epsilon/2`$. Its effects are the integrals of the Fourier basis outer products over the bins. Ideal packets give simultaneous accuracy with margin, with no wrap ambiguity since $`|x_j|\le w_j`$. Truncation and sufficiently small simulation error leave joint success above $`5/6`$. Apply once to $`C`$ and once to each fresh remainder, with empty sets skipped. A union bound for the two events proves the upper bound on each fixed round.

**Matching converse.** Choose $`w_s'=cA+\epsilon\sum_j s_j e_j/w_j`$, where $`c=\sqrt{1-\epsilon^2\sum_j w_j^{-2}}`$, and reflect about its orthogonal complement. Then $`x_j=-2c\epsilon s_j`$ so accurate output determines the sign. Flipping $`j`$ changes the defining vector by $`2\epsilon e_j/w_j`$ up to sign. For any nonnegative weights $`\lambda_j`$, the overlap argument of [the lookup experiment](lookup.md) and Cauchy–Schwarz bound the per-call increase of $`\sum_j\lambda_j h_j`$ by $`8\epsilon\sqrt{\sum_j(\lambda_j/w_j)^2}`$. For a set $`S`$ choose $`\lambda_j=w_j^2\mathbf{1}_{j\in S}`$.

Just before each request let $`C`$ contain all coordinates with $`h_j\ge c_{1/3}/2`$. The preceding calls have cost at least a constant times $`D(C)/\epsilon`$. Pick a set $`R`$ maximizing $`D(R\setminus C)`$. This schedule depends only on the algorithm and its averaged progress for a fixed prefix, so it can be fixed in advance independently of signs and measurement results. The additional cost that round is at least a constant times $`D(R\setminus C)/\epsilon`$ since each fresh address needs positive constant progress. Choose the cheapest round of the resulting schedule. Its cost is at most $`Q/B_0`$, and its preceding cost at most $`Q`$. That round's $`C`$ witnesses the displayed minimum at most a constant times $`\epsilon Q`$.

For all size-$`r`$ menus and equal weights the formula reduces to $`\Theta(w\min\{\sqrt{K},B_0\sqrt{r}\}/\epsilon)`$. For unequal weights the corresponding order is $`\epsilon^{-1}`$ times the Euclidean norm of the largest $`\min(K,B_0^2r)`$ weights. To see this, store those largest coordinates first. Each remaining weight is at most their norm divided by $`B_0\sqrt{r}`$ when a remainder exists. Conversely, fix any stored set $`C`$. Among the largest $`\min(K,B_0^2r)`$ coordinates, the part in $`C`$ has norm at most $`D(C)`$. The rest can be partitioned into at most $`B_0^2`$ groups of at most $`r`$ members, so its norm is bounded by $`B_0`$ times the maximal remaining menu norm.

No uniform polynomial bound on gate count for the weighted packet preparation is required for the query statement. For ordinary updates, [the path bound](programs.md) converts the simultaneous angle guarantee into an operator guarantee.
