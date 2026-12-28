# Repeated gradient updates with one complex objective

[Science guide](README.md) · [Model](model.md#the-update) · [Sources](../references/README.md#repeated-updates-and-conjugation)

How expensive is the second update if one can keep calling the same device? With a complex reflection the cost of preparing even the root state can rise from order $`\sqrt n`$ to order $`n^{2/3}`$. A third update raises the worst-case order to $`n^{3/4}`$. The processor can aim directly at the last state and discard everything else.

## The fixed-horizon law

Start with a known signed real tree of depth $`n`$ with $`2^n`$ leaves. Fix $`s\ge1`$ and steps $`0\lt\beta_t=2\eta_t\le1/8`$ independently of $`n`$. At each step use the [ordinary update](model.md#the-update) simultaneously at every split $`i`$,

```math
\theta_i^{(t)}=\theta_i^{(t-1)}
-\beta_t a_i^{(t-1)}
\operatorname{Re}\!\left[(e_i^{(t-1)})^\dagger O\psi^{(t-1)}\right].
```

Recompute the state, marker columns and signed incoming weights at the preceding angles. Keep empty branches and negative weights in the same chart. The only hidden input is one complex Hermitian reflection $`O`$ reused throughout. Count worst-case calls including controls, inverses and calls made on adaptive branches. Known operations and initialized work are unrestricted. There is no classical description of $`O`$ or port for its entrywise conjugate $`\bar O`$. Its adjoint is $`O`$ itself.

**Theorem.** For each sufficiently small fixed positive error $`\epsilon`$, the optimal worst-case number of calls for each of the following tasks is

```math
\boxed{\Theta_{s,\boldsymbol\beta,\epsilon}\!\left(n^{s/(s+1)}\right).}
```

- Prepare $`W(\theta^{(s)})|0\rangle`$ to unhalved trace norm error $`\epsilon`$ after discarding work. The physical density matrix averages over private randomness before the comparison.
- Implement $`W(\theta^{(s)})`$ on every input to [clean isometry error](model.md#when-is-a-program-successful) $`\epsilon`$, including phase and work return.

The lower bound uses only the zero-angle tree. The upper bound allows a different controlled reflection at each step, with access to all of them throughout. For a **fixed** number $`k\ge1`$ of adaptive forward uses of the final frame [after disconnection](hierarchy-upper.md#fixed-uses-after-disconnection), the same order holds with unrestricted quantum storage and sufficiently small fixed joint unhalved trace error. Constants may then depend on $`k`$. This also holds for a fixed number of joint root copies by independent preparation with divided error and the one-copy test.

### A common error for comparing several steps

Write

```math
B_s=\sum_{t=1}^s\beta_t,\qquad
\lambda_s=\min\{1,(B_s\sqrt{2s+1})^{-1}\},\qquad
p_s=\prod_{t=1}^s(\lambda_s\beta_t/2).
```

The [Haar reduction](hierarchy-haar.md) gives sufficient tolerances $`p_s/4`$ for the state and $`p_s/8`$ for the clean frame. Clean error $`\delta`$ on the root bounds its unhalved trace error by $`2\delta`$. A detached tester may request the root on its first use and keep the result, so $`p_s/4`$ also suffices for the joint test.

| Updates at step $`1/8`$ | Optimal call order | Sufficient state error | Sufficient clean frame error |
|---:|---:|---:|---:|
| 1 | $`\sqrt n`$ | $`1/64`$ | $`1/128`$ |
| 2 | $`n^{2/3}`$ | $`1/1024`$ | $`1/2048`$ |
| 3 | $`n^{3/4}`$ | $`1/16384`$ | $`1/32768`$ |

For example, use the **last row's tolerances throughout** to compare these three exponents. The [same distribution of objectives](hierarchy-haar.md#one-draw-for-all-prefixes) witnesses all three along one trajectory. These tolerances give a sufficient regime. They need not be optimal. One final step changes the frame in operator norm by at most $`\beta_s`$ by the [angle estimate](hierarchy-upper.md#selecting-the-active-tree). If the allowed error exceeds that displacement, a sufficiently good approximation to the preceding frame already suffices.

## Where the exponent comes from

1. **One device can hide alternating products.** The [two-query construction](hierarchy-haar.md) uses one Haar unitary $`U`$ to define $`O`$. A fresh group of markers receives a real vector representing either $`Uv`$ or $`\bar Uv`$ through the real part in the update. The path ending in conjugation at step $`s`$ encodes an alternating product of length $`s`$. Its root coherence survives the nonlinear rotations and the loss of private work. The one-output estimate from [Quantum Conjugation Hierarchy, Theorem A](../references/README.md#repeated-updates-and-conjugation) bounds the mean decoded fidelity over the Haar draw by order $`1/n+q^{s+1}/n^s`$ at $`q`$ reflection calls.
2. **A general signed tree needs at most this order.** The [construction](hierarchy-upper.md) learns which subtrees to retain and represents the truncated frame by known maps and outer products of vectors. Each update adds at most one unknown factor to a projected product. A batch of intermediate states supplies a conjugated contraction at a cost controlled by the ratio of the two batch sizes. Balancing the costs yields the exponent above. Reversing the learning stage cleans the work.
3. **Independent converse.** The [Gaussian argument](hierarchy-gaussian.md) embeds independent matrix blocks in a single repeated reflection and bounds their joint progress on one circuit state. It proves the same fixed-horizon exponent for sufficiently small fixed error without the Haar theorem. The explicit tolerances and the common distribution above use the Haar proof.

**Two steps in numbers.** The difficult order is a direct factor followed by a conjugated one. Preparing $`t`$ intermediate sites costs $`O(t)`$ calls. The [batch exchange](hierarchy-upper.md#balancing-calls-and-extracting-the-column) turns those sites into one output at cost $`O(n/\sqrt t)`$. Taking $`t=\lceil n^{2/3}\rceil`$ balances the terms. On the lower-bound side, constant mean fidelity requires $`1/n+q^3/n^2`$ bounded away from zero, giving the same power.

## Which resource changes the result?

With a controlled conjugate port, average the direct and conjugated projected blocks coherently. The active-tree embeddings are real, so this supplies their entrywise real parts. Every fixed-length product in the construction now takes a bounded number of calls. The cost is $`O_{s,\epsilon}(1)`$, also for real objectives. A gate list that one can conjugate can therefore change the question.

The depth $`n`$ grows here. The [real trajectory theorem](trajectories.md) varies the step count, while the [reuse law](reuse.md) varies how often one fixed update is applied to later inputs. This result gives no uniform law for growing $`s`$, growing $`k`$ or vanishing error. It prices a specified iterate. A [score test](score.md) can admit a different state, and the query count gives no native gate or convergence guarantee.

[Finite checks](../verification/README.md#repeated-gradient-updates) · [One complex step](complex.md)
