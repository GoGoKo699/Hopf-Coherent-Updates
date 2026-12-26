# Implementing the grouped readout at the cube-root cost

[Helper tradeoff](weighted-space.md) · [Response estimate](weighted-proxy.md) · [Readout](weighted-pairs.md) · [Finite checks](../verification/verify_weighted_batches.py)

Write $`A=2^a`$ for the number of initialized basis states beside the input port, and

```math
q_0=\max\{1,(n/A)^{1/3}\},\qquad d=\lceil q_0^2\rceil .
```

The constructions on this page reserve a constant number of clean bits and use a power-of-two address width $`D`$ of order $`\min(A,n)`$ in **basis states**. All constant factors may depend on the fixed step and error budgets. For $`A`$ below the fixed minimum required by these reservations use the original [zero-helper algorithm](weighted-groups.md). That costs $`O_\beta(q_0)`$ throughout this bounded range.

## Column operations

A real block is a matrix between designated input and output subspaces of a real unitary word, possibly divided by a known normalization. Tests are coherent and all controlled uses of either real reflection count. We use the [clean block rules](live-construction.md#when-an-address-fits-next-to-the-port). A membership test writes a failure bit only. Products keep successive tests on separate flags. A fixed sum selects blocks with probabilities proportional to absolute coefficients, applies signs and reverses the selector preparation. All normalizations for fixed expressions are constants. A successful column on a known input can be used as a block vanishing on other inputs by a membership test. For products of a fixed number of blocks the address can be reused by testing its return to zero into a fresh flag before reuse. Failed paths cannot contribute to the success block. No new address is needed per factor.

Conversely a bounded skew block $`K`$ can be exponentiated at fixed time to fixed joint accuracy at the same call order. Encode $`(I+hK)/2`$ for a small fixed $`h`$ by padding with a zero block. The [three-use amplification](live-construction.md#a-clean-block-with-small-singular-value-error) implements $`e^{hK}`$ with joint error $`O(h^2\|K\|^2)`$ on the clean subspace, including leakage. Repeat a fixed number of times. An approximate joint implementation can itself be used as a block by projecting the work back onto zero. For a column $`C`$ and a spare anchor $`a_0`$ we write $`K_{a_0}(C)=C\langle a_0|-|a_0\rangle C^T`$. The same rules apply to scalar blocks, inner products, and fixed polynomials. We approximate continuous functions on fixed compact intervals by real polynomials. Word inverses are literal adjoints. All approximation errors outside the long products below can be made arbitrarily small at fixed cost factors.

## Batched group weights

Use the [signed sum and clipping construction](weighted-groups.md#reduce-the-missing-weights-to-one-signed-sum) with heavy markers packed into groups of size $`d`$, except possibly the last. There are $`p=O_\beta(1+n/d)`$ such groups. Use $`M_g=\sum_{i\in g}v_i^2`$, $`f(m)=1-(1-m)^J`$, $`X_g=\sum_{i\in g}\sigma_i v_i`$ and $`Z=\sum_g f(M_g)X_g`$. Its bounded scalar readout is $`s_i=\sigma_i c(\beta Z)`$ with $`c`$ clipping to $`[-1,1]`$. We need the scalar as a coherent coefficient. This uses independent signs separate from the comparisons. For every $`i`$,

```math
|\mathbb E s_i-\beta v_i|
 \le\beta/\sqrt{2eJ}+2\beta^2 e^{-1/(2\beta^2)} .
```

We can make the first term arbitrarily small at fixed cost. The tail remains in our bias estimate.

We show how to obtain the column $`(f(M_g))_g`$ in $`O_\beta(1+p/D)`$ calls. Pack the groups into batches of $`D`$, allowing one shorter final batch. For each batch $`I`$, prepare $`v`$ from $`x`$, write the group label into the clean address, reject markers outside the batch, reverse the preparation on the port and test the port for $`x`$. The resulting successful column is $`(M_g)_{g\in I}`$, with **no batch-size normalization**. A known permutation can move the group label into the port. On the same group labels we also have the diagonal block $`M_g`$. Move the incoming group label into the address leaving a blank port, prepare $`v`$, test membership in that group and undo the preparation, testing the root. Move the label back. Apply the polynomial $`P(m)=f(m)/m=\sum_{\ell=0}^{J-1}(1-m)^\ell`$ in this diagonal to the first column. Since $`P(0)=J`$ and $`mP(m)=f(m)`$, the result is $`C_I=(f(M_g))_{g\in I}`$, including zero-mass groups.

The generators $`K_{a_0}(C_I)`$ share a spare anchor. Their norms are at most $`J\sum_{g\in I}M_g`$, with sum at most $`J`$. Use a first-order product of their exponentials repeated $`R`$ times at step $`h=T/R`$ for fixed total time $`T`$. The splitting error is $`O(T^2 J^2/R)`$ by the sum of pairwise commutator norms. The three-use procedure above costs another $`O(Rh^2\sum_I\|C_I\|^2)=O(T^2J^2/R)`$ by telescoping on ideal clean prefixes. Choose $`R`$ a sufficiently large constant independent of $`p`$. For the column itself take a small fixed time, project the rotated anchor onto the group labels and divide by time. Its error tends uniformly to zero since the generator norm is at most $`J`$. Choose that time before the simulation precision.

The other column $`X`$ uses $`O_\beta(\sqrt d)`$ calls by the amplification below. Take the inner product and clip by polynomial approximation **after** the two columns are available. Thus the costs add. The scalar can be used to any desired fixed mean accuracy by the estimates below. To insert this block in the earlier borrowed construction, put the scalar on a two-anchor skew coupling and use the clean exponential rule. It acts as identity on the borrowed register. Fixed outer products and adjoints telescope on ideal prefixes with initialized helpers returned. In particular these changes alone extend [the previous algorithm](weighted-groups.md#multiply-once-and-read-out) to $`O_\beta(q_0+\log^2(n+2))`$ calls.

## Bounded-cost inputs

For the faster measurement we need $`v,z`$ and the chain scalars of [the proxy estimate](weighted-proxy.md#weight-the-proxy) as real blocks at fixed accuracy using only a constant number of calls and clean bits. The extra address must remain available. Here is an explicit approximation in mean square over independent classical choices, before choosing any comparison signs.

For each chain hash its markers independently into $`H`$ colors uniformly, where $`H`$ is a sufficiently large fixed integer. Let $`m_i`$ be the total $`v_j^2`$ of markers of the color of $`i`$ in this chain. Replace $`t_i`$ in the proxy by

```math
v_i F_\gamma(m_i),\qquad
 F_\gamma(s)=\tan(\gamma\sqrt s/2)/\sqrt s,\quad F_\gamma(0)=\gamma/2 .
```

These functions have uniformly bounded derivatives. Since $`0\le m_i-v_i^2\le1`$ and $`\mathbb E(m_i-v_i^2)\le1/H`$, the expected squared column error is at most $`C\sum_{i\in G}v_i^2/H`$. Each color mass is a scalar block by a preparation, membership test and reversal. Multiply its polynomial coefficient by the projected column of that color and add across the fixed number of colors. The true and substituted $`T`$ have norm below $`.07`$, so use a uniformly truncated series $`C(T)=I+2\sum_{k\ge1}T^k`$. The Cayley transform is $`2`$-Lipschitz on skew matrices by the resolvent identity. There are boundedly many chains. Telescoping the products and using the same proxy words in all subsequent uses gives arbitrarily small root mean square error for $`z`$ and all needed scalars. The words are real, including on failure subspaces. Their exact projected columns, with known normalizations restored, have uniformly bounded norms for every choice of colors. This accuracy will be charged on whole columns, never once per amplification iteration or per tensor address.

## Amplify signed sums

For a partition into buckets of size at most $`d`$, let $`S`$ map an input $`u`$ to the bucket sums with specified signs. As $`S/\sqrt d`$ is a known contraction, implement it by a real unitary dilation with one clean bit. For a bounded-cost preparation with actual successful column $`\widetilde u/C`$, where $`C`$ is a fixed normalization, the combined success vector is $`X/(C\sqrt d)`$ with $`X=S\widetilde u`$. This handles incomplete buckets. We may increase $`C`$ to be at least one. Reflections about the prepared state and the success subspace give the [exact amplification identity](weighted-groups.md#amplify-the-group-sums) with odd multiplier $`k`$ and output

```math
\sin(k\arcsin(\|X\|/(C\sqrt d)))\, X/\|X\|.
```

Use zero when $`X=0`$. All reflections use the actual preparation and its exact inverse.

For clarity the rescaled column can approximate $`X`$ in **mean square**, uniformly over $`d`$. Conditional on the input word, $`\mathbb E\|X\|^4`$ is bounded by a constant by the [fourth moment argument](weighted-pairs.md#bound-the-normalization-loss). Choose a small fixed $`\kappa`$ and $`k`$ nearest positive odd to $`\kappa C\sqrt d`$. Divide by $`\kappa`$. For sufficiently large $`d`$, $`k/(\kappa C\sqrt d)\le2`$ so the result has norm at most $`2\|X\|`$ by $`|\sin(k\theta)|\le k|\sin\theta|`$. Therefore the contribution to mean squared error from $`\|X\|\gt B`$ is at most $`9\mathbb E\|X\|^4/B^2`$. Choose $`B`$ first, then $`\kappa`$ small, then a fixed threshold on $`d`$. On $`[0,B]`$ the rescaled radial function converges uniformly to $`\sin(\kappa u)/\kappa`$, within $`\kappa^2B^3/6`$ of $`u`$. Below the threshold take $`k=1`$ and restore the exact fixed factor $`C\sqrt d`$. The resulting block has fixed bounded normalization in both cases. Also $`\mathbb E\|S(\widetilde u-u)\|^2=\mathbb E\|\widetilde u-u\|^2`$ when the compression signs are independent of the input approximation. This is the only cost of approximating the input in this step.

## Tensor a column with many labels

Given a column $`X`$ on $`p`$ bucket labels and a bounded-cost real column $`u`$ on a polynomial number of data labels, we need $`X_h u_i`$ on pairs $`(h,i)`$. Apply the word for $`X`$ once. The remaining map $`|h\rangle\mapsto |h\rangle u`$ costs $`O_\beta(1+p/D)`$ calls with fixed normalization. The point is to reuse a work space without allowing failure components of different batches to interfere.

Write the exact output of a real preparation word $`P`$ on blank input as $`u/C+z_0`$ with the successful positions and the residual disjoint. Here $`u`$ denotes the actual projected column with normalization restored. The same $`P`$ is used at every address. Give each $`h`$ a distinct source label and its own destination labels $`(h,i)`$ in the data register with helpers zero. A flag separates these from a work sector containing the full port, a reusable address $`r`$ and the fixed auxiliaries of $`P`$.

In batch $`b`$ assign distinct addresses $`r(h)`$ to its labels. Simultaneously rotate each source by $`\pi/2`$ into the corresponding blank work input. Conjugate this rotation by the following known routing and preparation word, which fixes the source labels.

1. Apply $`P`$ in the work sector, leaving its address unchanged.
2. Swap its successful positions at each used address into the corresponding clean pair labels.
3. In the work sector apply $`\Gamma_b=X_b\prod_{j\lt b} Z_j`$ to the port, leaving the auxiliaries unchanged.

Here $`X_b,Z_j`$ are Pauli matrices. The batch count is $`O_\beta(q_0)`$ and hence at most $`n`$ for all sufficiently large $`n`$. The conjugated rotation couples each source exactly to

```math
\sum_i (u_i/C)|h,i\rangle + |{\rm work},r(h)\rangle\,\Gamma_b z_0 .
```

The residuals at reused addresses are orthogonal across different batches since $`\Gamma_b^T\Gamma_{b'}`$ is real skew for $`b\ne b'`$ and $`z_0`$ is real and identical. Different addresses are orthogonal already. All rotation planes are therefore mutually orthogonal for each fixed objective. The product projects onto the desired tensor block with normalization $`C`$, even for complex superpositions and external references. Replacing the successful column by an approximate one costs its column error in the direct sum, with no factor counting batches. A [finite example](../verification/verify_weighted_batches.py) also checks the failure of untagged reuse.

## Put the columns together

For $`A\ge n^{1/3}`$ use [the two experiments](weighted-pairs.md#one-comparison-at-a-time). The number of buckets per experiment is $`O_\beta(n/d+d)`$, so $`1+p/D=O_\beta(q_0)`$ since $`d=O(q_0^2)`$ and $`q_0=O(A)`$. A fixed number of repetitions preserves this estimate.

- Prepare $`V,X,Y`$ there using signed sums. Compute the dummy entry by a polynomial in the scalar heavy mass. The same compression signs are used for all three columns. The additional group signs are independent of them.
- Tensor $`V`$ with the projected $`z`$ for the baseline and apply known diagonal weights and a fixed number of chain and terminal scalars. For side entries also use the common clipped scalar from the batched group calculation. The remaining opener signs and weights are known. To multiply a masked column by an unknown scalar, apply the scalar block on the one-dimensional input anchor **before** preparing the column, and mask the output. Take the adjoint for the reverse operation. There are only a fixed number of these terms because the unknown incoming factors are shared by whole chains or terminal subtrees. No address batch contains a call to the clipped-scalar algorithm.
- Tensor $`Y`$ with the heavy part of $`v`$ and $`X`$ with the heavy part of $`z`$. Use the known comparison masks and the chain scalars in the formula for $`C_{hi}`$. Add the columns and concatenate the fixed number of repetitions by the block rules.

All these labels fit in the data port for large $`n`$ since their total is polynomial in $`n`$. Only the selected blocks of $`z`$ on the retained labels are needed in the tensor step. Real input words can be chosen throughout. For fixed cutoffs the operations give arbitrarily small mean norm error on the active column. More explicitly, first fix the side scalar accuracy, then the number of repetitions and the input accuracies. The tensor errors satisfy

```math
\|\widetilde X\otimes\widetilde u-X\otimes u\|
 \le\|\widetilde X-X\|\,\|\widetilde u\|+\|X\|\,\|\widetilde u-u\| .
```

The first term uses the uniform successful-column bound, and the second has arbitrarily small mean by Cauchy–Schwarz. Fixed scalar errors are handled the same way. Signed sums have bounded second moments. All remaining synthesis errors can be made small uniformly after fixing the normalizations. In particular we use exact bounded words inside the long products and charge their approximation by the preceding estimates.

For the actual active column $`F`$ use a spare anchor and the rotation generated by $`\phi(\|F\|^2)K_{a_0}(F)`$ at time one, with

```math
\phi(s)=\arcsin(\min(1,\sqrt{s/D_0}))/\sqrt s,\qquad \phi(0)=1/\sqrt{D_0}.
```

All physical block normalizations are bounded by fixed constants, including on atypical signs. Approximate this continuous scalar on the resulting fixed interval by a polynomial using $`F^T F`$, and apply the skew exponential rule. From the anchor the ideal rotation gives exactly the active column divided by $`\sqrt{\max(D_0,\|F\|^2)}`$, plus the spare amplitude. The [joint measurement estimate](weighted-pairs.md#a-single-terminal-measurement) controls all readouts. The number of copies of every long word is fixed at the chosen accuracy. In total the cost is $`O_\beta(q_0)`$ with one objective port.
