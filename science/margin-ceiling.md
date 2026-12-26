# The worst-case improvement of the stratified circuit

[Construction](margin-strata.md) · [General bounds](endpoint-margin.md) · [Response tests](margin-leverage.md#a-test-on-the-update-itself)

Two constraints determine the rate of this circuit. The depth assignments limit how many borrowed directions see a short interval. The time spent on the cosine correction limits how much it helps even when a direction sees the interval. Both constraints can be tested on the actual joint error.

## Result

Use $`L=\lceil\log_2(n+2)\rceil`$, $`q=\lceil\ln L\rceil`$ and fixed $`0\lt \beta\le1/8`$. Take the [stratified construction](margin-strata.md) with its stated coverage, cutoff, reset coordinate and times, allowing the cosine time to vary as

```math
T=T(u)=u\,q^{11/5}\ln q/L,\qquad 1\le u\le\ln q .
```

Let $`\epsilon_{\rm strat}(n,u)`$ be the worst-case joint error of this circuit over the signed trees and objectives. For all sufficiently large $`n`$, uniformly in $`u`$,

```math
\boxed{\epsilon_*-\epsilon_{\rm strat}(n,u)
       \asymp_\beta u\,q^{21/5}/L^3 .}                              \tag{1}
```

Constants allow the fixed construction parameters. The upper estimate on improvement uses only the zero tree and works with arbitrary partitions and bases satisfying the sizes and component estimates. Achievability uses the successful choices in the construction. The original time was $`T(1)`$. The revised time $`T(\ln q)`$ reaches the limit set by the depth assignments. The unrestricted optimum remains open.

For achievability use the [final cases](margin-strata.md#finish-the-worst-case-estimate). Decreasing the revised $`T`$ only decreases the costs proportional to that time. The prefix and center terms pay for the cosine losses with the same strict inequalities. The middle-rank contribution is at least $`cT/(L s_0)`$ with $`s_0\asymp L\ln q/q^2`$, while the concentrated contribution is at least $`c q^2/(L^2s_1)`$ with $`s_1\asymp L/(q^{11/5}\ln q)`$. The other cases and cutoff and truncation errors have strict power slack.

## An interval with a common borrowed input

Pick a uniformly random interval $`I`$ of $`M`$ consecutive depths within $`[L/3,2L/3]`$, with $`M`$ even and $`\ln L\ll M\le L/10`$. Mark $`I`$ and the next $`\lceil40\log_2 L\rceil`$ depths. Each fixed depth is marked with probability at most $`CM/L`$.

Take an address $`h`$ beginning with bits $`01`$ and alternating on $`I`$. At each depth in $`I`$ put mass $`w=(1-x_*)/M`$ uniformly on all leaves of the sibling of the prefix of $`h`$. Put mass $`x_*`$ at $`h`$ and zero elsewhere. The subtree beginning with $`01`$ lies among markers $`1,\ldots,n`$ since $`2^{L-1}-1\le n`$. Use signed square roots and the [swapping reflection](live-law.md#centers-and-scales). Both sides have equal total mass and every weak mass is exponentially small. Write $`\varepsilon`$ for an exponentially small bound in $`L`$, allowing its rate to decrease. In particular $`K\le\varepsilon`$ and $`|\phi_h|\le\varepsilon`$.

In the [prefix notation](margin-strata.md#starting-point-and-budgets),

```math
D_d=\sum_{\ell\in I,\ \ell\le d}w^2 2^{\ell-d},\qquad
|C_d|\le Cw\mathbf1_{d\in I}+\varepsilon .
```

The first identity follows by splitting uniform sibling masses. Each removed sibling has phase radius $`\beta^2 w/(4z_*)`$ up to summably exponentially small errors. The difference between the two removed totals alternates between zero and one such radius up to those errors. Hence

```math
\sigma^2+D_b\le C/(LM),\qquad
D_d+C_d^2\le C L^{-40}\quad\text{at unmarked depths}.              \tag{2}
```

Indeed $`\sum_d D_d\le 2Mw^2`$. For the padded prefix sine vector the path coefficient before normalization is $`\sin A_d\sin C_d`$ and off-path coefficients are bounded by a constant times the cell masses. On repeated singleton levels use the weak fourth moment and $`\phi_h`$. The sibling vector uses disjoint radii of order $`w`$ at just $`M`$ levels.

In any row discard every label with a marked depth in its group. If a label has at most $`k'`$ depth slots, the expected discarded rank divided by the full borrowed dimension is at most $`Ck'M/L`$. This counts repetitions and holds after any fixed basis change. For a grid group with no label choice count a hit as discarding the whole register. If the sum of expected discarded fractions is below $`1/2`$, some interval avoids all grid hits and retains a common subspace of at least half the dimension. Intersect the kernels of the discarded projections. They need not commute.

## The starting circuit on this input

Use the [common-anchor vectors](endpoint-rate.md#common-anchor-estimates) $`p_s,b_s`$ on a unit borrowed input $`\xi`$ with $`s=\pm1`$. The target satisfies $`Up_s=e^{\mathrm i s A_*}b_s+O(\varepsilon)`$ with $`2(1-\cos A_*)=\epsilon_*^2`$. Before the starting prefix and sibling corrections the implemented action on $`p_s`$ is $`b_s+O(\varepsilon)`$. This precision matters because the generic square-root cutoff error would be too large.

Indeed every incoming probability on the zero-tree path is one. There is one occupied bin with anchor $`x`$, no rounding drift and no outside mass. The [common-anchor substitution](endpoint-rate.md#separate-the-concentrated-case) costs $`O(K)`$. The [variable-cutoff reset coordinate](endpoint-rate.md#variable-geometric-cutoff) is constant on the support, so the two projectors in each [phase pair](endpoint-rate.md#products-of-phases-and-the-root) coincide and the pair cancels. Subsequent restricted rotation substitutions are exact at marker mass one.

Let $`C_{\rm in}`$ include the starting prefix and sibling corrections. With $`Y_0=q^2/(L^2M)`$, uniformly in $`\xi`$,

```math
\|(C_{\rm in}p_s-b_s)\xi\|\le C\sqrt{Y_0},\qquad
|\langle b_s\xi,(C_{\rm in}p_s-b_s)\xi\rangle|\le C Y_0.              \tag{3}
```

For the [prefix skew](endpoint-prefix.md#use-the-physical-root-and-the-whole-high-path) the norm is $`O(\sigma+\sqrt K)`$ and the compression on $`b_s`$ has norm $`O(\sigma^2+\varepsilon)`$. The symmetric real term cancels and the remaining bilinear form has arguments of sizes $`\sigma`$ and $`O(\sigma+\sqrt K)`$. For each [sibling skew](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) the norm is $`O(\sqrt{D_b}+\sqrt K)`$ and the compression is $`O(\sigma\sqrt{D_b}+\varepsilon)`$ by the same symmetry. Multiply by total times $`O(q/L)`$ and $`O(q^2/L)`$ respectively. The [product remainder](margin-small.md#keep-both-margins) is $`O(q^4(\sigma^2+D_b+K)/L^2)=o(Y_0)`$. Equation (2) proves (3).

## The limit from the number of depths

The ordinary digit rows and grid together have total slots per input at most $`Cqk_0`$, $`k_0=\lfloor q/(100\ln q)\rfloor`$. The larger rows have total at most $`Crk`$, where $`k=\lceil q^{11/5}\rceil`$ and $`r=\lceil C_0\ln q\rceil`$. Count a group once when comparisons share the same label basis. Take $`M`$ the largest even integer at most $`c_0L/(qk_0+rk)`$ with $`c_0`$ small. Discard labels in all rows as above and fix a unit $`\xi`$ in the common retained space. On every retained group $`V_G,D_G=O(L^{-40})`$ by (2). The digit weight is bounded by $`R^2 D_G`$ with $`R^2\le4L^{.16}`$ in every sector. The center cost is at most $`C V_G`$ and the polynomial multiplier at most one.

Let $`C_{\rm out}`$ be the product of all grouped corrections including the grid. The [input-wise displacement estimate](margin-strata.md#combine-the-estimates-on-arbitrary-inputs) gives $`\|(C_{\rm out}^\dagger-I)b_s\xi\|\le C L^{-18}`$. In the overlap we can therefore remove $`C_{\rm out}`$ at this cost by moving it to the target side. This does not require $`C_{\rm in}`$ to preserve the retained space. By (3),

```math
\|(C_{\rm out} C_{\rm in}-U)p_s\xi\|^2
=2-2\operatorname{Re}\langle U p_s\xi,C_{\rm out} C_{\rm in}p_s\xi\rangle
\ge\epsilon_*^2-CY_0 .
```

Since $`\epsilon_*\gt 0`$ is fixed, the improvement is at most $`C q^2(qk_0+rk)/L^3`$. This proves the upper estimate for the revised time.

More generally take any fixed list of rows after $`C_{\rm in}`$ whose sum of maximum slot counts is $`D`$, polynomially bounded in $`q`$. Suppose the total adjoint displacement on a common retained critical input is $`O(L^{-4})`$ whenever its labels miss the marked interval. With $`M`$ of order $`c_0L/(1+D)`$ the same proof bounds improvement by $`O(q^2(1+D)/L^3)`$. The displacement assumption is essential. A general circuit may use features from outside its sampled list.

## The limit from the cosine time

Take $`M`$ the largest even integer at most $`c_0 L/(q k_0)`$. Discard labels only in the ordinary digit rows and require the grid to miss. Every larger group contains at most $`C(kM/L+1)`$ marked depths by its bin spacing. Since $`kM/L\to\infty`$ and $`D_d+C_d^2\le C/M^2`$ everywhere, every such group has $`V_G+D_G\le C/(LM)`$.

Put $`Y_1=T/(LM)`$ and $`\delta=L^{-1}q^{-5}`$. On a common retained unit input $`\xi`$ we claim

```math
\|(C_{\rm out}^\dagger-I)b_s\xi\|\le C\sqrt{Y_1},\qquad
|\langle b_s\xi,(C_{\rm out}^\dagger-I)b_s\xi\rangle|\le C Y_1 .
```

Indeed the averaged weight is $`O(Y_1)`$ since $`t_c,t_p\le T`$ and $`\mathcal E_G\le C V_G`$. This pays for displacement and the product remainder by the same input-wise estimate. The ordinary and grid linear terms are negligible on this input by their retained column bounds. For the linear terms on each larger label the compression norms satisfy the following bounds up to exponentially small errors, before the common row strength.

- The prefix term costs $`C t_p V_G`$ by the bilinear estimate in (3).
- The [center term](margin-lags.md) costs $`C t_c\sqrt{V_G\mathcal E_G}\le C' t_c V_G`$. The symmetric form pairs the sine vector with the weighted differences of centers.
- The [cosine term](margin-strata.md#the-cosine-term) costs $`C T(V_G+D_G+\delta^2)`$. Indeed $`|v_G\cdot b|\le C D_G`$ and $`\|v_{0G}-p\|\le C(\sqrt{D_G}+\sqrt{V_G})`$ by the off-path bound and $`|\cos C_d-1|\le C|\sin C_d|`$ for the bounded centers. Multiply by $`\|b\|=\sqrt{D_G}`$ and use $`2\delta\sqrt{D_G}\le\delta^2+D_G`$ for the prediction error.

Average these estimates using $`\delta^2\le1/(LM)`$. This proves the claim. In the overlap (3) leaves a cross term at most $`C\sqrt{Y_0Y_1}`$. Since $`Y_0\le C Y_1`$, the squared-distance argument gives improvement at most $`C Y_1\asymp u q^{21/5}/L^3`$, proving (1).
