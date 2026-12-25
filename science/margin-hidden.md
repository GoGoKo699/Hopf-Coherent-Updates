# Small changes in mass can reverse the phase centers

[Grouped comparisons](margin-digits.md) · [Accumulating centers](margin-centers.md) · [Interval comparisons](margin-blocks.md)

A long alternating string can [reveal where to put a prefix mask](margin-predict.md#a-second-test-using-only-known-prefixes). For instance, on the [stretched example](margin-centers.md#how-long-does-the-imbalance-last) keep a prefix if its last bit differs from its bit two places back. Throughout the alternating portion, apart from the first two depths, this keeps the sibling and drops the path to the exceptional marker. It does the same inside each constant run. Only a bounded number of depths per cluster can retain a large center on that path.

Here is a different example with no prescribed bit pattern. Short transfers between adjacent depths make the centers large, with an independent choice of sign in each cluster. Their effect on the full array of prefix masses is much smaller. We give a limitation on a class of scalar gain estimates. It applies even if the best estimate in a prescribed list is chosen **after** seeing the response.

**Resolution for these responses.** A [comparison using later bits of the marker](margin-lookahead.md) gives improvement at least $`c_\beta kJ`$ throughout the family below, even with four-wise independent suffixes. The masks in this note can read only the current prefix. A [different construction](margin-cosine.md) uses a rough prediction of the accumulated masses. The [test on distance bands](margin-radial.md) concerns arbitrary circuits.

## Which estimates are tested?

Use the notation of [accumulating centers](margin-centers.md), with $`q=\lceil\ln L\rceil`$, $`J=q/L^2`$ and $`k=\lfloor q/(100\ln q)\rfloor`$. A mask assigns a fixed number $`a(d,c)\in[0,1]`$ to each prefix $`c`$ of length $`d`$. It can depend on every bit of that prefix. Define

```math
\begin{aligned}
D_a&=L^{-1}\sum_{d,c\ne h_d} a(d,c)m_{dc}^2,\qquad
U_a=L^{-1}\sum_d a(d,h_d) C_d^2,\\
T_a&=L^{-1/2}\big(\sqrt{a(d,h_d)}\sin A_d\sin C_d\big)_d,\qquad
\mathcal M=L^{-1/2}(m_{dc})_{d,c}.
\end{aligned}
```

Here $`A_d,C_d`$ are the radius and center on the exceptional path. The weight $`a`$ is used in the energies, so the corresponding multiplier on vectors is $`\sqrt a`$. All vector norms are Euclidean.

Allow a vector $`B_h(\mathcal M)`$ depending arbitrarily on the whole exceptional address $`h`$ and with Lipschitz constant at most $`C_0 q`$ in $`\mathcal M`$. This includes sums of $`O(q)`$ linear transformations of the mass array with sum of operator norms at most $`C_0 q`$, also followed by a contraction such as projection onto a Euclidean ball. No smallness at the origin is assumed.

**Claim.** Fix $`C_0,c_0\gt 0`$ and any list of at most $`L^{C_0}`$ pairs of masks and maps as above. For large $`L`$ there is a zero-tree response for which simultaneously

```math
\boxed{C_0 D_a-\frac{c_0}{q} U_a+
\operatorname{Re}\langle T_a,B_h(\mathcal M)\rangle
-c_0\|B_h(\mathcal M)\|^2\le o(J).} \tag{1}
```

The same conclusion holds using $`C_d`$ in place of $`\sin A_d\sin C_d`$. Moreover, for every **listed** mask retaining $`D_a\ge cJ`$ for any fixed $`c\gt 0`$, we have $`U_a/(qD_a)\to\infty`$ uniformly. The unmasked energies satisfy $`D\asymp kJ`$ and $`U\asymp fqD`$ for any prescribed $`f\to\infty`$ with $`f=o(\ln q)`$.

The negative terms in (1) are part of the estimate being tested. One pays for the path contribution to the exterior error by a constant times $`U_a/q`$ and for the squared correction size by a constant times $`\|B_h\|^2`$. A proof that avoids those charges, or a circuit with a different dependence on the response, is outside the claim. There is no upper bound here on the actual gain of a general circuit.

## Random positions and adjacent pairs

Take $`n=2^L-2`$, fix a small constant $`\delta\gt 0`$, and put

```math
b=8\lfloor q^3/8\rfloor,\quad
M=\left\lfloor\frac{\delta L}{kqb}\right\rfloor,\quad
g=\lceil\sqrt{qf}\rceil,\quad
t=\frac{\ln q}{f},\quad m=16\lfloor b/(16t)\rfloor .
```

Thus $`m\asymp b/t`$, $`m=o(b)`$ and $`m\gg q`$. In the middle third of the depths take $`M`$ disjoint cells of equal length $`s=\lfloor L/(8M)\rfloor`$. They can avoid any prescribed $`O(q)`$ grid points, by partitioning into cells and dropping those hit. In each cell independently choose a uniformly positioned interval of $`b`$ consecutive depths, leaving at least $`10q`$ unused at each end of the cell. Call these intervals clusters, their union $`I`$ and their total size $`N=Mb`$. Let $`P`$ consist of their interiors after deleting the first and last $`m`$ depths of each. Give $`h`$ initial bits $`01`$ and otherwise independent fair bits, independently of the positions.

Partition each cluster into consecutive pairs. Activate both depths of a pair precisely when the two bits of $`h`$ differ. Each active pair has one sibling on the left and one on the right. We may require at least $`r=m/16`$ active pairs in each of the first and last $`m`$ depths and at least $`b/16`$ in each interior. Indeed each count is a sum of independent fair indicators. The total failure probability is $`O(M e^{-c m})=o(1)`$ by the exponential bound for binomial tails.

Give $`h`$ squared mass $`x_*`$. Start with equal mass $`w`$ on each active sibling, uniform over its leaves, with the total weak mass $`1-x_*`$. Then $`w\asymp kq/L`$. In each cluster $`j`$ independently draw a fair sign $`\sigma_j`$. On the first $`r`$ active pairs of its first $`m`$ depths give the left and right siblings masses

```math
w(1+\sigma_j\eta),\quad w(1-\sigma_j\eta),\qquad \eta=\frac{g}{2r}=o(1).
```

Reverse the transfer on the last $`r`$ active pairs of its last $`m`$ depths. Keep all other masses unchanged. Every pair total is fixed, and each cluster has zero net imbalance. Realize the signed square roots by the swapping reflection. The signs of the square roots themselves can be arbitrary.

As in the [paired examples](margin-digits.md#a-family-close-to-the-limit-of-these-estimates), $`K`$ is exponentially small in $`L`$, $`E=0`$ and a weak sibling of mass $`v`$ has radius $`\kappa v`$ up to exponentially small errors, with $`\kappa=\beta^2/(4z)`$. We suppress such errors, which remain exponentially small on summation. Denote the profile before the transfers by a superscript $`0`$. Its centers are $`O(w)`$ inside clusters and zero outside. In the interior of cluster $`j`$,

```math
C_d=C_d^0+\sigma_j\kappa gw .
```

Everywhere in that cluster the change is $`O(gw)`$, and there is no change outside. Uniform subdivision gives $`D_d=O(w^2)`$ and $`\sum_d D_d\asymp Nw^2`$. Hence

```math
D\asymp Nw^2/L\asymp kJ,\qquad U\asymp g^2D\asymp fqD .
```

In particular, any partition into blocks of maximum length $`o(b)`$ still has $`H\gtrsim U`$ since all but $`o(b)`$ interior depths per cluster are covered by blocks starting inside the interior.

### Size of the change to all prefix masses

For each affected pair the mass on the path to $`h`$ changes at only its first depth. This is because the pair total is fixed. Off the path, the descendants of one affected sibling contribute at most
$`\sum_{v\ge0}2^{-v}\eta^2w^2=2\eta^2w^2`$
to the sum of squared changes. Distinct siblings have disjoint descendants. Thus, uniformly in the signs,

```math
\|\mathcal M-\mathcal M^0\|
\le C\eta w\sqrt{Mm/L}
\le C\frac{g\sqrt t}{b}\sqrt D . \tag{2}
```

The same estimate holds between opposite draws by the triangle inequality. It holds also for normalized prefix sums of phase radii since the exceptional radius is unchanged and the weak Taylor errors are exponentially small.

## Why fixed masks cannot isolate the siblings

Put $`S_R(a)=\sum_{d\in R}a(d,h_d)`$ for a set of depths $`R`$. We show that the locations and bits can be chosen so that for all masks in the list

```math
S_I(a)\le C S_P(a)+o(N/k),\qquad
L D_a/w^2\le C S_I(a)+o(N/k). \tag{3}
```

For the first bound condition on $`h`$. Except in boundary strips of length $`2b`$ at each end of a cell, the probability of coverage by $`P`$ is at least half that by $`I`$ for large $`L`$. Indeed the counts of possible starts giving the two events are $`b-2m`$ and $`b`$. The coverage probability anywhere is $`O(b/s)`$. The boundary strips therefore contribute at most $`O(Mb^2/s)=o(N/k)`$ to the expectation of $`S_I`$. Both sums are sums of independent cell contributions in $`[0,b]`$. Their deviations exceed $`N/q^2`$ with probability at most $`4\exp(-cM/q^4)`$ by the bounded difference estimate. This suffices for the list by a union bound.

For the second bound now condition only on the locations. A sibling removed at depth $`d-v`$ contributes to $`L D_a/w^2`$ at depth $`d`$ at most

```math
4\cdot 2^{-v} A_{dv},\qquad
A_{dv}=2^{-v}\sum_{u\in\{0,1\}^v} a(d,\overline h_{d-v}u),
```

where $`\overline h_{d-v}`$ flips the last bit of that prefix. We may include every possible removal in $`I`$ regardless of activation. Truncate at $`R=\lceil 4\log_2 q\rceil`$, losing at most $`O(N2^{-R})`$. For each $`0\le v\lt R`$ the depths $`d`$ with $`d-v\in I`$ but $`d\notin I`$ cost at most $`Mv`$. On the remaining deterministic depth set compare $`A_{dv}`$ with $`a(d,h_d)`$. Conditional on the bits through $`d-v-1`$, both have the same expectation, by the fair suffix of length $`v+1`$. Thus their difference is bounded by one and has conditional mean zero. Within any residue class modulo $`v+1`$ these differences form martingale differences. The sum in one class has absolute value at most $`N/q^2`$ except with probability at most $`2\exp(-cN/q^4)`$. The two concentration estimates here follow directly by bounding the conditional exponential moment of a centered variable of absolute value at most one by $`\cosh u\le e^{u^2/2}`$ at argument $`u`$ and iterating, after scaling by $`b`$ in the cell estimate.

Take a union bound over masks, offsets and residue classes. Summation with weights $`2^{-v}`$ gives the second bound in (3), since $`M+N/q^2=o(N/k)`$. Both probability estimates are unconditional after removing their respective conditioning. They hold together with the active-pair counts with probability tending to one. Fix such positions and bits.

On $`P`$ we have $`|C_d|\ge cgw`$. Thus for every choice of signs, with $`T_a^0`$ denoting the unperturbed vector,

```math
D_a+\|T_a^0\|^2\le C\frac{w^2}L S_P(a)+o(J)
\le C\frac{U_a}{g^2}+o(J). \tag{4}
```

This proves the asserted uniform divergence whenever $`D_a\ge cJ`$.

## A simultaneous bound on the path terms

For each listed map put $`B^0=B_h(\mathcal M^0)`$ and $`B=B_h(\mathcal M)`$. By (2),

```math
\|T_a\|\,\|B-B^0\|
\le C q g^2\sqrt t\,D/b
=O\!\left(\frac{f\sqrt t}{\ln q}J\right)=o(J),\qquad
\|B-B^0\|^2=o(J). \tag{5}
```

In particular the cost of replacing $`B`$ in its negative square can be bounded using $`\|B\|^2\ge\|B^0\|^2/2-\|B-B^0\|^2`$.

The remaining sign dependence has the form

```math
T_a=T_a^0+\sum_{j=1}^M\sigma_j v_j+e_a,\qquad
\|v_j\|\le Cg\sqrt{D/M},\qquad \|e_a\|=o(\sqrt J).
```

Indeed the first variations in $`A_d,C_d`$ are supported on their own clusters and are $`O(gw)`$ there. Taylor expansion of $`\sin A_d\sin C_d`$ costs $`O((gw)^2\sqrt{N/L})=o(\sqrt J)`$ in norm. The $`v_j`$ have disjoint supports. For fixed $`B^0`$, the sum of squared real coefficients $`\operatorname{Re}\langle v_j,B^0\rangle`$ is at most $`C g^2D\|B^0\|^2/M`$. The fair-sign exponential moment bound and a union bound over the list therefore allow a single choice of signs with

```math
\left|\operatorname{Re}\left\langle\sum_j\sigma_j v_j,B^0\right\rangle\right|
\le C qg\sqrt{D/M}\,\|B^0\|=o(\sqrt J)\|B^0\|
```

simultaneously. Here the failure probability per pair is at most $`2e^{-c q^2}`$, and $`M`$ grows faster than any fixed power of $`q`$.

Use (5) and absorb the terms linear in $`\|B^0\|`$ into the negative square. The left side of (1) is at most

```math
C(D_a+\|T_a^0\|^2)-c_0 U_a/q+o(J)
\le (C'/g^2-c_0/q)U_a+o(J).
```

Since $`g^2/q\to\infty`$, this proves (1). Linear centers in place of the sine product only simplify the expansion. The choices of signs can be simultaneous for both tests. The result is unchanged for convex combinations of the listed estimates.

### Charging the product directly

One can also keep a product loss for the exterior estimate. For the same response and all $`r'\ge\|B\|`$,

```math
C_0\sqrt{D_a}\,r'+|\operatorname{Re}\langle T_a,B\rangle|
-c_0\sqrt{U_a/q}\,r'-c_0 (r')^2\le o(J).
```

Indeed the sign bound and (4) give

```math
|\operatorname{Re}\langle T_a,B^0\rangle|
\le (C\sqrt{U_a}/g+o(\sqrt J))\|B^0\|.
```

Replacing $`B^0`$ by $`B`$ on the left costs $`o(J)`$ by (5). On the right we can use $`r'+\|B-B^0\|`$ and the added term is $`o(J)`$ since $`\sqrt{U_a}/g=O(\sqrt D)`$ and $`qg\sqrt t\,D/b=o(J)`$. Apply (4) also to $`\sqrt{D_a}`$. The negative product absorbs $`O(\sqrt{U_a}/g)r'`$ because $`g/\sqrt q\to\infty`$. Maximizing $`o(\sqrt J)r'-c_0(r')^2`$ gives $`o(J)`$. This still concerns only the specified charges.

## Other comparisons on the same example

The [common kernel argument](margin-digits.md#a-common-input-for-the-estimates) still applies. Mark each cluster and the next $`10q`$ depths. This set misses the grid, has size $`O(Mb)`$ and includes any given depth with probability $`O(b/s)=O(1/(kq))`$. The sum of the discarded grouped rank fractions is $`O(\delta)`$, and for any prescribed $`O(q)`$ interval rows the expected sum of discarded rank fractions is $`O(1/k)`$. By Markov's inequality it can be made $`o(1)`$ while keeping (3) and the active counts. Take $`\delta`$ sufficiently small. Neither the support nor the discarded labels depend on the transfer signs. Outside the marked set the centers are exponentially small and $`D_d=O(w^2 2^{-10q})`$. The estimates on the resulting common input are therefore unchanged in order, including $`Y\asymp f k q^3/L^3=o(J)`$.

Even before discarding intervals, at any aligned scale of length $`k_j\ge q`$ the sum of absolute center changes is $`O(Mw(g+1+b/k_j))`$ up to exponentially small errors. Whole pairs contribute total absolute imbalance $`O(gw)`$ per cluster, and each cut pair costs $`O(w)`$. Summing over the scales gives $`O(q(g+1)/b+1/q)=o(1)`$. The spread condition fails since at most $`N=o(L/q)`$ levels are occupied. This leaves open the unrestricted improvement problem.
