# Grouping scattered first differences

[Earlier zero-helper bound](margin-zero.md) · [Starting estimates](margin-small.md#starting-estimates) · [Improvement upper bound](endpoint-margin.md#how-far-below-the-threshold-can-a-circuit-go) · [Finite checks](../verification/verify_endpoint_margin.py)

The [stratified construction](margin-strata.md) improves the guarantee at zero initialization using the two estimates below.

**Theorem.** Fix $`0\lt\beta\le1/8`$, $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. With zero initialized helpers and $`O_\beta(q)`$ objective calls the worst-case joint error in the [ordinary real live model](threshold.md#the-sharp-infimum) is at most

```math
\boxed{\epsilon_*(\beta)-c_\beta\,\frac{q^4}{L^3\ln q}}
```

for sufficiently large depths. Known gates and finite borrowed dimensions are unrestricted. Every borrowed input, both critical signs, phase and leakage are included. This improves the previous general guarantee by a factor of order $`q/\ln q`$. The [extension to initialized labels](endpoint-margin.md#group-several-depths-in-each-branch) also improves the bound for small helper budgets. The upper bound on improvement remains $`O_\beta(q/L^2)`$.

A label can carry several widely separated depths. At each selected depth a truncated code for the current prefix is compared with the whole code of the exceptional marker. The code suppresses the contribution from prefixes that contain that marker. A second comparison on **the same label** pays for the residual. The cost of the large code coefficients limits how many depths fit in a group.

## A grid for the moving window

First consider the [sustained imbalance example](margin-zero.md#a-test-beyond-the-two-promises) with $`r_0=\lceil C_0 q\rceil`$, allowing its window to start anywhere with the same masses. Take a grid of depths with spacing $`\lfloor L/(20(C_0+1)q)\rfloor`$, including the first and last depths. It has $`m_g=O(q)`$ points and hits any window of length the largest even integer at most $`L/(8r_0)`$ for large $`L`$. Use the [one-level mass words](margin-zero.md#two-columns-for-one-level) at those points at times $`\kappa/m_g`$.

The [quadratic form argument](margin-zero.md#keep-the-gain-as-a-quadratic-form) with scalar weights gives additional gain $`c\kappa\sum_{\rm grid} D_d/m_g`$ after the earlier comparisons, up to the same absorbable starting costs. Every point has nonnegative leading gain, and the squared total displacement costs $`O(\kappa^2(K+\sum_{\rm grid} D_d/m_g))`$. One hit gives $`D_d\ge w_d^2\gtrsim q^2/L^2`$, hence order $`q/L^2`$ improvement on the example regardless of the bits of $`h`$. This addition is safe on all responses. An arbitrary scattered set of $`\Theta(L/q)`$ levels can miss the whole grid.

## Parameters and starting point

Use the notation of [the two earlier comparisons](margin-small.md#keep-both-margins) with the $`2L`$-bit padding, cutoff $`\lambda=L^{-4}`$ and zero initialization. In concentration the ideal endpoint estimates leave a critical gain $`c(K+E+Y)-C\lambda`$, a fixed complementary gap and action errors at most $`C\sqrt{K+E+\lambda+Y}`$, where

```math
Y\asymp\frac qL\sigma^2+\frac{q^2}L D_b,\quad
D_b\ge\frac cL\sum_{d=1}^L w_d^2,\quad
|\phi_h|^2\le C\sigma^2.
```

Here $`w_d`$ is the squared response mass in the sibling of the depth-$`d`$ prefix of the exceptional marker $`h`$. The siblings partition the other markers, so $`\sum w_d\ge3/4`$. The last estimate follows from the repeated singleton coordinates $`\sin\alpha_h\sin\phi_h/\sqrt{2L}`$, since $`\alpha_h`$ is bounded away from zero and $`|\phi_h|\le1.6`$. Reserve fixed fractions of all earlier margins for implementation errors as in that proof.

Set

```math
k=\left\lfloor\frac{q}{100\ln q}\right\rfloor,\quad
\theta=q^{-4},\quad R=2\theta^{-k},\quad
T=q^6/L,\qquad t=1/L .
```

In particular $`R=O(L^{.04})`$, $`TR^2=o(1)`$ and $`T\theta^2=t/q^2`$. Only the original $`L`$ depths are grouped. Use $`p`$ labels with $`p`$ the least power of two at least $`L/k`$, padding the $`pk`$ slots with dummy depths. There will be $`r=\lceil C_1q\rceil`$ rows, each with its own partition of the slots into groups of size $`k`$ and its own basis change on the borrowed register. No group or row depends on the response.

## Two comparisons in a group

In one group put the real depths in increasing order $`d_1,\ldots,d_m`$, $`m\le k`$. Index coordinates by $`(j,c)`$ for prefixes $`c`$ of length $`d_j`$. Put

```math
g_i^G=\frac1{\sqrt k}\sum_{j=1}^m e_{j,c_{d_j}(i)},\qquad
v_G=\sum_i \sin\alpha_i\sin\phi_i\,g_i^G,\qquad V_G=\|v_G\|^2 .
```

All these vectors use the original order of the entire list to define phases. Empty groups have zero comparisons.

**Local prefix comparison.** The [prefix construction](endpoint-prefix.md#a-linear-moment-on-each-interval) works with output vectors $`g_i^G`$ and right vector $`\sum_i\alpha_i\phi_i g_i^G`$. The interval proof is coordinatewise, and each vector $`g_i^G`$ has norm at most one. For the [internal sign calculation](endpoint-prefix.md#realize-the-normalized-column) keep both Clifford arguments on the full $`L`$ bits, changing only the factor $`B_\ell(g_i)`$ to $`B_\ell(g_i^G)`$. Thus the divisor is $`O(L)`$. The unscaled skew $`F_G`$ has

```math
\|F_G\|\le C(\sqrt{V_G}+\sqrt K),\qquad
s\,b_s^\dagger\mathrm i F_G b_s\succeq(cV_G-CK)I . \tag{1}
```

Use the physical response $`\widehat u`$ across the high path. As in the prefix proof the difference from the padded dominant-bin response $`u`$ is bounded by $`\sqrt K`$ and $`\|\widehat u^2-u^2\|_1\le K`$. These estimates and the fixed normalization of the output vectors justify the same error bounds uniformly in the group.

**Digit comparison.** Write $`h_j'=c_{d_j}(h)`$. Let $`b_d(i)`$ be bit $`d`$ in the $`L`$-bit index and define

```math
A_j(c)=\sum_{l\le j}\theta^{l-1} b_{d_l}(c),\quad
H=\sum_{l\le m}\theta^{l-1} b_{d_l}(h),\quad
s_{jc}=\theta^{1-j}(A_j(c)-H).
```

The absolute values of $`s_{jc}`$ and the two constituent scaled codes are at most $`R`$. On $`c=h_j'`$ the bound is $`\theta/(1-\theta)`$, and on its sibling the magnitude is at least $`1-\theta/(1-\theta)\ge1/2`$. Bits before $`d_j`$ agree for that sibling. Other prefixes may have either code sign.

Let $`m_{jc}=\sum_{i:c_{d_j}(i)=c}x_i`$, $`x_i=u_i^2`$, and put

```math
b_{jc}=s_{jc}\operatorname{sgn}(c-h_j')m_{jc}/\sqrt k,\qquad
P_G=\|b\|^2\ge \frac1{4k}\sum_{d\in G} w_d^2 .
```

Write $`S`$ for the diagonal matrix of $`s_{jc}`$. We construct an unscaled real skew $`J_G`$, including a possible spectator on a spare label, such that

```math
\begin{aligned}
\|J_G\|&\le C(R\sqrt{P_G}+R^2 K),\\
s\,b_s^\dagger\mathrm iJ_G b_s
&\succeq\big[cP_G-C\theta^2(V_G+|\phi_h|^2)-CR^2K\big]I .
\end{aligned}\tag{2}
```

Its global norm and implementation divisor are $`O_\beta(R^2)`$.

### Symmetry and the exceptional prefix

Use the [symmetric exterior form](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations) at small **fixed** tolerance $`\eta`$, padding its dimension by zeros as needed. Denote it by $`M`$, with scalar part $`\gamma (z\cdot b)I`$, $`\gamma\ge .9`$, and error at most $`\eta\|z\|\|b\|`$ for real arguments $`z,b`$. It factors into a fixed number of products $`A_\ell(z)B_\ell(b)`$ with bounded coefficients. Each value on real arguments is real symmetric.

First use ideal coefficients. Form a marker column with adjoint entries

```math
(D^\dagger)_i=u_i M(Sg_i^G,b).
```

Use the [shifted phase columns](margin-levels.md#columns-for-the-critical-phase) on the same list, with

```math
N=D^\dagger C_I,\quad B^\dagger=D^\dagger/\alpha_0+.06NP^\dagger,\qquad
J_G=BZ^\dagger-ZB^\dagger .
```

The phase column $`P`$ here is distinct from the scalar $`P_G`$. Approximate $`P^\dagger y`$ by $`I`$ and $`Z^\dagger y`$ by $`(e^{\mathrm i\phi_h}+.06)I`$. The errors are $`O(\sqrt K)`$, multiplied by $`O(R\sqrt{P_G})`$ in this test. The ideal projected term, apart from the positive normalization $`2/N_0^2`$, is

```math
M(Sz,b),\qquad z=\sum_i t_i g_i^G,\qquad
t_i=\frac{u_i r_i\cos\alpha_i}{\alpha_0}
       [\sin(\phi_i-\phi_h)+.06\sin\phi_i]-.06x_i\sin\phi_h .
```

Indeed the scalar imaginary part can be taken before applying the real symmetric form. This step eliminates the real component even on prefixes carrying most of the mass. Conjugation handles the other sign.

Off $`h`$, the first coefficient is $`x_i+O(x_i^2)`$. The [shifted sine inequality](margin-levels.md#how-a-signed-weight-improves-both-directions) gives $`\operatorname{sgn}(i-h)t_i\ge c x_i-C x_i^2`$ there, and $`|t_i|\le C x_i`$. Consequently

```math
(Sz)\cdot b\ge c P_G-C R^2K,\qquad
\|(Sz)_{\rm off}\|\le C\sqrt{P_G}
```

where off omits $`h_j'`$ at each depth. In the first estimate the other code sign disappears on squaring, and summing the Taylor errors costs at most $`CR^2\sum_{i\ne h}x_i^2`$ after division by $`k`$.

For all markers together,

```math
\sum_i\left|t_i-1.06\,\alpha_0^{-2}\sin\alpha_i\sin\phi_i\right|
\le C(K+|\phi_h|).
```

Indeed at zero shift the two sine terms add to $`1.06\sin\phi_i`$. Off $`h`$ use $`\sin\alpha_i=\alpha_0^2 x_i+O(x_i^2)`$ and bound the change from the shift by $`C x_i|\phi_h|`$. At $`h`$ all terms are $`O(|\phi_h|)`$. Hence $`\|(Sz)_{\rm on}\|\le C\theta(\sqrt{V_G}+K+|\phi_h|)`$. Choose $`\eta`$ sufficiently small and apply the squared triangle and product inequalities to $`\eta\|Sz\|\sqrt{P_G}`$. This proves the leading lower estimate in (2). In particular the exceptional marker can lie far from the phase midpoint.

### The two sides of the column

Use $`D`$ in column orientation. Symmetry permits $`A_\ell(Sg_i^G)`$ at the marker end and $`B_\ell(b)`$ at the internal end. Only the internal end can freely use transformations determined by $`h`$. Both ends require only a bounded number of terms.

- At the marker end split $`s_{jc}`$ into its two displayed terms. The first term and the multiplier $`\theta^{1-j}`$ of the second give known marker tags of norm at most $`R`$. Implement the scalar $`H`$ on the internal side by the [polynomial selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) on the candidate codes. This is a scalar times identity with error $`O(K)`$ because all candidate codes are bounded by two. It can multiply a whole column. There is no individual lookup of $`h`$ at a free marker index.
- On the internal side $`b/R`$ is a diagonal contraction of $`\sum_i x_i g_i^G`$. Its diagonal entries on $`(j,c)`$ are $`s_{jc}\operatorname{sgn}(c-h_j')/R`$. For each candidate $`h`$ express this contraction as the average of two orthogonals after doubling the prefix dimension. On each coordinate and a spare coordinate use rotations of opposite angles with the specified cosine. Pad all vectors by zero there. By [exterior covariance](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker), the right factor on a transformed vector is obtained by sandwiching the creation or annihilation map between the two appropriate exterior transformations. Apply a polynomial selector to each transformation separately. The sector splits use only a constant number of blocks, even after doubling, since the chosen occupation fraction stays fixed. The untransformed linear sum uses the squared physical weights. Its error is $`O(K)`$ before scaling, so each right factor has error $`O(RK)`$.

Use disjoint registers for the auxiliary Clifford operations. All estimates hold on entire registers. In changing the endpoint list to $`\widehat u`$, the column error is $`O(R\sqrt{P_G K}+R^2 K)`$ including the selectors. This follows by summing squared block norms for the list change and using the fixed number of factors for the remaining errors. The common phase columns on the physical list retain their $`O(\sqrt K)`$ action estimates by the same list bounds. The physical column $`B`$ therefore has norm at most $`C(R\sqrt{P_G}+R^2 K)`$. The anchor change costs at most this bound times $`C\sqrt K`$. The spectator misses the root and the markers and obeys the same norm estimate. Absorb $`CR\sqrt{P_G K}`$ into an arbitrarily small fraction of $`P_G`$ and a fixed multiple of $`R^2 K`$. This completes (2).

## Keep both comparisons on the same input

For each group put

```math
W_G=tV_G+T P_G,\qquad Q_G=t F_G+T J_G .
```

From (1), (2), $`T\theta^2=t/q^2`$ and $`|\phi_h|^2\le C\sigma^2`$, for large $`L`$,

```math
s\,b_s^\dagger\mathrm i Q_G b_s\succeq
[cW_G-C(K+Y)]I .
```

Both scaled summands have norm $`O(\sqrt{W_G+K})`$ in concentration by $`TR^2=o(1)`$. These statements are per group, before any averaging.

Run a word for $`Q_G`$ at time $`u_0=\kappa/r`$ with $`\kappa`$ a small fixed constant. Use the [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) for the first term and the [two-column word](margin-zero.md#implementation-with-no-prepared-label) for the second. The divisors times $`t,T`$ are bounded because $`t L=1`$ and $`T R^2=o(1)`$. The ideal word is

```math
I-u_0 Q_G+O(u_0^2(W_G+K)).
```

In fact the remainder uses the norms of the scaled active columns, bounded above in (1) by the prefix column estimate and after (2) by the estimate on $`B`$. The cross term obeys the same bound. On the full response domain the displacement is $`O(u_0)`$. The physical substitution cost per word is $`O(u_0 m_H(1-m_H))`$, with $`m_H`$ the total physical squared response on the high path. This uses the rotation angles including the divisors and the subtraction of identity in the conjugations. A fixed template with common divisors works in direct sum over all labels. Group choices affect only known gates. The data labels for compressed columns and spectators are reused and the objective has one common port. Each row costs a bounded number of calls.

Write $`[W]_l`$ for the label diagonal of group values in row $`l`$, with identities on all other borrowed factors. Conjugate the rows by known orthogonals $`U_l`$ on borrowed space, and set

```math
h_\xi=\left\langle\xi,\frac1r\sum_l U_l^T[W]_l U_l\,\xi\right\rangle,\qquad
\Xi'=K+E+\lambda+Y
```

for any unit borrowed input $`\xi`$. As in the [quadratic form estimate](margin-zero.md#keep-the-gain-as-a-quadratic-form), the ideal product and its adjoint displace a unit data vector tensored with $`\xi`$ by at most $`C\kappa\sqrt{h_\xi+K}`$. Indeed the individual action costs are bounded by $`Cu_0\sqrt{K+\langle\xi,U_l^T[W]_l U_l\xi\rangle}`$. Sum and apply Cauchy–Schwarz. Matrix elements of the product remainder after the linear term cost $`O(\kappa^2(h_\xi+K))`$, using the first and last displacements on opposite sides with the intervening unitary product. The direct-sum remainders satisfy the same bound after summation. The argument allows different partitions in different rows.

In the signed test the linear gain has the additional positive factor $`\cos A_*`$. Replacing the endpoint actions costs $`O(\kappa(\sqrt{\Xi'(h_\xi+K)}+\Xi'))`$. Completing a square against a fixed fraction of the complementary gap costs $`O(\kappa^2(h_\xi+\Xi'))`$. Pay a small fraction of $`\kappa h_\xi`$ and $`O(\kappa\Xi')`$ for the mixed term. The substitutions sum to $`O(\kappa K)`$ in concentration. Taking $`\kappa`$ small enough after fixing the starting estimates leaves, on each critical space after square completion,

```math
c(K+E+Y+h_\xi)-C\lambda . \tag{3}
```

The complement retains fixed slack and outside concentration the total added cost is $`O(\kappa)`$ against fixed slack. As in the earlier comparison, reserve the physical substitution costs until [conversion to chord error](endpoint-rate.md#convert-the-margin-to-error), allowing for the fixed conversion factors.

## Cover arbitrary sets of depths

Put $`s_0=\lceil p/q\rceil`$. We can fix $`r`$ partitions so that **every** set of $`s_0`$ depths meets at least $`r s_0/4`$ distinct pairs of a row and a label. To see this, partition by independent uniform permutations of the $`pk`$ slots. For a fixed set, the probability in a row of hitting at most $`a=\lfloor s_0/2\rfloor`$ groups is at most

```math
\binom p a (a/p)^{s_0}\le \exp[-c s_0\ln q] .
```

Sampling without replacement gives the power bound. If the stated total fails, at least half the rows are bad. The union bound costs at most $`2^r\binom L{s_0}`$ times the preceding probability to power $`r/2`$, which tends to zero since $`L/s_0\le kq`$.

For each such set let $`\Pi_l`$ be the projector onto hit labels in row $`l`$. We may arrange simultaneously that

```math
\frac1r\sum_l U_l^T\Pi_l U_l\succeq\frac{s_0}{8p}I .
```

Indeed the [Haar bound (1)](margin-zero.md#mixing-the-borrowed-labels) for these varying projectors gives deviation $`C(\sqrt\mu+1)`$ from scalar $`\mu=\sum_l\operatorname{tr}(\Pi_l)/\dim\ge r s_0/(4p)`$. Its proof multiplies the centered moment bounds, adding the normalized second moments, with common norm bound one. Choose $`C_1`$ large enough that this deviation is at most half the mean. Tensor with a sufficiently large identity before choosing the orthogonals so the exponential failure probability covers the finite list of sets. All these choices precede the objective.

If the largest $`s_0`$ masses $`w_d`$ sum to at least $`1/2`$, then

```math
Y\ge c\frac{q^2}{L^2s_0}\ge c'\frac{kq^3}{L^3}.
```

Otherwise the remaining mass is at least $`1/4`$. Every one of the top $`s_0`$ levels has $`w_d\ge1/(4L)`$. Use them as the set in the projector estimate. Each hit group has $`P_G\ge1/(64k L^2)`$, so

```math
h_\xi\ge c\frac{T}{q k L^2}=c\frac{q^5}{k L^3}\ge c\frac{k q^3}{L^3} .
```

Thus (3) proves the theorem, since $`k\asymp q/\ln q`$ and $`\lambda`$ is smaller. The grid addition is optional. No efficient gate synthesis or practical size for the borrowed space is claimed.

The sufficient bounds still lose a factor of order $`L\ln q/q^3`$ relative to the improvement upper bound. In this construction $`R`$ grows exponentially in $`k\ln q`$ and both the squared displacement and the implementation have to fit the budget $`TR^2=O(1)`$. This cost is specific to the construction. The [longer block comparison](margin-centers.md), [interval comparison](margin-blocks.md) and [redistribution test](margin-tilt.md) give independent information about the remaining gap.

## A family close to the limit of these estimates

The following profiles evade the grid, the spread and interval conditions, the small-$`\sigma`$ condition and the [additional sibling condition](margin-zero.md#a-test-beyond-the-two-promises). They nearly exhaust the **positive lower estimate** (3), even with the other nonnegative terms added. The [address comparison](margin-predict.md) gives a different circuit that succeeds on these profiles. The example can be chosen after all the comparisons have been fixed, as is allowed in a worst-case test.

Fix the constants in the circuits, and let $`f=f(q)`$ tend to infinity arbitrarily slowly with $`1\le f\le\sqrt q`$. Take $`n=2^L-2`$ and use the zero tree. Choose

```math
M=\left\lfloor\frac{\delta L}{k q^2}\right\rfloor,\qquad
a=2\lfloor q/8\rfloor,\qquad g=\lceil\sqrt{q f}\rceil ,
```

where $`\delta\gt0`$ is sufficiently small and fixed. Use $`M`$ distinct aligned blocks of length $`32q`$ inside the middle third of the depths. Exclude blocks containing any of the $`O(q)`$ grid points. There remain $`\Theta(L/q)`$ choices, since $`q^2=o(L)`$. Within each chosen block take $`a`$ consecutive depths inside one length-$`q`$ subblock near the middle, leaving at least $`10q`$ unused depths at either end of the large block. Let $`S`$ be the union of the chosen large blocks.

Give squared mass $`x_*`$ to a marker $`h`$ beginning with bits $`01`$. Give every selected sibling mass $`w=(1-x_*)/(M a)\asymp kq/L`$, uniform over its leaves. In each cluster prescribe the bits of $`h`$ so the first $`g`$ siblings are on the left, the last $`g`$ on the right, and the intervening even number alternate. Here $`g=o(q)`$. The net imbalance in each cluster vanishes up to exponentially small errors. All subtrees are strictly inside the marker range. As in the [original window](margin-zero.md#a-concentrated-family-that-exhausts-the-estimate), signed square roots are realized by a swapping reflection, $`E=0`$, $`K`$ is exponentially small and each selected phase radius is $`\beta^2 w/(4z)`$ up to exponentially small error.

The phase center along the path of $`h`$ has magnitude comparable to $`gw`$ throughout the alternating part of each cluster. It is $`O(gw)`$ everywhere and exponentially small outside the clusters. The radius stays between $`\alpha_h`$ and $`1.6`$. By geometric decay under uniform subdivision $`D_d=O(w^2)`$, $`\sum_d D_d=O(M q w^2)`$ and $`D_d=O(w^2 2^{-10q})`$ outside $`S`$. Consequently, including the padding,

```math
D_b\asymp \frac{k q}{L^2},\qquad
\sigma^2\asymp\frac{M q}{L} g^2 w^2\asymp f q D_b,\qquad
Y\asymp\frac{f k q^3}{L^3}.
```

The added singleton terms are exponentially small. Thus $`\sigma^2=o(1/L)`$, but both $`\sigma^2/(q/L^2)`$ and $`\sigma^2/(qD_b)`$ diverge. Spread fails since $`M q=o(L/q)`$. At every [aligned scale](margin-blocks.md#the-condition-on-blocks) only whole clusters are included, so even the sum of all absolute changes of center over all those blocks is exponentially small.

### A common input for the estimates

In each grouped row discard every label meeting $`S`$. The sum of the rank fractions of these projectors over all rows is at most

```math
r |S|/p=O(\delta).
```

This holds for every partition. For the original one-depth mixing the analogous cost is $`O(q|S|/L)=O(\delta/k)`$.

We can also include any fixed $`O(q)`$ rows of interval comparisons with arbitrary predetermined pairs of endpoint depths and label multiplicities. In each row discard the labels with either endpoint in $`S`$. Choose the $`M`$ blocks uniformly without replacement from the eligible blocks. Each depth belongs to $`S`$ with probability at most $`C M q/L`$, so the expected total discarded rank fraction over the interval rows is $`O(M q^2/L)=O(\delta/k)`$. Fix a choice no worse than the expectation. This argument includes shifts of the aligned partitions and different weights on the scales.

Choose $`\delta`$ so the sum of all rank fractions is below one for large $`L`$. After **any** of the known changes of basis, including extensions by identity to common registers, the discarded projectors have a common unit kernel vector $`\xi`$. On this input, every retained group has

```math
V_G=O(w^2 2^{-10q})+O(e^{-cL}),\qquad
P_G\le C R^2 w^2 2^{-10q}.
```

Indeed its on-path centers are exponentially small and its off-path squared masses satisfy the bound outside $`S`$. The grid and one-depth mass terms are $`O(w^2 2^{-10q})`$, the one-depth sibling weight is zero, and the interval gains are $`O(w^2 2^{-10q})`$ plus exponentially small terms since neither endpoint cuts a cluster. Using $`R=O(L^{.04})`$, all these terms and $`h_\xi`$ in (3) are $`o(kq^3/L^3)`$.

Thus the positive estimate including $`Y`$ is of order $`f k q^3/L^3`$, still $`o(q/L^2)`$. Taking $`f=1`$ instead exhausts the order of (3) exactly, but then the additional sibling condition can hold. The calculation concerns the explicit terms in the estimates. It gives no upper bound on the actual improvement of a circuit. Indeed [accumulating centers inside short blocks](margin-centers.md) attains order $`q/L^2`$ on this family.
