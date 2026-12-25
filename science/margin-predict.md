# When the exceptional address predicts a long imbalance

[Grouped comparison](margin-digits.md) · [Accumulating centers](margin-centers.md) · [General bounds](endpoint-margin.md) · [Checks](../verification/verify_endpoint_margin.py)

The [length-$`q^3`$ example](margin-centers.md#spending-some-of-the-mass-gain-on-longer-blocks) admits improvement **larger** than $`J=q/L^2`$. Here $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. Even allowing a separate reversal of left and right in each cluster, one circuit ensures improvement at least

```math
c_\beta\sqrt q\,gD,\qquad
D=L^{-1}\sum_{d=1}^L D_d\asymp kJ,\qquad
g=\lceil\sqrt{q f}\rceil,\quad 1\le f\le\sqrt q.
```

In particular this family cannot prove a smaller upper bound on the general improvement. The construction requires no knowledge of the locations, orientations or $`g`$. If $`g`$ is prescribed, the same argument gives $`c_\beta g^2D`$. The claims concern the specified zero-tree responses. We do not claim these rates are best possible on that family.

Use the same [model and starting estimates](margin-small.md#starting-estimates) with zero initialized helpers, $`O_\beta(q)`$ objective calls, arbitrary finite borrowed space and joint operator error. Write $`h_d`$ for the prefix of $`h`$ of length $`d`$, $`\bar h_d`$ for its sibling, $`w_d`$ for that sibling's mass, $`C_d`$ for the phase center of $`h_d`$ and $`A_d`$ for its radius. All depths here are unpadded.

## Read the orientation from the address

For a candidate address take the most recent pair of consecutive equal bits ending at or before depth $`d`$. Put $`p_d=+1`$ for a pair of ones, $`-1`$ for zeros and $`0`$ when there is no pair. This sign records the direction of motion of the center, since removing a left sibling increases the center. Use the right vector

```math
b_{dc}=\mathbf1_{c=h_d}\,p_d(h)\, w_d/\sqrt L .
```

This is a known signed partial permutation of the prefix mass vector for each candidate. Apply it on the internal side by [orthogonal dilation and exterior covariance](margin-centers.md#a-bounded-linear-transformation-of-the-masses). There is no address oracle. On the marker side keep the full vectors $`g_i`$.

Let $`b_0`$ denote the stretch length, $`b_0\asymp q^3`$. Each cluster has $`a=2\lfloor b_0/8\rfloor`$ consecutive occupied depths with common sibling mass $`w`$, the first $`g`$ on one side, the last $`g`$ on the other, and alternating in between. In the first run the address bits are equal. Throughout the intervening segment the most recent equal pair has the sign of that first run, even if the first alternating bit extends it. After reversal of the cluster both signs change. Up to exponentially small radius errors, the running imbalance in this segment has magnitude between $`g-1`$ and $`g+1`$ times a single sibling radius. Thus $`p_d C_d\ge c g w`$ there. Outside the intervening segment the absolute center within this cluster is $`O(gw)`$. The possible adverse contribution from the two end runs is $`O(g^2w^2)`$ before division by $`L`$, compared with a positive contribution of order $`a g w^2`$. Since $`g=o(a)`$, the sign and size persist. This reasoning works also for the shorter cluster lengths of orders $`q`$ and $`q^2`$.

More explicitly, put $`v'=\sum_i u_i\operatorname{Im}(y_i)g_i`$. By the unshifted [root test](margin-centers.md#a-small-column-with-a-large-divisor),

```math
\sqrt L\,v'_{d,h_d}=\alpha_0^{-1}\sin A_d\sin C_d+O(K+|\phi_h|).
```

In these examples $`K`$ and $`|\phi_h|`$ are exponentially small. The radii $`A_d`$ lie in $`[\alpha_h,1.6]`$, with $`\alpha_h`$ bounded below. The preceding sign argument and uniform subdivision of the siblings give

```math
v'\cdot b\ge c g D,\qquad
\|v'\|^2\le Cg^2D,\qquad \|b\|^2\le D .
```

Indeed each sibling contributes $`w^2`$ at its own depth and at most another $`w^2`$ over later subdivisions. Off the path the squared sine norm is $`O(D)`$. On the path the centers outside the clusters are exponentially small.

Use the real symmetric exterior comparison at sufficiently small **fixed** tolerance. Its projected loss is at most $`\eta\|v'\|\|b\|\le C\eta gD`$. Symmetry cancels the real component and the opposite critical sign follows by conjugation. The resulting reference skew $`G`$ therefore has norm at most $`C\sqrt D`$ and signed compression at least $`c gD`$ up to exponentially small terms, including the list and anchor errors.

## Repeat the correction

For a fixed candidate, the selected siblings are disjoint. Their physical masses sum to at most one on any response. Thus $`\|b\|\le1/\sqrt L`$ globally for the reference vector, and replacing the squared list costs at most $`K/\sqrt L`$. Use $`m=\lfloor\sqrt q\rfloor`$ repetitions, or $`m=g`$ when specified. For large $`L`$, $`m\le q`$ and $`L^{-1/2}\le m^{-2}`$. The [protected selector calculation](margin-centers.md#a-phase-that-also-protects-the-selectors) applies with $`m`$ replacing the repetition count, since the transformation is a contraction and the reference column has the required uniform norm. The [repeated product](margin-centers.md#bound-all-repetitions) at strength $`\rho`$ is

```math
I-2m\rho G+O(\rho^2 m^2\|G\|^2+\rho e),\qquad e\le CK^2
```

in concentration. For the exact examples one can also telescope the selector errors directly because $`K`$ is exponentially small and $`m_H=1`$.

The linear signed gain is at least $`c\rho m g D`$ including the positive endpoint factor. The word remainder and complementary square cost $`O(\rho^2m^2D)`$ plus exponentially small terms. Endpoint replacement costs $`O(\rho m\sqrt{D\Xi}+\rho\Xi)`$ where $`\Xi=K+E+L^{-4}`$ and $`E=0`$. Thus $`m\le g`$ and a sufficiently small fixed $`\rho`$ leave order $`m gD`$ after [conversion to joint error](endpoint-rate.md#convert-the-margin-to-error). The cutoff loss is negligible. This proves the stated improvement uniformly over the prescribed family.

## A second test using only known prefixes

A different circuit can use any fixed rule that, given a parent prefix, predicts the next bit. Keep just the child where the prediction fails. This choice is made for **every parent**, independently of $`h`$. More generally let $`0\le M_{dc}\le1`$ be any fixed array. Set

```math
D_M=L^{-1}\sum_{d,c\ne h_d} M_{dc}m_{dc}^2,\qquad
U_M=L^{-1}\sum_d M_{d,h_d}(C_d^2+|\phi_h|^2).
```

A sufficient condition for improvement at least $`cD_M`$ is $`D_M\ge c_0 J`$ and $`U_M\le C_0 qD_M`$ in concentration, with fixed positive $`c_0,C_0`$. Use the [off-path comparison](margin-centers.md#gain-and-error) with both the marker features and the off-path right vector multiplied coordinatewise by $`\sqrt{M_{dc}}`$. The marker transformation is known in advance. The right norm squared is $`D_M`$, the projected scalar is at least $`cD_M-CK`$, and the projected left norm squared is at most $`C(D_M+U_M+K)`$ by the shifted sine estimates. Taking a sufficiently large fixed multiple of $`q`$ exterior rows makes their average error an arbitrarily small multiple of $`D_M`$ plus $`O(K)`$. The row norms are $`O(\sqrt{D_M}+\sqrt K)`$. At small fixed total strength the [same signed test and square completion](margin-centers.md#one-circuit) cost $`O(\kappa^2(D_M+K))`$ and $`O(\kappa\Xi)`$ after absorbing the mixed term. This proves the sufficient condition, with fixed slack outside concentration. When $`U_M=O(D_M)`$, only a fixed number of additional rows is needed.

For instance predict the bit from two positions earlier, taking zero mask on the first two levels. The rule predicts correctly on constant or alternating strings except within two positions of a transition. When it is correct at $`h`$, the sibling is retained. Thus $`D_M\asymp D`$ on the displayed clusters, and $`U_M/D_M=O(g^2/a)`$ up to exponentially small terms since the centers outside the clusters are negligible. This handles even the shortest clusters and is independent of their orientation. Both constructions exploit properties of these examples. A general mass profile need have no such relation between its address and its phase motion.

See [hidden signs](margin-hidden.md) for a family limiting both kinds of estimates and [reading past the current prefix](margin-lookahead.md) for a circuit that succeeds there.
