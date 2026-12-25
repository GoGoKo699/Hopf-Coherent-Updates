# Zero initialized helpers below the threshold

[Improvement bounds](endpoint-margin.md) · [Starting circuit](margin-small.md) · [Level comparisons](margin-levels.md) · [Finite checks](../verification/verify_endpoint_margin.py)

Fix $`0\lt\beta\le1/8`$ in the [ordinary real live model](threshold.md#the-sharp-infimum), $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. Use zero initialized helpers, arbitrary known gates and finite borrowed registers. Count all objective calls and test joint operator error with phase on every input.

**Stronger guarantee.** [Grouping scattered depths](margin-digits.md) improves the general guarantee to order at least $`q^4/(L^3\ln q)`$ and handles the [moving window](margin-digits.md#a-grid-for-the-moving-window) at order $`q/L^2`$. [Comparing two endpoints](margin-blocks.md) and [tracking centers inside blocks](margin-centers.md) treat additional scattered profiles at that order. The [redistribution test](margin-tilt.md) gives a necessary condition on circuits at equality. The original estimates below are used in these arguments.

**One depth per borrowed label.** At $`O_\beta(q)`$ calls, every signed old tree admits error at most

```math
\boxed{\epsilon_*(\beta)-c_\beta q^3/L^3.}
```

This gains another factor $`q`$ over [repeated prefix and sibling comparisons](margin-small.md). The [upper bound](endpoint-margin.md#how-far-below-the-threshold-can-a-circuit-go) on the improvement is $`O_\beta(q/L^2)`$. For this guarantee the ratio is $`L/q^2`$.

**Sharp result with a promise.** A separate circuit gives improvement of order $`q/L^2`$ under the spread condition below for a sufficiently small fixed positive spread constant. This includes the entire [family of centers, middle positions and signs](live-law.md#centers-and-scales) used to prove the upper bound at zero tilt. The spread circuit requires this promise. A [different comparison](#a-different-circuit-succeeds-on-the-concentrated-example) achieves the same rate for small prefix sine norm, including some concentrated examples. The rate is [sharp even on the intersection](#sharpness-even-when-both-conditions-hold).

## Which levels carry the mass?

Use the [starting estimates](margin-small.md#starting-estimates) at zero initialization and cutoff $`\lambda=L^{-4}`$. In concentration write $`u`$ for the dominant-bin list padded by zeros on the high path, $`x_i=u_i^2`$, $`h`$ for its exceptional index and $`K=1-\sum_i x_i+(x_h-x_*)^2+\sum_{i\ne h}x_i^2`$. The physical list $`\widehat u=\rho_H`$ obeys

```math
\|\widehat u-u\|\le\sqrt K,\qquad
\|\widehat u^2-u^2\|_1\le K .
```

Use $`L`$ bits for the high-path positions. For depth $`d`$ and prefix $`c`$ put $`m_{dc}=\sum_{i:c_d(i)=c}x_i`$ and $`h_d=c_d(h)`$. Write $`\bar h_d`$ for its sibling. Set

```math
w_d=m_{d,\bar h_d},\qquad D_d=\sum_{c\ne h_d}m_{dc}^2 .
```

Then $`D_d\ge w_d^2`$ and $`\sum_d w_d=\sum_i x_i-x_h\ge 3/4`$ for small $`K`$. Each other marker first differs from $`h`$ at just one depth. Write $`w_{(j)}`$ for the decreasing rearrangement.

For a fixed spread constant $`a\gt0`$ (local to this proof) and $`k=\lceil L/q\rceil`$, the **spread condition** is

```math
\sum_{j\gt k} w_{(j)}\ge a .
```

Impose it only in concentration. Constants for the promised construction can depend on $`a`$. A sufficiently small absolute $`a`$ covers the upper-bound example. No circuit receives $`h,u,w`$ or these tests.

Use $`p`$ equal-dimensional depth blocks, where $`p`$ is the least power of two at least $`L`$. Pad unused labels by zeros. This register is borrowed. Repeat a direct sum of level comparisons in $`r=\lceil C_0q\rceil`$ different known bases. Each repetition uses one common objective port and a bounded number of calls.

## Mixing the borrowed labels

Write $`\tau`$ for normalized trace. For real matrices $`F`$ on a register of dimension $`B`$, choose independent Haar orthogonals $`U_l`$, $`1\le l\le r`$. With failure probability at most $`C e^{-c B}`$ for each fixed $`F`$,

```math
\left\|\sum_l U_l^T F U_l-r\tau(F)I\right\|
\le C\left(\sqrt{r\tau(F^\dagger F)}+\|F\|\right). \tag{1}
```

For symmetric $`F`$ put $`F_0=F-\tau(F)I`$. A uniform unit vector $`\xi`$ times an independent chi radius $`R`$ in dimension $`B`$ is a standard Gaussian $`g`$. Since $`\mathbb E R^2=B`$, Jensen's inequality followed by Gaussian integration gives

```math
\mathbb E e^{t\xi^T F_0\xi}
\le\mathbb E e^{(t/B)g^T F_0g}
=\det(I-2tF_0/B)^{-1/2}
\le e^{C t^2\tau(F^2)/B}
```

for $`|t|\le B/(8\|F\|)`$, by expanding the logarithm and cancelling its linear term. For a skew matrix $`F`$, test on a random orthonormal pair $`\xi,\zeta`$. Take independent standard Gaussians $`g=R\xi`$ and $`h'=N\xi+R'\zeta`$ by orthogonalization, with independent lengths $`R,R'`$ in dimensions $`B,B-1`$ and independent standard normal $`N`$. The conditional mean of $`g^T F h'`$ given the pair is $`c_B\xi^T F\zeta`$, where $`c_B=\mathbb E R\,\mathbb E R'\asymp B`$ by the Gaussian second and fourth moments. Jensen now gives the bound

```math
\det(I-t^2 F^TF/c_B^2)^{-1/2}
\le e^{C t^2\tau(F^T F)/B}
```

for $`|t|\le cB/\|F\|`$. Arbitrary unit pairs cost at most the same by removing the parallel component.

Multiply the moment bounds over $`r`$ independent choices. Optimizing up to the cutoff gives a two-sided tail at $`s`$ bounded by

```math
2\exp[-cB\min\{s^2/(r\tau(F^\dagger F)),s/\|F\|\}].
```

Use a $`1/4`$-net of size at most $`9^B`$ for each test vector, then double the supremum on the nets. Splitting into symmetric and skew parts proves (1), also for complex matrices by separating real and imaginary parts. All bounds are operator bounds on complex inputs.

Write $`[z]`$ for the direct sum of $`z_d I`$ on the depth blocks and put

```math
\mathcal A(z)=r^{-1}\sum_l U_l^T[z]U_l .
```

First, for all nonnegative arrays $`z`$,

```math
\mathcal A(z)\succeq \frac{1}{2p}\sum_{j\gt k}z_{(j)} I. \tag{2}
```

Impose (1) for every subset projector $`[\mathbf1_S]`$. For $`|S|\ge k`$, the mean of the sum is $`r|S|/p\ge C_0/2`$. The deviation is at most half the mean for large fixed $`C_0`$. Integrate over upper level sets of $`z`$. Smaller sets can be discarded by positivity. At every height the number of entries beyond the first $`k`$ is bounded by the retained count.

Second, fix the original depth blocks before tensoring with the extra identity described below. In (3) we require the bound simultaneously for matrices on those original blocks tensored with this identity. Suppose $`F=\bigoplus F_d`$ is Hermitian with every block traceless and $`\|F_d\|\le\eta\sqrt{D_d}`$. Put $`b=r/L`$. Then we can arrange

```math
\pm b\,r^{-1}\sum_l U_l^T F U_l
\preceq C\eta\big(\mathcal A(D)+(b^2/r)I\big). \tag{3}
```

On $`D_d\gt b^2`$, use $`b\sqrt{D_d}\le D_d`$ before averaging. On the remaining set put $`Z_0=[D\,\mathbf1_{D\le b^2}]/b^2`$. The truncated $`F/(\eta b)`$ has norm at most one, trace zero and square bounded by $`Z_0`$. Equation (1) bounds its conjugate sum by $`C(1+\sqrt{r\tau(Z_0)})`$. Applying (1) also to $`Z_0`$ gives $`\sum_l U_l^T Z_0 U_l\succeq(r\tau(Z_0)/2-C')I`$, proving (3).

These choices can be simultaneous. For fixed $`n`$ keep the one-level matrices below fixed and tensor with an arbitrarily large identity **before** drawing the orthogonals. Normalized traces and norms are unchanged. For (2) use all $`2^p`$ subsets. For (3) include every truncation subset and the compact family of normalized truncated matrices and $`Z_0`$ obeying the stated bounds on the original space. Apply (1) on a finite operator-norm $`1/r`$-net in that family, chosen before tensoring. The additive constant from extension is harmless in (3). Other uses of (1) below have finite lists. Thus the union bound succeeds on a finite qubit register. These basis changes are fixed before the objective.

## Two columns for one level

At depth $`d`$ use the [one-level tables](margin-levels.md#one-weight-for-the-first-difference-and-one-for-the-mass) with two choices of left array, zero at $`h_d`$,

```math
f^M_c=\operatorname{sgn}(c-h_d)m_{dc},\qquad
f^S_c=\operatorname{sgn}(c-h_d)\mathbf1_{c=\bar h_d}.
```

The superscripts denote mass and sibling. Keep a fixed number of tables at tolerance $`\eta`$ and average only over their table index. There is no division by $`L`$ inside a block. In the leading calculation the marker column $`D^j`$ for $`j=M,S`$ has adjoint entries

```math
(D^{j\dagger})_i=u_i\,T_d(f^j,e_{c_d(i)}) ,
```

where $`T_d`$ is the table bilinear form at one level, with a zero second argument when $`c_d(i)=h_d`$. The [uniform estimate](margin-levels.md#a-uniform-estimate-across-levels) gives

```math
\|T_d(f,g)-(f\cdot g)I\|\le\eta\|f\|_2\|g\|_2 .
```

The dot is bilinear. Every off-diagonal product contains two different Pauli $`X`$ factors, so its trace vanishes. Thus

```math
\tau_d(T_d(f^S,g))=\gamma_d\,\operatorname{sgn}(\bar h_d-h_d)g_{\bar h_d},
\qquad |\gamma_d-1|\le\eta ,
```

where $`\tau_d`$ denotes normalized trace in that block. The last inequality follows by testing the sibling unit vector. Use the **whole** depth and table register, including the Pauli bits, in the basis changes.

Use the [phase columns and shifted sine test](margin-levels.md#columns-for-the-critical-phase). In their notation, for either column form

```math
N=D^{j\dagger}C_I,\qquad B^\dagger=D^{j\dagger}/\alpha_0+.06NP^\dagger,
\qquad G=BZ^\dagger-ZB^\dagger .
```

Here $`B`$ now denotes a column. The common columns $`C_I,P,Z`$ use auxiliary factors disjoint from the basis changes. In concentration $`P^\dagger y=I+O(\sqrt K)`$, $`Z^\dagger y=(e^{\mathrm i\phi_h}+.06)I+O(\sqrt K)`$. The critical outputs are $`b_+=(d_0 a_0+y)/N_0`$ and its conjugate $`b_-`$, with $`\|a_0-x\|\le C\sqrt K`$ for the physical root $`x`$. Include a spectator on a spare label perpendicular to the root and high markers, as explained below.

For the leading compression let $`g_c=\sum_{i:c_d(i)=c}x_i e^{\mathrm i\phi_i}`$ off $`h_d`$ and $`m_c=m_{dc}`$ there. Both arrays have norm at most $`\sqrt{D_d}`$. In $`B^\dagger y`$ the leading matrix is $`T_d(f,g+.06m)`$. Indeed $`D^{j\dagger}y/\alpha_0`$ uses $`u_i y_i/\alpha_0=x_i e^{\mathrm i\phi_i}+O(x_i^2)`$ off the exceptional prefix, at total cost $`O(K)\|f\|_2`$. The leading part of $`b_+^\dagger\mathrm iG b_+`$ is

```math
\frac{2}{N_0^2}\operatorname{Im}\left[(e^{-\mathrm i\phi_h}+.06)T_d(f,g+.06m)\right],
```

where the imaginary part is Hermitian. The scalar dot term is positive per unit signed mass by the [shifted sine inequality](margin-levels.md#how-a-signed-weight-improves-both-directions). The normalization is bounded above and below. Complex conjugation handles the other sign.

For $`M`$ we obtain, now using the physical list and ideal query rotations,

```math
\|G^M_d\|\le C(\sqrt{D_d}+\sqrt K),\qquad
s\,b_s^\dagger\mathrm iG^M_d b_s\succeq(c D_d-CK)I . \tag{4}
```

In fact $`\|f^M\|_2=\sqrt{D_d}`$, the scalar weights sum to $`D_d`$ and the table error costs $`C\eta D_d`$. Choose $`\eta`$ sufficiently small. The [polynomial selectors](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) use $`\widehat u`$ and cost $`O(K)`$ in the internal sums, including the mass factor. The endpoint list change of order $`\sqrt K`$ is multiplied by that mass factor. The phase column errors and anchor replacement therefore cost $`O(\sqrt{K D_d}+K)`$ in the compression. Absorb the mixed term.

For $`S`$ the leading compression is a scalar at least $`c w_d`$ times identity plus a traceless Hermitian block of norm at most $`C\eta\sqrt{D_d}`$. This uses the trace identity and the same sine inequality. The positive scalar is the normalized trace, including $`\gamma_d`$.

### Sum the sibling columns before estimating their size

Write $`G_l^j`$ for conjugation of the direct sum by $`U_l`$, including the spectator. All generators are bounded on every response. We claim in concentration

```math
\begin{aligned}
\left\|\sum_l G_l^S\right\|&\le C(\sqrt r+rK),\\
\frac b r \sum_l s\,b_s^\dagger\mathrm iG_l^S b_s
&\succeq cb\,\mathcal A(w)-C\eta\mathcal A(D)\\
&\quad-\left(C\eta\,r/L^2+C\sqrt{Kr}/L+CbK\right)I . \tag{5}
\end{aligned}
```

For each $`h`$ and marker $`i`$ apply (1) to the direct sum of the sibling table coefficients of $`u_i`$. Its norm is bounded by a constant. Its trace has magnitude $`O(1/p)`$ since at most one level has $`c_d(i)=\bar h_d`$. Thus the conjugate sum has norm $`O(\sqrt r+r/p)=O(\sqrt r)`$ uniformly. Squaring the block norms with weights $`u_i^2`$ and summing proves the same column bound. This works with the physical list as well. Selector errors add $`O(rK)`$. Multiplication by the common columns and the spectator formula preserve this bound.

For the compression, changing the endpoint list therefore costs $`O(\sqrt{rK})`$ **after summing**. The same bound covers replacing the common columns by their leading actions and replacing the anchor, in addition to $`O(rK)`$ for selectors and the weak Taylor remainders. The matrices in the leading compression act trivially on the common column registers. Apply (3) to their traceless blocks for either sign and use $`b^2/r=r/L^2`$. This proves (5). Estimating each phase error separately would lose the required rate.

## Implementation with no prepared label

Use the [table formulas](margin-levels.md#recover-the-weights-without-knowing-the-exceptional-marker) separately for their mass and sibling summands. They use the same physical list on all of $`H`$. The [internal polynomial sums](endpoint-chain.md#internal-moments-with-arbitrary-tags) and [compressed columns](endpoint-words.md#internal-sums-as-compressed-columns) give each $`B,Z`$ up to fixed divisors. The known tags, including the selector candidates, are direct sums over the depth label. In particular the port never acquires an extra initialized input. All levels use the same template and the [restricted rotation](endpoint-words.md#restrict-the-response-to-a-set-of-markers) on the same markers with scale one. Basis changes are outside this template. All spare data labels can be chosen off the root and high markers.

For clarity, a block at small time $`t`$ admits an ideal unitary word

```math
I-t G+R_t,\qquad \|R_t\|\le C t^2\|B\|^2 .
```

As in the [two-column construction](endpoint-words.md#from-a-column-to-a-unitary), use $`K_a(C)=Ca^\dagger-aC^\dagger`$ for a spare label $`a`$. The bracket $`[K_a(Z),K_a(B)]`$ has active block $`BZ^\dagger-ZB^\dagger`$ and spectator $`B^\dagger Z-Z^\dagger B`$ on $`a`$. Include this block in $`G`$. It misses the leading critical action and obeys the same norm estimates. Split $`K_a(Z)`$ as a fixed linear combination of isometric-column generators. The bracket with each such generator is a fixed linear combination of five conjugations of $`K_a(B)`$ by its rotations, by differentiating the degree-two trigonometric polynomial. For each coefficient use the [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) with sine proportional to $`t`$, absorbing divisors. Their remainder is $`O(t^2\|B\|^2)`$ and multiplying a fixed number of factors preserves the bound. This also proves the blockwise bound for simultaneous levels, since the divisors and rotation angles are common.

A physical substitution in any conjugated small rotation costs at most $`C|t|j`$, where $`j=m_H(1-m_H)`$, by subtracting identity from that rotation before telescoping the conjugators. This includes the fixed-time isometric conjugations, because the entire product of small rotations they surround differs from identity by $`O(|t|)`$. Each word costs a fixed number of calls. We will use total absolute time $`O(\kappa)`$ for a small fixed $`\kappa`$, so substitution costs $`O(\kappa K)`$ in concentration and $`O(\kappa)`$ elsewhere.

## Keep the gain as a quadratic form

Let $`\xi`$ be any unit borrowed vector, including all other borrowed registers. Put

```math
H_l=U_l^T[D]U_l+K I,\qquad
h_\xi=\langle\xi,\mathcal A(D)\xi\rangle,\quad e_\xi=h_\xi+K .
```

Tensor identities are implicit. Apply each mass word at time $`t=\kappa/r`$. In the basis of row $`l`$, the displacement $`X_l`$ of the word from identity and its adjoint act on any unit data vector tensored with $`\xi`$ with norm at most $`Ct\sqrt{\langle\xi,H_l\xi\rangle}`$. The same estimate holds with a bounded data map in place of that vector, tensored with the identity. The remainder after its linear term has matrix elements between such vectors bounded by $`Ct^2\langle\xi,H_l\xi\rangle`$. In each block the mass column itself has $`\|B_d\|\le C(\sqrt{D_d}+\sqrt K)`$ by the one-level table bound, selector error and bounded common columns. Hence before the basis change, both squared displacements $`X_l^\dagger X_l,X_l X_l^\dagger`$ are bounded blockwise by $`Ct^2(D_d+K)I`$, and the remainder norm by $`Ct^2(D_d+K)`$. Summing block contributions after transport by $`U_l`$ gives the claimed bounds, including for entangled borrowed inputs. Globally $`\|X_l\|\le Ct`$.

Write the mass product as $`I+X`$. On those inputs $`X`$ and $`X^\dagger`$ have action norm at most $`C\kappa\sqrt{e_\xi}`$ by telescoping and Cauchy–Schwarz. The matrix elements of $`X+t\sum_l G_l^M`$ cost at most $`C\kappa^2 e_\xi`$. Indeed, ordering the product with higher indices on the left gives the exact identity

```math
X-\sum_l X_l=\sum_{i\gt j}X_i (I+X_{i-1})\cdots(I+X_{j+1})X_j .
```

Take the two outer displacements on the test vectors. Each intermediate product is unitary, including an empty product. The bound follows by squaring $`Ct\sum_l\sqrt{\langle\xi,H_l\xi\rangle}`$ and adding the single-word remainders.

The [signed endpoint test](endpoint-rate.md#add-the-correction-on-the-left) changes $`Q=V^\dagger U`$ to $`V^\dagger(I+X)^\dagger U`$. Here $`U,V`$ denote the target and old approximation in the starting estimates. On $`p_s\xi`$ the linear term in the signed gap has factor $`\cos A_*\gt0`$ multiplying the signed compression of $`t\sum_l G_l^M`$. Replacing the endpoint actions by $`b_s,e^{\mathrm i sA_*}b_s`$ costs at most

```math
C\kappa\left(\sqrt{\Xi e_\xi}+\Xi\right),\qquad
\Xi=K+E+\lambda .
```

Indeed terms with one action error use the displacement bound on the other, and two errors use the global $`O(\kappa)`$ bound. The change of the signed operator on $`p_s\xi`$ has norm at most $`C\kappa(\sqrt{e_\xi}+\sqrt\Xi)`$. Completing a square against a fixed fraction of the complementary gap thus costs $`C\kappa^2(e_\xi+\Xi)`$ on this vector. All these estimates are uniform in $`\xi`$. By (4), paying a small fraction of $`\kappa h_\xi`$ for the mixed term and taking $`\kappa`$ sufficiently small leaves an additional $`c\kappa h_\xi`$ on the critical space, at cost $`C\kappa\Xi`$ and a fixed fraction of the complementary gap.

### General guarantee

Append the mass product to the [two earlier comparisons](margin-small.md#keep-both-margins). To make the accounting explicit, write

```math
Y=t'\sigma^2+T D_b,\qquad t'\asymp q/L,\qquad T\asymp q^2/L
```

in that proof's notation. Retain a fixed fraction of the complementary gap there by increasing the constant in its square completion. The earlier comparisons leave a critical margin $`c(K+E+Y)-C\lambda`$, and the endpoint actions are within $`C\sqrt{\Xi+Y}`$ by their first-order and quadratic bounds. Here and below joint substitution errors can be charged at the end by telescoping. Use the preceding argument with $`\Xi+Y`$ in place of $`\Xi`$ and choose $`\kappa`$ after the earlier constants. The cost $`C\kappa(\Xi+Y)`$ is absorbed apart from $`O(\lambda)`$. The resulting margin on the critical space after the square completion is at least

```math
c\big(K+E+Y+h_\xi\big)-C\lambda . \tag{6}
```

All complementary directions keep fixed slack. Outside concentration the new product has distance $`O(\kappa)`$ from identity against fixed slack.

If $`\sum_{j\gt k} w_{(j)}\ge1/4`$, then (2) and $`D_d\ge w_d^2`$ give $`h_\xi\ge c/L^2`$ by Cauchy–Schwarz. Otherwise $`\sum_{j\le k}w_{(j)}\ge1/2`$, so $`\sum_d w_d^2\ge1/(4k)`$. The [sibling signal](margin-small.md#siblings-locate-a-second-positive-signal) uses $`\alpha_i\ge c x_i`$ and $`2L`$ padded levels, so

```math
D_b\ge \frac cL\sum_d w_d^2\ge c'q/L^2.
```

Consequently $`Y\ge c q^3/L^3`$. Since $`q^3=o(L)`$, either case yields this last guarantee. **The same circuit covers both cases.**

### Sharp guarantee under the spread condition

Here use the starting circuit, the mass product and an additional sibling product. The earlier two comparisons can be omitted. Put $`J=r/L^2`$. Apply the sibling rows at times $`\kappa/(2L)`$ in forward and reverse order, with the same sign. For the ideal words put $`T_S=(\kappa/L)\sum_l G_l^S`$. The product is

```math
I-T_S+\tfrac12 T_S^2+O(\kappa^2 J+\kappa^3 r^3/L^3).
```

Indeed replacing each word by its exponential costs $`O(\kappa^2/L^2)`$ per occurrence. In the product of exponentials the order symmetry makes the degree-two term half the square of the sum, by pairing each ordered cross term with its reverse. The scalar exponential tail bounds all higher terms. As $`r^2=o(L)`$, (5) implies

```math
\|T_S\|\le C\kappa(\sqrt J+bK),\qquad
\|\text{product}-I+T_S\|\le C\kappa^2(J+K).
```

This order symmetry prevents an unnecessary factor $`r`$ in the quadratic error.

By (2), $`b\,\mathcal A(w)\succeq (a/4)J I`$ under the promise. Thus (5) supplies at least

```math
\kappa\left(ca J-C\eta(h_\xi+J)-C\sqrt{KJ}-CbK\right)
```

in signed compression on the critical input. Choose $`\eta`$ small compared with $`a`$ and the positive coefficients of both comparisons. Pay a small fraction of $`a J`$ for $`\sqrt{KJ}`$, leaving $`C_a K`$. The constants multiplying $`\eta`$ in (4) and (5) come from the table inequalities and phase estimates, independent of the number of tables.

For the product with the mass words, the cross term on the leading test vectors costs $`C\kappa^2\sqrt{e_\xi}(\sqrt J+bK)`$ by taking the two displacements on opposite sides of the inner product. In the mass argument the total displacement on those vectors is now at most $`C\kappa\sqrt{e_\xi+J}`$. Hence the endpoint replacements and complementary square completion use the same estimates with $`e_\xi+J`$ in place of $`e_\xi`$. Taking $`\kappa`$ sufficiently small gives a margin of at least $`c_a(K+E+h_\xi+J)-C\lambda`$ on the critical space. Away from concentration the total extra norm is $`O(\kappa)`$.

For both circuits the cutoff loss is of smaller order. All reserved joint implementation errors fit by the starting estimates and the small-time substitution bounds. The two signed gaps give the stated orders in operator error by [conversion to chord distance](endpoint-rate.md#convert-the-margin-to-error), since all extra perturbations are uniformly small. There are $`O_\beta(q)`$ objective calls with the allowed dependence on the fixed promise constant. The bases and contractions need only exist. No efficient compilation or small borrowed dimension follows.

## The upper-bound family satisfies the promise

On the [zero-tree family](live-law.md#centers-and-scales) take $`N=n`$, $`g=\beta`$. The high path is a single bin, the middle marker $`h`$ is within $`P_0/2`$ of the center and $`K=o(1)`$. For every power of two $`s'`$ with

```math
4P_0\le s'\le M_1/8 ,
```

consider the sibling of length $`s'`$ in the binary path to $`h`$. It lies in the marker range since the center is in the middle half. Every position there is within $`2s'+P_0/2`$ of the center. At least a fixed fraction of the $`s'`$ positions are at distances at least $`P_0`$, since fewer than $`2P_0`$ positions are excluded. On these positions the taper is at least $`1/2`$ and the squared response is at least $`c/(s'L)`$ by the normalization $`H\asymp L`$. This gives $`w_d\ge c/L`$ on $`\Omega(L)`$ distinct depths, uniformly over all draws. Removing $`k=o(L)`$ levels leaves a fixed positive mass. The improvement upper bound uses only this family, proving sharpness for the promise with a sufficiently small fixed $`a`$ and even for this family alone at the specified call budget.

## What is still missing?

If $`w`$ is supported on fewer than $`p/r`$ levels then $`\mathcal A(w)`$ has a kernel for **every** choice of bases, by summing the ranks. The additive loss of order $`J`$ in the promised proof cannot be charged to the uniform guarantee (6). This explains the need for separate statements. The rank calculation concerns this particular method of mixing levels. It does not establish an obstruction for general circuits on concentrated profiles.

### A concentrated family that exhausts the estimate

One can check the limitation on genuine zero-tree responses. Fix the construction constant $`C_0`$, let $`n=2^L-2`$, and choose $`h`$ with alternating bits beginning with $`01`$. Let $`m_0`$ be the largest even integer at most $`L/(8r)`$, so $`m_0\asymp L/q`$. Take $`m_0`$ consecutive depths starting at $`\lfloor L/3\rfloor`$. Put squared mass $`x_*`$ at $`h`$. Give each selected sibling mass $`(1-x_*)/m_0`$, uniform on all its leaves, and put zero elsewhere. All these subtrees lie strictly inside the marker range. The vector of square roots with arbitrary signs is a unit response, realizable by the swapping reflection. All nonexceptional leaf masses are exponentially small. Thus $`K`$ is exponentially small and the [reset coordinate](endpoint-rate.md#closing-the-gap-left-by-the-cutoff) on the zero tree is constant, so $`E=0`$.

Let $`d_1`$ be the last selected depth. During the selected depths $`D_d\le C/m_0^2`$ since each earlier uniform sibling's squared mass sum halves at each further split. Before the window $`D_d=0`$ and afterwards $`D_d\le C2^{-(d-d_1)}/m_0^2`$. Use the selected depths and the next $`\lceil 5\log_2 L\rceil`$ as a set $`S`$. Then $`r|S|\lt p`$ for large $`L`$. The conjugates of $`[\mathbf1_S]`$ have a common unit kernel vector $`\xi`$. For this vector $`h_\xi\le C L^{-5}/m_0^2`$.

For the [padded prefix quantities](margin-small.md#starting-estimates), each selected sibling has phase radius comparable to $`1/m_0`$ and equal to $`\beta^2(1-x_*)/(4zm_0)`$ up to exponentially small error, by Taylor expansion on the weak leaves. Hence $`D_b\asymp1/(L m_0)`$. The phase center of the prefix containing $`h`$ is the difference of the total radii removed on its two sides. During the window it is $`O(1/m_0)`$ by alternation, and outside it is exponentially small, including on the padded singleton copies. Off that path the squared sine moments are bounded by a constant times $`D_d`$ before normalization, using $`\alpha_i\le C x_i`$. Beyond the unpadded levels the off-path leaf contribution is exponentially small. Therefore

```math
\sigma^2\le \frac C L\left(\frac{m_0}{m_0^2}+\sum_d D_d\right)+O(e^{-cL})
=O(1/(L m_0)).
```

For this response and borrowed input the positive quantity $`K+E+t'\sigma^2+T D_b+h_\xi`$ in (6) is of order $`q^3/L^3`$. Thus optimizing the lower estimate of that quantity alone cannot close the gap. This calculation neither bounds the circuit's actual gain from above nor precludes a different comparison.

### A different circuit succeeds on the concentrated example

The last example also shows why a failure of (6) gives little evidence for a general upper bound. For every fixed $`M_0`$, suppose whenever the starting circuit is in concentration its padded prefix sine vector satisfies

```math
\sigma\le M_0\sqrt q/L.
```

A third circuit achieves improvement at least $`c_{\beta,M_0} q/L^2`$ under this condition. This covers the alternating example for sufficiently large fixed $`M_0`$. Separately, the [repeated prefix comparison](margin-small.md#repetition-with-a-phase-on-the-root) suffices by itself when $`\sigma^2\ge 1/L`$.

To prove the small-$`\sigma`$ statement, use $`\ell=2L`$ and the [prefix vectors](endpoint-prefix.md#a-linear-moment-on-each-interval) $`g_i,f_h`$ with $`g_i\cdot f_h=\operatorname{sgn}(i-h)/\ell`$. Write

```math
v'=\sum_i u_i\,\operatorname{Im}(y_i)\,g_i .
```

We have $`\|v'\|\le C(\sigma+K)`$ and $`v'\cdot f_h\ge c/L`$. Indeed off $`h`$ the coefficients are $`1/\alpha_0`$ times the coefficients of $`v`$ up to a total $`O(K)`$ by Taylor expansion. The term at $`h`$ changes by a bounded multiple of $`|\sin\phi_h|`$, itself $`O_\beta(\sigma)`$ by the padded singleton coordinates and $`\alpha_h\ge c_\beta`$. Thus $`\phi_h=o(1)`$ under the promise, since $`|\phi_h|\le 1.6`$. All other positive-mass cells lie on their designated sides of zero with phase magnitude at least $`\alpha_h/2`$. Their unsigned contributions $`|u_i\operatorname{Im}(y_i)|`$ are bounded below by $`c_\beta x_i`$.

Take $`R=\lceil C_1q\rceil`$ conjugates of the [symmetric exterior matrix](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations). Call their compressed matrices $`M_l`$. Choose them so that with $`\nu`$ the exterior degree divided by the prefix dimension,

```math
\left\|\sum_l M_l(w,z')-R(1-2\nu)(w\cdot z')I\right\|
\le C\sqrt R\,\|w\|\|z'\|
```

for all real vectors. This applies to $`w=v',z'=f_h`$ and also to every marker pair $`g_i,f_h`$. By choosing $`C_1`$ sufficiently large depending on $`M_0,\beta`$ we get

```math
\sum_l M_l(v',f_h)\succeq(c R/L-C\sqrt R\,K)I,\qquad
\max_i\left\|\sum_l M_l(g_i,f_h)\right\|\le C\sqrt R .
```

Use a root-to-marker column with block $`\widehat u_i M_l(g_i,f_h)`$ at marker $`i`$. In its fixed product factorization replace each right factor at $`f_h`$ with the [polynomial selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) over $`f_j`$. This costs $`O(K)`$ per column. No correction of the exceptional marker coefficient is needed since $`g_h\cdot f_h=0`$. If $`G_l`$ denotes the resulting skew between this column and the physical root, the total norm is bounded by $`C(\sqrt R+RK)`$. On replacing the selectors by their values at $`h`$, the real parts of the projected columns cancel by exact matrix symmetry. Changing the list back to $`u`$ and the anchor to the root costs $`O(\sqrt{R K})`$ after summing. The remaining compression is a positive constant factor times the sum at $`v',f_h`$, since the root component in $`b_+`$ is real and bounded below. Consequently

```math
\sum_l s\,b_s^\dagger\mathrm iG_l b_s
\succeq (c R/L-C\sqrt{R K}-CRK)I.
```

Apply the same forward and reverse sweep at times $`\kappa/(2L)`$ using the four rotations. The linear term has norm $`O(\kappa(\sqrt R/L+RK/L))`$, the quadratic and higher costs are $`O(\kappa^2(R/L^2+K))`$, and substitutions cost $`O(\kappa R j/L)`$. As before the mixed term $`\sqrt{R K}/L`$ costs an arbitrarily small fraction of $`R/L^2`$ plus a constant times $`K`$. The signed test and square completion give the claimed margin.

This last circuit has no guarantee here for larger $`\sigma`$ outside its promise. In particular the available upper bound on the comparison error before the sweep is $`C\sqrt R\,\sigma`$, while the positive term we used is only of order $`R/L`$. Combining the different promises requires one circuit with a uniform bound on all responses.

### Sharpness even when both conditions hold

For sufficiently large fixed $`M_0`$ and sufficiently small fixed $`a`$, the upper bound $`O_\beta(q/L^2)`$ on improvement already holds on the **intersection** of the spread and small-$`\sigma`$ promises. This requires some care because deleting centers could change the upper-bound argument.

Use the same random family as above. For an unpadded depth $`d`$ let $`s=2^{L-d}`$ be the size of a prefix block. Let $`t`$ be one plus the smaller of the numbers of leaves between $`h`$ and either edge of its block, and let $`R_d`$ be the initial run length of equal bits in the last $`L-d`$ bits of $`h`$, zero for an empty suffix. Then $`s/t\le 2^{R_d+1}`$ by reading the first change of bit. In that block, the phase center is the difference of the total phase radii removed on its two sides. Since the weak list is symmetric about the original center and $`h`$ lies inside the gap, this equals, up to sign, the difference of the two retained weak totals. Symmetric pairs cancel. Each unpaired retained distance $`j`$ satisfies

```math
j\ge P_0,\qquad j\ge t-P_0/2,\qquad j\le s+P_0/2.
```

Indeed below the second cutoff both positions must lie in the block. The last cutoff follows from the distance to $`h`$. Thus $`j\ge \max(t,P_0)/2`$ and summing the phase bound $`C/(jL)`$ gives absolute phase center at most $`C(1+R_d)/L`$.

For either immediately adjacent block, distances also satisfy the first two lower cutoffs and the upper cutoff with $`2s`$ in place of $`s`$. Its mass is at most $`C(1+R_d)/L`$. For blocks $`b'\ge2`$ steps away, every contributing distance is at least $`(b'-1)s/2`$, by the gap and the center shift. Thus the block mass is at most $`C/((b'-1)L)`$. Summing squares and using the prefix sine formula proves

```math
\sigma^2\le \frac C{L^3}\sum_{d=1}^L(1+R_d)^2+O(1/(P_0 L)).
```

The padded singleton copies contribute only the final term by the weak fourth moment and $`\phi_h=0`$.

Each possible $`h`$ has probability $`O(2^{-L})`$, since the center is uniform on a set of size comparable to $`n`$ and the shift is independent. Compare with fair independent bits. For $`m=\lceil12\log_2 L\rceil`$, the probability of any run longer than $`m`$ is at most $`O(L2^{-m})`$. Replace each $`R_d`$ by $`\min(R_d,m)`$. Their summed expectation is at most $`2L`$ by the geometric tail. Changing one bit changes at most $`m`$ terms by at most $`m`$ each. Exposing bits in turn therefore gives an upper tail at $`3L`$ at most $`\exp(-2L/m^4)`$ for the truncated sum. In detail the conditional expectation increments have mean zero and range length at most $`m^2`$. Their conditional log moment at $`t'`$ is at most $`(t')^2m^4/8`$, by integrating its second derivative, a tilted variance bounded by $`m^4/4`$. Multiply these bounds and optimize. Off these two exceptional events the sum of squares is $`O(L\ln L)`$. The same failure probability up to a constant holds for the actual law of $`h`$.

Thus the original draw violates the joint promise with probability $`O(L^{-10})`$. Keep the **unconditioned** law in the [improvement upper bound](endpoint-margin.md#how-far-below-the-threshold-can-a-circuit-go). The displacement, rank and baseline estimates require no success assumption. The first-input error inequality can lose at most a constant on a discarded draw since all actual and target maps are isometries. The bound on the squared norm of the saturation defect applied to $`P`$ likewise loses only a constant there, since the defect has norm at most two. Both averaged losses are $`O(L^{-10})`$, absorbed by the existing $`O(H^{-4})`$ terms. The same upper bound follows for any circuit required to succeed just on the intersection. In particular, excluding a negligible set of centers by this estimate does not justify a sharper general obstruction.

## A test beyond the two promises

There is a useful additional estimate on the sparse side. If $`D_b\ge c_1 q/L^2`$ and $`\sigma^2\le C_2 q D_b`$ in concentration for fixed positive $`c_1,C_2`$, the [earlier sibling comparison](margin-small.md#siblings-locate-a-second-positive-signal) alone after the starting circuit reaches improvement of order at least $`q/L^2`$. Indeed use $`R=\lceil C_3 q\rceil`$ conjugates and total time $`T=\kappa`$, with $`C_3`$ sufficiently large and $`\kappa`$ sufficiently small. The signed lower bound $`cD_b-C\sigma^2/R-CK`$ becomes $`cD_b/2-CK`$. The sibling proof uses only $`R\le L`$ for its geometric estimate. Its row expansion at time $`\kappa/R`$ costs $`O(\kappa^2(D_b+K))`$ in total and $`O(\kappa K)`$ in substitutions, so the same square completion applies. This estimate still requires a promise.

For a concrete next test, keep the concentrated window and masses above. Change only the bits of $`h`$ in the window, taking the first $`q`$ siblings on the right, the last $`q`$ on the left, and alternating in the intervening even number of positions. Redistribute each level’s prescribed mass uniformly on the sibling subtree determined by the new $`h`$. This preserves the bounds for $`D_d,D_b,K,E`$ and the kernel argument. The cumulative imbalance on the middle part is now comparable to $`q/m_0`$. Each prefix containing $`h`$ has phase radius bounded below by $`\alpha_h`$ and above by $`1.6`$, so the sine of the radius stays bounded below. The phase center is still exponentially small after the window. Thus

```math
\sigma^2\asymp\frac{q^2}{L m_0}\asymp\frac{q^3}{L^2},
\qquad D_b\asymp\frac q{L^2}.
```

This misses the spread condition, the small-$`\sigma`$ condition and the additional estimate above. It also has $`\sigma^2=o(1/L)`$. The positive quantity in (6) on the kernel input is only of order $`q^4/L^3=o(q/L^2)`$. A [fixed grid of depths](margin-digits.md#a-grid-for-the-moving-window) reaches the upper rate on this window. More widely scattered mass is treated by the [grouped proof](margin-digits.md), with a remaining gap in the unrestricted model.
