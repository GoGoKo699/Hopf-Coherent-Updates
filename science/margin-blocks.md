# Comparing two ends of a block of depths

[Zero helpers](margin-zero.md) · [Starting estimates](margin-small.md#starting-estimates) · [Improvement bounds](endpoint-margin.md)

A signed imbalance across several depths can be measured at its two ends. The two phase intervals containing the exceptional marker have different radii. Taking the imaginary part of the product of one complex integral with the conjugate of the other keeps both radii as positive factors. This gives a square of the change in phase center, even when many positive and negative contributions nearly cancel.

Fix $`0\lt\beta\le1/8`$, $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. Use the [ordinary real live model](threshold.md#the-sharp-infimum), zero initialized helpers, arbitrary known gates and finite borrowed registers. All errors are joint operator errors including phase. We give a single circuit at $`O_\beta(q)`$ objective calls with improvement at least $`c_\beta q/L^2`$ on the **union** of the [spread condition](margin-zero.md#which-levels-carry-the-mass) and a condition on blocks defined below. The conditions use fixed positive constants and apply only in concentration. The circuit can depend on those constants. For a sufficiently small fixed spread constant this order is sharp on the union, since it contains the [upper-bound family](margin-zero.md#the-upper-bound-family-satisfies-the-promise).

## The condition on blocks

Use the [starting estimates](margin-small.md#starting-estimates), with cutoff $`\lambda=L^{-4}`$, dominant list $`u`$, exceptional index $`h`$, masses $`x_i=u_i^2`$, deficit $`K`$, comparison gain parameter $`E`$, phase radii $`\alpha_i`$ and centers $`\phi_i`$. All evaluations use the physical list $`\widehat u=\rho_H`$ on the high path. In concentration $`\|\widehat u-u\|\le\sqrt K`$ and $`\|\widehat u^2-u^2\|_1\le K`$.

Append zero bits to the $`L`$-bit marker addresses to length $`N=q2^J`$ where $`J=\lceil\log_2(L/q)\rceil`$. Thus $`L\le N\lt2L`$. Let $`h_d`$ denote the prefix of $`h`$ of length $`d`$, including the empty prefix at zero. Write $`A_d,C_d`$ for the radius and center of the interval of phase cells with prefix $`h_d`$. For a depth-$`d`$ prefix $`c`$ set

```math
m_{dc}=\sum_{i:c_d(i)=c}x_i,\qquad D_d=\sum_{c\ne h_d}m_{dc}^2.
```

At zero $`A_0=\sum_i\alpha_i`$, $`C_0=D_0=0`$. Beyond depth $`L`$ the prefix interval and $`D_d`$ stay fixed. For any $`I=(a,b]`$ with $`0\le a\lt b\le N`$ put

```math
\Delta_I=C_b-C_a
=-\sum_{i:\,\delta(i,h)\in I}\operatorname{sgn}(i-h)\alpha_i ,
\qquad k=|I|.
```

Here $`\delta(i,h)`$ is the first differing bit and $`\delta(h,h)=\infty`$. Removing a left sibling increases the center by the removed radius and removing a right sibling decreases it by that radius.

At scale $`j=0,\ldots,J`$ partition the depths into $`p_j=N/k_j`$ consecutive blocks of length $`k_j=q2^j`$ starting at depth one. Give scale $`j`$ weight

```math
\pi_j=\frac{q^{-1}+(j+1)^2 2^{-j}}{\sum_{v=0}^J (q^{-1}+(v+1)^2 2^{-v})}.
```

The denominator is bounded above and below by absolute positive constants. Fix a small absolute $`\gamma\gt0`$. On scale $`j`$, discard the $`\lfloor\gamma p_j/(q\pi_j)\rfloor`$ largest $`|\Delta_I|`$ (all if necessary) and let $`S_j`$ be the sum of the remaining absolute values. The **block condition** is

```math
\sum_{j=0}^J S_j\ge a_{\rm b}
```

for a fixed $`a_{\rm b}\gt0`$. No circuit receives the dominant list, the exceptional index, the discarded blocks or the promise outcome.

## Extract the change in center

Use the real [exceptional-marker column](endpoint-prefix.md#the-exceptional-marker-without-an-index-oracle) $`F`$ with tags $`T_i=T_{c_d(i)}`$, where the $`T_c`$ are real symmetric Clifford generators. Multiply the column on the right by the [selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) $`H_0(T^\dagger)`$, giving a column $`P_d`$. In concentration, with $`y_i=r_i\cos\alpha_i\,e^{\mathrm i\phi_i}`$,

```math
P_d^\dagger y=z_d I+O(\sqrt{D_d}+\sqrt K),\qquad
z_d=\sin A_d\,e^{\mathrm i C_d}.
```

Indeed the projected coefficients before the selector are $`\sin\alpha_i\, e^{\mathrm i\phi_i}`$ up to the cited $`O(\sqrt K)`$ operator error. The selector gives $`T_{h_d}^\dagger+O(K)`$ and $`T_{h_d}^2=I`$. Integrating $`e^{\mathrm i t}/2`$ over the cells in $`h_d`$ gives $`z_d`$. In each other prefix the absolute coefficient is at most $`C m_{dc}`$ since $`\alpha_i\le C x_i`$. Their Clifford sum costs $`O(\sqrt{D_d})`$ by separating real and imaginary parts. This proof includes $`d=0`$ with one tag and no other prefix. Each $`P_d`$ vanishes at the root and has bounded norm on every response.

For the internal multiplier, restrict the [prefix features](endpoint-prefix.md#a-linear-moment-on-each-interval) $`g_i,f_i`$ to the levels in $`I`$, using $`1/\sqrt k`$ in place of $`1/\sqrt L`$. Denote them by $`g_i^I,f_i^I`$. Their dot product is $`\operatorname{sgn}(i-h)\mathbf1_{\delta(i,h)\in I}/k`$ when evaluated at $`i,h`$. On a fresh Clifford bank write $`\Gamma(v)`$ for the corresponding linear combination of generators. Use the [Hermite weights and selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) on $`X_i=\widehat u_i^2`$. Form

```math
T_I=-\tfrac12\left\{
\sum_i X_i\widehat D(X_i)\Gamma(g_i^I),
H_0\big((\Gamma(f_i^I))_i\big)
\right\}
=\frac{\Delta_I}{k}I+O(K).
```

The braces are the anticommutator. The weights differ in total absolute value from $`\alpha_i`$ by $`O(K)`$ and the selector error is $`O(K)`$. This uses a fixed number of internal sums with bounded divisors, uniformly in the block length. A block entirely beyond $`L`$ has $`\Delta_I=0`$ and can be disabled.

Take the skew generator

```math
G_I=(P_b T_I)P_a^\dagger-P_a(P_b T_I)^\dagger .
```

Include the spectator on an unused label from the [two-column implementation](margin-zero.md#implementation-with-no-prepared-label). In the leading compression on $`b_+=(d_0 a_0+y)/N_0`$, the spectator misses both root and markers. Replacing $`a_0`$ by the root costs $`O(\sqrt K\|G_I\|)`$. The main term in $`b_+^\dagger\mathrm iG_I b_+`$ is

```math
\frac{2}{N_0^2}\frac{\Delta_I}{k}
\operatorname{Im}(\overline{z_a}z_b)I
=\frac{2\sin A_a\sin A_b}{N_0^2}
\frac{\Delta_I\sin\Delta_I}{k}I .
```

Both radii are between $`\alpha_h\ge c_\beta`$ and $`1.6`$, while $`|\Delta_I|\le\sum_i\alpha_i\le1.6`$. Thus this is at least $`c_\beta\Delta_I^2/k`$ times identity. Projection and selector errors cost at most

```math
C\left[K+\frac{|\Delta_I|}{k}
(\sqrt{D_a}+\sqrt{D_b}+\sqrt K)\right].
```

Realness gives the other signed estimate on $`b_-=\overline{b_+}`$. Completing squares yields, for $`s=\pm1`$,

```math
\begin{aligned}
s\,b_s^\dagger\mathrm iG_I b_s
&\succeq \left[c\Delta_I^2/k-C(D_a+D_b)/k-CK\right]I,\\
\|G_I\|&\le C(|\Delta_I|/k+K).
\end{aligned}
```

## Pay both endpoint errors in the same block

Add the two [mass generators from (4)](margin-zero.md#two-columns-for-one-level) at $`a,b`$ with a sufficiently large fixed coefficient, omitting depth zero since $`D_0=0`$. For padded endpoints use the original depth $`L`$ mass generator. For a disabled block one may keep its mass words. Write $`G_I'`$ for the sum including all spectators and let

```math
z_I=\Delta_I^2/k,\qquad W_I=z_I+D_a+D_b .
```

The signed compression of $`G_I'`$ is at least $`(cW_I-CK)I`$. Each summand has norm at most $`C\sqrt{W_I+K}`$ in concentration. The [small-time words](margin-zero.md#implementation-with-no-prepared-label) therefore implement the ideal row $`I_{\rm op}-tG_I'+O(t^2(W_I+K))`$ at a bounded number of calls. Here $`I_{\rm op}`$ is identity. The physical substitution costs $`O(|t|m_H(1-m_H))`$. A fixed template suffices for every endpoint, using the high-path list throughout and multiplexing only known tags and enables. A direct sum over all blocks has the same call cost. No initialized register accompanies the query.

Mix that direct sum in $`r=\lceil C_0' q\rceil`$ known orthogonal bases $`U_l`$ on the borrowed space. Give each block of scale $`j`$ a dimension fraction between $`\pi_j/(2p_j)`$ and $`2\pi_j/p_j`$. This is possible by taking sufficiently many identical copies of the common workspace in a power-of-two register and rounding the multiplicities. The conjugations can act on the label and an arbitrarily large redundant factor alone. Write $`[W]`$ for the diagonal with scalar $`W_I`$ on each block and

```math
\mathcal A(W)=r^{-1}\sum_l U_l^T[W]U_l.
```

Use $`t=\kappa/r`$. For any unit borrowed input $`\xi`$, set $`e_\xi=K+\langle\xi,\mathcal A(W)\xi\rangle`$. The [quadratic form argument](margin-zero.md#keep-the-gain-as-a-quadratic-form) applies with $`[W]`$ in place of $`[D]`$. In detail, on each unit data vector tensored with $`\xi`$, the displacement of row $`l`$ and its adjoint cost at most $`Ct\sqrt{K+\langle\xi,U_l^T[W]U_l\xi\rangle}`$. Its remainder in matrix elements costs the square of this bound. Telescoping and Cauchy–Schwarz give total displacement $`O(\kappa\sqrt{e_\xi})`$ on these inputs. Placing the outer two displacements on opposite sides of the matrix element, with unitary intervening factors, bounds the total remainder by $`O(\kappa^2 e_\xi)`$. Globally the displacement is $`O(\kappa)`$. These estimates hold for arbitrary entanglement of the borrowed registers.

## Mix the scales

By the [subset estimate](margin-zero.md#mixing-the-borrowed-labels), choose the bases so that each union of labels of dimension fraction at least $`\gamma/(2q)`$ has averaged projection at least half that fraction times identity. Indeed the mean of the sum is at least $`C_0'\gamma/2`$ and (1) there applies to all finitely many unions after enlarging the redundant factor. Take $`C_0'`$ large depending on $`\gamma`$.

At any height consider the union of the labels with $`z_I`$ above that height. If its dimension fraction is below $`\gamma/(2q)`$, at every scale the count is below $`\gamma p_j/(q\pi_j)`$, so all these entries were discarded. Otherwise its averaged projection dominates half the dimension fraction of the retained entries. Integrating in height, using $`W_I\ge z_I`$ and Cauchy–Schwarz twice, gives

```math
\begin{aligned}
\mathcal A(W)&\succeq
c\sum_j\frac{\pi_j}{p_j k_j}\sum_{I\ {\rm retained\ at}\ j}\Delta_I^2\,I_{\rm op}\\
&\succeq \frac c{N^2}\sum_j\pi_j k_j S_j^2\,I_{\rm op}
\succeq \frac{c'q}{L^2}\left(\sum_j S_j\right)^2 I_{\rm op}.
\end{aligned}
```

The final step uses $`\sum_j q/(\pi_j k_j)\le C\sum_{j\ge0}(j+1)^{-2}`$. Thus a single choice of known gates covers all scales and all responses.

## One circuit for the union

Put $`J_*=q/L^2`$. Start with the [starting estimates](margin-small.md#starting-estimates). Use the mass and sibling sweeps in the [spread construction](margin-zero.md#sharp-guarantee-under-the-spread-condition), together with the block rows above on separate borrowed labels. The positive terms can be kept before imposing either promise. Specifically, with $`r_{\rm s}\asymp q`$ spread rows write $`h_\xi=\langle\xi,\mathcal A_{\rm s}(D)\xi\rangle`$ and $`w_\xi=(r_{\rm s}/L)\langle\xi,\mathcal A_{\rm s}(w)\xi\rangle`$ in that construction. Up to the positive endpoint factor $`\cos A_*`$, the three products at common small strength $`\kappa`$ give linear gain at least

```math
\kappa\left[c(h_\xi+w_\xi+\langle\xi,\mathcal A(W)\xi\rangle)
-C\eta(h_\xi+J_*)-C\sqrt{KJ_*}-CK\right].
```

This uses (4) and (5) of the spread proof without assuming spread. The constants of the table errors are independent of their tolerance $`\eta`$. The spread condition gives $`w_\xi\ge c_a J_*`$, while the block condition gives $`\langle\xi,\mathcal A(W)\xi\rangle\ge c_{a_{\rm b}}J_*`$. Choose $`\eta`$ small enough for the smaller of these constants and pay an arbitrarily small fraction of $`J_*`$ plus $`C'K`$ for $`\sqrt{KJ_*}`$.

For clarity set $`F_\xi=K+h_\xi+\langle\xi,\mathcal A(W)\xi\rangle+J_*`$. The two earlier sweeps have displacement $`O(\kappa\sqrt{F_\xi})`$ on the same test vectors and remainder $`O(\kappa^2 F_\xi)`$ in matrix elements, as in the spread proof. Cross terms with the block product obey the same remainder bound by taking displacements on opposite sides. Replacing endpoint actions costs $`O(\kappa(\sqrt{\Xi F_\xi}+\Xi))`$ where $`\Xi=K+E+\lambda`$, and square completion against the fixed complementary gap costs $`O(\kappa^2(F_\xi+\Xi))`$. Pay a small fraction of the new positive terms and $`O(\kappa\Xi)`$ for the mixed term. Taking $`\kappa`$ sufficiently small leaves signed gap at least $`c(K+E+J_*)-C\lambda`$ on the critical inputs, with fixed complementary slack. Physical substitutions of order $`O(\kappa K)`$ and the reserved starting errors fit as in the spread proof. Outside concentration the additional cost is $`O(\kappa)`$ against fixed slack. Since $`\lambda=o(J_*)`$, [conversion to chord distance](endpoint-rate.md#convert-the-margin-to-error) proves the claim.

The block product can also be appended by itself to the [general guarantee](margin-zero.md#general-guarantee). There is then no additive $`J_*`$ loss. The same displacement argument, using the earlier squared endpoint error $`O(\Xi+Y)`$ from that proof in place of $`O(\Xi)`$, retains a constant fraction of (6) and adds $`c\langle\xi,\mathcal A(W)\xi\rangle`$. This version keeps the unconditional $`q^3/L^3`$ improvement and reaches $`q/L^2`$ under the block condition. The same proof with $`\Xi+Y+h_\xi^{\rm group}`$, where $`h_\xi^{\rm group}`$ is the gain in [the grouped construction](margin-digits.md#keep-both-comparisons-on-the-same-input), retains its stronger unconditional guarantee. Use the new strength after the strength of those rows. The grouped action estimate holds for each borrowed input, as required in the cross terms. The union assertion above uses a separate circuit.

## What the condition detects

Take the zero tree at $`n=2^L-2`$ and the scale $`k_j=q2^j`$ with $`j=\lfloor\log_2 q\rfloor`$, so $`k_j\asymp q^2`$. Use the largest even number of whole consecutive blocks in the middle third of the depths. In each choose the same relative position, giving $`m_0\asymp L/q^2`$ selected depths. Choose $`h`$ beginning with $`01`$ and prescribe its bits at these depths so the siblings alternate right and left. Give $`h`$ squared mass $`x_*`$ and each selected sibling squared mass $`(1-x_*)/m_0`$, uniform on its leaves. All subtrees are inside the marker range. The signed square roots are realizable by the swapping reflection. As in the [concentrated example](margin-zero.md#a-concentrated-family-that-exhausts-the-estimate), $`K`$ is exponentially small, $`E=0`$ and each selected radius equals a common positive constant divided by $`m_0`$ up to exponentially small error.

The spread test drops all occupied levels. At the chosen scale only $`O(p_j/(j+1)^2)=o(m_0)`$ blocks are dropped, and each selected block contributes one radius in absolute value. The block condition holds for sufficiently small fixed $`a_{\rm b}`$. Also $`D_b\asymp1/(L m_0)`$ in the [earlier sibling test](margin-small.md#siblings-locate-a-second-positive-signal). The center of the prefix containing $`h`$ has magnitude comparable to $`1/m_0`$ in alternate gaps and is exponentially small elsewhere. Off the path the sum of the $`D_d`$ is $`O(1/m_0)`$ by geometric decay under uniform subdivision. Thus the padded sine norm satisfies $`\sigma^2\asymp1/m_0^2\asymp q^4/L^2`$. This misses both the small-$`\sigma`$ condition and $`\sigma^2=O(qD_b)`$, while $`\sigma^2=o(1/L)`$.

Cancellation can still hide a sparse profile. For example replace each selected sibling by two equally weighted siblings on opposite sides at adjacent depths inside one smallest block, choosing the bits of $`h`$ accordingly and retaining the same total mass. Their radii agree up to exponentially small errors. All larger blocks are unions of smallest blocks, so $`\sum_j S_j=o(1)`$ and the occupied depths are still fewer than $`L/q`$. The union condition fails. This limits the sufficient conditions only. The [center comparison](margin-centers.md) also tests motion inside a block.
