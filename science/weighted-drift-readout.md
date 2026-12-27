# A common readout for nearby objectives

[Objective drift](weighted-drift.md) · [Ordered columns](weighted-circuit.md) · [Checks](../verification/verify_weighted_drift.py)

Use the [drift parameters](weighted-drift.md#bias-below-the-cube-root-call-scale) $`c,d,D_0,\alpha`$. Let $`v=W^T O W x`$ be the old response and $`r=U^T Q U x`$ the next one. We prove the upper bound $`E_+=\alpha^2/(2\sqrt2)+.256\beta^4`$ up to arbitrarily small fixed error. The side coordinates reuse part of the main response through a correlated sign measurement. We bound the two errors separately and add their squares.

## Form the main and side columns

Use the [tree partition](weighted-repeat.md#separate-the-paths-using-only-the-old-tree) with an arbitrarily small cutoff $`0\lt\xi\lt1/4`$ at fixed parameters.

Retain the heavy splits $`\mathcal H=\{i: |a_i|\ge\xi\}`$. Group connected splits with the same integer bin of $`a_i^2`$ into chains using bin width below $`\xi^4/4`$. There are a fixed number of chains at fixed cutoff. For a subtree that leaves $`\mathcal H`$ at root $`d_k`$, keep descendants $`k`$ whose old relative incoming amplitude satisfies $`|c_{d_k k}|\ge\xi`$. They form two disjoint sets. Terminal labels $`\mathcal T`$ leave at chain ends. Each side label $`k\in\mathcal S`$ leaves at a unique interior split $`i=i(k)`$. The known signed factor $`t_{ik}`$ is minus the derivative of the leaving branch factor times the old relative amplitude down to $`k`$, so $`|t_{ik}|\le1`$.

For $`i\in\mathcal H`$ set $`\Delta_i=\beta a_i v_i`$. Write $`p_i`$ for the sum of the squared earlier steps and $`P_i`$ for the product of their cosines, both within that chain. Let $`A_i`$ be the new signed incoming amplitude at the chain top times the continuation signs down to $`i`$. In particular $`|A_i|\le1`$. Define

```math
h_i^*=A_iP_i r_i,\qquad
b_i^*=A_i v_i P_i\,\operatorname{sinc}(\Delta_i)
\quad (i\in\mathcal H),
```

where $`\operatorname{sinc}(u)=\sin(u)/u`$ by continuity. For a terminal label $`k`$, take $`h_k^*=a'_{d_k}c_{d_k k}r_k`$, using its terminal subtree root $`d_k`$ and old relative amplitude $`c_{d_k k}`$. The ideal main and side outputs are

```math
h^*\ \text{on }\mathcal H\cup\mathcal T,\qquad
\beta a_i t_{ik} b_i^* r_k\ \text{on }\mathcal S,\qquad 0\ \text{elsewhere}.
```

Their combined distance to $`g`$ is at most $`(1+\beta)\xi`$. Also $`\|(h^*,r_{\mathcal S})\|\le1`$. The norm follows by disjoint support. These estimates allow signed old amplitudes and vanishing old branch probability.

Let $`r^0=U_0^T Q U_0x`$ be the frozen response from the [two response columns](weighted-circuit.md#two-response-columns). We use $`\|r^0-r\|\le\beta^2/\sqrt2`$. To reduce the main approximation error, center the prefix multiplier before inserting this proxy. With $`l=1/2-\beta^2/16`$ set on $`\mathcal H`$

```math
h_i=A_i\big[(1-l\beta^2/2)r_i-l(p_i-\beta^2/2)r_i^0\big],
\qquad
b_i=A_i v_i\big[1-p_i/2-(\Delta_i)^2/6\big].
```

On $`\mathcal T`$ keep $`h=h^*`$. The cosine moment bound gives $`0\le P_i-(1-p_i/2)\le p_i^2/8`$. Since $`0\le p_i\le\beta^2`$, it follows that $`|P_i-(1-lp_i)|\le\beta^4/16`$. The centered proxy costs at most $`\beta^4/(4\sqrt2)`$. For the second column include an independent uniform $`[-1,1]`$ multiplier for the last step in the moment estimate, as in the [original proof](weighted-repeat.md#two-nearby-vectors). Thus

```math
\|h-h^*\|\le(1/16+1/(4\sqrt2))\beta^4\lt .24\beta^4,\qquad
\|b-b^*\|\le\beta^4/8 .
```

Project $`(h,r_{\mathcal S})`$ radially onto the unit ball to obtain $`(\bar h,u)`$. By nonexpansiveness the joint error from $`(h^*,r_{\mathcal S})`$ is at most $`.24\beta^4`$. Put $`T=\sqrt{1-\|\bar h\|^2}`$, so $`\|u\|\le T`$. The working targets

```math
\bar h,\qquad \beta a_i t_{ik} b_i u_k
```

cost at most $`.256\beta^4+(1+\beta)\xi`$ relative to $`g`$. Indeed the main and side substitutions of the projected vector together are contractive because $`\beta|a_i t_{ik} b_i|\le1`$. The additional cost to replace $`b^*`$ is at most $`\beta^5/8`$, using $`\sum_k r_k^2\le1`$ even if many $`k`$ share an opener.

## A geometric bound for the correction

On the heavy labels define $`b_i^{\rm corr}=a_i(b_i-c\bar h_i)`$. We show that for sufficiently small fixed $`\xi`$,

```math
\boxed{\ \|b^{\rm corr}\|\le D(T)=D_0+2\beta T.\ }
```

Let $`W(t)`$ be the straight path in angles from the old frame to the new one, and let

```math
Y(t)=W(t)^T O W(t)x,\quad y=Y(1),\quad
A(t)=\operatorname{diag}(0,(a_i(t))_i),\quad C(t)=\sqrt{I-A(t)^2}.
```

Here $`A(t)`$ acts on all markers, distinct from the chain factors $`A_i`$. Write $`A=A(0)`$ and $`m=\|Av\|^2`$. The projection $`P`$ deletes the root coordinate. Directly from the formulas for $`b`$, $`h^*`$ and $`\bar h`$,

```math
\|b^{\rm corr}\|
\le\|A(v-cr)\|+\beta^2/6+.37\beta^4 .
```

Indeed the prefix error is at most $`\beta^4/8`$ in the coefficient of $`v`$, the final squared step costs $`\beta^2/6`$, and the error from $`\bar h-h^*`$ costs at most $`.24\beta^4`$. The multipliers $`A_iP_i`$ have modulus at most one.

The drift condition gives $`\|y-cr\|\le d`$. For $`c\gt 0`$ use $`\langle y,r\rangle\ge1-\delta^2/2=c`$ and unit norms. For $`c=0`$ the bound is automatic. Set $`e=\|C(0)(y-cr)\|`$. Then

```math
\|A(y-cr)\|\le\sqrt{d^2-e^2}.
```

We need to control marker motion from $`v`$ to $`y`$. The [frame derivative bound](records.md#from-angle-error-to-joint-error) gives $`\|\dot W(t)\|\le\beta\sqrt m`$ on every prefix and hence $`\|\dot Y(t)\|\le2\beta\sqrt m`$. Differentiating the scalar objective along the path gives the root component

```math
\dot Y_x(t)=-2\beta\langle Av,A(t)Y(t)\rangle .
```

For each split, the pair $`(a_i(t),C_i(t))`$ has speed at most $`\beta\sqrt m`$ almost everywhere. Use the prefix state immediately before the split. The incoming coordinate has its actual sign and the norm of the other coordinates is $`C_i(t)`$. Taking that norm is contractive, including through zeros. The root pair is constant. Consequently the unit vector

```math
Z(t)=(A(t)Y(t),C(t)Y(t))
```

has speed at most $`\sqrt5\,\beta\sqrt m`$. The cross terms vanish by differentiating each pair's squared norm, and the other terms cost at most $`4\beta^2m+\beta^2m`$ in squared speed.

If $`m=0`$ the path is stationary. Otherwise subtract the squared root velocity from the speed bound for $`Y`$ and project $`Z(t)`$ perpendicular to $`(Av/\sqrt m,0)`$. The perpendicular part of the first block has norm at most $`\|Z(t)-Z(0)\|\le\sqrt5\,\beta t`$. Hence

```math
\|P\dot Y(t)\|\le2\beta\sqrt{\|C(t)Y(t)\|^2+5\beta^2t^2}.
```

To bound the remaining term, $`\|A(1)r\|\ge\|\bar h\|-.24\beta^4-O(\xi)`$ follows by restricting to the main labels. Therefore

```math
\|C(1)r\|\le\sqrt{T^2+.48\beta^4+O(\xi)}
\le T+.70\beta^2+O(\sqrt\xi).
```

Use $`Y(t)=(y-cr)+cr+(Y(t)-y)`$ and the Lipschitz bound for $`C(t)`$ first from $`0`$ and then from $`1`$. This gives

```math
\|C(t)Y(t)\|\le e+cT+.70\beta^2+
\beta[(2+c)(1-t)+td]+O(\sqrt\xi).
```

The integral of $`[(2+c)(1-t)+td]^2+5t^2`$ over $`[0,1]`$ equals $`(10+4c+2d+cd)/3\le(10+\sqrt{20}+1/2)/3\lt 5`$. Apply the triangle inequality in the two-dimensional square root, then Cauchy–Schwarz in $`t`$, to get

```math
\|P(v-y)\|\le 2\beta(e+cT+.70\beta^2+\sqrt5\,\beta+O(\sqrt\xi)).
```

Finally $`\sqrt{d^2-e^2}+2\beta e\le d\sqrt{1+4\beta^2}`$. The coefficient of the remaining $`\beta^2`$ is bounded by $`2\sqrt5+1.4/8+1/6+.37/64\lt 4.82`$ before the vanishing cutoff error. This leaves room for the claimed $`5\beta^2`$. The term linear in $`\beta`$ is proportional to $`T`$, which is essential near a main response of norm one.

## A state of norm at most one

Define

```math
p=(1+\alpha^2/2)^{-1/2},\quad z=\sqrt3/2,\quad
\lambda_i=\frac{\beta a_i c}{zp^2},\quad
\rho=\left(1-\frac{\alpha^2}{4\beta T D(T)}\right)_+ .
```

Use $`\rho=0`$ at $`T=0`$, the continuous extension. The values $`\lambda_i`$ are known. The quantity $`\alpha/\beta`$ is at most $`1.14d+.09`$, and $`(1.14d+.09)^2+4(1-d^2)/3\le1.513`$. Thus

```math
p^4(1-\lambda_i^2)\ge 1-\alpha^2-4\beta^2 c^2/3\ge (1-\beta^2)^2 .
```

Prepare $`F/\sqrt2`$ on distinct active labels and put the unused norm on a spare label, where

```math
F=\left(
 1_{\rm ref},\ p\bar h,\ pzu,\
 \left(\frac{\beta\rho b_i^{\rm corr}}{pz\sqrt{1-\lambda_i^2}}\right)_{i\in\mathcal H}
 \right).
```

Call the last labels $`\widehat i`$. To verify the normalization let $`B_T=\beta D(T)/(1-\beta^2)`$. Then

```math
\|F\|^2\le 1+p^2\left(1-T^2/4+(4/3)(\rho B_T)^2\right).
```

The scalar $`B_T`$ is the convex combination $`\gamma \alpha+(1-\gamma)2T/5`$ with $`\gamma=(1-6\beta^2)/(1-\beta^2)`$. At $`T\gt 0`$,

```math
\rho B_T\le(B_T-\alpha^2/(4T))_+
 \le\max\{(\alpha-\alpha^2/(4T))_+,\,2T/5\}.
```

Each of these two entries, squared and multiplied by $`4/3`$, is at most $`T^2/4+\alpha^2/2`$. For the first, put $`k=T/\alpha`$. When $`k\ge1/4`$ the slack divided by $`\alpha^2`$ is

```math
\frac{(k-1)^2(3k^2+6k-1)}{12k^2}\ge0 .
```

For $`k\lt 1/4`$ the first entry is zero. For the second use $`16/75\lt 1/4`$. The case $`T=0`$ is immediate. Thus $`\|F\|^2\le 1+p^2(1+\alpha^2/2)=2`$.

## The terminal measurement and its errors

Use independent unbiased ordinary signs $`s_{\rm ref},s_i,s_k`$ for the reference, main and side labels. For each heavy $`i`$ give $`s_i`$ a partner $`b'_i\in\{-1,1\}`$ with joint law $`\Pr(s_i=s,b'_i=t)=(1+\lambda_i st)/4`$. Distinct blocks are independent. On ordinary labels put the ordinary signs into an unnormalized vector $`S`$. On the last labels put

```math
S_{\widehat i}=\frac{b'_i-\lambda_i s_i}{\sqrt{1-\lambda_i^2}} .
```

The POVM effect for a sign tuple of probability $`p_s`$ is $`p_s|S\rangle\langle S|`$. The second moment matrix is the identity on the active labels since each block is centered and whitened. The complementary outcome reports zero. Set omitted coordinates to zero on every outcome. On the active outcomes report

```math
Y_i=s_{\rm ref}s_i\quad(i\in\mathcal H\cup\mathcal T),\qquad
Y_k=t_{ik} b'_i s_k\quad(k\in\mathcal S,\ i=i(k)).
```

Every coordinate is bounded by one. For a side score, only cross terms between $`k`$ and its opener block survive. The correlations of $`b'_i`$ with $`s_i,S_{\widehat i}`$ are $`\lambda_i,\sqrt{1-\lambda_i^2}`$. Thus the means on $`F/\sqrt2`$ are exactly

```math
p\bar h_i,\qquad
\beta t_{ik}u_k\big(a_i c\,\bar h_i+\rho b_i^{\rm corr}\big).
```

The main bias relative to the working targets is at most $`1-p\le \alpha^2/4`$. The joint side bias is at most $`\beta T D(T)(1-\rho)\le \alpha^2/4`$. These are disjoint coordinate sets, so the combined error is at most $`\alpha^2/(2\sqrt2)`$. Adding the earlier $`.256\beta^4`$ and taking sufficiently small cutoff and synthesis errors proves the construction.

**Measurement stability.** On any actual reduced data state each main score selects one off-diagonal pair. Each side score selects a linear combination of two off-diagonal pairs with coefficient vector of norm at most one. The unordered pairs used by distinct outputs are disjoint, including when the opener is shared. For a density perturbation $`\Delta`$, the full change of means has norm at most $`2\|\Delta\|_F\le2\|\Delta\|_1`$. Joint vector error $`\nu`$ therefore costs at most $`4\nu`$ in the means. No dimension-dependent precision is implicit.

## Query accounting

Use the [available generators](weighted-circuit.md#available-operations) and their [ordered columns](weighted-circuit.md#ordered-columns-at-one-comparison-cost). The [incoming scalars](weighted-circuit.md#incoming-scalars) at the bounded number of chain tops and terminal roots are available at the same order. The only ordered products required are the old response multiplied by its strict or weak squared prefix and the frozen response multiplied by the strict prefix. Centering the prefix introduces an ordinary scalar multiple of the frozen column. The full updated response stays outside the growing comparison products. The same bounded proxy word is used in every row, and $`Q`$ occurs in the middle of both next responses. This avoids multiplying two growing query counts.

For clarity, if a column $`C`$ on a support disjoint from an anchor $`a_0`$ is available as the generator $`C\langle a_0|-|a_0\rangle C^\dagger`$, its commutator with the same column from a second anchor gives a coupling of strength $`\|C\|^2`$. Bracketing again multiplies a column by this scalar. Fixed polynomials in a fixed number of such scalars are therefore available at the largest of the existing call orders. In particular the two scalar inputs $`\|h\|^2`$ and $`\|r_{\mathcal S}\|^2`$ give the common radial multiplier $`1/\sqrt{\max(1,\|h\|^2+\|r_{\mathcal S}\|^2)}`$. This implements the projection, $`T`$ and $`\rho`$ by uniform polynomial approximation of continuous functions on compact intervals. One can clip the scalar arguments at their ideal endpoints for the approximation. The measurement correlations $`\lambda_i`$ are known diagonal data. There is no measurement of an unknown norm.

Finally apply the [normalization argument](weighted-circuit.md#normalize-without-learning-the-norm) with squared norm cap two. Its rotation multiplier $`\arcsin\sqrt{s/2}/\sqrt{s}`$ is continuous on $`1\le s\le2`$, including saturation. Analyze the ideal column first and approximate the bounded generator expressions to fixed joint tolerance. A fixed number of disjoint copies of the $`O_\xi(n^2)`$ labels fits in the data port for sufficiently large $`n`$. No initialized flag is needed. The cost is $`O(\log^2(n+2))`$ at fixed parameters. The terminal POVM is allowed by the model. Its physical implementation cost has not been bounded.
