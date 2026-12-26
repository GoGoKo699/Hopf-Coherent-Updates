# A positive comparison for sampled centers

[Stratified comparison](margin-strata.md) · [Starting estimates](margin-small.md#starting-estimates)

Use $`k=\lceil q^{2.2}\rceil`$, allowing a constant factor in $`k`$. The real depths of a group are $`d_1\lt \cdots\lt d_b`$ with $`b\le k`$. Assume

```math
d_j-d_{j-1}\le C_0 L/k,\qquad d_0=0 .
```

The proof also works with repeated depths. Let $`g_i=k^{-1/2}\sum_{j=1}^b e_{j,c_{d_j}(i)}`$ be the group features, $`v_G=\sum_i\sin\alpha_i\sin\phi_i\,g_i`$ and $`V_G=\|v_G\|^2`$. Write $`x'_j=C_{d_j}`$ for the sampled centers and take $`x'_j=0`$ for $`j\le0`$. Put $`p_j=\sin A_{d_j}`$, so the path coefficients of $`v_G`$ are $`p_j\sin x'_j/\sqrt k`$.

Shrink the fixed concentration neighborhood if needed. We have $`p_j\ge c_\beta\gt 0`$ and $`|x'_j|\le\Phi-\alpha_h\le\pi/2-c_\beta`$, where $`\Phi=\sum_i\alpha_i`$. Indeed the [threshold calculation](threshold.md#why-the-maximum-has-one-exceptional-position) gives $`z\lt .0025`$ and $`p_*\gt z`$ for its maximizing argument. In its stationary equation the left side at $`z`$ is below $`z`$, while the right side exceeds $`z`$ since the integrand for the ratio there is at least $`(1+s^2)/(1+z^2)^2`$ for $`0\le s\le1`$. Thus $`\alpha_h`$ approaches $`\arctan p_*\gt \arctan z`$ while $`\Phi`$ approaches $`\pi/2+\arctan z`$. The center bound follows by summing the removed radii. In particular

```math
U_G=k^{-1}\sum_j (x'_j)^2\le C_\beta V_G .
```

## Differences with a range of lags

Use $`a=.90`$, $`M=\lceil kq^{-1.50}\rceil`$ and weights

```math
\omega_m=\left(\frac M{M+m-1}\right)^a-
         \left(\frac M{M+m}\right)^a,\qquad m=1,2,\ldots .
```

They are positive and sum to one. Define

```math
\Delta_j=\sum_{m\ge1}\omega_m(x'_j-x'_{j-m}),\qquad
\mathcal E_G=\frac1k\sum_{j=1}^b\sum_{m\ge1}\omega_m(x'_j-x'_{j-m})^2 .
```

All lags $`m\ge k`$ give a zero past center, so one term of weight $`(M/(M+k-1))^a`$ suffices for that tail. Jensen gives $`k^{-1}\sum_j\Delta_j^2\le\mathcal E_G\le4U_G`$.

We will prove

```math
\frac1k\sum_{j=1}^b p_j\sin x'_j\,\Delta_j\ge c_\beta\mathcal E_G . \tag{A}
```

The difficulty is that $`A_{d_j}`$ decreases but $`p_j`$ may initially increase. We first give a bound at any cut $`1\le l\le b`$,

```math
\sum_{j=1}^l \left(\frac M{M+l-j}\right)^a (x'_j)^2
\le 6000\sum_{j=1}^l\sum_{m\ge1}\omega_m(x'_j-x'_{j-m})^2 . \tag{B}
```

To prove it, use the weighted Euclidean norm on the left and put $`r=M+l-j`$. Replace $`x'_j`$ by the average of $`x'_{j-m}`$ over the $`r`$ integers $`r\le m\lt 2r`$. By Jensen the coefficient of $`(x'_i)^2`$ in the new squared norm, with $`t=M+l-i`$, is at most

```math
M^a\sum_{t/3\lt r\le t/2}r^{-1-a}
\le (M/t)^a\left[(3^a-2^a)/a+O(1/M)\right].
```

The inequality follows by comparing the decreasing summand with its integral, since $`t\ge M`$. The constant in brackets is below $`.914`$ for all large $`q`$, so this averaging map has norm at most $`.96`$. The difference from the average therefore has norm at least $`.04`$ times the original norm. On $`r\le m\lt 2r`$ we have $`\omega_m\ge aM^a/(3r)^{1+a}`$. Jensen applied to the differences now proves (B), since $`3^{1+a}/(a\cdot .04^2)\lt 6000`$.

Set $`f(x)=1-\cos x`$. By convexity,

```math
\sin x'_j(x'_j-x'_{j-m})\ge f(x'_j)-f(x'_{j-m})+c_\beta(x'_j-x'_{j-m})^2 ,
```

with $`c_\beta\gt 0`$ by the uniform bound on $`|x'_j|`$. In the initial segment with $`A_{d_j}\gt \pi/2`$ all current and past centers have magnitude below $`.003`$, since we can take $`\Phi\le\pi/2+.003`$. There $`p_j\ge.99`$ and the quadratic coefficient before multiplication by $`p_j`$ can be $`.49`$.

For fixed $`m`$ the sum of $`p_j(f(x'_j)-f(x'_{j-m}))`$ is

```math
\sum_{j=1}^b(p_j-p_{j+m})f(x'_j)
```

with $`p_i=0`$ for $`i\gt b`$. Only positive jumps $`p_{l+1}-p_l`$ can cause a loss. Each such $`l`$ is in the initial segment just described, and their total rise is at most $`1-\cos(.003)\lt 5\cdot10^{-6}`$ by unimodality. For each jump the loss after summing the weights is at most

```math
(p_{l+1}-p_l)\sum_{j=1}^l f(x'_j)\sum_{m\gt l-j}\omega_m
\le\frac{p_{l+1}-p_l}{2}\sum_{j=1}^l (x'_j)^2\left(\frac M{M+l-j}\right)^a .
```

By (B) the total loss is at most $`.015`$ times the quadratic sum on the initial segment, absorbed by the coefficient $`.99\cdot.49`$. The remaining indices retain their fixed positive coefficient. This proves (A).

## Column cost and signed gain

Put

```math
b'_G=\frac1{\sqrt k}\sum_{j=1}^b \Delta_j e_{j,c_{d_j}(h)},\qquad
B_0=L(M/k)^a=O(Lq^{-1.35}).
```

The [partial-sum construction](margin-centers.md#a-bounded-linear-transformation-of-the-masses) realizes the right factors for $`b'_G`$ with divisor $`O_\beta(B_0)`$. Here are the details of the normalization. Start from the $`L`$-depth radius features normalized by $`1/\sqrt L`$. Select the sibling at each depth and apply the negative of its side sign. The entries are the one-depth increments of $`C_d`$ divided by $`\sqrt L`$. Sum over the disjoint intervals $`(d_{j-1},d_j]`$ with operator norm at most $`\sqrt{C_0L/k}`$. For a lag $`m`$ the triangular sum of the most recent $`\min(m,k)`$ such entries has norm at most $`\min(m,k)`$ by summing shifted copies. The weighted average therefore costs at most

```math
\sum_m\omega_m\min(m,k)=\sum_{s=0}^{k-1}(M/(M+s))^a
\le C M^a k^{1-a}.
```

Multiplication by $`\sqrt{L/k}`$ gives the required normalization. The combined norm is $`O(B_0)`$. Embed the output on the indicated path coordinates, padding the common vector space by zeros. Use the candidate orthogonal dilations, exterior covariance and polynomial selectors from the partial-sum construction, including the Hermite weights on the physical list. All candidate transformations divided by a common $`C B_0`$ are contractions. Each right factor thus has error $`O(B_0 K)`$ before division, uniformly over all borrowed inputs. Each uses a fixed number of calls.

Use $`R=\lceil q^{.50}\rceil`$ [symmetric exterior comparisons](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations) with left marker features $`g_i`$, the right vector $`b'_G`$ and the ordinary unshifted [exceptional-marker column](endpoint-prefix.md#the-exceptional-marker-without-an-index-oracle). Write $`J_l`$ for the resulting unscaled root skews, using the ideal restricted rotations with the physical list. With $`T_c=q^{1.335}/L`$ they satisfy

```math
\begin{aligned}
\|J_l\|&\le C(\sqrt{\mathcal E_G}+B_0 K),\\
\frac{T_c}R\sum_{l=1}^R s b_s^\dagger\mathrm i J_l b_s
 &\succeq [cT_c\mathcal E_G-C(T_c/R)V_G-CK] I,\qquad s=\pm1 .
\end{aligned} \tag{C}
```

Indeed the column bound uses $`\|b'_G\|^2\le\mathcal E_G`$. Symmetry cancels the real part of the projected list. The leading scalar term is a positive bounded factor times $`v_G\cdot b'_G`$, estimated in (A). The averaged exterior error is at most $`C\sqrt{V_G\mathcal E_G/R}`$, using the full projected sine vector including every off-path coefficient. The change to the physical list at the marker end and replacement of the anchor cost $`O(\sqrt{K\mathcal E_G}+B_0 K)`$ including the right-factor error. Apply Young's inequality and use $`T_c B_0=O(q^{-.015})`$ to obtain (C).

For common small strength $`\kappa`$ use the [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) at times $`\kappa T_c/R`$. The sum of the absolute rotation sizes is $`O(\kappa T_c B_0)=o(\kappa)`$. Thus the total substitution cost is $`O(\kappa K)`$ in concentration and the displacement is $`O(\kappa)`$ globally. In concentration before substitutions the sum of the displacement bounds for one fixed group is at most $`C\kappa\sqrt{T_c\mathcal E_G+K}`$. The remainder after subtracting all the linear terms is bounded by $`C\kappa^2(T_c\mathcal E_G+K)`$ by the same column estimate and the product expansion. These comparisons are in direct sum over the group labels, keeping a single choice of label basis throughout the $`R`$ comparisons. Their call count is $`O_\beta(q^{.50})`$ per partition.

## Paying for the remaining cosine term

Let $`T=q^{2.2}(\ln q)^2/L`$. If the coefficient of the cosine error is bounded by $`C T q^{-1.98}`$, then

```math
C T q^{-1.98}\left(\frac1k\sum_j (x'_j)^4\right)^{1/2}
\le o(T_c)\mathcal E_G+o(q^{.99}/L)V_G .
```

Indeed write $`x'_j=\Delta_j+y_j`$ where $`y_j=\sum_m\omega_m x'_{j-m}`$. We have $`\sum_j y_j^2\le k U_G`$ and $`\max_j y_j^2\le (a/M)k U_G`$ by Jensen and $`\max\omega_m\le a/M`$. Thus

```math
\left(\frac1k\sum_j (x'_j)^4\right)^{1/2}
\le 2\sqrt k\,\mathcal E_G+2\sqrt{ak/M}\,U_G .
```

The two resulting coefficients are $`O(q^{1.32}(\ln q)^2/L)`$ and $`O(q^{.97}(\ln q)^2/L)`$ respectively. The exterior loss in (C) has coefficient $`O(q^{.835}/L)`$. A local prefix comparison of strength at least $`c q^{.99}/L`$ on the same labels absorbs both losses involving $`V_G`$.
