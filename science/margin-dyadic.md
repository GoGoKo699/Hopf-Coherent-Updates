# A test using successive dyadic averages

[Odd and even tests](margin-leverage.md) · [Derivative at a marker](margin-common.md#reading-an-unoccupied-marker) · [Improvement bounds](endpoint-margin.md)

A dyadic choice of profiles saves a factor $`L^{a/2}`$ in the factorization of the signed input. The averages along a random path form a matrix martingale. We compare its increments to its past values, removing exceptional directions only in the sampled intervals. The resulting necessary condition concerns a different family and a different centering from the [smooth test](margin-leverage.md#a-test-on-the-update-itself). A response estimate is still needed to improve the unrestricted upper bound.

## Profiles and conclusion

Use the [zero-tree model and matrix notation](margin-leverage.md#model-and-scales) with $`N=2^L`$, $`n=N-2`$, $`1\le Q\le C_0\ln L`$, borrowed dimension $`B`$, and $`0\lt \beta\le1/8`$ fixed. Let

```math
0\lt \theta\lt 1,\quad 0\lt a\lt (1-\theta)/2,\qquad H=\lfloor L^\theta\rfloor,\quad r=L^{-a}.
```

Choose $`h`$ uniformly in the dyadic interval $`[7N/16,8N/16)`$. Let $`I_j(h)`$ be the dyadic cell containing $`h`$ of size $`2^{D-j}`$, with $`D=\lfloor L/2\rfloor`$. Put $`m=\lceil40\log_2 L\rceil`$ and let $`J`$ be the largest multiple of $`m`$ with $`D-J\ge\lceil L/3\rceil`$. Independently sample $`H`$ endpoints $`j`$ without replacement from $`m,2m,\ldots,J`$, getting a set $`S`$.

For each endpoint take the two cells $`I_j^\pm`$ obtained from $`I_j(h)`$ by shifting its cell index by $`\pm 2`$, cyclically within $`I_{j-m}(h)`$. Work on draws without wraparound at any endpoint, an event of probability $`1-O(L2^{-m})`$. The cells at an endpoint of size $`2^d`$ are at distances between $`2^d`$ and $`3\cdot 2^d`$ on opposite sides. The selected cells are disjoint.

Use the [arccosine rule](margin-leverage.md#choose-the-response-to-give-the-odd-block) with $`v_h^2=x_*`$. On **each side** order the selected positions outwards from $`h`$. Give each position in a selected cell of size $`2^d`$ weight $`\psi=1/(H2^d)`$ and apply the rule in this order. In other words, start with $`A=\alpha_*`$ and at each position replace $`A`$ by

```math
A'=\arccos\big(\cos A-(\cos\alpha_*-\cos\Phi_*)\psi\big),\qquad
v_i^2=(A'-A)/(2\kappa).
```

Unselected weak masses vanish. Use independent uniform signs for the square roots. Both lists of masses agree in outward order. The gaps between positions need not agree.

For the actual circuit $`C_v`$ and the real plane vector $`F`$ at $`v`$, define

```math
J_j=\mathbb E_\sigma\frac1{|I_j(h)|}\sum_{i\in I_j(h)}
F^\dagger\left.\frac{d}{dt}C_{(v+t|i\rangle)/\|v+t|i\rangle\|}\right|_{t=0} I_i^{\rm in}.
```

Here $`I_i^{\rm in}`$ embeds the borrowed register at marker $`i`$. Hold $`F`$ fixed in the derivative. For any matrix sequence $`X_0,\ldots,X_J`$ define its centered sequence by

```math
\mathcal C_0(X)=0,\qquad
\mathcal C_j(X)=(1-r)\mathcal C_{j-1}(X)+X_j-X_{j-1}.
```

Equivalently subtract an exponentially weighted average of the earlier values. Form the horizontal matrix $`\mathcal J_r=[\mathcal C_j(J_\bullet)]_{j=0}^J`$.

**Theorem.** Suppose the uniform joint error is $`\epsilon_n\le\epsilon_*`$. Fix $`0\lt \eta\lt 1/2`$. For large $`L`$, with probability at least $`1-\eta`$ over $`h,S`$, the draw has no wraparound and

```math
\boxed{\epsilon_*^2-\epsilon_n^2
\le C\left[
\sqrt{\frac{r Q(\ln L)^4}{H L}}\,
s_{\lceil(1-\eta)B\rceil}(\mathcal J_r)
+\frac Q{L^2}\sqrt{\frac{\ln L}{H}}+L^{-10}
\right].}                                                        \tag{1}
```

The singular values are in decreasing order and $`C`$ may depend on the fixed parameters. For example, at $`\theta=3/4`$ and $`a=1/10`$, reaching order $`(\ln L)/L^2`$ requires the indicated singular value to be at least $`cL^{-43/40}/(\ln L)^{3/2}`$. An upper estimate of $`L^{-9/8}`$ times any fixed power of $`\ln L`$ on a set of probability greater than $`\eta`$ would then give a stronger upper exponent. This estimate remains open.

## Small increments after normalization

Let $`E_j`$ be the average of the [diagonal query blocks](margin-leverage.md#model-and-scales) $`B_i`$ on $`I_j(h)`$, and put $`A_j=\mathcal C_j(E)`$. Conditional on $`I_{j-1}(h)`$, the two choices of $`E_j-E_{j-1}`$ are $`\pm d_j`$ with equal probability. Define

```math
\lambda=L^{-40},\qquad M_j=\lambda I_{QB}+\sum_{k=0}^{j-1}A_k A_k^\dagger,\qquad
Y_j=M_j^{-1/2}A_{j-1},\qquad Z_j=M_j^{-1/2}d_j .
```

Use $`1\le j\le J`$ and include $`M_{J+1},Y_{J+1}`$. Denote the unnormalized Frobenius norm by $`\|\cdot\|_{\rm F}`$ and write $`N_0=QB\ln L`$. Since $`\|A_k\|\le2\sqrt Q`$, telescoping log determinants gives pathwise

```math
\sum_{j=1}^{J+1}\|Y_j\|_{\rm F}^2\le C N_0.
```

Indeed adding $`A A^\dagger`$ to $`M`$ increases the log determinant by $`\sum_i\ln(1+s_i^2)`$ with $`s_i=s_i(M^{-1/2}A)`$, and the squared singular values after normalization by the **updated** matrix are $`s_i^2/(1+s_i^2)\le\ln(1+s_i^2)`$. This follows by factoring $`M+A A^\dagger`$ through $`M^{1/2}`$.

Write $`b(X)=\sum_i\min(1,s_i(X)^2)`$. For $`X=(1-r)Y_j\pm Z_j`$ with the realized sign, $`b(X)\le 2\|Y_{j+1}\|_{\rm F}^2`$ by the same update formula. Also $`b(Z_j)\le 2b(X)+2\|Y_j\|_{\rm F}^2`$. Indeed $`b(Z)`$ is the minimum of $`\operatorname{rank}R+\|Z-R\|_{\rm F}^2`$ by singular value truncation, so we can use the minimizer for $`\pm X`$. Thus $`\sum_j b(Z_j)\le C N_0`$.

Let $`Z_j^s`$ retain just the singular values at most $`\tau=r^{3/2}`$. We claim

```math
\mathbb E_h\sum_j\operatorname{rank}(Z_j-Z_j^s)\le C r^{-2}N_0,\qquad
\mathbb E_h\sum_j\|Z_j^s\|_{\rm F}^2\le C r N_0 .                    \tag{2}
```

Put $`b_\tau(X)=\sum_i\min(\tau^2,s_i(X)^2)`$. It suffices to show $`\mathbb E_h\sum_j b_\tau(Z_j)\le CrN_0`$ since each removed singular value costs $`\tau^2=r^3`$. Use

```math
\mathcal F(X)=\sup_{\|U\|\le1}\left(
\operatorname{Re}\operatorname{Tr}(U^\dagger X)-\tfrac r2\|U\|_{\rm F}^2\right)
=\sum_i f(s_i(X)),
\quad
f(s)=\begin{cases}s^2/(2r)&s\le r,\\s-r/2&s\gt r.\end{cases}
```

Indeed in singular coordinates keep only the diagonal and optimize each entry.

Condition on the parent, suppress $`j`$, let $`Y'=(1-r)Y`$, and let $`Z^c`$ discard the singular values of $`Z`$ above one. We have

```math
\mathbb E[\mathcal F(Y_{j+1})\mid I_{j-1}]
\ge \tfrac12\sum_{\pm}\mathcal F(Y'\pm Z^c)
-C(\|Y\|_{\rm F}^2+b(Z)).                                         \tag{3}
```

Replacing $`Z`$ by $`Z^c`$ in the sum of $`f(s/\sqrt{1+s^2})`$ costs at most $`\operatorname{rank}(Z-Z^c)`$ by singular value interlacing, because this function is increasing and bounded by one. Removing the normalization then costs at most $`\sum_i s_i^2`$ since $`f`$ is 1-Lipschitz and $`s-s/\sqrt{1+s^2}\le s^2`$.

Let $`P_0,Q_0`$ project onto the left and right singular spaces of $`Y'`$ of values at most $`r/2`$, including null spaces. Their total codimension is at most $`8\|Y\|_{\rm F}^2/r^2`$. In the variational formula at $`Y'\pm Z^c`$ take the optimizer at $`Y'`$ plus or minus a matrix $`\Psi=P_0\Psi Q_0`$ of norm at most $`1/2`$. This remains feasible since the optimizer on this block has norm at most $`1/2`$. Align $`\Psi`$ with the singular vectors of $`P_0 Z^c Q_0`$ and use singular values $`\min(s_i,\tau)/r`$, at most $`1/2`$ for large $`L`$. Averaging the signs gives

```math
\tfrac12\sum_{\pm}\mathcal F(Y'\pm Z^c)
\ge\mathcal F(Y')+\frac1{2r}\sum_i\min(s_i(P_0Z^cQ_0)^2,\tau^2)
\ge\mathcal F(Y)+\frac1{2r}b_\tau(Z^c)-C\|Y\|_{\rm F}^2 .
```

Indeed the compression loses at most $`\tau^2`$ times the total codimension in the sum by interlacing, and $`\mathcal F(Y)-\mathcal F(Y')\le\|Y\|_{\rm F}^2`$ since $`f'(s)\le s/r`$. Combine with (3) and telescope. As $`\mathcal F(Y_{J+1})\le B`$ and $`Y_1=0`$, this bounds $`\mathbb E_h\sum_j b_\tau(Z_j^c)`$ by $`CrN_0`$. Restoring the singular values above one costs at most $`\tau^2\sum_j b(Z_j)\le Cr^3N_0`$, proving (2).

## From increments to opposite cells

For an endpoint $`j`$ put $`u=j-m`$. On a path within this window use $`M=M_{u+1}`$, fixed at the ancestor. Let $`P'`$ be the projection perpendicular to the images of all

```math
M^{-1/2} M_k^{1/2}(Z_k-Z_k^s),\qquad u\lt k\le j.
```

Replace $`E_j`$ by

```math
E_j^c=E_u+M^{1/2}P' M^{-1/2}(E_j-E_u).
```

The change has rank at most the sum of the discarded ranks in the window. For $`b_*=\max_{u\lt k\le j}\|P'M^{-1/2}M_k^{1/2}\|`$, each projected increment $`P'M^{-1/2}(E_k-E_{k-1})`$ has norm at most $`b_*\tau`$. Thus $`\|P'M^{-1/2}A_t\|\le1+m b_*\tau`$ for $`u\le t\le j`$ by the centering recursion and $`M\succeq A_u A_u^\dagger`$. By the definition of $`M_k`$,

```math
b_*^2\le1+m(1+m b_*\tau)^2,\qquad b_*^2\le C m
```

for large $`L`$ since $`m^3\tau^2=o(1)`$. Consequently

```math
\|M^{-1/2}(E_j^c-E_u)\|_{\rm F}^2
\le C m^2\sum_{k=u+1}^j\|Z_k^s\|_{\rm F}^2 .                       \tag{4}
```

Let $`O_j`$ be the difference of $`E_j`$ at the cells $`I_j^+,I_j^-`$, and $`O_j^c`$ the corresponding difference of $`E_j^c`$. Each shift permutes the descendants of the ancestor, so (4) controls the conditional mean normalized energy of $`O_j^c`$ up to a factor four. The conditional mean of $`O_j^c`$ itself is zero. This uses the cyclic convention, including draws with wraparound.

Write $`O=H^{-1}\sum_{j\in S}O_j`$ and similarly $`O^c`$. For fixed $`S`$ accumulate the latter sum from coarse to fine. Measure squared Frobenius energy with the inverse of $`M_{u+1}`$ before adding each term and the inverse of $`M_{j+1}`$ afterwards. Increasing $`M`$ can only decrease the energy, and at the earlier normalization the cross term vanishes in conditional expectation since the preceding sum is known on the ancestor. Now average over $`S`$ with inclusion probability $`H m/J`$. By (2), (4) and disjointness of the windows,

```math
\begin{aligned}
B^{-1}\mathbb E\operatorname{rank}(O-O^c)
 &\le C (H m/J) r^{-2}Q\ln L=o(1),\\
B^{-1}\mathbb E\|M_{J+1}^{-1/2} O^c\|_{\rm F}^2
 &\le C\frac{m^3 rQ\ln L}{HJ}
 \le C\zeta^2,\qquad \zeta^2=\frac{rQ(\ln L)^4}{HL}.
\end{aligned}
```

Thus with $`\mathcal A=[A_j]_{j=0}^J`$ horizontal,

```math
O=\mathcal A D_1+L^{-20}D_0+(O-O^c),\qquad
\mathbb E(|D_1|_2^2+|D_0|_2^2)\le C\zeta^2,                           \tag{5}
```

where the vertical stack of $`D_0,D_1`$ is $`[L^{-20}I,\mathcal A]^\dagger M_{J+1}^{-1} O^c`$ and $`|X|_2^2=\|X\|_{\rm F}^2/B`$.

## Return to the joint error

On draws without wraparound the [signed projection formula](margin-leverage.md#choose-the-response-to-give-the-odd-block) applies with this $`O`$. The ordered lists agree on the two sides, so the same phase calculation gives $`v_i P_i=\pm c_S\psi_i`$ up to exponentially small total error. In particular the sign-averaged $`F^\dagger(C_v-V)P`$ equals $`c_S W^\dagger O`$ up to exponentially small normalized trace error with $`W`$ as there.

For the [identity-query term](margin-leverage.md#the-identity-query-term-on-a-selected-subspace), use the same positive matrices $`A_i'`$ and dyadic differences of mean normalized trace norms $`a_l`$ as in that argument. In a pair of cells of size $`2^d`$ the coefficients $`f_iP_i`$ cancel in total and have magnitude at most $`C/(H2^d)`$ with successive differences inside each cell at most $`C/(H2^{2d})`$, up to exponentially small total error. This follows from the same arccosine rule and the constant weights in the cell.

The contribution from the $`l`$th dyadic difference, averaged in normalized trace norm over the centers without wraparound, is at most $`C 2^{-|l-d|}a_l/H`$. For $`l\lt d`$ subtract a constant coefficient on each aligned subcell of size $`2^{l+1}`$ where the difference sums to zero. For $`l\ge d`$ subtract the value of the difference at $`h`$ under both sets of weights. A change is possible only within $`3\cdot2^d`$ of a boundary of a cell of size $`2^l`$. For each such cell only $`O(2^d)`$ centers can contribute its constant value, counting both the original and the shifted cells. These bounds use a center count comparable to $`N`$. Thus the same entropy and Cauchy–Schwarz estimates give an expected cost at most $`CQ L^{-2}\sqrt{(\ln L)/H}+O(L^{-20})`$ on the no-wrap event.

Finally the [marker derivative calculation](margin-common.md#reading-an-unoccupied-marker) gives $`|J_j-W^\dagger E_j|_2`$ exponentially small. The tested cells can now contain occupied markers. Differentiating the normalized response adds $`-v_i v`$ to the direction $`|i\rangle`$, costing $`O(Q|v_i|)`$ in the derivative by the product rule. This averages to at most $`CQ|I_j(h)|^{-1/2}`$. All other estimates there apply verbatim. The centered stack therefore differs from $`W^\dagger\mathcal A`$ by exponentially little in normalized Hilbert–Schmidt norm.

Apply the [singular subspace argument](margin-leverage.md#centering-and-a-necessary-singular-value-bound) to (5). Outside an event of probability at most $`\eta`$ we can require no wraparound, the preceding identity-query bound up to a fixed multiplier, $`|D_0|_2+|D_1|_2\le C_\eta\zeta`$ and $`\operatorname{rank}(O-O^c)\le\eta B/4`$ by Markov's inequality. Intersect the kernel of $`O-O^c`$ with the complement of the right singular directions of $`D_1`$ above $`C'_\eta\zeta`$, losing at most another $`\eta B/4`$ dimensions. Remove also the first $`\lceil(1-\eta)B\rceil-1`$ left singular directions of $`\mathcal J_r`$ and the $`o(B)`$ left directions where its discrepancy from $`W^\dagger\mathcal A`$ exceeds $`L^{-20}`$. At least $`\eta B/3`$ dimensions remain. The compressed trace of the joint error inequality on $`P`$ gives (1). The [extension to arbitrary depths](margin-leverage.md#arbitrary-depths) applies without change.

## What changes in the response bound

The [two-direction test](margin-diffuse.md) applies with the same distant markers and the present profiles, conditioning on no wraparound. Its bound acquires a factor $`r^{-1/2}`$. To see this, use only the dyadic center interval specified here. The excluded set of centers has relative size $`O(L2^{-m})`$ and depends only on $`h`$. For the interval selection in that proof, one may define the original response on excluded centers by the smooth test instead. The extra squared action cost is $`O(L2^{-m})`$ by unitarity, so include $`L^{-18}`$ in the additive error instead of $`L^{-30}`$. In the Parseval step extend the normalized sequence by zero. Its dyadic conditional averages have orthogonal successive differences in the sum of squared Frobenius norms over all centers. In the centered sequence each difference recurs with squared coefficients summing to at most $`1/(1-(1-r)^2)\le1/r`$. The dyadic cell containing a retained center also lies within the interval used in that step by the same boundary exclusion. Thus the trace bound costs an extra $`r^{-1/2}`$. For the stratified example the same shell counts apply since the two occupied cells at each scale have equal outward mass lists and distances between one and three cell widths. The boundary probability estimate uses only that distance bound.

Consequently the gain in (1) from the factor $`\sqrt r`$ is offset by $`r^{-1/2}`$ if one uses just this two-direction estimate. A sharper argument would have to control the centered sequence itself or its contribution to the signed gain.
