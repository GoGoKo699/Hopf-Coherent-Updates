# Why increasing the number of sampled depths needs a different calculation

[Stratified comparison](margin-strata.md) · [Radius calculation](margin-sine.md) · [Many unknown splits](margin-many.md) · [Skew part](margin-product.md)

An obvious enlargement of the stratified construction would put $`L^\gamma`$ depths on every label and spend a polynomial divisor to compute the same sine predictor. Even allowing **any fixed polynomial divisor**, this operation requires polynomially many calls. The argument uses a family with only one variable mass split per response. Its location varies over many possible windows. Taking a high finite difference and controlling many singular values at once makes the divisor affordable in the lower bound.

## Statement

Use the [zero-helper model of the many-split test](margin-many.md#statement), with fixed $`0\lt \beta\le1/8`$, $`n=2^L-2`$, $`q=\lceil\ln L\rceil`$ and signed square roots of the squared responses. The $`Q`$-call unitary $`C_u`$ is fixed before the response is chosen. Write $`X=J_{\rm out}^\dagger C_u J_{\rm in}`$ for any fixed extraction using **all** $`B`$ borrowed dimensions at both ends. Use $`|V|_p=(\operatorname{Tr}[(V^\dagger V)^{p/2}]/B)^{1/p}`$, with the same denominator for rectangular matrices. The absolute value $`|\cdot|_1`$ below is thus a normalized trace norm.

Fix $`0\lt \gamma\le1`$ and $`L^\gamma\le k\le L`$. Choose one depth in each of $`k`$ consecutive bins of lengths differing by at most one. Call the resulting set $`G`$. In the notation of the [stratified comparison](margin-strata.md#larger-groups-and-their-three-comparisons), set

```math
p_G=\frac1{\sqrt k}\sum_{d\in G}\sin A_d\, e_{d,h_d},\qquad
(v_{0G})_{dc}=\frac1{\sqrt k}\sum_{i:c_d(i)=c}\sin\alpha_i\cos\phi_i ,
\qquad
(b_G)_{dc}=\frac{\operatorname{sgn}(c-h_d)m_{dc}}{\sqrt k},\quad
D_G=\|b_G\|^2 .
```

Here $`h`$ is the exceptional position, $`A_d`$ the radius in its prefix, and $`m_{dc}`$ the mass in prefix $`c`$ at depth $`d`$. Use Hermitian Clifford generators $`\Gamma`$ linear on real vectors with $`\{\Gamma(v),\Gamma(w)\}=2(v\cdot w)I`$.

**Theorem.** Let $`1\le R\le L^b`$ be a known divisor, where $`b`$ is any fixed constant. Fix $`C\gt 0`$ and $`a\ge0`$. On the profiles below, each of the following uniform requirements has the indicated call lower bound.

- For $`P_G=p_G`$ or $`v_{0G}`$, require $`|R X-\Gamma(P_G)|_1\le Cq^a\sqrt{D_G}`$. Then $`Q\ge L^\alpha`$ eventually for every $`0\lt \alpha\lt \gamma/4`$.
- Require $`|R(X-X^\dagger)-[\Gamma(v_{0G}),\Gamma(b_G)]|_1\le C q^a D_G`$. Then $`Q\ge L^\alpha`$ eventually for every $`0\lt \alpha\lt \gamma/4`$.

The same bounds hold if the target is a fixed direct sum of such blocks over the borrowed space, with possibly different choices of $`G`$ and Clifford representation in each block. Use the dimension-weighted average of the displayed error allowances for this version, with one common divisor. The error controls the full matrix, including its off-diagonal blocks. A block diagonal extraction meeting the corresponding operator norm allowances on each block suffices. The case $`k=L`$ tests every depth.

## Move a single mass split

Put $`M=\lfloor L^\gamma/q^{a+2}\rfloor`$, $`K_0=\lfloor L/(12M)\rfloor`$ and $`s=\lfloor K_0/8\rfloor`$. Use $`M`$ disjoint consecutive windows of $`K_0`$ band indices each, starting at $`\lceil L/3\rceil`$. Write $`l_j`$ for the start of window $`j`$. Also use a fixed spectator window of length $`K_0`$ starting at $`\lceil 3L/5\rceil`$. All bands lie below $`7L/10`$ for large $`L`$. Choose $`h`$ uniformly among the integers in $`[2^{L-2},3\cdot 2^{L-2})`$. Give $`h`$ mass $`x_*`$ and choose **one** active window $`j`$.

Band $`\ell`$ consists of distances $`2^\ell\le r\lt 2^{\ell+1}`$. Let $`H_\ell=\sum_{r=2^\ell}^{2^{\ell+1}-1}1/r`$. In the first and last $`s`$ bands of window $`j`$, respectively, let $`\sigma_j(\ell)`$ be $`+1`$ and $`-1`$. Assign

```math
x_{h\pm r}=\frac{w}{rH_\ell}(1+t\sigma_j(\ell)),\qquad
w=\frac{1-x_*}{8s},\qquad -1/4\le t\le1/4 .
```

In every spectator band assign $`x_{h\pm r}=w'/(rH_\ell)`$ with $`w'=(1-x_*)/(4K_0)`$. Other weak masses vanish. Each window in use carries total mass $`(1-x_*)/2`$, counting both sides. The masses stay within the marker range, $`w,w'\asymp M/L`$, and the largest weak mass is exponentially small. For the swapping reflection use arbitrary signs on the square roots. Couple the different values of $`t`$ with identical signs.

For each $`G`$, uniformly in $`j,t`$,

```math
\mathbb E_h D_G\le C_\beta M/L^2.                                      \tag{1}
```

Indeed at cell size $`2^u`$ the band at scale $`\ell`$ contributes an off-path mass vector of mean squared norm at most $`Cw^2 2^{-|u-\ell|}`$ as in the [many-split calculation](margin-many.md#independent-redistributions-at-separated-scales). For $`u\le\ell`$ bound the largest cell mass. For $`u\gt \ell`$ bound the probability of running into a cell boundary. Summing the square roots and squaring gives an upper bound of $`Cw^2`$ times the sum of $`2^{-|u-\ell|/2}`$ over occupied bands, since the sum over all bands is bounded. For $`u=L-d`$ with $`d\in G`$, at most $`Ck/M`$ samples lie in the two occupied windows. The geometric tails beyond each end add $`O(1)`$, and $`k/M\to\infty`$. Dividing by $`k`$ proves (1).

## What a high difference has to produce

Fix a positive even integer $`m`$, independent of $`L`$, and use the centered difference

```math
\mathcal D_m F=\sum_{i=0}^m(-1)^{m-i}\binom mi F\left(\frac{i-m/2}{2m}\right).
```

It kills every polynomial in $`t`$ of degree less than $`m`$.

For $`l_j+K_0/3\le u\le l_j+2K_0/3`$ use the selected path coordinates at depths $`d=L-u`$. There are $`\asymp k/M`$ such coordinates for every $`G`$, by counting the bins wholly inside the range and those touching it. Except on a set of centers of probability $`O(L 2^{-K_0/5})`$, simultaneously at all these cell sizes the path cell contains all of the nearer bands and none of the farther bands. In fact the distance of $`h`$ from either boundary only needs to be at least $`2^{l_j+s}`$. All spectator masses lie outside. Consequently on these coordinates

```math
\sqrt k\, (p_G)_{d,h_d}=\sqrt k\, (v_{0G})_{d,h_d}
=\sin(\theta+\omega t)+O_\beta(e^{-cL}),
\quad
\theta=\alpha(x_*)+\kappa(1-x_*)/4,\qquad \omega=\kappa(1-x_*)/4 ,
```

where $`\kappa=\beta^2/(4z_*)`$. The occupied mass inside the path cell is symmetric, so its center is zero. Integrating cosine over its concatenated phase cells gives the stated real coefficient, and $`\alpha(X)=\kappa X+O_\beta(X^2)`$ controls the radius. The absolute difference of the sine is $`\sin\theta\,(2\sin(\omega/(4m)))^m\gt 0`$. Thus for good centers

```math
\|\mathcal D_m P_G\|\ge c_{\beta,m}/\sqrt M .                       \tag{2}
```

The Clifford matrix of this difference has every singular value equal to its vector norm.

For the skew target, let $`e`$ be the unit vector uniform on the same path coordinates. At cell sizes $`2^u`$ in the middle third of the spectator window with $`L-u\in G`$, take all the cells meeting the right-side band at $`\ell=u+2`$. There are at most six cells per depth, entirely to the right of the path cell. They are too far out to contain any active mass. The restriction of $`b_G`$ to these coordinates is independent of $`t`$ and has norm at least $`c w'/\sqrt M\ge c'\sqrt M/L`$ by the mass $`w'`$ in each band and Cauchy–Schwarz. Let $`y`$ be this restriction normalized. Then $`e\cdot b_G=0`$, and $`y\perp e`$. For $`V_G=[\Gamma(v_{0G}),\Gamma(b_G)]`$ the Clifford trace identity gives

```math
\left|\operatorname{tr}_B\big(\Gamma(y)\Gamma(e)\mathcal D_m V_G\big)\right|
=2|y\cdot b_G|\,|\mathcal D_m(e\cdot v_{0G})|
\ge c_{\beta,m}/L.                                                 \tag{3}
```

Here and for direct sums take the normalized trace in the individual block. The path differences have a common leading sign by the sine formula.

There is a constant $`\rho_m\gt 0`$ such that at least a $`\rho_m`$ fraction of the singular values in (3) for $`\mathcal D_m V_G`$ are at least $`c_{\beta,m}/L`$. Indeed the vectors in those $`m+1`$ commutators span a real space of dimension at most $`2(m+1)`$. In an orthonormal basis of that space the products of two distinct generators in increasing order are orthonormal in normalized Hilbert–Schmidt inner product. To check this, any nonempty even product of distinct generators has trace zero by conjugating with a participating generator. The operator norm of the difference is therefore at most $`\sqrt{\binom{2m+2}2}`$ times its normalized Hilbert–Schmidt norm. That latter norm is bounded below by (3). At least a fixed fraction of singular values must be at least half this norm, by summing their squares. These bounds hold on each block, hence also on a fixed direct sum.

## What a circuit can supply

Assume $`1\le Q\le L`$. A zero-call circuit already fails by (2) or (3). For the chosen $`h,j`$ and signs, write the [stacked query identity](margin-many.md#express-a-block-in-terms-of-query-projections) as

```math
X(t)=X_{\rm fixed}-W_t^\dagger H_t R_t,\qquad
H_t=T_t^{-1},\quad T_t=I+\operatorname{strictLower}(\Pi_t\Pi_t^\dagger).
```

Here $`\Pi_t`$ consists of the $`Q`$ rows $`E_p(\langle x-u(t)|\otimes I_B)V_p`$ with $`E_p`$ the enabling projectors and $`V_p`$ the identity-query prefixes at the port. The matrices $`R_t,W_t`$ are the projections of the two fixed input and output isometries in those coordinates. The inverse norm is at most $`2Q`$, both outer factors have norm at most $`\sqrt{2Q}`$, and $`\|W_t^\dagger H_t\|,\|H_t R_t\|\le\sqrt{2Q}`$.

Up to errors of exponentially small expected $`|\cdot|_2`$ over signs, uniformly in $`h,j,t`$,

```math
R_t=R_0,\qquad W_t=W_0,\qquad T_t-T_0=t F_j .
```

For $`p\gt r`$ take $`D_i`$ the $`i`$-th diagonal data block of $`V_pV_r^\dagger`$ with enabling projectors on the left and right. The corresponding block of $`F_j`$ is

```math
(F_j)_{pr}=\sum_{\ell:\sigma_j(\ell)=\pm1}
\frac{w\sigma_j(\ell)}{H_\ell}
\sum_{v=2^\ell}^{2^{\ell+1}-1}\frac{D_{h+v}+D_{h-v}}v ,
```

with all other blocks zero. In the outer factors, sign orthogonality and the isometric column bound give mean squared weak terms at most the largest weak mass per row. The same estimate applies to pairings with the root or $`h`$ in a Gram block. For distinct weak pairs sign orthogonality up to reversal and the unitary row bounds give at most twice this estimate. The diagonal terms have exactly the stated affine changes. These are the [diagonal reduction estimates](margin-many.md#reduce-changes-to-translated-diagonal-sums).

Importantly, every $`F_j`$ uses the same diagonal sequences $`D_i`$, although the underlying responses **and the matrices $`T_0`$** vary with $`j`$. We have

```math
\|F_j\|\le C Q,\qquad
\sum_{j=1}^M \mathbb E_h |F_j|_2^2\le C Q^2 .                        \tag{4}
```

For the norm use absolute summation. For the second bound apply the [translation multiplier argument](margin-many.md#bound-the-sum-of-squared-changes) to each block. The multipliers vanish at zero. At nonzero frequency $`\xi`$ of absolute value at most $`\pi`$ they are bounded by $`Csw`$ times $`2^{-\operatorname{dist}(\log_2(1/|\xi|),[l_j,l_j+K_0])}`$. This follows by absolute summation inside the window, subtracting the zero-frequency value above it on the logarithmic scale, and summing by parts below it. Since $`sw`$ is constant and windows have disjoint interiors, the squares sum to a constant. Extend the sequences by zero. Parseval, $`\sum_i |D_i|_2^2\le n`$ and the count of centers comparable to $`n`$ prove (4).

Choose $`j,h`$ and signs for which the center is good,

```math
|F_j|_2\le C Q/\sqrt M,
```

the simultaneous size estimates (1) for the difference nodes hold with a sufficiently large fixed multiplier on their right, and the stacked approximation errors are exponentially small. For direct sums impose the size estimates on the dimension-weighted average of $`D_G`$. These choices exist by averaging uniformly over $`j,h`$ and independent signs, using (1), (4), Markov's inequality and the finite number of nodes. In the vector case use concavity of square root. The total normalized trace error allowed after differencing and restoring $`R`$ is at most

```math
O_m(q^a\sqrt M/L)=o(1/\sqrt M)\quad\text{or}\quad
O_m(q^a M/L^2)=o(1/L)
```

respectively. These hold since $`q^a M/L\to0`$, including at $`\gamma=1`$.

For $`\Delta_t=T_t-T_0`$ expand the inverse exactly as

```math
H_t=\sum_{l=0}^{m-1}(-H_0\Delta_t)^l H_0+(-H_0\Delta_t)^m H_t .
```

Freeze the outer factors at zero and substitute $`tF_j`$ for $`\Delta_t`$. The errors in $`|\cdot|_2`$ are exponentially small, as all other norms are polynomial in $`L`$ for fixed $`m`$. The difference kills the finite sum. In the remainder we can restore the final $`R_t`$ in place of $`R_0`$, with the same type of negligible error. Thus $`\mathcal D_m X`$ is, up to this error and fixed scalar coefficients, a sum of at most $`m+1`$ products

```math
W_0^\dagger H_0 F_j (H_0F_j)^{m-1}H_t R_t .                        \tag{5}
```

The skew requirement adds their adjoints.

Write $`F_j=F_{\rm small}+F_{\rm large}`$ by cutting singular values at $`C_m Q/\sqrt M`$, so $`\|F_{\rm small}\|\le C_m Q/\sqrt M`$. By (4) and the chosen pair,

```math
\operatorname{rank}F_{\rm large}\le C^2 B/C_m^2 .
```

The denominator in the normalized squared norm of the stack is $`B`$, even though it has $`QB`$ columns. Replacing all occurrences in (5) by $`F_{\rm small}`$ changes each product by a matrix of rank at most $`m\operatorname{rank}F_{\rm large}`$ by telescoping. Choose $`C_m`$ large enough that the total such rank, including possible adjoints, is at most $`\rho_m B/4`$. The remaining products have total operator norm at most

```math
C'_m Q^{2m} M^{-m/2}.                                             \tag{6}
```

Use the two outer projection bounds and $`m-1`$ interior inverses of norm at most $`2Q`$.

## Compare singular values

Write $`\eta_L=M^{-1/2}`$ in the vector case and $`\eta_L=L^{-1}`$ in the skew case. Equations (2)–(3) give a subspace of dimension at least $`\rho_m B`$ on which the differenced target has lower norm bound $`c_{\beta,m}\eta_L`$. Intersect it with the kernel of the low-rank contribution removed above, meaning the sum of all terms containing at least one discarded singular direction. This costs at most $`\rho_m B/4`$ dimensions. Discard also the right singular subspace where the total error exceeds $`c_{\beta,m}\eta_L/2`$. This costs $`o(B)`$ dimensions by the normalized trace bound, including the negligible stacked errors multiplied by $`R\le L^b`$. A nonzero vector remains, so (6) forces

```math
R Q^{2m} M^{-m/2}\ge c'_{\beta,m}\eta_L .
```

Given $`\alpha\lt \gamma/4`$, take a sufficiently large fixed even $`m`$ such that $`m(\gamma/2-2\alpha)\gt b+1`$. Then $`Q\le L^\alpha`$ is impossible in either case.

The result concerns extraction on the entire borrowed register. It does not require the intermediate polynomial approximation to have any particular form. It does require the specified full matrix to appear, up to the allowed error. An update may directly produce a signed gain, change its amplitude with the objective, or combine different conjugates without exposing that matrix. This argument does not give a stronger upper bound on unrestricted improvement.
