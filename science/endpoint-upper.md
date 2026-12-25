# Bounded calls at the live threshold

For the sharp count see [minimum initialization](endpoint-helpers.md). The construction here uses more initialized space and gives a separate proof by averaging over resolutions.

[Live threshold](threshold.md) · [Necessary resources](endpoint.md) · [Chain margin](chain-margin.md) · [Finite checks](../verification/verify_scaling.py)

**Theorem.** Fix $`0\lt \beta\le1/8`$. For every known signed tree of depth $`n`$, the [ordinary real update](model.md#the-update) admits a circuit with $`O_\beta(1)`$ controlled calls to the unknown real reflection and $`O_\beta(\log\log(n+2))`$ initialized helpers. The live operator error is at most $`\epsilon_*`$ on the full input and borrowed space, including leakage. The circuit is fixed before receiving the objective. It uses arbitrary known unitaries and borrowed work. This theorem gives no native gate bound or small numerical call cap.

A single path carries all incoming probabilities above one half. We partition it in several ways. Fine partitions preserve directions accurately but carry expensive comparisons. Coarse partitions leave more to correct. We [move each approximation](#transport-through-one-refinement) toward the finest target and combine them with decaying weights. The [implementation](#which-register-holds-the-data) uses one query port. A [variance estimate](#the-spread-of-the-average-controls-leakage) pays for returning the initialized helpers.

## Separate the high path from the rest

Work in the [old frame](threshold.md#from-one-chain-to-the-full-tree). Let $`p_i`$ be the squared incoming amplitude, $`v_i`$ the pulled-back incoming vector of norm $`\sqrt{p_i}`$, $`\rho_i`$ the signed response and $`e_i`$ the fresh marker. In particular $`\rho_i=e_i^T W^T O W x`$ for the root $`x`$. The generator at $`i`$ is $`\beta\rho_i(v_i e_i^T-e_i v_i^T)`$. Put $`A=A(\beta)`$, so $`.315\beta^2\lt A\lt .32\beta^2`$ and $`\epsilon_*=2\sin(A/2)`$.

The nodes with $`p_i\gt 1/2`$ form a single initial path by conservation of squared amplitude. Give it priority in tree order. On it write $`a_i=v_i/\sqrt{p_i}`$ and $`u_i=\sqrt{p_i}\rho_i`$ and $`x_i=u_i^2`$. These are the chain weights. The present $`p_i`$ is an incoming probability, distinct from the phase parameter used in the chain calculation. Put $`m=\sum_{\rm path}u_i^2`$, $`l=\sum_{\rm rest} p_i\rho_i^2`$. Then $`2l\le1-m`$.

On the remaining nodes take the exponential of the sum of their generators. For this sum use vectors rounded by the [positive-label grouping](initialization.md#group-markers-with-similar-incoming-vectors) at a width $`\lambda^4/2\lt w\lt \lambda^4`$ avoiding label ties, including zero for discarded rows. Here $`\lambda=.01/\lceil\log_2(n+2)\rceil`$. The resulting unitary $`B`$ has relative angle error at most

```math
\begin{aligned}
\beta^2 l/(2\sqrt2)+O_\beta(\lambda^2) \\
{}\le .57A(1-m)+O_\beta(\lambda^2).
\end{aligned}
```

Indeed, scaling all angles by $`s`$, each preceding prefix moves by at most $`s\beta`$ times the Euclidean norm of its angle weights $`\sqrt{p_i}\rho_i`$, by the distinct lower rows in its body derivative. The same rows in the difference from the initial generator give speed at most $`s\beta^2 l/\sqrt2`$ since the ordered sum of pair products of squared weights is at most $`l^2/2`$. Integrate the speed on unit vectors. Rounding the generator costs at most $`\beta\sqrt w`$. The number of distinct rounded vectors is $`O(\lambda^{-4})`$. Indeed each low-path subtree with root label $`l'\gt 0`$ contributes at most $`2l'-1`$ groups. The roots are disjoint and their labels sum to at most $`1/w`$.

## Resolve the path at several scales

Partition $`(1/2,1]`$ into $`b_0`$ equal bins, open on the left and closed on the right, and bisect repeatedly, at levels $`j=0,\ldots,J`$. Here $`b_0`$ is a sufficiently large fixed power of two depending on $`\beta`$, and $`J`$ is the first level with width $`\le\lambda^4`$. Use the first anchor of each nonempty bin throughout it, leaving the $`u_i`$ unchanged. Let $`T_j`$ be the path product at this resolution.

By nested projections, $`\|v_i-v_k\|^2=|p_i-p_k|`$ on the path. Normalization costs a bounded factor. Thus anchors change by at most $`d_j=C b_0^{-1/2}2^{-j/2}`$ on refinement from $`j-1`$ to $`j`$. The [prefix comparison](threshold.md#from-one-chain-to-the-full-tree) gives angle error $`O_\beta(\lambda^2)`$ for $`T_J`$ relative to the exact path. This uses at most polynomially many bins in $`\log(n+2)`$. Number bins in decreasing order of incoming weight, so that their order agrees with the path, including across levels after taking ancestors.

## The cost to avoid

Splitting the path this finely controls geometric error. Directly comparing two finest bins by the first bit where they differ charges order $`\log\log n`$ in the sum of absolute coefficients. Even this charge is too large for a bounded call count. We will pay for a fine comparison only on a term that is already small.

## A margin at each resolution

Denote the [chain approximation](chain-margin.md#turn-the-matrix-margin-into-an-angle) by $`\widehat U`$. Use the same $`\lambda`$ at all levels. Let $`P_j`$ be the product of these approximations on level $`j`$. For a bin $`h`$ put $`m_h=\sum_{i\in h}u_i^2`$. Write $`h_j`$ for a heaviest nonempty bin, $`R_j=1-m_{h_j}`$ and $`K_j`$ for its chain quantity $`K`$. Define

```math
S_j=R_j+\lambda+\mathbf{1}_{m_{h_j}\ge.9}K_j .
```

The $`R_j`$ are nondecreasing. All $`S_j`$ are bounded. The [exterior-square argument](threshold.md#from-one-chain-to-the-full-tree) applies because the anchor of every bin is supported strictly before its markers. The chain bound is $`A m_h^{3/4}`$, with an extra saving for $`m_h\ge.9`$. The relative angle of $`P_j`$ to $`T_j`$ is bounded by the root sum of squares of the individual angle bounds. Ignoring the strict gain for a moment, this is at most

```math
\begin{aligned}
A\sqrt{\sum_h m_h^{3/2}}&\le A m^{1/2}(1-R_j)^{1/4} \\
&\le A\big[1-(1-m)/2-R_j/4\big].
\end{aligned}
```

The last step uses weighted arithmetic and geometric means. Since $`1-m\le R_j`$, adding $`.57 A(1-m)`$ still leaves $`.18 A R_j`$. Here $`K_j`$ uses the weights and total mass of that bin only. When the heaviest bin has mass at least $`.9`$, reducing its angle bound by $`c_\beta(K_j+\lambda)`$ reduces the root sum by at least a constant times that amount, by taking the difference of squares. Otherwise $`R_j\gt .1`$ pays for $`\lambda`$. Consequently, for some $`c_\beta\gt 0`$,

```math
\operatorname{angle}(P_j,T_j)+.57 A(1-m)\ \le\ A-c_\beta S_j .
```

Here and below angle denotes the largest absolute relative eigenangle. In a zero-mass bin use identity, including for its polynomial. Ties for heaviest nonempty bin can be settled in path order.

## Why average over resolutions?

At a fine level the ordered product must combine a growing number of chains. At a coarse level the replacement of the incoming directions may consume the margin when almost the entire response is in one bin. We average over resolutions with weights

```math
\pi_j=\frac{2^{-j/4}}{\sum_{r=0}^J2^{-r/4}},\qquad S=\sum_j\pi_j S_j\ge\lambda .
```

The weights pay for the cost of comparisons at fine levels. To protect accuracy at coarse levels we transport each approximation towards the finest target. We first describe exact transport for analysis, then replace its use of the unknown heaviest bin by a fixed polynomial.

## Transport through one refinement

Fix a nonempty bin $`h`$ at level $`k\gt 0`$. Decompose $`T_{k-1}=A_-D_-B_-`$ and $`T_k=A_+D_+B_+`$ into the rotations after, inside and before $`h`$, in matrix order. The known planar rotation $`\Omega`$ carrying the old anchor of $`h`$ to its new one fixes its markers. Take identity for equal anchors. Thus $`D_+=\Omega D_-\Omega^T`$ and $`\|\Omega-I\|\le d_k`$. Define the map

```math
\mathcal L_{k,h}(X)=A_+\Omega A_-^T\,X\,B_-^T\Omega^TB_+ .
```

It sends $`T_{k-1}`$ to $`T_k`$ and preserves relative angles. We transport $`P_j`$ to $`Q_j`$ by successive maps $`\mathcal L_{k,h_k}`$, $`k=j+1,\ldots,J`$. Thus $`\operatorname{angle}(Q_j,T_J)=\operatorname{angle}(P_j,T_j)`$.

## Bounds on the transport coefficients

Scale all angles outside $`h`$ by a complex variable $`t`$ and put $`r=1-m_h`$. The degree-$`p`$ coefficient in each of $`A_\pm,B_\pm`$ has norm at most $`(\beta\sqrt r)^p`$. The difference of plus and minus coefficients has norm at most $`p d_k(\beta\sqrt r)^p`$.

To verify this, take the maximum over prefixes of any outside list. Write $`V'=VC`$ where $`C=V^TV'`$ has one distinct lower row per marker before skew symmetrization, with its anchor pulled back by the preceding prefix. If the prefix coefficients through degree $`p`$ satisfy the stated bounds, then

```math
\begin{aligned}
\|[t^p]C\|\le(\beta\sqrt r)^{p+1},\\
 \|[t^p]\,(C_+-C_-)\|\le(p+1)d_k(\beta\sqrt r)^{p+1}.
\end{aligned}
```

This uses the real skew norm bound on each real coefficient. Convolution in $`V'=VC`$ and division by $`p+1`$ prove both assertions inductively, starting with the identity. Indeed the convolution for the difference costs $`i+(p-i+1)=p+1`$ per summand of degrees $`i`$ and $`p-i`$ before division. The same proof allows any subset of the outside angles to be zero.

Subtract identity in the map and use $`A_-A_-^T=B_-^TB_-=I`$. In the induced operator norm its difference from identity is $`O_\beta(d_k)`$, uniformly on $`|t|\sqrt r\le2`$, by the convergent series. This argument uses transpose throughout, including for complex $`t`$. It also holds with $`r`$ enlarged to include the mass outside a smaller, nested bin.

## A fixed-degree substitute for the choice of bin

For $`k\gt j`$ and a nonempty level-$`k`$ bin $`h`$, let $`h_i`$ temporarily mean its level-$`i`$ ancestor, including $`h`$ itself. Form the linear map

```math
\mathcal D_{j,k,h}=(\mathcal L_{k,h}-I)
 \mathcal L_{k-1,h_{k-1}}\cdots \mathcal L_{j+1,h_{j+1}} .
```

Scale all angles outside $`h`$ as before, only in these maps. Denote by $`D_{j,k,h}`$ its constant plus linear coefficients, evaluated at one. The disk bound, $`\prod_i(1+C_\beta d_i)=O_\beta(1)`$ and the Cauchy estimate give

```math
\begin{aligned}
\|D_{j,k,h}\|\le C_\beta d_k,\\
 \|\mathcal D_{j,k,h}(1)-D_{j,k,h}\|\le C_\beta d_k(1-m_h).
\end{aligned}
```

For zero outside mass this follows directly. Otherwise sum the geometric tail starting at degree two with ratio $`\sqrt{1-m_h}/2`$.

Replace $`Q_j`$ by the linear expression in $`P_j`$

```math
F_j(P_j)=P_j+\sum_{k\gt j}\sum_{h\ {\rm at}\ k}m_h^2\, D_{j,k,h}(P_j).
```

If $`R_k\lt 1/2`$, the heaviest bin and its ancestors are uniquely heaviest throughout those levels. Its weight differs from one by at most $`2R_k`$, and the other weights sum to at most $`R_k^2`$. Thus the level-$`k`$ term approximates the actual telescoping increment within $`C_\beta d_kR_k`$. If $`R_k\ge1/2`$ both increments have norm $`O_\beta(d_k)`$, which suffices. Moreover $`\|F_j\|=O_\beta(1)`$.

## Pay for all refinements together

Averaging over $`j`$ gives

```math
\begin{aligned}
\sum_j\pi_j\|Q_j-F_j(P_j)\| \\
{}\le C_\beta\sum_{k\gt 0}d_kR_k\le C'_\beta b_0^{-1/2}S
\end{aligned}
```

since $`\pi_k`$ is bounded below by a fixed multiple of $`2^{-k/4}`$. Choose $`b_0`$ once to make this cost an arbitrarily small multiple of $`S`$. None of the transport estimates depend on the number of initial bins. The square on $`m_h`$ lets the circuit generate the bin weights on opposite sides of a compressed calculation.

## Bound the length of an ordered product expansion

We now show that $`P_j`$ admits a fixed-degree polynomial approximation to any prescribed error $`\eta S_j`$. Write $`\Delta_h=\widehat U_h-I`$ for one bin. With $`a_h`$ its common anchor and $`M_h`$ the isometry listing its markers, put

```math
L_h=[\sqrt{m_h}a_h,\ M_h],\qquad \Delta_h=L_h H_h L_h^T .
```

The normalization here is only for bounding norms. A bin of zero mass gives zero change. Since $`\|\Delta_h\|\le\beta\sqrt{m_h}+A m_h^{3/4}\le.13\sqrt{m_h}`$, the two scaled off-diagonal blocks together have norm at most $`.13`$. The scaled anchor diagonal is bounded by $`.13^2/2`$ since $`1-\langle a_h,\widehat U_h a_h\rangle=\|\Delta_h a_h\|^2/2`$. Hence $`\|H_h\|\le.26`$.

For a consecutive interval of bins of total mass $`r`$ concatenate $`L_h`$ to $`L`$, put $`H=\bigoplus H_h`$ and take the strictly block-lower part $`G`$ of $`L^TL`$. Then $`\|L\|\le\sqrt2`$, $`\|G\|\le\sqrt{2r}`$. Indeed the later marker rows vanish against every earlier column. The remaining row for $`h`$ has squared norm at most $`2m_h`$. The sum over all ordered products of length $`s\ge1`$ is exactly

```math
LH(GH)^{s-1}L^T .
```

It has norm at most $`.52(.37\sqrt r)^{s-1}`$. To get a small tail even near concentration, separate paths using the heaviest bin and those missing it. The latter concatenate the rest, of mass at most $`R_j`$. For paths through the heaviest bin, split there into two independent intervals. For length $`s\ge3`$ and $`b`$ bins before the heaviest, the two intervals leave $`\max(0,b-1)+\max(0,s-2-b)\ge s-3`$ powers of $`\sqrt{R_j}`$. There are only $`s`$ splits, and the geometric factor $`.37^{s-3}`$ remains summable even with this multiplier. The sum of all lengths above a fixed cutoff can therefore be made at most $`\eta R_j`$.

## Replace the remaining factors

Use the chain polynomial with individual error $`\le\epsilon m_h^2(K_h+\lambda)`$, writing $`K_h`$ here for the local chain quantity. The factor $`m_h^2`$ matters because the number of bins grows. [Matching coefficients at zero response](chain-margin.md#polynomial-accuracy-that-follows-the-margin) supplies this factor without increasing the degree as the depth grows.

The sum of individual errors is $`O_\beta(\epsilon S_j)`$ since outside the largest bin the total mass is at most $`R_j`$. In any fixed length, expand by positions of the errors. Between them sum all unchanged paths by the preceding interval bound, including empty paths. The total perturbation is $`O_{\beta,\mathrm{cutoff}}(\epsilon S_j)`$. Choose cutoff first and coefficient tolerances second. Write $`\widetilde P_j`$ for the resulting polynomial. Also truncate $`B`$ by its exponential series to error $`\eta(1-m)`$, using $`\|\log B\|\le C_\beta\sqrt{1-m}`$ from the rounded lower rows and the total response off the high path.

## Which register holds the data?

We encode a matrix divided by a known scalar as a block between initialized zeros. Known contractions use unitary dilations. A sum uses a control prepared with probabilities proportional to the absolute weights, its selected blocks with signs, then inverse preparation. Products use fresh zero-work tests. Each failed projection can be recorded in a fresh flag, so only successful paths ever contribute to the final clean block. The same data port is reused. All tests are coherent. A conjunction controlling a call can be computed into one clean flag and then uncomputed. In particular, to test that the port is blank one can flip a fresh success flag conditioned on the all-zero string. The failed branch keeps the data and never needs to fit in a short register.

The known anchors at all levels, and normalized vectors for the low-path rounding, span a known space of dimension $`\mathrm{poly}(\log(n+2))`$. On its projection, a known isometry compresses the data into a short register and leaves the data port blank. Other components fail that block. We also use these two operations.

- At a marker input $`i`$, compute just the features needed by the term, with an explicit rule for erasing each one. Apply the old-frame objective $`W^T O W`$ and project the port onto the root. This contributes $`\rho_i`$, since the objective is real symmetric. Multiply by known bounded scalars such as $`\sqrt{p_i}`$ as required. The output operation is the adjoint.
- On a free port, prepare the response, perform a known contraction controlled by its marker, then undo preparation and project to the root. This inserts $`\sum_i x_i L_i`$ for any known contractions $`L_i`$ on the retained registers, with the same known amplitude weighting. Masking by the stored bin restricts any internal sum.

For the low-path generator the same compression gives $`\sum_i\rho_i|e_i\rangle\langle v_i^{\rm rounded}|`$ and its adjoint. The known vector is selected by the output marker, so no sum over groups is paid. These constructions use the original port only when it is free or being compressed.

## Sum over bins without counting each one

Consider one nonidentity monomial from the chain approximation, summed over bins at one fixed level. The input and output are anchors or weighted markers. The internal positions are weighted by $`x_i`$, with equality tests for powers. The first marker encountered sets the bin register. Check the level bin at all later positions, clearing it against the last label on success. Anchor endpoints are selected in the compressed space by that same bin. If both endpoints are anchors, the monomial contains at least one internal label. Whenever there is only one label occurrence, prepare or contract all adjacent anchor endpoints while the marker is present. No bin register needs to survive it. Thus one sums over bins at unit scale. Known factors depending on the bin can be attached during this procedure.

## Three different comparisons

For a fixed list of marker labels, equality can be tested to uniform additive error $`\xi`$ with $`O(\xi^{-2}\log(n+2))`$ coordinates. Choose independent random sign vectors of that dimension, normalized to length one. The exponential moment bound $`\cosh t\le e^{t^2/2}`$ and a union bound give all unequal overlaps of magnitude at most $`\xi`$. Prepare a vector at one position and project onto the other at the later position. The markers used in the whole construction number at most $`n`$ times the number of retained groups. Use this construction also for the $`O(n)`$ possible prefixes of high-path marker indices. Fix all vectors before seeing the objective.

For the unscaled order term in $`V`$, use the [four-position comparison](order.md). The spare factors $`x_i x_j`$ create two extra occurrences. Place the tags in order $`i,j,i,j`$, using $`X_i`$ and $`\prod_{k\gt j}Z_k`$ on borrowed qubits. Their product is scalar $`(-1)^{[i\gt j]}`$. The desired sign is $`\big((-1)^{[j\gt i]}-(-1)^{[i\gt j]}\big)/2`$. Use equality tests to enforce the repeated labels. For the cross term the free endpoint precedes the four positions, or take adjoints. Read positions in matrix order, applying operations from right to left. At a contracted marker the two lists share the position, contributing $`x_i`$. Use separate banks for separate comparisons. No borrowed state is discarded.

For $`\lambda S`$ read the first differing bit in the marker order on the high path. For each bit compare the preceding prefixes for equality, multiplying by the difference of the bits. The sum over $`L=\lceil\log_2(n+2)\rceil`$ positions is the sign. The difference of bits has absolute value at most one and is a sum of two products of local bits. Thus $`\lambda L=.01`$ bounds the weight up to a factor of two. Each occurrence carries its own factor $`\lambda`$ even after multiplying polynomials. A comparison between two bin indices at level $`j`$ uses the same idea with exact prefix storage and weight $`O(1+\log b_0+j)`$, since the bin set has polynomial size in $`\log(n+2)`$.

## Chronological products and the cost of refinement

Between adjacent factors of the truncated product impose strict bin order. For each bit in the preceding construction the two compared label features are attached to the two factors, with the short prefix register retained across their boundary. For strict order, test opposite specified bits and require equal preceding prefixes. The later factor clears the prefix by comparison on its own marker, even if that marker is internal. This implements the ordered sum with normalization at most a fixed polynomial in $`1+j+\log b_0`$. The degree cutoff is fixed. In particular there is no enumeration cost proportional to the number of bins.

In $`D_{j,k,h}`$, zeroth-order factors are known rotations on the compressed anchor span, extended by identity. A linear coefficient inserts one sum of outside generators, available by the same compressed column construction as for $`B`$. Only its before or after mask depends on $`h`$ within this sum. To exhibit the factor $`d_k`$ in normalization, subtract identity in the last transport. For example, on the left one has

```math
\begin{aligned}
A_+\Omega A_-^T-I&=A_+(\Omega-I)A_-^T\\
&\quad +(A_+-A_-)A_-^T .
\end{aligned}
```

At order zero $`\Omega-I`$ is supported on the anchor span and has norm $`\le d_k`$. At order one the last difference uses anchor differences of length at most $`d_k`$. The right side of the transport has the same bounds. Use the product difference rule for the two sides. Products of known rotations cost one, and at most $`O(1+k)`$ choices are needed for the single derivative. Hence normalization costs at most $`d_k`$ times a fixed polynomial in $`1+k+\log b_0`$.

## Insert the weights without a second data port

Combine consecutive known rotations. The single $`\widetilde P_j`$ and at most one derivative leave at most four runs of known rotations on the two sides. Expand each run as identity plus a map supported on the anchor span, for a bounded number of terms. A factor $`\widetilde P_j`$ at either extreme can be pulled outside the weighted sum, since it is independent of $`h`$. Each remaining term has at least one anchor map or derivative column from the final difference. Compress external anchor endpoints in the common span independently of $`h`$.

For an exposed derivative marker at level $`\ell\le k`$, its vector is the level-$`\ell`$ or previous anchor for that marker, or their difference, scaled to norm at most one. The mask compares its level-$`\ell`$ bin to the ancestor of $`h`$ there. Sum over the first differing bit, costing $`O(1+k+\log b_0)`$. While the input marker is present, test its bit locally, prepare its vector and keep only the preceding prefix. Project against the response. Given $`h`$, test the opposite bit and erase the prefix by matching it to the ancestor. For an exposed output marker reverse this procedure. Compute the matching prefix from $`h`$ before undoing its preparation and expand the marker only after the port is blank again. This leaves no unmatched index.

Between these outer compressions, prepare $`\sum_h m_h |h\rangle`$ in a short register using the blank data port. Copy the level-$`k`$ bin between response preparation and reversal with weight $`p_i`$, retaining only high-path markers. Project the port back onto the root. Run the interior controlled by $`h`$, then undo the state preparation. Its two amplitudes supply $`m_h^2`$. The interior may reuse the port since it starts and ends blank on success.

## Bound the normalization before amplification

For a prescribed small $`\eta\gt 0`$ we can therefore block encode a matrix $`M`$ approximating

```math
Z=B\sum_{j=0}^J\pi_j Q_j,\qquad \|M-Z\|\le\eta S .
```

All estimates include the borrowed identity. The target here is $`Z\otimes I`$ on the data and borrowed registers. Choose the initial bin count first for the transport error, and the fixed polynomial degrees next. For $`\widetilde P_j`$ the polynomial is a sum over [fixed contraction patterns](chain-margin.md#check-the-label-factors). The two coefficient sums are bounded by sums of $`\pi_j`$ times a polynomial in $`1+j`$ and $`d_k`$ times a polynomial in $`1+k`$, respectively. Both converge.

For imperfect equality tests, each failed comparison costs at most $`\xi`$ per unmatched tuple. Dropping all equality restrictions leaves endpoint factors $`|u_i|`$ with $`\sum_i |u_i|^2\le1`$ and internal weights $`x_i`$ with $`\sum_i x_i\le1`$. In each bin the resulting block norm bound follows by Cauchy–Schwarz and the rank-one envelope $`|u_i u_l|`$, also for operator-valued tags. Even charging every bin tuple separately would cost only a fixed polynomial in $`\log(n+2)`$ before multiplying by $`\xi`$, since the product length is fixed. Choose $`\xi`$ an inverse polynomial making this cost $`\le\eta\lambda/4`$.

Every product has a bounded number of query-bearing factors. The long strings of known rotations in a transport can be multiplied as known matrices conditional on the short indices. The sum over derivative locations is a choice of a single location. Thus the normalization is bounded independently of $`n`$ and the number of controlled calls is bounded. Branches with fewer queries are padded with disabled calls. A bin index uses $`O(\log b_0+J)`$ bits, and a comparison vector needs the logarithm of its dimension in qubits. A constant number of registers suffices because the degrees are fixed and sums use a single selector per choice. All short indices, flags and features together need $`O_\beta(\log\log(n+2))`$ initialized helpers. The degree and all constants may depend on $`\beta,\eta`$. We will choose $`\eta`$ as a constant depending only on $`\beta`$.

## Averaging leaves a strict margin

Write $`U`$ for the actual updated operation in old coordinates. The angle bounds, including the two $`O_\beta(\lambda^2)`$ errors, imply for all sufficiently large $`n`$

```math
\begin{aligned}
\operatorname{Re}(U^\dagger Z)\succeq (\cos A+c_\beta S) I,\\
 \operatorname{Re} X=(X+X^\dagger)/2 .
\end{aligned}
```

Indeed for each summand the angle is at most $`A-c_\beta S_j+O_\beta(\lambda^2)`$ and $`S_j\ge\lambda`$. Reduce the gain constant so that the angle cap stays above $`A/2`$, then integrate the sine. Choose $`\eta`$ small enough to retain half this gain for $`M`$ and for its unitary polar factor. For the latter, first take the polar factor $`V`$ of $`Z`$. On an eigenvector of $`U^\dagger V`$, the real part of $`U^\dagger Z`$ in expectation is the cosine of that eigenangle times the expectation of $`|Z|\le I`$. Polar factors are Lipschitz here since singular values stay in $`[.9,1.1]`$, for example by the inverse square root power series near identity. All estimates for $`Z`$ precede the choice of $`\eta`$. The constant in the allowed $`\eta S`$ can therefore be fixed using only $`\beta`$.

## The spread of the average controls leakage

We need $`\|I-Z^\dagger Z\|\le C_\beta S`$. The left side is bounded by
$`\tfrac12\sum_{i,j}\pi_i\pi_j\|Q_i-Q_j\|^2`$ by the variance identity. For $`i\lt j`$ we show $`\|Q_i-Q_j\|=O_\beta(\sqrt{S_j})`$. This is automatic if $`R_j\ge.1`$.

Otherwise restrict the response to the heaviest bin at level $`j`$. At levels $`i`$ through $`j`$ its ancestors are heaviest. Use this same sequence of maps for the comparison. Outside the corresponding dominant bin the product of exact chains is $`O_\beta(\sqrt{R_j})`$ from identity on each side, by the prefix bound. The product of their approximations differs from that product by $`O_\beta(R_j^{3/4})`$ by the exterior-square estimate.

In the dominant chain at either starting level, $`K`$ is $`O_\beta(S_j)`$ before and after restriction. Indeed using the largest entry of the retained bin as the exceptional index adds at most $`R_j^2`$ from the other entries, and choosing the maximum only improves this. By the bound on $`Y`$, replacing the approximation by $`H^2`$ thus costs $`O_\beta(\sqrt{S_j})`$. Removing the other markers changes $`t`$ by $`O_\beta(\sqrt{R_j})`$, which gives the same order in $`H^2=C(T)`$. In the intermediate transports setting outside angles to zero costs $`O_\beta(d_k\sqrt{R_j})`$ each by the disk estimate. After restriction the two $`H^2`$ expressions have identical surviving marker angles. Each intermediate transport conjugates the common anchor to the next one, giving exact agreement at level $`j`$. Subsequent transports preserve distance. This proves the variance estimate.

## Return the helpers

Pad the block normalization to $`\alpha=1/\sin(\pi/(2b))`$ for a sufficiently large fixed odd integer $`b`$. The usual two-reflection rotation on each singular plane, using the circuit and its adjoint with signs on the clean space, transforms each singular value $`\sigma`$ of $`M`$ to

```math
\sin(b\arcsin(\sigma/\alpha)).
```

Indeed the prepared vector makes angle $`\arcsin(\sigma/\alpha)`$ with the failure direction, and each pair of reflections adds twice that angle. The clean block differs from the polar factor by $`O(\|I-M^\dagger M\|^2)=O_\beta(S^2)`$ since the derivative vanishes at one. The maximum deficit $`d`$ is also below $`1/3`$ by $`\sigma\in[.9,1.1]`$ and $`b/\alpha\le\pi/2`$ for $`b\ge3`$.

With a fresh flag halve the clean block and apply the same formula for $`b=3`$. This maps $`s`$ to $`(3s-s^3)/2`$, preserving the polar factor and giving $`d'\le1.5d^2\le d/2`$. Since $`S`$ is bounded and $`d=O_\beta(S^2)`$, a fixed number of iterations makes the deficit smaller than half the polar margin.

The final clean block $`C`$ has $`\operatorname{Re}(U^\dagger C)\succeq\cos A\,I`$. For the full circuit $`V`$ in old coordinates and zero-work inclusion $`J_0`$, $`C=J_0^\dagger VJ_0`$. Expanding $`\|(VJ_0-J_0U)v\|^2`$ on a unit vector gives $`2-2\operatorname{Re}\langle Uv,Cv\rangle`$. The squared joint error, including leakage, is therefore at most $`2-2\cos A=\epsilon_*^2`$. Restoring $`W`$ preserves it. Finitely many small depths use the [compact circuit](gates.md#one-use-at-fixed-accuracy).
