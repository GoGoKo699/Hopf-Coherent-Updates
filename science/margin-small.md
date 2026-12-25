# A larger margin with few initialized helpers

[Improvement bounds](endpoint-margin.md) · [One level per label](margin-levels.md) · [Prefix comparison](endpoint-prefix.md)

Fix $`0\lt\beta\le1/8`$ and write

```math
L=\lceil\log_2(n+2)\rceil,\qquad A=2^a,\qquad
q=\lceil(\ln L)/A\rceil,\qquad R=qA .
```

For $`1\le A\le L`$, the ordinary real live update admits joint error

```math
\boxed{\epsilon_*-c_\beta\,qR/L^3}
```

with $`O_\beta(q)`$ objective calls, uniformly for sufficiently large $`n`$. In particular zero initialization gives a margin of order at least $`(\ln L)^2/L^3`$. For $`A\ge\ln L`$ this gives $`c_\beta A/L^3`$ with bounded calls. The threshold angle is $`A_*=2\arctan z`$.

This is the contribution of two comparisons. [Adding a mass comparison](endpoint-margin.md#combining-the-two-constructions-below-logarithmic-dimension) improves the guarantee to $`c_\beta\min\{L^{-2},q R^2/L^3\}`$, including [zero initialization](margin-zero.md). [Grouping more than one depth per label](endpoint-margin.md#group-several-depths-in-each-branch) strengthens this further for small helper budgets.

Two comparisons act on the same high path. The first repeats the [prefix correction](endpoint-prefix.md) $`q`$ times. The second uses the siblings of the exceptional marker's prefixes. Its average over $`R`$ choices of known orthogonals has a possible loss proportional to $`1/R`$ times the first comparison's signal. We show how to pay for that loss and keep both comparisons within budget. The circuit never learns the exceptional index.

## Starting estimates

For $`A`$ below a fixed constant use the [zero-initialization circuit](endpoint-rate.md#keep-the-complementary-gap) with cutoff $`\lambda=L^{-4}`$, stopping before its last prefix correction. Otherwise use [the batched circuit](endpoint-tradeoff.md#keep-one-chain-and-split-two-corrections) at the same cutoff, leaving the slot for $`P`$ in [the one-chain product](endpoint-helpers.md#the-candidate-product) empty. Both cost $`O_\beta(q)`$ calls in their respective ranges. Analyze ideal products first, reserving the implementation bounds of those proofs.

Write $`H`$ for the high path, $`x`$ for the physical root in old coordinates, $`\rho_i`$ for the response on marker $`i`$ and $`m_H=\sum_{i\in H}\rho_i^2`$. In concentration on the path, the zero-initialization argument uses $`u_i=\sqrt{p_{\rm top}}\rho_i`$ on its dominant bin and zero elsewhere on $`H`$. The batched argument uses $`u_i=\sqrt{p_i}\rho_i`$ on all of $`H`$. In either case let

```math
\begin{aligned}
x_i&=u_i^2,\quad m=\sum x_i,\quad h\in\arg\max x_i,\\
J_2&=\sum_{i\ne h}x_i^2,\quad
K=1-m+(x_h-x_*)^2+J_2 .
\end{aligned}
```

Write $`E`$ for the nonnegative comparison gain in the respective argument and $`\Xi=K+E+\lambda`$. With the relative unitary in the coordinates used there, write $`Q=V^\dagger U`$ so the new corrections multiply $`V`$ on the left. For the batched version these factors are $`V=e^{-\tau F}B_0`$ and $`U=(I+J)(T+D_U)`$ in the [common root coordinates](endpoint-helpers.md#close-the-exact-error-bound-on-the-initial-path). For $`s=\pm1`$ one has

```math
\begin{aligned}
\sin A_*\,I-s\operatorname{Im}Q
&\succeq [c(K+E)-C\lambda]I+c_0(I-P_s),\\
\|Vp_s-b_s\|+\|Up_s-e^{\mathrm i sA_*}b_s\|
&\le C\sqrt\Xi .
\end{aligned}
```

Here $`P_s=p_s p_s^\dagger`$ includes the whole borrowed register. In the batched proof retain half the complementary gap in the square completion for (12) with $`t=0`$. The action bounds follow from (11) and the chain actions. The same estimates for zero initialization are the [cutoff estimates](endpoint-rate.md#keep-the-complementary-gap). In all other cases there is fixed slack once the geometric parameters are fixed.

Use the [phase cells](endpoint-prefix.md#a-linear-moment-on-each-interval) on the padded list, with $`r_i=\tan(\beta u_i/2)/\sqrt z`$, $`\alpha_i=\arctan r_i^2`$, $`\Phi=\sum\alpha_i`$ and $`\phi_i=\sum_j\operatorname{sgn}(i-j)\alpha_j`$. The output vectors are

```math
\begin{aligned}
y_i&=r_i\cos\alpha_i\,e^{\mathrm i\phi_i},\quad d=\sqrt z\sin\Phi,\\
b_+&=(d a_0+y)/N_0,\quad b_-=\overline{b_+}.
\end{aligned}
```

Here $`a_0`$ is the bin anchor or the root, $`\|a_0-x\|\le C\sqrt K`$, and $`d,N_0`$ are bounded above and below by positive constants. For the two comparisons only, append $`L`$ zero bits to every $`L`$-bit marker index. Write $`\ell=2L`$ and put $`g_i=\ell^{-1/2}\sum_{B\ni i}e_B`$ over the positive-length prefixes of this padded index, in dimension $`N=2^{\ell+1}-2`$. Padding preserves the first differing bit, hence the sign identity and interval proof in the prefix construction with $`\ell`$ in place of $`L`$. It repeats the singleton interval of every marker at least $`L`$ times. The extra coordinates are known tags on borrowed space. They require no initialized register. Define

```math
v=\sum_i\sin\alpha_i\sin\phi_i\,g_i,\quad
v_0=\sum_i\sin\alpha_i\cos\phi_i\,g_i,\quad \sigma=\|v\| .
```

If prefix $`B`$ has phase interval of radius $`a_B=\sum_{i\in B}\alpha_i`$ and midpoint $`c_B`$, then $`v_B=\sin a_B\sin c_B/\sqrt\ell`$. This integrates sine over the consecutive cells of $`B`$. Zero-radius intervals contribute zero.

### Repetition with a phase on the root

The ideal [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) give $`P_0=I-tG+O(t^2\|G\|^2)`$ with $`t=1/(M_\beta\ell)`$. The skew $`G`$ has only root-to-marker and marker-to-root blocks. It is bounded everywhere and satisfies

```math
\|G\|\le C(\sigma+\sqrt K),\qquad
s\,b_s^\dagger\mathrm iG b_s\succeq(c\sigma^2-CK)I .
```

In the batched version use the [known marker weights](endpoint-helpers.md#the-candidate-product). Let $`j=m_H(1-m_H)`$, so $`j\le K`$ in concentration. Simply repeating a physical approximation with error $`\eta j`$ might cost $`q\eta j`$. We instead realize the ideal product

```math
P_0^q S P_0^{-q} S,\qquad S=I-2X,\quad X=xx^\dagger
```

to joint error at most $`C\eta j+o(j)`$ uniformly, for arbitrarily small fixed $`\eta`$. All little-oh terms here are bounded by a coefficient tending to zero times the displayed quantity, including when it vanishes. Since $`SGS=-G`$, this ideal product is

```math
I-2qtG+O((qt)^2\|G\|^2).
```

First the physical word $`P`$ can satisfy $`\|P-P_0\|\le\eta j^2`$ at fixed cost. In the [restricted rotation proof](endpoint-words.md#restrict-the-response-to-a-set-of-markers) use $`C^4`$ approximation and prescribe jets through order three at both ends. At $`s'=\sqrt{m_H}=0`$ the coefficient of order $`r\ge1`$ of an elementary path has trigonometric degree at most $`2r`$ in the remaining angle, since its projector has degree at most two. Indeed for the elementary path there, with $`D_H=I-2P_H`$, the product of projectors reduces by $`R_\pm D_H R_\pm=(1-(s')^2)R_\pm`$. This follows from $`\|P_H r_\pm\|^2=(s')^2/2`$. Its constant term as a path at $`s'=0`$ is the identity. For higher orders use multiplication of Taylor series truncated after degree three. The product of coefficients of orders $`i,j`$ has trigonometric degree at most $`2i+2j`$, so the product, inverse and local logarithm all stay in the same finite-dimensional data space. This gives the data algebra needed in the [interpolation lemma](endpoint-words.md#a-finite-interpolation-lemma). Near $`s'=1`$ take both Cartesian coordinates of the residual vector off $`H`$. Odd polynomials approximating $`\arcsin(s'/2)`$ in $`C^4`$ can match the needed derivatives exactly by adding fixed Hermite basis polynomials to the truncated series. Equivalently interpolate the smooth quotient by $`s'`$ as a function of $`(s')^2`$ at zero and one. Taylor's theorem gives the factors $`(s')^4`$ and $`(1-(s')^2)^2`$ at the respective ends, with arbitrary fixed accuracy on the intervening compact interval. Telescope over the fixed number of rotations in one copy.

To separate the root when $`j`$ is large, put $`H_O=W^{\mathsf T}OW`$, let $`P_H`$ project onto the high markers and set $`Q_H=H_O^\dagger P_H H_O`$. We can phase $`Q_H`$ with two calls. For $`0\lt m_H\lt1`$ put $`w=(Q_H x-m_H x)/\sqrt j`$. Construct a fixed word $`D`$ with

```math
D_0=\exp(\mathrm i j(X-ww^\dagger)),\qquad
\|D-D_0\|\le\eta j^2 .
```

At either endpoint $`D_0=I`$. Indeed on $`x,w`$ the matrix of $`Q_H`$ has diagonal $`m_H,1-m_H`$ and off-diagonal $`\sqrt j`$. The bracket of $`[\mathrm iX,\mathrm iQ_H]`$ with $`[\mathrm iX,[\mathrm iX,\mathrm iQ_H]]`$ is $`2\mathrm i j(X-ww^\dagger)`$ up to sign. All brackets vanish on the complement. Apply the same interpolation lemma with $`m_H=\sin^2\theta`$, $`0\le\theta\le\pi/2`$, including the scalar complementary blocks with $`Q_H=0,1`$ and $`X=0`$. Match through order three at both ends in $`C^4`$. The model at a degenerate endpoint restricts to the actual space. This proves the claimed uniform error without a query to $`m_H`$ or $`w`$.

Use $`(DP)^q S(DP)^{-q} S`$. If $`j\le1/q`$, substitutions cost at most $`4q\eta j^2\le4\eta j`$. Moving $`D_0`$ to the right past $`P_0`$ in the power costs $`O(q^2j/L)`$ since both differences from identity have norms $`O(j)`$ and $`O(1/L)`$, respectively. The resulting $`D_0^q`$ commutes with $`S`$. If $`j\ge1/q`$, the root eigenvalue $`e^{\mathrm i j}`$ of $`D_0`$ is separated from all others by at least $`j/2`$. Write $`e=\|DP-D_0\|\le2\eta j^2+C/L`$. For small fixed $`\eta`$ and large $`L`$, $`e\le j/8`$. The spectral projector $`X'`$ of $`DP`$ inside the circle of radius $`j/4`$ about that eigenvalue satisfies $`\|X'-X\|\le8e/j`$ by integrating the resolvent identity. The two resolvent norms are bounded by $`4/j`$ and $`8/j`$. Since $`X'`$ commutes with every power of $`DP`$, the implemented product differs from identity by $`O(e/j)`$. The ideal product differs from identity by $`O(q/L)`$. In this range $`1/(Lj)+q/L\le2q^2j/L`$, as required. In the fixed-slack cases this argument costs at most $`C\eta+o(1)`$ in norm.

### Siblings locate a second positive signal

At each depth of the binary path to $`h`$, take the child opposite the child containing $`h`$. Denote the resulting $`\ell`$ disjoint siblings by $`\mathcal S_h`$ and put $`s_B=+1`$ to the right of $`h`$ and $`-1`$ to the left. For analysis define

```math
b=\frac1{\sqrt\ell}\sum_{B\in\mathcal S_h}s_B a_B e_B,\qquad
D_b=\|b\|^2=\frac1\ell\sum_{B\in\mathcal S_h}a_B^2 .
```

The siblings partition every index except $`h`$, so $`D_b\ge(\Phi-\alpha_h)^2/\ell^2\ge c/L^2`$. We claim

```math
v\cdot b\ge cD_b-C\sigma^2/R .
```

Fix $`r_0\gt0`$ depending only on $`\beta`$ with $`\alpha_h\ge r_0`$ throughout concentration. Each sibling with $`s_B c_B\ge r_0/2`$ contributes at least $`c_\beta a_B^2/L`$, since $`\Phi\le1.6`$. If a nonempty right sibling fails this test, its left endpoint is below $`r_0/2`$. Thus the interval of $`h`$ ends below $`r_0/2`$ and has radius at least $`r_0`$. Its center satisfies $`\phi_h\le-r_0/2`$. A failing left sibling gives the opposite inequality. In either case the last $`L`$ padded prefixes of $`h`$ alone give $`\sigma^2\ge c_\beta`$ since $`\ell=2L`$. This absorbs the total possible loss $`C\sum_B a_B^2/\ell\le C\Phi^2/\ell`$ into $`C'\sigma^2/R`$ as $`R=qA\le L`$ for large $`L`$. If no positive-mass sibling fails, the lower bound follows by summing the good terms.

### A uniform estimate for the orthogonal conjugations

Use the [exterior-power construction](endpoint-prefix.md#a-symmetric-operator-on-arbitrary-borrowed-inputs) with $`k=\lfloor N/64\rfloor`$, dimension $`D_e=\binom Nk`$, $`p=k/N`$, creation and annihilation $`a^\dagger,a`$ and

```math
M(w,z')=a(w)a^\dagger(z')-a^\dagger(w)a(z').
```

This is real symmetric for every pair, symmetric in the two arguments, and $`M(w,w)=\|w\|^2 I-2a^\dagger(w)a(w)`$. We can choose $`R`$ real orthogonals $`U_l`$ simultaneously for all real $`w,z'`$ so

```math
\left\|\frac1R\sum_{l=1}^R U_l^{\mathsf T}M(w,z')U_l
 -(1-2p)(w\cdot z') I\right\|
\le\frac{C}{\sqrt R}\|w\|\|z'\| .
```

Here is a quantitative proof. For independent Haar choices and fixed real unit $`w,\xi`$, the variable $`Y_l=\|a(w)U_l\xi\|^2`$ has law $`A_1/(A_1+A_2)`$ for independent chi-squares with $`pD_e,(1-p)D_e`$ degrees of freedom. This follows from the rank $`pD_e`$ of the projection and uniform Gaussian direction. For $`b_0\gt p`$, apply the exponential moment of $`(1-b_0)A_1-b_0 A_2`$ at $`(b_0-p)/(2b_0(1-b_0))`$. The lower tail uses the same expression at $`b_0\lt p`$. The corresponding tail is at most

```math
\exp\left(-\frac{D_e}{2}
\left[p\ln\frac p{b_0}+(1-p)\ln\frac{1-p}{1-b_0}\right]\right)
\le e^{-D_e(b_0-p)^2}.
```

The bracket has derivative $`(b_0-p)/(b_0(1-b_0))`$ and vanishes at $`p`$. Thus $`\mathbb E e^{D_e(Y_l-p)^2/2}\le3`$ by integrating the two tails. A deviation of the average by $`B/\sqrt R`$ forces $`\sum_l(Y_l-p)^2\ge B^2`$. Independence bounds its probability by $`3^R e^{-D_e B^2/2}`$. For sufficiently large absolute $`B`$ this covers $`1/10`$-nets of both real unit spheres, with at most $`21^{N+D_e}`$ pairs, since $`R\le N\le D_e`$. The error form is quadratic separately in $`w`$ and $`\xi`$. Its supremum on unit pairs bounds the bilinear polarization in either variable with the other fixed, by the norm of a real symmetric matrix. Approximating both vectors by net points therefore loses at most $`.4`$ times that supremum. Polarize in $`w`$ once more to obtain the displayed estimate. Real symmetry gives the operator bound on complex inputs as well.

Compress by a fixed isometry $`J_0`$ from the largest qubit dimension at most $`D_e`$ as in [the register construction](endpoint-prefix.md#compression-to-a-whole-register). Write $`M_l`$ for the compressed conjugate. Each $`M_l`$ factors into a bounded sum of products $`A_{l,f}(w)B_{l,f}(z')`$ with known signs and norms bounded by the argument norms. The two neighboring exterior degrees cost at most 128 blocks each. In particular the geometric estimate and $`C\sigma\sqrt{D_b/R}\le cD_b/2+C'\sigma^2/R`$ give

```math
\frac1R\sum_l M_l(v,b)
\succeq [c'D_b-C'\sigma^2/R-C'K]I .
```

### Realize the sibling weights without identifying the marker

The circuit evaluates the zero-initialization list on all of $`H`$, using $`\widehat u_i=\rho_i`$. In the batched case take $`\widehat u_i=\sqrt{p_i}\rho_i`$. In either case with $`X_i=\widehat u_i^2`$ we have

```math
\sum_i|X_i-x_i|\le K,\qquad
\|\widehat u-u\|\le\sqrt K .
```

Indeed the padded zero-initialization list only decreases magnitudes, preserving signs, and the total increase of squared weights is at most $`1-m`$. Use the [internal polynomial sums](endpoint-chain.md#internal-moments-with-arbitrary-tags). For any fixed contractions $`T_i`$ the selector

```math
H_0(T)=\sum_i [4(X_i/x_*)^3-3(X_i/x_*)^4]T_i
```

equals $`T_h+O_\beta(K)`$, since the polynomial has zero derivative at $`x_*`$, $`|X_h-x_*|=O(\sqrt K)`$ and $`\sum_{i\ne h} X_i^2=O(K)`$. Let $`D_\beta(X)=\arctan(\tan^2(\beta\sqrt X/2)/z)/X`$ by continuity and take its quadratic Hermite interpolant $`\widehat D`$ matching the value at zero and value and derivative at $`x_*`$. Then

```math
\widehat w=\sum_i X_i\widehat D(X_i)g_i
=\sum_i\alpha_i g_i+O_\beta(K) .
```

The weighted errors away from $`h`$ are $`O(X_i^2)`$, the one at $`h`$ is $`O((X_h-x_*)^2)`$ and replacing the list in the smooth true weights costs $`O(K)`$.

For each candidate $`i`$ use diagonal orthogonals $`T_i^+,T_i^-`$ on the prefix space. On the siblings of $`i`$ both have the corresponding signs $`s_B`$, and elsewhere they have opposite entries $`+1,-1`$. Thus $`b`$ is the average of $`T_h^\pm\sum_i\alpha_i g_i`$. To implement $`a^\dagger(T_h^\pm\widehat w)`$ use

```math
(\bigwedge^{k+1}T_h^\pm)\,a^\dagger(\widehat w)\,
(\bigwedge^k T_h^\pm)^{\mathsf T}.
```

The identity follows by applying the orthogonal transformation to every vector in a wedge. Use degree $`k-1`$ on the left for annihilation. Replace each exterior transformation separately by its $`H_0`$ selector over candidates and average the two signs. All intermediate identities may be split into a fixed number of physical blocks as before. In particular, even the two inserted transformations require only boundedly many products of internal sums. This gives right factors $`\widehat B_{l,f}=B_{l,f}(b)+O_\beta(K)`$ with bounded normalization independent of $`L`$. All factors are bounded on every response. The use of order $`K`$ error here prevents a larger uncancelled term from the real part of the phase.

For the left factors use the [exceptional-marker columns](endpoint-prefix.md#the-exceptional-marker-without-an-index-oracle) with $`T_i=A_{l,f}(g_i)`$ and input list $`\widehat u`$. Their proof and the list estimate above give

```math
y^\dagger F_{l,f}=A_{l,f}(v_0)-\mathrm i A_{l,f}(v)+O_\beta(\sqrt K).
```

Combine them with their right factors, including the fixed signs, to form $`C_l=\sum_f \pm F_{l,f}\widehat B_{l,f}`$. Since $`\|B_{l,f}(b)\|\le\sqrt{D_b}`$, we have

```math
\begin{aligned}
\|C_l\|&\le C(\sqrt{D_b}+K),\\
y^\dagger C_l&=M_l(v_0,b)-\mathrm i M_l(v,b)
+O(\sqrt{KD_b}+K).
\end{aligned}
```

Put $`G_l=C_l x^\dagger-x C_l^\dagger`$, $`\overline G=R^{-1}\sum_l G_l`$. On subtracting the adjoint, the $`v_0`$ term vanishes by exact symmetry. Since $`x^\dagger C_l=0`$ and $`\|a_0-x\|\le C\sqrt K`$, the anchor replacement costs $`O(\sqrt{KD_b}+K)`$. The main coefficient of $`M_l(v,b)`$ in $`b_+^\dagger\mathrm iG_l b_+`$ is $`2d(x^{\mathsf T} a_0)/N_0^2`$, uniformly positive. Realness gives the opposite sign on $`b_-`$. Absorb $`C\sqrt{KD_b}`$ by a small fraction of $`D_b`$ plus $`C'K`$ to conclude

```math
s\,b_s^\dagger\mathrm i\overline G b_s
\succeq(cD_b-C\sigma^2/R-CK)I .
```

### Apply all rows within the call budget

Set $`\theta=\kappa q/L`$ for a small fixed positive $`\kappa`$ and $`T=R\theta`$. We need the linear change $`-T\overline G`$ with quadratic error. The sum of the norms of all linear terms is $`O(T(\sqrt{D_b}+\sqrt K))`$ in concentration and $`O(T)`$ everywhere. Indeed $`qR\le4(\ln L)^2`$ when $`A\le\ln L`$, and $`qR=A`$ otherwise. Hence $`T\le\kappa`$ is uniformly small, and tends to zero if $`A=o(L)`$.

For $`A`$ below the fixed constant, use one [four-rotation word](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) per term. The active column is $`Z_l=C_l/M`$ with fixed divisor $`M`$, and the known rotation has sine $`s_0=M\theta/4`$. The expansion there has linear term $`-4s_0G_l/M`$ and remainder at most $`24(1-\sqrt{1-s_0^2})\|Z_l\|^2=O(\theta^2\|C_l\|^2)`$. A physical substitution in a conjugation $`Y D' Y^\dagger`$ costs at most $`2\|\Delta Y\|\|D'-I\|`$ by first subtracting the identity. Thus the substitutions in all rows together cost $`O(Tj)`$, as every conjugated rotation has distance $`O(\theta)`$ from identity. Here $`R=O_\beta(q)`$.

For larger $`A`$, split the terms into batches $`\mathcal B`$ of at most $`\lfloor A/C_\beta\rfloor`$ rows with a sufficiently large fixed constant. There are $`O_\beta(q)`$ batches. In each, a block for

```math
Z_{\mathcal B}=-\theta\sum_{l\in\mathcal B}G_l
```

uses a fixed number of flags and one initialized label of dimension $`O(|\mathcal B|)`$. To see this, a single row on clean flags can use the exact response $`H_O x`$ with a projection onto the markers, followed by known attenuation and its matrix tags. For a column reject inputs other than $`x`$ before this step. For an internal sum apply $`H_O`$, the known tagged contraction and $`H_O^\dagger`$, selecting the root on both ends. The factors $`p_i`$ are known and fit in these contractions. Multiply the bounded number of factors with separate failure flags and sum terms and adjoints by a fixed selector as in [the block construction](endpoint-helpers.md#products-with-one-label). Each row therefore has the same padded template of a bounded number of calls. All choices depending on $`l`$ occur in known gates, or in known enables of a shared controlled call. The oracle port never carries the row label. Prepare and recombine an equal superposition of the batch labels to encode the average row, using a common fixed divisor. Its scalar multiplier $`\theta|\mathcal B|\le T`$ is bounded. A fixed larger divisor accommodates the identity term as well.

Apply the [degree-one signed amplification](endpoint-tradeoff.md#reuse-the-label-without-resets) to $`I+Z_{\mathcal B}`$, padding to a fixed allowable divisor. Its joint error relative to $`e^{Z_{\mathcal B}}`$ is at most $`2\|Z_{\mathcal B}\|^2`$, including leakage. Reuse the label by the joint telescope in that proof. The sum of all these quadratic errors is bounded by the square of the total linear norm times a fixed constant.

In either case, expanding the ideal product and bounding degree two and above by the scalar exponential series yields

```math
I-T\overline G+O(T^2(D_b+K))
```

in concentration, with the additional substitution cost $`O(Tj)`$ in the first case. The expansion for label batches refers to ideal exponentials with the joint errors charged separately. Outside concentration the total change costs $`O(T)`$.

### Keep both margins

Let $`t'=2qt`$ and recall $`T=\kappa qR/L`$. Multiplying the two ideal corrections gives linear change $`-t'G-T\overline G`$ and quadratic cost

```math
O((t')^2(\sigma^2+K)+T^2(D_b+K)).
```

The product of the two first-order norms is covered by the same bound. The change of $`s\operatorname{Im}Q`$ compressed to $`P_s`$ has linear contribution at most

```math
-ct'\sigma^2-cTD_b+CT\sigma^2/R+C(t'+T)K
```

times the identity after replacing both endpoint actions. Indeed each leading signed compression acquires the factor $`-\cos A_*`$ as in [the signed test](endpoint-rate.md#add-the-correction-on-the-left). The replacement costs

```math
C\sqrt\Xi\,[t'(\sigma+\sqrt K)+T(\sqrt{D_b}+\sqrt K)] .
```

Use the scalar square inequality to pay a small fraction of each positive gain and $`O((t'+T)\Xi)`$. Completing a square against the fixed complementary gap costs only the same quadratic bound as above. First choose $`\kappa`$ so $`CT/R`$ is below a quarter of $`ct'`$, further reduce $`\kappa`$ to bound $`T`$, and take $`L`$ large so the quadratic terms and $`O((t'+T)(K+E))`$ are absorbable. The result is a signed gap of at least

```math
c(K+E+t'\sigma^2+TD_b)-C\lambda .
```

All previously reserved simulation costs fit by the same choices as in the starting estimates, decreasing their tolerances if necessary. In particular the batch and anchor errors in [the tradeoff proof](endpoint-tradeoff.md#error-margins-and-call-count) consume small fractions of the $`E,K`$ margins. The new root word costs $`C\eta j+o(j)`$ and the sibling words cost $`O(Tj)`$ or $`O(T^2(D_b+K))`$ in joint norm. In concentration $`j\le K`$. In all other cases fixed slack absorbs these changes for small fixed $`\eta,\kappa`$ and sufficiently large $`L`$.

Since $`TD_b\ge c_\beta qR/L^3`$, the cutoff loss is smaller. Both signs apply and the ideal angles remain in $`(-\pi/2,\pi/2)`$ by the original distance bound and the uniformly small ideal perturbations. Sine is 1-Lipschitz and the chord derivative is at least $`\cos(A_*/2)`$ on $`[0,A_*]`$. Thus the same orders of margin hold in joint chord error before charging implementation costs, which proves the assertion after reducing the constant. All auxiliary labels for the zero-initialization words are reused data sectors. The initialized batch labels are reused across the tree and the sibling corrections.
