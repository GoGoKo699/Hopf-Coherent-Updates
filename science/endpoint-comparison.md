# Comparing marker order with a small rotation

[Calls at equality](endpoint-rate.md) · [Column construction](endpoint-words.md) · [Finite checks](../verification/verify_endpoint_comparison.py)

This alternative comparison acts directly on the markers, using a finite occupation space that can start in any state. Its projected gain is of order at least $`1/L`$ before the small rotation. The [optimal call law](endpoint-rate.md) instead uses the [root and a linear prefix moment](endpoint-prefix.md) to keep the normalization proportional to $`L`$.

## A centered comparison

Put $`L=\lceil\log_2(n+2)\rceil`$. Use the chain notation at fixed $`z=z(\beta)`$, $`u_i`$ real, $`x_i=u_i^2`$, $`m=\sum x_i\le1`$, $`t_i=\tan(\beta u_i/2)`$, $`r_i=t_i/\sqrt z`$, $`\alpha_i=\arctan(r_i^2)`$,

```math
\begin{aligned}
&R=\sum_i\alpha_i,\\
&\phi_i=\sum_j\operatorname{sgn}(i-j)\alpha_j,\\
&y_i=r_i\cos\alpha_i\,e^{\mathrm i\phi_i}.
\end{aligned}
```

Let $`h`$ be one largest entry by mass and $`K=1-m+(x_h-x_*)^2+\sum_{i\ne h}x_i^2`$. The circuit never chooses $`h`$. All constants may depend on $`\beta`$. We give a real skew matrix $`E`$ on markers and borrowed work such that, for all sufficiently large $`L`$,

```math
\begin{aligned}
&\|E\|\le C m^2\quad\text{always},\\
&y^\dagger\mathrm i E y\succeq(c/L)I\quad(K\le L^{-3}).
\end{aligned} \tag{1}
```

Thus the opposite sign works on the conjugate critical vector. We will realize the signal with $`O_\beta(d)`$ calls for $`d=\lceil5\ln L/\ln\ln L\rceil`$, at the price of a very small rotation. Its amplitude matters since it sets the smallest geometric scale in the tree argument.

## Two lists of Clifford tags

Write each index in $`L`$ bits. At level $`\ell`$ let $`p_i`$ be the preceding prefix and $`b_i`$ the current bit. In a common Euclidean space with coordinates $`(\ell,p,b)`$ put

```math
\begin{aligned}
&a_i=L^{-1/2}\sum_{\ell}e_{\ell,p_i,b_i},\\
&b'_i=L^{-1/2}\sum_{\ell}(1-2b_i)e_{\ell,p_i,1-b_i}.
\end{aligned}
```

These unit vectors satisfy $`a_i\cdot b'_j=\operatorname{sgn}(i-j)/L`$, by the first differing bit. For a real vector $`a`$ write $`\Gamma(a)=\sum_k a_k\Gamma_k`$, with real symmetric anticommuting involutions $`\Gamma_k`$ on borrowed qubits. Then $`\Gamma(a)\Gamma(b)+\Gamma(b)\Gamma(a)=2(a\cdot b)I`$ and $`\|\Gamma(a)\|=\|a\|`$. Extend $`\Gamma`$ by complex linearity when needed.

Define

```math
\begin{aligned}
&s=\sum_i u_i y_i,\\
&f=\sum_i u_i y_i a_i,\quad b=\sum_j x_j b'_j .
\end{aligned}
```

The ideal comparison uses the real columns

```math
\begin{aligned}
&D_i=u_i I,\\
&C_i=u_i\Gamma\big(|s|^2a_i-\operatorname{Re}(f\bar s)\big)\Gamma(b).
\end{aligned} \tag{2}
```

The centering in (2) removes an unwanted skew term on the borrowed space. In fact, with $`v=\operatorname{Im}(f\bar s)`$ real, one has

```math
\begin{aligned}
&y^\dagger C=-\mathrm i\bar s\,\Gamma(v)\Gamma(b),\\
&y^\dagger\mathrm i(CD^\dagger-DC^\dagger)y\\
&\qquad =2|s|^2(v\cdot b)I .
\end{aligned} \tag{3}
```

The identity holds on every borrowed input, with no trace averaging.

## Uniform lower bound for the scalar in (3)

For $`K\le L^{-3}`$ and large $`L`$, $`m\ge .999`$ and $`x_h\le .005`$. Set $`w_i=u_i r_i\cos\alpha_i\ge0`$ and $`q_i=\sum_{j\lt i}x_j+x_i/2`$. From $`.158\beta^2\lt z\lt .16\beta^2`$ and $`|\beta u_i/2|\le .005`$ one obtains

```math
\begin{aligned}
&1.55x_i\le\alpha_i\le1.6x_i,\\
&1.2x_i\le w_i\le1.3x_i .
\end{aligned}
```

For instance use $`1\le\tan t/t\le1/\cos t`$ and $`p-p^3/3\le\arctan p\le p`$ for $`p\ge0`$. In particular $`1.54\lt R\le1.6`$. The telescoping identity $`\sum_i\sin\alpha_i e^{\mathrm i\phi_i}=\sin R`$ gives $`|s|\gt .7`$, since $`w_i/\sin\alpha_i=(2\sqrt z/\beta)(\beta u_i/2)/t_i`$ at nonzero entries and the last ratio differs from one by at most $`.00002`$.

The comparison inner products give

```math
\begin{aligned}
&L(v\cdot b)=2\sum_{i\gt j}w_i w_j(q_i-q_j)\\
&\qquad\qquad{}\times\sin(\phi_i-\phi_j).
\end{aligned} \tag{4}
```

For $`a=q_i-q_j`$ the phase difference lies between $`3.1a`$ and $`3.2a`$, including the half-weights at the endpoints. Take $`q_i\in[.6,.8]`$ and $`q_j\in[.2,.4]`$. Both sets have mass at least $`.19`$ since these are midpoints of consecutive intervals of lengths $`\le .005`$ covering $`[0,m]`$. Then $`.2\le a\le.6`$, so the sine exceeds $`.57`$. Negative terms require $`a\gt \pi/3.2\gt .98`$, which puts the two indices in opposite end intervals of length $`.02`$, each of mass $`\le.03`$. Therefore (4) exceeds

```math
\begin{aligned}
&2(1.2)^2(.19)^2(.2)(.57)\\
&\qquad -2(1.3)^2(.03)^2\gt .008 .
\end{aligned}
```

This proves a positive multiple of $`1/L`$ in (3). In particular the lower bound does not rely on the position of the exceptional marker. The centering term in (2) has an essential role. Without it the symmetric part of the Clifford product would still give the desired scalar, but a skew part with no definite sign on borrowed inputs would remain.

## A short polynomial for the centered column

The vectors in (2) depend on phases of the critical test input. To use them in a circuit they must be expressed in terms of the response. This next step uses only internal sums of its squared coordinates.

Use smooth real functions on $`[0,1]`$ given by $`A(x_i)=\alpha_i/x_i`$ and $`W(x_i)=w_i/x_i`$, extended at zero. Let $`\widehat A,\widehat W`$ interpolate their values at $`0`$ and $`x_*`$ by affine polynomials. For either function $`G`$,

```math
\begin{aligned}
&\sum_i x_i|G(x_i)-\widehat G(x_i)|\\
&\quad\le C_\beta\big(|x_h-x_*|+\sum_{i\ne h}x_i^2\big)\le C_\beta\sqrt K.
\end{aligned}
```

Replace each $`u_i y_i`$ in $`s,f`$ by

```math
\begin{aligned}
&x_i\widehat W(x_i)\sum_{j=0}^d\frac{(\mathrm i\widehat\phi_i)^j}{j!},\\
&\widehat\phi_i=\sum_l\operatorname{sgn}(i-l)x_l\widehat A(x_l).
\end{aligned}
```

All phases here are bounded by a fixed constant. Taylor's remainder is at most $`L^{-3}`$ for large $`L`$, by $`(d+1)!\ge((d+1)/e)^{d+1}`$. The sum of absolute errors in these coefficients is $`O_\beta(\sqrt K+L^{-3})`$. Denote the resulting moments by $`\widehat s,\widehat f`$. For every $`m`$, $`|\widehat s|+\|\widehat f\|\le C m`$, by the exponential series. Use these moments in (2) to obtain $`\widehat C`$ and put $`E=\widehat C D^\dagger-D\widehat C^\dagger`$. Thus $`\|E\|\le C m^4`$ and the change to (3) is $`O_\beta(\sqrt K+L^{-3})`$, since $`\|y\|`$ is bounded. For example, each endpoint perturbation has column norm bounded by the scalar and Euclidean vector errors times a fixed constant, by the real Clifford norm identity. This is $`o(1/L)`$ when $`K\le L^{-3}`$, proving (1).

## Computing the centered moments on borrowed space

Keep the comparison and polynomial moments above, with $`L=\lceil\log_2(n+2)\rceil`$ and $`d=\lceil5\ln L/\ln\ln L\rceil`$. We need all four real polynomial moments, the real and imaginary parts of a scalar and a vector. All work here is borrowed. We show that each real or imaginary moment is a sum of $`O(d)`$ products of length $`O(d)`$, with each factor a fixed-size combination of known contractions and internal tagged sums. The total normalization is $`\exp(O_\beta(d\ln L))`$. We keep the expression factored throughout.

## Compress only the internal comparisons

Continue to use the exact vectors $`a_i,b'_i`$ on the main Clifford bank in the two columns of the comparison. For the phases alone take real vectors $`v_i,w_j`$ of dimension $`k=O(L^9)`$ with norms $`\le2`$ and

```math
|v_i\cdot w_j-\operatorname{sgn}(i-j)/L|\le L^{-4}.
```

For existence apply a common matrix with independent $`N(0,1/k)`$ entries to the original two lists. A fixed nonzero vector has squared norm multiplied by a chi-square variable divided by $`k`$. The tail outside $`1\pm e`$, $`0\lt e\lt 1/2`$, is at most $`2\exp(-ke^2/8)`$ by the exponential moment $`(1-2t)^{-k/2}`$ and optimization on both sides. Use $`e=L^{-4}`$ and a union bound over the two lists and all pairwise sums and differences between them, at most $`O(n^2)`$ tests. Polarization gives the claim since the original vectors are unit. Choose a successful matrix in advance.

Set

```math
b_A=\sum_j x_j\widehat A(x_j) w_j,\qquad
\widetilde\phi_i=L(v_i\cdot b_A).
```

The affine coefficient $`\widehat A`$ is bounded, so $`|\widetilde\phi_i-\widehat\phi_i|\le C_\beta L^{-3}`$. The truncated exponential has bounded derivative on the resulting fixed interval. This preserves both the $`O_\beta(\sqrt K+L^{-3})`$ accuracy of the moments and the $`O_\beta(m)`$ uniform bound. This compression has no effect on the exact signed scalar in [the centered comparison](#two-lists-of-clifford-tags).

## A homogeneous polynomial for all Taylor degrees

Take $`p=k+1`$ coordinates indexed from zero and let $`N=8dp`$. On occupation vectors $`|\nu\rangle`$ with $`\nu\in\mathbb Z_{\ge0}^p`$ define

```math
\begin{aligned}
&a_j|\nu\rangle=\sqrt{\nu_j}\,|\nu-e_j\rangle,\\
&a_j^\dagger|\nu\rangle=\sqrt{\nu_j+1}\,|\nu+e_j\rangle
\end{aligned}
```

with the first expression zero when $`\nu_j=0`$. For real $`v`$ put $`a(v)=\sum_j v_j a_j`$. We use only the finite space of total occupation $`|\nu|=\sum_j\nu_j\le N`$, compressing all matrices to that space. Its dimension is $`D=\binom{N+p}{p}`$. The identities

```math
[a(v),a^\dagger(w)]=(v\cdot w)I,\qquad [a(v),a(w)]=0
```

follow on the unrestricted basis by multiplication and will only be used for products that stay inside the cutoff. The compressed norms of both $`a(v)`$ and its transpose are at most $`\sqrt N\|v\|`$ by Cauchy–Schwarz and $`\sum_j\|a_j\xi\|^2\le N\|\xi\|^2`$.

Write

```math
\begin{aligned}
&X=a^\dagger(1,b_A),\\
&A_i=a(0,v_i),\quad H=a(e_0).
\end{aligned}
```

For the real moment take $`c_\ell=\operatorname{Re}(\mathrm i^\ell)/\ell!`$, and for the imaginary moment take $`c_\ell=\operatorname{Im}(\mathrm i^\ell)/\ell!`$. Form the known matrices

```math
P_i=\sum_{\ell=0}^d c_\ell L^\ell A_i^\ell H^{d-\ell}.
```

The extra coordinate lets one homogeneous polynomial encode every Taylor degree. Put $`\mathcal D(Y)=YX-XY`$ and let $`\Pi`$ project onto $`|\nu|\le N-d`$. Then

```math
\frac1{d!}\mathcal D^d(P_i)\Pi
=\left(\sum_{\ell=0}^d c_\ell\widetilde\phi_i^\ell\right)\Pi .
\tag{5}
```

Indeed $`\mathcal D`$ is a derivation with $`\mathcal D(A_i)=(v_i\cdot b_A)I`$ and $`\mathcal D(H)=I`$ on the unrestricted basis. In the $`d`$-fold derivative of a product of $`d`$ annihilators, each nonzero term differentiates each factor once. The $`d!`$ orders give identical scalars. In the expanded words there are only $`d`$ raising factors in total, so starting at $`\Pi`$ makes the calculation identical on the compressed space.

## A finite circuit expression on all borrowed inputs

Let $`U_i`$ be $`I`$ or the main-bank tag $`\Gamma(a_i)`$. The four desired operators are given by the choices of real or imaginary coefficients and $`U_i`$. Put

```math
Y=\sum_i x_i\widehat W(x_i)\,P_i\otimes U_i ,
```

with the affine coefficient from the centered moments. Suppress identity tensors on the main bank for $`X,\Pi`$. By (5),

```math
\begin{aligned}
&\frac1{d!}\sum_{j=0}^d(-1)^j\binom dj X^j Y X^{d-j}\Pi\\
&=\Pi\otimes\Big(\sum_i x_i\widehat W(x_i) U_i\\
&\qquad\qquad{}\times\sum_{\ell=0}^d c_\ell\widetilde\phi_i^\ell\Big).
\end{aligned} \tag{6}
```

This is a coefficient matrix between the left and right powers, supported on $`j+k=d`$. In particular the total number of factor occurrences in the displayed expression is $`O(d^2)`$ even without reusing any powers.

Extend the space of dimension $`D`$ by zero to the next power of two $`D'`$. The interior projection has rank fraction within $`D`$ given by

```math
\begin{aligned}
&\frac{\binom{N-d+p}{p}}{\binom{N+p}{p}}=\prod_{r=0}^{d-1}\frac{N-r}{N+p-r}\\
&\quad\ge1-\frac{dp}{N-d+1}\ge\frac34.
\end{aligned}
```

Since $`D'\lt 2D`$, partition the $`D'`$ basis vectors into at most three sets each no larger than $`\operatorname{rank}\Pi`$. For each set use a known permutation taking it into the interior, put its projector on the input of the conjugated expression (6), and sum. Each summand then returns the requested moment on its set and vanishes on the rest. This gives the full borrowed identity tensor the moment. These are identities for a linear combination of operations, with no promise on initial occupation and no measurement or preparation of a vacuum.

## Factor complexity and normalization

Each of $`X`$ and $`Y`$ is a sum of a bounded number of terms built from known matrices and at most two internal sums $`\sum_i x_i T_i`$. Indeed the only label coefficients are $`1,x_i,x_i^2`$. To form $`\sum_i x_i^2 T_i`$ with arbitrary matrix tags, use an additional Clifford bank with tags $`\gamma_i`$ and take the half anticommutator of $`\sum_i x_i\gamma_i\otimes T_i`$ and $`\sum_j x_j\gamma_j\otimes I`$. This is an exact identity on that bank. Rescale known matrices first. Any real contraction $`T=U\Sigma V^T`$ times the identity of one borrowed bit equals the average of the two orthogonal matrices

```math
\begin{aligned}
&J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\\
&(U\otimes I)\left(\Sigma\otimes I\ \pm\ \sqrt{I-\Sigma^2}\otimes J\right)\\
&\qquad{}\times(V^T\otimes I).
\end{aligned}
```

This also handles known projectors and uses the same extra bit throughout.

The normalization per $`X`$ is $`O_\beta(\sqrt N)`$ by its definition. Per $`Y`$ it is at most $`C_\beta(d+1)(2L\sqrt N)^d`$ by the triangle inequality for the known $`P_i`$. Since $`N=O(dL^9)`$, including the binomial factors and the three conjugates costs at most $`\exp(O_\beta(d\ln L))`$ in total normalization. Use constant-size sums as single factors when implementing a product. A linear-cost product primitive and additive-cost sums realize (6) in $`O_\beta(d^2)`$ calls. Composing a bounded number of the moment expressions in the [two columns](#two-lists-of-clifford-tags) has the same order and normalization when composition adds costs.

## A linear call count for the moments

In fact the coefficient matrix in (6) permits linear cost in $`d`$. Divide $`X,Y`$ by their respective normalizations $`\alpha_X,\alpha_Y\ge1`$ to get $`X',Y'`$. Use two data labels as the two coordinates of the following block product, in the written order, with $`c_j=(-1)^j\binom dj/2^d`$,

```math
\prod_{j=0}^d \frac13
\begin{pmatrix}X'&c_j Y'\\0&X'\end{pmatrix}.
```

Its top-right block equals

```math
\frac{\sum_{j=0}^d(-1)^j\binom dj X^j Y X^{d-j}}
{3^{d+1}2^d\alpha_X^d\alpha_Y}.
```

Indeed the block index changes exactly once. Each factor is a sum of three compressed maps with known input and output labels. In the selected column route the specified component through its expression and send the result to its output label. The projection here is a block of a larger unitary. All other components go to distinct labels. Use equal amplitude splitting and joining, attenuating the off-diagonal term by the known $`c_j`$. Each step costs a bounded number of calls, even counting the two copies of $`X'`$ separately. The chosen input label and final compression specify a column of a unitary, with no assumption about the actual state of either label.

Append the interior projections and use the permutations above. With the divisor $`d!`$ in (6), the total normalization still fits $`\exp(O_\beta(d\ln L))`$. Before the permutations the normalization is $`3^{d+1}2^d\alpha_X^d\alpha_Y/d!`$. Only one factor $`\alpha_Y`$ occurs. The same holds for any fixed number of sums or products of these moments, with $`O_\beta(d)`$ total calls. The direct quadratic construction has the same normalization bound.

## Pay for the comparison once

Apply the expression just proved on the [high path of markers](endpoint-rate.md#geometric-bins). Use $`u_i=\rho_i`$ on that path. Denote the final real skew by $`\mathcal E=\widehat C D^\dagger-D\widehat C^\dagger`$ and the mass on the path by $`m_H`$. Choose

```math
t=L^{-C_\beta d}
```

with the constant sufficiently large. Use the [column construction](endpoint-words.md#internal-sums-as-compressed-columns) for $`\widehat C,D`$ with normalizations whose product is $`\alpha\le L^{C_1 d}`$, where $`C_1`$ is independent of $`C_\beta`$. Transferring amplitude through successive compressed factors adds their costs. After each factor move earlier failure outputs to fresh labels. Adding several alternatives also adds their costs by splitting and joining the successful labels. Thus we implement the factored expression without distributing its products over all summands. The query count and number of active data copies needed are $`O_\beta(d)`$ up to a fixed factor for label routing. Even allowing polynomially many extra copies uses only a polynomial in $`n`$ of the $`2^n`$ data labels. Occupation coordinates and Clifford tags live on borrowed registers, outside this count.

For either normalized column the two conjugated isometry rotations at half-time give a word with first derivative $`K_a`$ of the normalized column. Form their group commutator at $`\theta=\sqrt{t\alpha}`$, choosing the order for the negative sign. Using true inverses cancels the individual second-order terms. The leading skew on markers is $`-t\mathcal E`$, with the companion block on a spare label $`a`$ of norm $`O_\beta(t)`$ because the two unnormalized ideal columns are bounded. The full operator error relative to the exponential of these two blocks is $`O(\theta^3)=o(t/L)`$ by choosing $`C_\beta\gt 3C_1+10`$. The spare label is perpendicular to the root and the entire high path. It is thus perpendicular to the output critical vectors of every high bin, including the anchor component.

Use fixed accuracy in all underlying query rotations. Replacing each full column unitary $`W_0`$ by its actual version $`W_1`$ costs $`O_\beta(d(1-m_H))`$ in operator norm by telescoping. In the commutator the column unitaries occur only inside conjugations of short rotations $`R`$. Hence the actual cost per conjugation is bounded by

```math
2\|W_1-W_0\|\,\|R-I\|=O_\beta(d\theta(1-m_H)).
```

This is $`o(1)`$ uniformly and $`o(K)`$ when a high bin has mass $`m`$ and $`K\ge1-m`$, since $`m_H\ge m`$. In particular the unitaries obtained after substitution do not need to fix the spare label exactly. The commutator remainder is $`o(t/L)`$, and the ideal separate block has zero compression in the critical test. To use this alternative with the [variable cutoff](endpoint-rate.md#variable-geometric-cutoff), take $`\lambda=t^2`$. In concentration the high-path list differs from its padded dominant bin by $`O(\sqrt K)`$ in norm. The ideal unnormalized comparison is uniformly Lipschitz there. The squared weights change by $`O(\sqrt K)`$ in absolute sum, the scaled feature inner products are bounded, and the truncated exponentials have uniformly bounded derivatives on the fixed phase interval. The endpoint factors have bounded tags. Thus testing on the two critical outputs costs $`O(t\sqrt{K+E+\lambda})`$ for all replacements, using the [endpoint actions](endpoint-rate.md#keep-the-complementary-gap). This spends a small fraction of the old margin plus $`O(t^2)`$. The off-diagonal blocks also cost $`O(t^2)`$ by square completion. For $`K\le L^{-3}`$ the gain $`ct/L`$ covers these costs. For larger $`K`$ the full change is $`o(K)`$. This route costs $`O_\beta(d\ln L)`$ calls including the mesh. It is independent of the prefix proof.
