# An odd test controlled by the even rows of the query projections

[General upper bound](endpoint-margin.md#how-far-below-the-threshold-can-a-circuit-go) · [Redistribution test](margin-tilt.md) · [Critical vectors](live-law.md#the-real-test-and-its-profile)

The following gives a necessary condition for improving on the threshold. It applies to arbitrary circuits in the ordinary zero-initialization model. The odd test in the gain can be replaced, on most borrowed input dimensions, by a small linear combination of even tests. The remaining factor in this reduction is circuit-dependent. Its extra decay is a **hypothesis**, so the reduction alone does not improve the unrestricted upper bound.

The [main test](#a-test-on-the-update-itself) uses (8) with differences of derivatives at unoccupied markers. It asks how many borrowed directions have a sufficiently large response. A [common term](margin-common.md) can defeat the analogous estimate before taking differences. The separate limits on [predicting phase radii](margin-wide.md) and [suppressing earlier prefixes](margin-masks.md) apply to specific constructions.

**Current status.** For $`H=\lfloor L^{3/4}\rfloor`$ the [general estimate](margin-blend.md) gives $`L^{-7/8}`$ up to logarithms on the full centered stack in expected normalized trace norm. The stronger $`L^{-5/4}`$ estimate there applies to Hermitian parts averaged over long bands. The [two-direction criterion](margin-diffuse.md) excludes the stratified circuit and nearby perturbations as counterexamples to the desired singular value decay. A [dyadic alternative](margin-dyadic.md) changes both the profiles and the centering. None of these estimates closes the unrestricted gap.

## Model and scales

Fix $`0\lt \beta\le1/8`$, $`n=2^L-2`$ and $`1\le Q\le C_0\ln L`$ objective calls. Use the zero tree, query root $`x`$ and signed swapping reflection $`I-|x-v\rangle\langle x-v|`$ on real marker responses. Let $`B`$ be the entire borrowed dimension. Write $`\operatorname{tr}_B=\operatorname{Tr}/B`$ and $`|A|_p=(\operatorname{Tr}[(A^\dagger A)^{p/2}]/B)^{1/p}`$ even for rectangular matrices. The norm without a subscript is operator norm. Use fixed identity-query prefixes $`V_j`$ and identity-query final unitary $`V`$. The projection stack and inverse for the actual circuit $`C_v`$ are

```math
\Pi_j=D_j(\langle x-v|\otimes I_B)V_j,\qquad
T=I+\operatorname{strictLower}(\Pi\Pi^\dagger),\qquad
C_v-V=-V\Pi^\dagger T^{-1}\Pi
```

with enabling projectors $`D_j`$ on the side space. In particular $`\|\Pi^\dagger T^{-1}\|\le\sqrt{2Q}`$ by the [stacked query identity](margin-tilt.md#control-the-nonlinear-circuit). Stack the diagonal marker blocks

```math
B_i=\big(D_j(\langle i|\otimes I_B)V_j(|i\rangle\otimes I_B)\big)_{j=1}^Q,\qquad
\|B_i\|\le\sqrt Q .
```

Extend by zero off the markers. All $`B_i`$ are independent of the response.

Put $`N=2^L`$. Choose a uniform integer $`h`$ in $`[7N/16,9N/16)`$ and a uniform $`H`$-element subset $`S`$ of a set $`\mathcal D`$ of scales, independently. For fixed $`0\lt \theta\lt 1`$ let $`H=\lfloor L^\theta\rfloor`$. Take $`\mathcal D`$ to be the arithmetic progression from $`\lceil L/3\rceil`$ up to $`\lfloor L/2\rfloor`$ with step $`\lceil1000\log_2 L\rceil`$, so $`P_0=|\mathcal D|\asymp L/\ln L`$. Fix a nonnegative even continuously differentiable function $`K`$ of integral one supported on $`1/8\le |t|\le 1/4`$. Use the probability kernels

```math
k_d(i)=K(i/2^d)/\sum_{j\in\mathbb Z} K(j/2^d),\qquad
E_d(h)=\sum_i k_d(i-h)B_i,\qquad
O_d(h)=E_d(h+2^d)-E_d(h-2^d).
```

Write $`\mathcal A(h)=[E_d(h)]_{d\in\mathcal D}`$ for **horizontal** concatenation. All the $`E_d`$ have norm at most $`\sqrt Q`$. Our target odd block is

```math
O(h,S)=H^{-1}\sum_{d\in S}O_d(h).
```

These even tests include the inactive scales, where no weak mass need be present.

## Choose the response to give the odd block

Let $`\psi_r=H^{-1}\sum_{d\in S}k_d(r-2^d)`$ for $`r\gt 0`$. This is a probability distribution supported on separated shells $`3\cdot2^d/4\le r\le5\cdot2^d/4`$. Use the [threshold data](threshold.md#the-sharp-infimum) $`z_*=z(\beta)`$ and $`x_*=4b_*^2/\beta^2`$, where $`b_*`$ is the maximizing half-angle at $`z_*`$. Put

```math
\alpha_*=\arctan\frac{\tan^2(\beta\sqrt{x_*}/2)}{z_*},\qquad
\kappa=\frac{\beta^2}{4z_*},\qquad \Phi_*=\pi/2+\arctan z_*=\alpha_*+\kappa(1-x_*).
```

With $`a=\cos\alpha_*-\cos\Phi_*\gt 0`$ define

```math
A_r=\arccos\left(\cos\alpha_*-a\sum_{s=1}^r\psi_s\right),\quad
A_0=\alpha_*,\qquad p_r=(A_r-A_{r-1})/(2\kappa).
```

Set $`v_h^2=x_*`$ and $`v_{h\pm r}^2=p_r`$, with independent fair signs on square roots. The total is one. All positions lie inside the marker range. Since $`\sin A_r`$ stays bounded below at fixed $`\beta`$, $`p_r\le C_\beta\psi_r`$ and $`\max p_r`$ is exponentially small in $`L`$.

Use the real vectors $`P,F=f+\rho x`$ for this response as in the [critical-plane formula](live-law.md#the-real-test-and-its-profile), so $`UP=cP+s_zF`$ for the target update $`U`$. The scalar phase root equals $`z_*+O(e^{-c_0L})`$ for some $`c_0\gt 0`$ by weak linearization, and $`s_z`$ is bounded above and below. Here and below the positive exponent $`c_0`$ can decrease. The middle sine coefficient is zero. The phase at $`h\pm r`$ is $`\pm(A_r+A_{r-1})/2`$ up to exponentially small errors, since each weak radius is $`\kappa p_r+O(p_r^2+e^{-c_0L}p_r)`$. Thus

```math
v_{h\pm r} P_{h\pm r}=\pm c_S\psi_r+O(e^{-c_0L}p_r),\qquad
c_S=\frac{\beta a}{4\kappa\sqrt{z_*}D_y}.
```

Indeed $`2\sin((A_r+A_{r-1})/2)\sin(\kappa p_r)=a\psi_r`$ and $`D_y`$ is the real test normalization, bounded above and below. Neither $`c_S`$ nor the phase root depends on $`h`$ or the signs.

Consequently with $`\mathbb E_\sigma`$ conditional on $`h,S`$,

```math
\mathbb E_\sigma|\Pi P+c_S O(h,S)|_2^2\le C e^{-c_0L}.
```

For the terms pairing a weak index with the root or the middle, use sign orthogonality and the fact that the squared normalized block norms along a unitary row sum to one. For distinct weak indices the two sign products agree only up to reversal, giving at most $`C\max p_r`$ by the same row estimate. The weak diagonal terms give exactly the displayed main term up to the exponentially small errors. Define the $`B`$ by $`QB`$ matrix

```math
W^\dagger=\mathbb E_\sigma [F^\dagger V\Pi^\dagger T^{-1}\mid h,S] .
```

Here and throughout, a data ket acting on borrowed space includes the identity. Since $`\|W\|\le C\sqrt Q`$, Cauchy–Schwarz gives

```math
\left|\mathbb E_\sigma[F^\dagger(C_v-V)P\mid h,S]-c_S W^\dagger O(h,S)\right|_1
\le C e^{-c_0L}.                                                     \tag{1}
```

## Conditional upper bound

Assume a uniform error $`\epsilon_n\le\epsilon_*`$ on every reflection. Permit an arbitrary matrix $`R(h,S)`$ of the same dimensions as $`W^\dagger\mathcal A(h)`$ with $`\mathbb E_{h,S}\operatorname{rank} R=o(B)`$. In particular this can remove an exceptional subspace on either side of the whole matrix. Set

```math
\mathcal N=\mathbb E_{h,S}|W^\dagger\mathcal A(h)-R(h,S)|_1 .
```

For all sufficiently large $`L`$,

```math
\boxed{\epsilon_*^2-\epsilon_n^2\le C_{\beta,C_0,\theta,K}
\left[
\sqrt{\frac{Q(\ln L)^2}{H L}}\,\mathcal N+
\frac{Q}{L^2}\sqrt{\frac{\ln L}H}+L^{-10}
\right].}                                                        \tag{2}
```

Thus for example $`\mathcal N\le L^{-3/2+\theta/2-\delta}`$ with $`\delta\gt 0`$ would improve the upper exponent by any amount smaller than $`\min(\delta,\theta/2)`$. A common projection of codimension $`o(B)`$ on the output of the stack suffices to test this hypothesis, by putting the omitted part into $`R`$. Separate small-rank errors for different scales only suffice if their concatenation still has the stated small rank.

## Rank and size of the odd block

We prove a decomposition with a common set of $`B`$ input columns,

```math
O(h,S)=\mathcal A(h) D(h,S)+R_1(h,S)+L^{-20}D_0(h,S),
```

where

```math
\mathbb E\operatorname{rank}R_1=o(B),\qquad
\mathbb E(|D|_2^2+|D_0|_2^2)\le C\frac{Q(\ln L)^2}{H L}.                \tag{3}
```

The statement uses only the bound $`\|B_i\|\le\sqrt Q`$.

### Truncate each scale after normalizing by coarser scales

Put $`\lambda=L^{-40}`$ and

```math
M_d(h)=\lambda I_{QB}+\sum_{s\in\mathcal D,\ s\gt d}E_s(h)E_s(h)^\dagger,\quad
Y_d(h)=M_d(h)^{-1/2}E_d(h).
```

Let $`Y_d^c`$ be obtained by capping all singular values at one, and set $`E_d^c=M_d^{1/2}Y_d^c`$. For every $`h`$,

```math
\sum_d\Big(\operatorname{rank}(E_d-E_d^c)/B+|Y_d^c|_2^2\Big)\le C Q\ln L .   \tag{4}
```

In fact the increase of $`\ln\det M_d`$ on adding $`E_d E_d^\dagger`$ is $`\sum_i\ln(1+\sigma_i(Y_d)^2)`$. Each summand controls both $`\mathbf1_{\sigma_i\gt 1}`$ and $`\min(\sigma_i^2,1)`$ up to constants. The final matrix has norm at most $`\lambda+P_0 Q`$. Telescope and divide by $`B`$.

Form $`O_d^c`$ by replacing $`E_d`$ at **both translated centers** by $`E_d^c`$, and $`O^c`$ by averaging over $`S`$. Each translation changes a uniform center average of a bounded function by at most $`C2^{-L/2}`$ times the bound. Since $`\Pr(d\in S)=H/P_0`$, the expected rank of $`R_1=O-O^c`$ divided by $`B`$ is at most $`C Q H\ln L/P_0+o(1)=o(1)`$ by (4).

### Sum from long distances to short distances

For fixed $`S`$ let $`Z_d=H^{-1}\sum_{s\in S,\ s\gt d}O_s^c`$. We claim

```math
\left|\mathbb E_h\operatorname{tr}_B Z_d^\dagger M_d^{-1} O_d^c\right|
\le C L^{-100}.                                                     \tag{5}
```

The two shifts in $`O_d^c`$ have opposite signs, and the factor $`M_d^{-1}Z_d`$ varies negligibly over a shift by $`2^d`$. Here are uniform details. For $`s\gt d`$ and $`|\Delta h|\le2^d`$, summing the absolute changes of the smooth kernel gives $`\|E_s(h+\Delta h)-E_s(h)\|\le C\sqrt Q\,2^{d-s}\le L^{-990}`$ for large $`L`$. This bound holds also at any translated center. Consequently $`M_s`$ for $`s\ge d`$ varies by at most $`L^{-985}`$ in operator norm. Each $`M_s`$ lies between $`L^{-40}I`$ and $`L^4I`$. The inverse differences cost at most $`L^{80}`$ times the original differences. The square-root differences cost at most $`L^{20}`$ times the original differences, by the identity $`A^{1/2}X+XB^{1/2}=A-B`$ for $`X=A^{1/2}-B^{1/2}`$, solved by integrating $`e^{-t A^{1/2}}(A-B)e^{-t B^{1/2}}`$ on $`t\ge0`$. Thus the inverse square roots vary by at most $`L^{-920}`$.

Capping singular values is nonexpansive in $`|\cdot|_2`$, being the Euclidean projection onto the operator norm unit ball. In singular coordinates dropping the off-diagonal entries preserves feasibility and can only reduce the distance, proving the projection description. Nonexpansion follows by adding the two projection variational inequalities. Hence for $`s\gt d`$ each $`E_s^c`$ varies in $`|\cdot|_2`$ by at most $`L^{-900}`$ and has norm at most $`L^2`$. The same size and variation estimates up to a factor two hold for $`Z_d`$. It follows that $`M_d^{-1}Z_d`$ changes in $`|\cdot|_2`$ by at most $`L^{-850}`$. Translating $`h`$ separately in the two summands, the boundary changes cost at most a polynomial times $`2^{-L/2}`$. Cauchy–Schwarz proves (5).

Starting with the largest $`d`$, bound the energy $`|M_d^{-1/2}Z_d|_2^2`$ after adding the next term. Updating $`M_d`$ by a positive matrix only reduces this energy for fixed numerator. With $`M_d`$ held fixed, the cross term in expectation is negligible by (5). The square term is bounded using

```math
\mathbb E_h|M_d(h)^{-1/2} O_d^c(h)|_2^2
\le 4\mathbb E_h|Y_d^c(h)|_2^2+O(L^{-100}) .
```

Indeed in each summand we can shift the inverse square root to the translated center at negligible cost by the variation estimate above. Summing the energy inequalities and using (4) with the inclusion probability $`H/P_0`$ gives

```math
\mathbb E_{h,S}|(\lambda I+\mathcal A\mathcal A^\dagger)^{-1/2}O^c|_2^2
\le C Q\ln L/(H P_0)+O(L^{-90}).
```

Now take the vertical concatenation of $`D_0,D`$ to be

```math
[\sqrt\lambda I,\mathcal A]^\dagger(\lambda I+\mathcal A\mathcal A^\dagger)^{-1}O^c .
```

Its squared norm is the preceding energy, proving (3).

## The identity-query term on a selected subspace

The odd cancellation from averaging the center cannot be used unchanged after retaining a subspace depending on that center. We therefore bound the **normalized trace norm** of the sign average

```math
\mathbb E_{h,S}
\left|\operatorname{Re}\mathbb E_\sigma[F^\dagger(V-I)P\mid h,S]\right|_1
\le C\frac Q{L^2}\sqrt{\frac{\ln L}H}+O(L^{-20}) .                    \tag{6}
```

Here $`\operatorname{Re}`$ of a square matrix denotes its Hermitian part.

Let $`I_i`$ embed at marker $`i`$. Put $`A_i'=I_i^\dagger(V-I)^\dagger(V-I)I_i`$ in the middle third of the marker range and zero elsewhere on the integer interval $`[0,N)`$. Then $`0\preceq A_i'\preceq4I`$ and

```math
\mu=N^{-1}\sum_i\operatorname{tr}_B A_i'\le C_\beta Q/L^2.
```

This follows from the [general improvement estimate](endpoint-margin.md#subtract-a-fixed-vector-from-the-adjoint-difference) on its **original** family. Indeed that argument bounds $`R_0^2=\mathbb E\|(V-I)P\|_2^2`$ there by $`C Q/L^2`$, using the gain bound in the following subsection. In that family the signs reduce this squared norm to a positive weighted sum of marker contributions. The real input has unit norm, with squared coefficients translating with a center uniform on the middle half and supported within $`o(N)`$ of it. Its middle coefficient is zero and shifting the middle position inside the empty gap does not change the weak coefficients. Each marker in the middle third therefore has total weight reciprocal to the number of possible centers. The identity-query circuit is common to both families.

In the present test all supported markers lie in the middle third for large $`L`$. Sign averaging eliminates the cross terms since the root and middle have zero $`P`$ coefficient. By unitarity the Hermitian part of $`I_i^\dagger(V-I)I_i`$ is $`-A_i'/2`$. Thus (6) reduces to estimating an odd convolution of $`A_i'`$ with coefficients $`f_i P_i`$. On the positive shell $`d\in S`$, these coefficients are bounded by $`C/(H 2^d)`$, and their adjacent differences, including the edges of the support, by $`C/(H 2^{2d})`$ up to exponentially small total error. In detail the coefficient is a bounded constant times $`\psi_r\cos((A_r+A_{r-1})/2)`$ with summably exponentially small errors by the same calculation as (1), now using $`f_i/v_i`$. The smooth bump bound gives the stated difference bound since $`|A_r-A_{r-1}|\le C\psi_r`$. The negative shell has the opposite coefficients.

### A trace estimate for smooth odd convolutions

Work periodically on $`[0,N)`$, which agrees with the convolution on the tested centers. Let $`A^{(j)}`$ be the ordinary dyadic cell average of $`A'`$ at cell length $`2^j`$, $`0\le j\le L`$, and put

```math
a_j=N^{-1}\sum_i |A^{(j)}_i-A^{(j+1)}_i|_1,\quad 0\le j\lt L.
```

Then

```math
\sum_j a_j^2\le C\mu^2\ln(4/\mu),                                  \tag{7}
```

interpreted by continuity at zero. To see this, for $`\mathcal H(X)=\operatorname{tr}_B X\ln X`$, the gap

```math
\tfrac12\mathcal H(X)+\tfrac12\mathcal H(Y)-\mathcal H((X+Y)/2)
\ge c\,|X-Y|_1^2/\operatorname{tr}_B(X+Y)
```

holds for positive matrices, with zero over zero interpreted as zero. For completeness, in a basis diagonalizing a positive definite $`Z`$ with eigenvalues $`z_i`$, the second derivative in the Hermitian direction $`D`$ is

```math
B^{-1}\sum_{i,j}|D_{ij}|^2\int_0^\infty\frac{dt}{(z_i+t)(z_j+t)}
\ge B^{-1}\sum_{i,j}\frac{2|D_{ij}|^2}{z_i+z_j}
\ge |D|_1^2/\operatorname{tr}_B Z .
```

The formula follows by differentiating the log integral $`\ln Z=\int_0^\infty((1+t)^{-1}I-(Z+tI)^{-1})dt`$, first using cyclicity for the derivative of $`\mathcal H`$. The first inequality uses the arithmetic mean of the two denominator factors. The second is weighted Cauchy–Schwarz against the sign matrix of $`D`$. Apply the bound on the segment from $`X`$ to $`Y`$ and use continuity for singular endpoints. Average the gaps for sibling cells and apply Cauchy–Schwarz with their traces. Each entropy drop bounds $`c a_j^2/\mu`$. The sum telescopes between at most $`\mu\ln4`$ and at least $`\mu\ln\mu`$ by scalar convexity on the eigenvalues. This proves (7).

For a single shell, multiply its odd kernel by $`H`$ to remove the common weight. Its convolution with $`A^{(j)}-A^{(j+1)}`$ has mean trace norm at most $`C2^{-|d-j|}a_j`$. For $`j\lt d`$ each length-$`2^{j+1}`$ cell has zero total difference, so subtracting the kernel at the first cell point saves $`O(2^{j-d})`$ in summed absolute kernel coefficients by the adjacent difference bound. For $`j\ge d`$ subtract the unshifted cell function under the kernel, whose sum is zero. A shift by $`|r|\le 2^{d+1}`$ changes this piecewise constant function in mean trace norm by at most $`C 2^{d-j}a_j`$ by counting boundary crossings. The constant coarsest average contributes nothing. Summing over $`j`$ and averaging over the $`H`$ shells now costs at most

```math
\frac C{\sqrt H}\left(\sum_j a_j^2\right)^{1/2}
```

by Cauchy–Schwarz and the summability of $`2^{-|u|}`$. Restricting the nonnegative bound to the middle eighth of the centers costs at most eight. Equation (7) and the bound on $`\mu`$ prove (6).

## Finish the reduction

Put $`\zeta=(Q(\ln L)^2/(H L))^{1/2}`$. By (3), removing the right singular directions of $`D`$ above $`C_1\zeta`$ costs at most $`B/8`$ dimensions in expectation for a sufficiently large fixed $`C_1`$. For each $`h,S`$ intersect the retained domain with $`\ker R_1`$ and $`\ker(RD)`$, and let $`P'`$ be the resulting orthogonal projection on borrowed space. It satisfies

```math
\mathbb E\operatorname{tr}_B P'\ge 1/2,\qquad \|DP'\|\le C_1\zeta.
```

This projection is independent of the response signs. By (3),

```math
\mathbb E\left|\operatorname{tr}_B P' W^\dagger O(h,S)P'\right|
\le C_1\zeta\,\mathcal N+C\sqrt Q L^{-20}\mathbb E|D_0|_2 .
```

In particular this bounds a signed trace without requiring estimates for every scale separately.

Finally the actual joint error inequality on input $`P`$ gives

```math
(\epsilon_*^2-\epsilon_n^2) I+c P^\dagger(C_v-I)^\dagger(C_v-I)P
\preceq 2s_z\operatorname{Re} F^\dagger(C_v-I)P+O(e^{-c_0L})I .
```

This follows by expanding the squared error using $`UP=cP+s_zF`$ and $`2(1-c)=\epsilon_*^2+O(e^{-c_0L})`$. Drop the positive term, average the signs, compress by $`P'`$, and take normalized traces and expectations over $`h,S`$. Equations (1), (6) and the preceding estimate prove (2).

A bound on a Hermitian part for a single redistribution does not supply the whole horizontal trace norm in (2). Nor can one discard independently chosen subspaces at each scale unless their cumulative codimension is small. The missing step is an estimate on the joint family of even responses, or a different way to exploit the projected signed trace.

## Centering and a necessary singular value bound

There is a stronger formulation that discards scale-independent responses. Let $`b=\lceil1000\log_2 L\rceil`$ be the spacing of the scales. Use the same formula for $`E_{d+b}`$ even one step past the last scale. Define

```math
A_d(h)=E_d(h)-E_{d+b}(h),\qquad
\mathcal A_\Delta(h)=[A_d(h)]_{d\in\mathcal D}.
```

The even rows in (2) may be replaced by this centered stack. Indeed use $`A_d`$ in place of $`E_d`$ throughout the factorization (3), leaving the response and the odd block unchanged. Each $`A_d`$ has norm at most $`2\sqrt Q`$ and the same translation estimates up to constants. Its difference at $`h\pm 2^d`$ equals $`O_d(h)`$ up to $`O(\sqrt Q\,2^{-b})`$ in operator norm, absorbed into the $`D_0`$ error in (3). Thus only variation between neighboring scales is required. A component common to the even rows is replicated across all the columns of the uncentered stack. The [example with a small additional rotation](margin-common.md) shows why this matters.

In fact put

```math
g=\epsilon_*^2-\epsilon_n^2,\qquad
\zeta=\sqrt{Q(\ln L)^2/(HL)},\qquad
e_0=\frac{Q}{L^2}\sqrt{\frac{\ln L}H}+L^{-10}.
```

For any fixed $`0\lt \eta\lt 1/2`$ and all sufficiently large $`L`$, with probability at least $`1-\eta`$ over $`h,S`$,

```math
\boxed{\quad
g\le C_{\beta,C_0,\theta,K,\eta}\left(
\zeta\,s_{\lceil(1-\eta)B\rceil}(W^\dagger\mathcal A_\Delta)+e_0
\right) .\quad}                                                  \tag{8}
```

Here $`s_j`$ is the $`j`$th singular value in **decreasing** order. This is an unconditional requirement on circuits satisfying the error bound. In particular if $`g\gtrsim q/L^2`$ and $`Q=O(q)`$ with $`q=\lceil\ln L\rceil`$, then on this fraction of the profiles at least $`(1-\eta)B`$ singular values must be of order at least

```math
\frac{\sqrt H}{L^{3/2}\sqrt{\ln L}} .
```

The necessity applies even to a construction using entirely different tags or a different choice of internal blocks.

To prove (8), use Markov's inequality on (3) with centering, on its discarded rank, and on the left of (6) before averaging over $`h,S`$. Outside a set of probability at most $`\eta`$ we have

```math
|D|_2+|D_0|_2\le C_\eta\zeta,\qquad
\operatorname{rank} R_1\le \eta B/4,\qquad
\left|\operatorname{Re}\mathbb E_\sigma[F^\dagger(V-I)P\mid h,S]\right|_1
\le C_\eta e_0 .
```

For that draw discard right singular directions of $`D`$ above $`C'_\eta\zeta`$, losing at most $`\eta B/4`$ dimensions. Intersect with $`\ker R_1`$ and the orthogonal complement of the first $`\lceil(1-\eta)B\rceil-1`$ **left** singular directions of $`W^\dagger\mathcal A_\Delta`$. The resulting projection has rank at least $`\eta B/2`$. Its left compression bounds the operator norm of the remaining stack by the singular value in (8). Its right compression bounds the operator norm of $`D`$ by $`C'_\eta\zeta`$. Apply the same trace argument that proved (2) on this projected space, now without averaging the draw. The term containing $`L^{-20}D_0`$ is bounded by $`C_\eta\sqrt Q L^{-20}\zeta`$ in normalized trace. This proves (8).

For example, at $`H=\lfloor L^{3/4}\rfloor`$ the necessary singular value for an improvement of order $`q/L^2`$ is at least $`c L^{-9/8}/\sqrt{\ln L}`$. An estimate $`s_{\lceil(1-\eta)B\rceil}\le L^{-9/8-\delta}`$ on a set of probability strictly larger than $`\eta`$, for any fixed $`\delta\gt 0`$, would yield a stronger exponent in the upper bound. This last estimate has not been proved.

## A test on the update itself

The singular value condition can be stated without the query decomposition. Hold the real test vector $`F`$ fixed at the original response. For a marker embedding $`I_i`$, define

```math
J_d(h,S)=\mathbb E_\sigma\sum_i k_d(i-h)
 F^\dagger\left.\frac{d}{dt}C_{v\cos t+|i\rangle\sin t}\right|_{t=0} I_i .
```

This derivative uses actual signed swapping reflections. The markers tested have zero mass on the original draw, so every curve consists of unit responses. For $`d`$ in $`\mathcal D`$ or one step beyond the largest scale the [calculation at an unoccupied marker](margin-common.md#reading-an-unoccupied-marker) gives $`|J_d-W^\dagger E_d|_2\le C e^{-c_0L}`$. The errors summed over polynomially many scales remain exponentially small in normalized Hilbert–Schmidt norm.

Thus (8) also holds with the same probability and adjusted constants for the matrix

```math
\mathcal J=[J_d-J_{d+b}]_{d\in\mathcal D}.
```

Indeed the difference of this stack from $`W^\dagger\mathcal A_\Delta`$ has at most $`o(B)`$ singular values above $`L^{-20}`$ by summing squares. In the proof of (8) discard the corresponding **left** singular subspace together with the first $`\lceil(1-\eta)B\rceil-1`$ left singular directions of $`\mathcal J`$. The intersection still has dimension at least $`\eta B/3`$. The extra $`O(\zeta L^{-20})`$ term is absorbed by $`e_0`$.

This form requires no choice of a particular gate sequence among equivalent realizations. It compares how the same update responds to adding amplitude in two empty regions at consecutive scales. A small number of unusually sensitive borrowed directions cannot by themselves meet the condition.

### Other choices of reference

One can replace $`E_{d+b}`$ in the centered factorization by a prescribed matrix $`U_d(h)`$ of the same size with $`\|U_d(h)\|\le C\sqrt Q`$ and

```math
\|U_d(h+t)-U_d(h)\|\le C\sqrt Q\,2^{-b}
\qquad(|t|\le 2^d).
```

Require these bounds also on the translated centers used above. These matrices can depend on the fixed circuit but are chosen independently of $`S`$ and the signs. The log determinant argument is unchanged, the additional term in the translated difference is $`O(\sqrt Q\,2^{-b})`$, and the variation estimates in (5) still hold. For instance, any fixed linear combination of the strictly coarser rows with bounded absolute coefficient sum is allowed. The probability in (8) is for each prescribed choice. This does not justify optimizing the reference separately after each draw.

### Arbitrary depths

For general $`n`$ use $`L_0=\lfloor\log_2 n\rfloor`$ in the test in place of $`L`$, and center a block of $`2^{L_0}`$ consecutive markers on the full zero-tree path, rounding to integer positions. Use local coordinates starting at zero. Set all masses outside this block to zero. The extra markers have zero update angle and remain available to the circuit. All unitary row estimates use the full data space. The middle third used in (6) is inside the middle half of the full path, at distance at least $`n/13`$ from its boundary for large $`n`$. Hence the original baseline argument gives the same estimate on this block, with at most a constant change from $`n/2^{L_0}\lt 2`$. The rest of the proof is unchanged, and $`L_0`$ differs from $`\lceil\log_2(n+2)\rceil`$ by at most two.
