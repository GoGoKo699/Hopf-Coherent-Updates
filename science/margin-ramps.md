# Moving the entire active interval without supplying its location

[Improvement bounds](endpoint-margin.md) · [Cosine comparison](margin-cosine.md) · [All-depth exterior test](margin-exterior.md) · [Finite tests](../verification/verify_endpoint_coherent.py)

The circuit here uses all depths on every borrowed input. It predicts a nonlinear function of a **translated** mass profile by a linear operation. Averaging shifted grids inside the vector of marker features makes the prediction independent of the binary expansion of the exceptional address. The length of the interval is supplied. Its position, the address, the directions of the transfers and the response signs are unknown.

## Results on a moving interval

Use the ordinary real zero tree, $`n=2^L-2`$, $`q=\lceil\ln L\rceil`$, fixed $`0\lt \beta\le1/8`$ and unit marker response $`u`$. Write $`x_i=u_i^2`$. Assume $`x_h=x_*`$ at some marker $`h`$. Use the [threshold parameters](threshold.md#the-sharp-infimum)

```math
a=\alpha(x_*),\quad \alpha(x)=\arctan\frac{\tan^2(\beta\sqrt x/2)}{z_*},
\quad \nu=\frac{\beta^2}{4z_*},\qquad
\Phi_*=a+\nu(1-x_*)=\pi/2+\arctan z_* .
```

Let $`M`$ be even, $`2\le M\le L/q`$. All remaining mass lies at distances $`2^\ell\le |i-h|\lt 2^{\ell+1}`$ for an unknown interval of $`M`$ consecutive band indices inside $`[L/3,2L/3]`$. Each side of $`h`$ carries half the remaining mass. Require the following conditions with fixed constants.

- Each active band carries total $`w=(1-x_*)/M`$ and no marker in it has mass exceeding $`Cw2^{-\ell}`$.
- On combining both sides, the conditional mean of $`|i-h|/2^\ell`$ in each active band is $`\mu+O(\sqrt{M/L})`$, for a known constant $`1\lt \mu\lt 3/2`$. The same proof allows a fixed known $`\mu`$ strictly between $`3/2`$ and 2 by reversing the inversion below.

For grid exponent $`j`$ write $`b_j`$ for $`\nu`$ times the left mass minus right mass at distances at least $`2^j`$. All sums over $`j`$ below use $`0\le j\lt L`$. Set $`U=L^{-1}\sum_j b_j^2`$.

**Theorem.** For sufficiently large $`L`$ there are zero-initialization circuits at $`O_\beta(q)`$ objective calls with the following worst-case improvements on the specified classes, allowing constants also to depend on the fixed promise constants.

| Additional condition | Guaranteed joint error improvement below $`\epsilon_*`$ |
|---|---|
| None | $`c q/(L^2 M^{1/5})`$ |
| $`\max_j b_j^2\le C_0(L/M)U`$ | $`c q/L^2`$ |

These are two choices of strength. A [second filter](#remove-the-mean-distance-condition) removes the mean-distance condition at a cost of at most a logarithmic factor. A [renewal calculation](#a-known-shape-can-have-unequal-band-totals) allows unequal band totals. The first bound is at least $`c q^{6/5}/L^{11/5}`$. Both include every borrowed input and both critical signs. The result concerns promised responses, so the unrestricted upper bound on improvement need not be sharp for these promises.

For example take an interior marker $`h`$ with space on both sides and $`H_\ell=\sum_{r=2^\ell}^{2^{\ell+1}-1}1/r`$ and

```math
x_{h\pm r}=\frac{w}{2r H_\ell}(1\pm t_\ell),\qquad
|t_\ell|\le1,\qquad \sum_{\ell\ {\rm active}}t_\ell=0 .             \tag{1}
```

Here the distance mean is $`1/H_\ell=1/\ln 2+O(2^{-\ell})`$ by integral comparison. The first bound allows arbitrary transfers of this form. Taking $`t_\ell=t`$ on the first half and $`-t`$ on the second gives a triangular cumulative imbalance and satisfies the second condition for every $`|t|\le1`$. These include the opposing perturbations in the [exterior test](margin-exterior.md).

## Average grids coherently

Use $`S=2^L`$ shifts $`s=0,\ldots,S-1`$. At exponent $`j`$ take the cells $`c=\lfloor(i+s)/2^j\rfloor`$ without reducing the indices modulo $`S`$. Write $`c_{js}(i)`$ for the cell of marker $`i`$ and $`h_{js}`$ for the cell of $`h`$. Every cell intersects the list in a consecutive interval. Use the real unit vectors

```math
g_i=(LS)^{-1/2}\sum_{j,s} e_{js,c_{js}(i)} .
```

A fixed tag such as $`\Gamma(g_i)`$ is a known matrix. There is no initialized shift register, and no random shift is chosen at run time. The dimensions of the Clifford and exterior representations may be very large.

Let $`m_{jsc}`$ be cell mass, $`A_{js}`$ the radius of the cell of $`h`$ in the [critical phase partition](endpoint-prefix.md#a-linear-moment-on-each-interval), and $`C_{js}`$ its center. Put

```math
D_{js}=\sum_{c\ne h_{js}}m_{jsc}^2,\qquad D=\frac1{LS}\sum_{j,s}D_{js}.
```

Then

```math
D\asymp\frac1{LM},\quad
A_{js}=P_j+O(\sqrt{D_{js}}+\varepsilon),\quad
C_{js}=b_j+O(\sqrt{D_{js}}+\varepsilon),                              \tag{2}
```

where $`P_j=a+\nu\sum_{\ell\lt j}w_\ell`$, $`w_\ell`$ equals $`w`$ on the interval and zero elsewhere, and $`\varepsilon`$ denotes exponentially small errors in $`L`$ with rate allowed to decrease.

Indeed the largest weak mass is exponentially small, so $`K=\sum_{i\ne h}x_i^2\le\varepsilon`$ and the weak radii can be linearized with exponentially small total error. The phase of $`h`$ is exponentially small. The cell containing $`h`$ lies within the distance cutoff $`2^j`$. Missed positions at smaller distances lie in at most two adjacent cells with total mass at most $`\sqrt{2D_{js}}`$. This proves the two approximations. The band at $`j`$ lies off the path in at most four cells, giving the lower bound on $`D`$. For the upper bound, the contribution of band $`\ell`$ to the off-path mass vector has mean squared norm over shifts at most $`C w^2 2^{-|j-\ell|}`$. For $`j\le\ell`$ use the pointwise mass bound times cell length. For $`j\gt \ell`$ use the probability of a boundary between $`h`$ and a marker in that band, bounded by $`2^{\ell+1-j}`$. Sum the square roots over occupied bands before squaring. The geometric sequence $`2^{-|j|/2}`$ has bounded sum, so Cauchy–Schwarz followed by summation over $`j`$ gives $`O(Mw^2)`$ before division by $`L`$.

## Recover the translated sine by a fixed filter

Average the path masses over $`s`$ and subtract $`x_*`$. This gives the vector of known-kernel measurements

```math
t_j=\frac1S\sum_s m_{js,h_{js}}-x_* =
\sum_{i\ne h}x_i(1-|i-h|/2^j)_+ .
```

Indeed exactly that fraction of shifts puts the two indices in the same cell. Use $`W_j=\sum_{\ell\lt j} w_\ell`$ and $`\eta=2-\mu`$. At $`0\le j\lt L-1`$,

```math
2t_{j+1}-t_j=(1-\eta)W_j+\eta W_{j+1}+e_j,\qquad
|e_j|\le Cw\sqrt{M/L}\,\mathbf1_{\{j\ {\rm active}\}}.           \tag{3}
```

The combined tent is one up to distance $`2^j`$, decreases linearly to zero on band $`j`$, then vanishes. Solve (3) with the error omitted starting at $`W_0=0`$ for $`\eta\gt 1/2`$, or backwards from $`W_{L-1}=1-x_*`$ for $`\eta\lt 1/2`$. The linear part of the inverse has bounded Euclidean norm by the geometric series with ratio $`\min(\eta,1-\eta)/\max(\eta,1-\eta)`$. The recovered vector $`\widehat W`$ differs from $`W`$ by a sum of shifts of $`e`$ with absolutely summable coefficients of bounded total magnitude, with truncation at the boundaries.

Let $`Z`$ denote the causal shift on the $`L`$ entries with zero fill. For $`1\le j\le M`$ put

```math
h_j'=\frac{\sin(a+\nu wj)-\sin(a+\nu w(j-1))}{w},\qquad
H(Z)=\sum_{j=1}^M h_j' Z^{j-1},\qquad
F(Z)=H(Z)(I-Z)(I-Z^M)^{-1}.
```

The inverse is a finite geometric sum. If $`j_0`$ is the first occupied band then $`W=w Z^{j_0+1}(I+\cdots+Z^{M-1})\mathbf1`$, where $`\mathbf1`$ is the all-ones vector. Consequently

```math
\sin P=\sin(a)\mathbf1+F(Z)W .                                      \tag{4}
```

This identity uses only the length, never the starting index in the implementation. The coefficients of $`H(Z)(I-Z)`$ have bounded absolute sum since the endpoint coefficients are bounded and $`|h'_{j+1}-h'_j|\le Cw`$. Therefore $`\|F(Z)\|\le C L/M`$. Its coefficients on **any** $`M`$ successive lags have bounded absolute sum, since at most three repeated copies meet those lags. Each shift of $`e`$ is supported on at most $`M`$ consecutive entries. It follows that the prediction $`\widehat p=\sin(a)\mathbf1+F(Z)\widehat W`$ has

```math
\|\widehat p-\sin P\|_\infty\le Cw\sqrt{M/L}\le C/\sqrt{LM}.
```

In particular this error does not grow with the number of possible interval positions. The construction in [the moving-split lower bound](margin-wide.md) varies the mass **inside** the active window by a constant fraction with its total fixed. Its variable profiles do not have the box of equal band totals used in (4).

## Implement the prediction on borrowed space

Form $`p`$ with entries $`\widehat p_j/\sqrt{LS}`$ on the path of $`h`$ and zero elsewhere. The vector $`t/\sqrt L`$ is obtained from $`\sum_i x_i g_i`$ by taking inner products at each exponent with the unit vector uniform over shifts on the candidate path, followed by a known offset. Inserting the predicted entries back along that path is an isometry after the same normalization. The whole affine operation has linear norm and offset norm at most $`C L/M`$ on normalized vectors.

For each candidate, divide by a common multiple of $`L/M`$ and use the [orthogonal dilation and Clifford conjugations](margin-cosine.md#remove-the-real-skew-term). The offset uses one matrix per candidate. Use the [polynomial selectors](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) on both sides of each conjugation. Thus $`\Gamma(p)`$ is available with divisor $`O(L/M)`$ and exponentially small error before division, with a fixed number of objective calls. The only variable input vector needed is a single tagged mass sum. There is no call for each application of $`Z`$ or each term in its polynomial.

In the same coordinates put

```math
v_0+\mathrm i v=\sum_i\sin\alpha_i\, e^{\mathrm i\phi_i}g_i,\qquad
b_{js,c}=\operatorname{sgn}(c-h_{js})m_{jsc}/\sqrt{LS}.
```

The notation $`b`$ for this vector is distinct from the cumulative imbalances $`b_j`$. It has $`\|b\|^2=D`$, and $`\Gamma(b)`$ needs a fixed divisor by the same candidate transformation. As the central phase is exponentially small, [the off-path estimate](margin-cosine.md#predict-the-real-component) gives $`v\cdot b\ge cD`$. By (2) and cell integration,

```math
\|v_0-p\|\le C(\sqrt D+V),\qquad
 V=\left(L^{-1}\sum_j b_j^4\right)^{1/2}.                            \tag{5}
```

Indeed the path coefficient before normalization is $`\sin A_{js}\cos C_{js}`$ and $`1-\cos b_j\le b_j^2/2`$. All other real coefficients are bounded by a constant times the cell masses.

The starting [repeated prefix correction](margin-small.md#repetition-with-a-phase-on-the-root) can use these same grid features. Each cell is consecutive and each $`g_i`$ is unit. Keep the original binary sign computation on the internal side and change only the output vector, as for [local prefix comparisons](margin-digits.md#two-comparisons-in-a-group). Its squared sine norm is comparable to $`D+U`$ up to exponentially small errors. In one direction use (2) and the mass bound off the path. In the other direction use the off-path lower bound and $`\sin A_{js}\ge c_\beta`$, $`|\sin C_{js}|\ge c|C_{js}|`$, then (2). Keep the gain $`c(q/L)(D+U)`$. At this zero tree all restricted rotation substitutions are exact. The geometric cutoff may be $`L^{-4}`$ throughout.

## Pay for the unknown imbalances

Use the [cosine column and root skew](margin-cosine.md#remove-the-real-skew-term) with this $`p,b`$. Its norm before division on the promised responses is $`O(\sqrt D)`$ by (5), since $`p`$ is bounded there. The signed compression on either critical output is bounded below after a fixed number of known orthogonal conjugations by

```math
cD-C\sqrt D\,V-\varepsilon .                                         \tag{6}
```

The commutator term has norm $`O(D+\sqrt D\,V)`$ and trace zero. The fixed average at sufficiently small fixed tolerance absorbs the part proportional to $`D`$. The constants are uniform on the promised responses.

Use total strength $`\rho T`$ with small fixed $`\rho\gt 0`$, taking $`T=qM/L`$ under the extra condition and $`T=qM^{4/5}/L`$ otherwise. Implement $`q`$ copies of the average at equal strengths. With divisor $`R=O(L/M)`$ and $`r`$ fixed conjugations, set $`4\sin\theta=\rho T R/(rq)`$. Thus each sine is $`O(\rho TL/(Mq))=O(\rho)`$, allowing the divisor of the prediction. The [four-rotation remainder](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) uses the square of the actual active column times the squared sine. Hence the total displacement is $`O(\rho T\sqrt D)`$ and the product remainder is $`O(\rho^2 T^2 D)`$ up to exponentially small errors. The call count including the starting circuit is $`O_\beta(q)`$.

Under the extra condition, $`V\le C\sqrt{L/M}\,U`$, so $`T\sqrt D\,V\le C(q/L) U`$. For arbitrary transfers, $`b_j`$ is zero outside the window with increments at most $`C/M`$. At a maximum of magnitude $`B_0`$ it stays above half that magnitude in absolute value at $`\gtrsim M B_0`$ positions, counting the maximum itself. Thus $`B_0\le C(LU/M)^{1/3}`$ and

```math
V\le C(L/M)^{1/3}U^{5/6},\qquad
C\sqrt D\,V\le \delta D+C_\delta M^{-4/5}U .
```

For the last inequality use weighted Young with the first factor $`D^{1/6}`$ and $`D\asymp1/(LM)`$. Take $`\delta`$ small enough in (6). Again the remaining loss after multiplying by $`T`$ is at most a constant times $`(q/L)U`$.

Finally use the [joint endpoint estimate](margin-small.md#keep-both-margins). With $`Y=(q/L)(D+U)`$, replacing the endpoint actions costs $`O(\rho T\sqrt{D(Y+L^{-4})})`$ and the complementary square costs $`O(\rho^2 T^2D)`$. The linear gain carries the positive factor $`\cos A_*`$. Since $`T\le1`$, first pay a small fraction of the $`\rho T D`$ gain for the mixed term and then choose $`\rho`$ small enough that all costs proportional to $`\rho Y`$ fit the starting margin. The signed gap is at least $`c(Y+\rho T D)-O(L^{-4})`$. The perturbations are small, so the same conversion to joint chord error applies. Substitution of (2) gives both guarantees.

## Remove the mean-distance condition

Keep the equal band totals, pointwise density bound and total balance between the two sides. Drop the hypothesis on $`\mu`$ entirely. With $`O_\beta(q)`$ calls the following improvements still hold:

```math
\frac{c}{L^2}\min\{1,q/M^{1/5}\}\quad\text{in general},\qquad
\frac{c}{L^2}\quad\text{if }\max_j b_j^2\le C_0(L/M)U .
```

In particular the uniform guarantee $`c q^{6/5}/L^{11/5}`$ over the allowed lengths is preserved, with the circuit still given the length. To prove this extension we construct a separate vector of internal features. The marker end and the shifted-grid estimates (2) are unchanged.

On a cycle of size $`N'=4\cdot2^L`$ let $`s=2^j`$, $`d_j=\lfloor s/L\rfloor`$ and let $`f_j`$ be the convolution of the indicator of $`|r|\lt s`$ with the probability measure uniform on $`[-d_j,d_j]`$. Here $`|r|`$ is cyclic distance. On marker differences the cycle does not wrap. The function equals one at zero. It agrees with the indicator outside the strip $`||r|-s|\le d_j`$, and agrees everywhere when $`d_j=0`$. Therefore

```math
\widetilde W_j=\sum_i x_i f_j(i-h)-x_*
```

differs from $`W_j`$ by at most $`Cw/L`$, supported on at most $`M+1`$ consecutive indices. Indeed only two neighboring bands can meet the strip. When $`d_j\ge1`$ it contains $`O(s/L)`$ positions, each of mass at most $`C' w/s`$. By the local coefficient estimate after (4), $`\sin(a)\mathbf1+F(Z)\widetilde W`$ has entrywise error $`O(w/L)`$, well within the tolerance in (5).

In the Fourier convention $`f_j(r)=\sum_k c_{jk}\exp(2\pi\mathrm i kr/N')`$ the real coefficients have absolute sum $`O(q)`$. To see this, for $`0\lt  k\le N'/2`$ the two geometric sums give

```math
|c_{jk}|\le C\min(s/N',1/k)\min(1,N'/((1+d_j)k)).
```

Sum up to $`N'/s`$, then to $`N'/(1+d_j)`$, then above that. Only the middle sum can grow, by $`O(1+\ln(s/(1+d_j)))=O(q)`$. Use symmetry for negative frequencies and $`|c_{j0}|\le1`$.

Divide by a common $`B_0=O(q)`$ bounding these sums. For each exponent take the real cosine and sine features of marker $`i`$ at every frequency with weights $`\sqrt{|c_{jk}|/B_0}`$. Take the same features at $`h`$ with an additional coefficient sign. Each vector has norm at most one and their inner product is $`f_j(i-h)/B_0`$. Take a direct sum of the marker vectors divided by $`\sqrt L`$. Its tagged mass sum followed by the blockwise inner product with the candidate vectors gives the desired measurements at divisor $`B_0`$. The offset and filter thus need divisor $`O(q L/M)`$ by the same dilation and selector argument.

Use $`T=\min\{M,qM^{4/5}\}/L`$ for arbitrary transfers and $`T=M/L`$ under the additional condition. Both are within the respective bounds used in (6), and $`T\cdot O(q L/M)/q=O(1)`$ keeps the same rotation budget. The joint estimates now give the two claimed improvements.

## A known shape can have unequal band totals

All the guarantees also hold when the band totals are an unknown translate of a **known nonincreasing list** $`a_0,\ldots,a_{M-1}`$ of positive masses summing to $`1-x_*`$, with $`a_0\le C/M`$. Keep the pointwise density bound $`C'2^{-\ell}/M`$ and the same assumptions on the two sides in each guarantee. Use the actual band totals in $`W_j`$ and $`P_j`$. In (2) the upper bound uses the maximum band total, and the lower bound uses $`\sum_i a_i^2\ge(1-x_*)^2/M`$. The bound on imbalance increments is unchanged. Only the translation identity and the filter estimates need a new proof.

Set $`a_M=0`$, $`A(z)=\sum_{i=0}^{M-1}a_i z^i`$ and define

```math
R(z)=\sum_{j=1}^M\frac{a_{j-1}-a_j}{a_0}z^j,\qquad
B(z)=\sum_{i=0}^{M-1}z^i\left[
 \sin\left(a+\nu\sum_{l=0}^i a_l\right)
 -\sin\left(a+\nu\sum_{l=0}^{i-1}a_l\right)\right].
```

Here $`a`$ without a subscript is the central radius. Since $`(1-z)A(z)=a_0(1-R(z))`$, the new filter

```math
F(Z)=a_0^{-1}(I-Z) B(Z)\sum_{t=0}^{L-1} R(Z)^t
```

satisfies $`F(Z)A(Z)=B(Z)`$ by nilpotence. Apply it to $`W=Z^{j_0+1}A(Z)\mathbf1`$ to obtain (4). The coefficient absolute sum of $`(1-z)B(z)`$ is $`O(a_0)`$, since adjacent increments differ by at most $`C(|a_i-a_{i-1}|+a_{i-1}^2)`$ and each endpoint is $`O(a_0)`$.

It remains to bound the absolute sum on any $`M`$ successive lags of the sum of powers. The coefficients of $`R`$ are probabilities on steps from 1 to $`M`$, of mean $`R'(1)=(1-x_*)/a_0\gtrsim M`$. In a random walk with independent such steps the coefficient sum is the expected number of visits to those lags before time $`L`$. From the first visit, the number of further visits is bounded by the number of fresh steps needed to travel at least $`M`$. That stopping time is bounded by $`M`$ and the distance at stopping is below $`2M`$. Its expectation is at most $`2M/R'(1)`$, by summing the mean step times the probability of needing each step. This proves the uniform local bound. Convolution with the first factor preserves it and the full coefficient sum in absolute value is $`O(L/M)`$. All the cost and error estimates therefore carry over, including the Fourier construction without mean-distance data.

Both filters can also tolerate perturbations of the prescribed totals when the actual cumulative masses $`W`$ differ in Euclidean norm by $`O(\sqrt{M}/L)`$ from the translated template. Keep the same density and balance assumptions. The prediction changes in normalized Euclidean norm by at most $`O((L/M)\sqrt M/(L\sqrt L))=O(1/\sqrt{LM})`$, and the change of the intended sine is no larger in order by Lipschitz continuity. This is sufficient in (5).

The missing step for unrestricted profiles is a replacement for (4). Even the position of a single moved mass split can be hard to process when the shape of the ramp changes. Knowledge of the translated shape remains a substantive assumption.
