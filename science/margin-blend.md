# Upper estimates for differences of even responses

[Centered test](margin-leverage.md#a-test-on-the-update-itself) · [Redistribution](margin-tilt.md) · [Improvement bounds](endpoint-margin.md)

Use the [model, kernels and profiles](margin-leverage.md#model-and-scales) of the centered test. In particular $`0\lt \beta\le1/8`$ is fixed, $`Q\le C_0\ln L`$, the entire borrowed register has dimension $`B`$ and there are no initialized helpers. Assume uniform joint error at most $`\epsilon_*`$ on the zero tree. Write $`q=\lceil\ln L\rceil`$, $`H=\lfloor L^\theta\rfloor`$ with fixed $`0\lt \theta\lt 1`$ and $`X\lesssim_*Y`$ for an upper bound by $`Y`$ times a fixed power of $`q`$ and a constant depending only on the fixed test parameters. Expectations include the uniform center $`h`$ and the uniform subset $`S`$. We obtain

```math
\mathbb E|\mathcal J|_1 \lesssim_* (HL)^{-1/2}.                         \tag{1}
```

Here $`\mathcal J`$ is the horizontal stack of centered derivatives in the test and $`|\cdot|_1`$ is trace norm divided by $`B`$. In particular (1) also bounds the singular value at any fixed positive fraction of the borrowed dimension with any fixed high probability, by Markov's inequality and summing singular values. At $`\theta=3/4`$ this gives exponent $`-7/8`$. The proposed exponent strictly below $`-9/8`$ remains open.

There is a stronger bound for the Hermitian parts after averaging over long blocks of bands. Specialize to $`\theta=3/4`$. Write

```math
H_l'=\sum_{r=2^l}^{2^{l+1}-1}1/r,\qquad
E'_l(h)=\frac1{2H_l'}\sum_{r=2^l}^{2^{l+1}-1}
                 \frac{B_{h+r}+B_{h-r}}{r} .
```

Use any fixed disjoint consecutive blocks of $`2m`$ band indices in $`[L/3,L/2]`$, where $`m=\lfloor L^{7/8}\rfloor`$. For each block $`j`$ let $`A'_j`$ be the mean of the first $`m`$ matrices $`E'_l`$ minus the mean of the last $`m`$. Write $`\operatorname{Re}`$ for Hermitian part and use $`W`$ of the original sparse test. Then

```math
\mathbb E\left|[\operatorname{Re}(W^\dagger A'_j)]_j\right|_1
       \lesssim_* L^{-5/4}.                                           \tag{2}
```

This concerns the projected query blocks. The bands may contain occupied markers. The estimate does not bound the skew part or resolve the unaveraged scales required in (1).

## Mix in a distribution covering the larger distances

Let $`p_r`$ be the original mass on each side at distance $`r`$. For $`j_0=\lceil L/4\rceil`$, $`j_1=\lfloor 7L/10\rfloor`$ and $`J=j_1-j_0+1`$, use

```math
a_j=((j_1-j+1)/J)^2,\quad j_0\le j\le j_1,\qquad
u_r=Z^{-1}\sum_{j=j_0}^{j_1}a_j2^{-j}\mathbf1_{1\le r\le2^j}.
```

Normalize to $`\sum_r u_r=(1-x_*)/2`$, so $`Z\asymp L`$. On both sides use mass $`p_r(t)=(1-t)p_r+t u_r`$ for $`0\le t\le1`$, preserving the middle mass and using independent signs as before. Use subscripts $`t`$ for the resulting vectors and circuit. Suppress errors exponentially small in $`L`$ in normalized mean square or smaller, with exponent allowed to decrease. All weak masses are exponentially small. For

```math
A_r(t)=\alpha_*+2\kappa\sum_{v\le r}p_v(t),\qquad
\vartheta_r(t)=(A_{r-1}(t)+A_r(t))/2
```

the weak phases are $`\pm\vartheta_r(t)`$ to this precision. The phase root and normalizations can use their limiting values. This follows by the same weak Taylor estimates as in the [sparse profile](margin-leverage.md#choose-the-response-to-give-the-odd-block), since the total weak mass and middle angle are fixed. In particular the weak coefficients of $`P_t,F_t`$ divided by the corresponding signed amplitudes are a common positive constant $`c_y=\beta/(2\sqrt{z_*}D_y)`$ times the sine and cosine of the phases, respectively, up to exponentially small errors. The middle entry of $`P_t`$ is zero.

For a random matrix $`X`$ write $`\|X\|_p=(\mathbb E|X|_p^p)^{1/p}`$ for $`p=1,2`$, with the trace divided by $`B`$ even on rectangular matrices. Use the same letters for maps on data kets as in the centered test. In particular $`V`$ is the circuit with identity queries and $`I_i`$ embeds at marker $`i`$. Put

```math
G_t=\operatorname{Re}\mathbb E_\sigma
       [F_t^\dagger(C_t-I)P_t\mid h,S],\quad
g_t=\mathbb E\operatorname{tr}_B G_t,\quad
\mathcal B_t=\mathbb E\sum_{i\ne h}p_{|i-h|}(t)|W_t^\dagger B_i|_2^2 .
```

We first show

```math
\mathcal B_t\le C(g_t+q/L^2).                                         \tag{3}
```

### Saturation and the weak sign coefficients

Use the Hermitian defect $`\mathcal F=\operatorname{Re}(U_t^\dagger C_t)-(1-\epsilon_*^2/2)I`$. It is positive by joint error, and $`\mathcal F^2\preceq 2\mathcal F`$. Expanding $`U_tP_t=c P_t+s_z F_t`$ gives

```math
\mathbb E\operatorname{tr}_B P_t^\dagger\mathcal F P_t
 +\tfrac c2\|(C_t-I)P_t\|_2^2=s_z g_t
```

to the stated precision. Thus $`G_t\succeq0`$ up to exponentially small errors and $`\|\mathcal F P_t\|_2,\|(C_t-I)P_t\|_2\le C\sqrt{(g_t)_+}`$ up to those errors. Since $`U_t^\dagger P_t=cP_t-s_z(f_t-\rho x)`$ by the [critical plane identities](endpoint.md#two-anchor-coordinates-with-the-same-sign), expanding $`2\mathcal F P_t`$ and using $`\|(C_t^\dagger-I)P_t\|_2=\|(C_t-I)P_t\|_2`$ gives

```math
\|(C_t^\dagger-I)F_t+2\rho x\|_2\le C\sqrt{(g_t)_+}.
```

All supported nonroot positions are in the middle third. Sign orthogonality and the [baseline estimate](margin-leverage.md#the-identity-query-term-on-a-selected-subspace) show $`\|(V^\dagger-I)f_t\|_2^2\le C q/L^2`$. Indeed for each $`S`$ the squared coefficient weights translate with $`h`$ and have sum at most one. The adjoint has the same squared displacement on each marker as $`V`$. Therefore with $`\Delta_t=C_t-V`$,

```math
\|\Delta_t^\dagger F_t+2\rho x+\rho (V^\dagger-I)x\|_2^2
\le C(g_t+q/L^2).
```

In $`F_t^\dagger\Delta_t=-F_t^\dagger V\Pi_t^\dagger T_t^{-1}\Pi_t`$ replace the factor before the last stack, apart from the minus sign, by its average over weak signs only. The error is exponentially small in $`\|\cdot\|_2`$. Indeed in $`F_t^\dagger V\Pi_t^\dagger`$ and $`T_t`$, terms involving a weak index off the diagonal have mean squared normalized norm bounded by a constant times the largest weak mass per block. Pairings with the root and middle use the sum of squared block norms on one row or column. Distinct weak pairs agree as sign products only up to reversal, and the remaining mass weights sum to at most a constant. These are the [diagonal reduction estimates](margin-many.md#reduce-changes-to-translated-diagonal-sums). For the inverse, compare two independent choices of weak signs by the resolvent identity and $`\|T_t^{-1}\|_{\rm op}\le 2Q`$, then average. All other norms cost only powers of $`q`$.

Now average also over the middle sign while keeping weak signs fixed. For each weak marker $`i`$ the coefficient of its sign in the resulting row is

```math
\sqrt{p_{|i-h|}(t)}\,W_t^\dagger
       \big(D_j(\langle i|\otimes I_B)V_j\big)_{j=1}^Q .
```

The added fixed row from the preceding estimate has zero coefficient. Sum the squared norms of these orthogonal sign coefficients, restricting each coefficient on its right to the input with marker $`i`$. This gives (3).

## A local normalization for convolution estimates

For $`j_0\le j\le j_1-2`$ partition centers by ordinary dyadic intervals $`I`$ of length $`2^j`$. Let $`I^*`$ be $`I`$ together with both neighbors, and set

```math
M_{j,I}=|I^*|^{-1}\sum_{i\in I^*} B_i B_i^\dagger,\qquad
X_j^2=\mathbb E|W_t^\dagger M_{j,I(h)}^{1/2}|_2^2 .
```

Here $`I(h)`$ is the interval containing $`h`$. Every position of $`I^*`$ is within distance $`2^{j+2}`$ of $`h`$. Since $`a_{j+2}\ge a_j/9`$,

```math
\frac1L\sum_{j=j_0}^{j_1-2}a_j X_j^2\le C\mathcal B_t/t               \tag{4}
```

for $`t\ge q^{-2}`$, with the middle term $`i=h`$ costing only an exponentially small additive error. In particular some $`j`$ between $`.55L`$ and $`.6L`$ has $`X_j\le C\sqrt{\mathcal B_t/t}`$ to that precision.

For any convolution using shifts of size at most $`2^j`$ let $`Y(h)`$ be its value on $`B_i`$. It equals $`M^{1/2}`$ times the same convolution on $`M^{-1/2} B_i\mathbf1_{I^*}(i)`$ for $`h\in I`$, where $`M=M_{j,I}`$ and the inverse is on the support. The sum of squared normalized norms of this new sequence is $`|I^*|\operatorname{rank}(M)/B\le |I^*| Q`$. Suppose the convolution uses scalar kernels independent of $`h`$, possibly depending on $`S`$, and the expected sum over the kernels of their squared Fourier multipliers is at most $`D^2`$ at each frequency. Concatenate the outputs horizontally. Parseval on each interval's new sequence, summing over intervals and dividing by the number of centers, gives

```math
\|M^{-1/2}Y\|_2\le C\sqrt Q\,D,\qquad
\|W_t^\dagger Y\|_1\le C X_j\sqrt Q\,D.                             \tag{5}
```

Here $`M=M_{j,I(h)}`$. The second inequality is Cauchy–Schwarz for the product. No independence of $`W_t`$ from the kernels is needed. Without normalization, the corresponding estimate $`\|Y\|_2\le C\sqrt Q\,D`$ follows directly from $`\|B_i\|_{\rm op}\le\sqrt Q`$ and the support size. The same argument applies to other bounded diagonal sequences with the corresponding block count.

### Odd kernels and the gain

For signed distances $`\pm r`$ consider the odd kernel with values $`\pm p_r(t)\sin\vartheta_r(t)`$. Its pairing with $`W_t^\dagger B_i`$, multiplied by $`c_y`$, gives the contribution from $`\Delta_t`$ to $`G_t`$ after taking Hermitian parts. This follows from the [projection formula](margin-leverage.md#choose-the-response-to-give-the-odd-block) by sign averaging. The contribution from $`V-I`$ is $`O(q/L^2)`$ in $`\|\cdot\|_1`$ by the same baseline estimate used above, using the Hermitian part $`-I_i^\dagger(V-I)^\dagger(V-I)I_i/2`$ on each marker.

For the part using $`p_r`$, on a selected shell $`d`$ the supremum and total variation of the positive-side kernel extended by zero are $`O(2^{-d}/H)`$. This follows from the smooth bump and monotone phase, since $`p_r`$ is the bump times a bounded factor of bounded variation divided by $`H`$. Indeed the divided difference of arccos in the mass formula averages a smooth derivative over successive intervals in a compact subinterval of $`(-1,1)`$. At $`0\lt |\omega|\le\pi`$, by the sine bound and summation by parts the multiplier on this shell is bounded by

```math
(C/H)\min(2^d|\omega|,1/(2^d|\omega|)).
```

The minima sum to a constant over all integer $`d`$. Squaring the sum over selected shells and using the inclusion probability $`H/P_0`$ gives $`D^2\le C/(H P_0)`$, where $`P_0\asymp L/\ln L`$ counts the scales. Apply (5) with the good $`j`$ from (4).

For the part using $`u_r`$, write the sum by differences of $`a_j`$, setting $`a_{j_1+1}=0`$. The partial kernel through $`j`$ has positive-side values

```math
Z^{-1}\sin\vartheta_r(t)\sum_{l=j_0}^j2^{-l}\mathbf1_{r\le2^l}.
```

The same odd multiplier argument gives $`D\le C/L`$ uniformly in $`j`$, using the geometric sum over $`l`$. Apply (5) at the corresponding $`j`$. By (4) and $`\sum_j(a_j-a_{j+1})^2/a_j\le C/L`$,

```math
\sum_{j\le j_1-2}(a_j-a_{j+1}) X_j\le C\sqrt{\mathcal B_t/t}.
```

The last two terms have coefficients $`O(L^{-2})`$ and can use the unnormalized bound with $`\|W_t\|_{\rm op}\le C\sqrt Q`$.

Writing $`\alpha=(HL)^{-1/2}`$, we have proved

```math
g_t\lesssim_* q/L^2+\alpha\sqrt{\mathcal B_t}.
```

Equation (3) and square completion therefore give $`g_t,\mathcal B_t\lesssim_* \alpha^2`$. For the centered stack $`\mathcal A_\Delta`$ use the good $`j`$ again. Its kernels have squared multipliers summing to $`O(1)`$ at each frequency. In fact each difference is bounded by

```math
C\min(1,2^{d+b}|\omega|,1/(2^d|\omega|))
```

by subtraction at zero and summation by parts, with scale spacing $`b`$. Only a bounded number of terms can lie between the two geometric tails. Thus

```math
\|W_t^\dagger\mathcal A_\Delta\|_1\lesssim_*\alpha
\quad(q^{-2}\le t\le1).                                               \tag{6}
```

We return to $`t=0`$ below.

## A transfer on long blocks

Take $`H=\lfloor L^{3/4}\rfloor`$, $`\lambda=L^{-5/16}`$ and $`e=\lambda m/L\asymp L^{-7/16}`$. In particular

```math
\alpha\asymp e^2,\qquad \lambda/L\asymp e^3 .
```

Keep $`q^{-2}\le t\le1`$ fixed and suppress this subscript. On each block $`j`$ in (2) choose any sign $`\epsilon_j`$. On its first $`m`$ bands put $`v_r'=\epsilon_j/(LrH_l')`$, on its last $`m`$ bands use the negative of this formula and elsewhere put $`v_r'=0`$. Write $`p=p_r(t)`$ locally. For $`s=1,1/2`$ define

```math
B'_r=\arcsin\left(\frac{2\kappa s\lambda\sum_{l\le r}v_l'}{\sin A_r(t)}\right),\quad
\delta_r=(B'_r-B'_{r-1})/(2\kappa),\qquad b_r=(B'_r+B'_{r-1})/2 .
```

The cumulative sum is zero off the blocks and $`\sup |B'_r|\le Ce`$ by the positive lower bound on $`\sin A_r(t)`$. For $`\nu=0,\pm1`$ use masses $`p\pm\nu\delta_r`$ at $`h\pm r`$. Their side totals are unchanged. In fact

```math
\delta_r=\lambda v'_r\, c_r+p\,d_r,\qquad
|c_r|\le C,\quad |d_r|\le Ce .
```

This follows by integrating the derivatives of $`(w,A)\mapsto\arcsin(w/\sin A)`$ on the segment between successive arguments. On each dyadic band the total variations of $`c_r,d_r,b_r`$ are $`O(1),O(e),O(e)`$ respectively. The argument $`w`$ varies by $`O(\lambda/L)`$ per band, $`A`$ is monotone, and the first two derivatives in $`A`$ are $`O(e)`$. On the blocks $`u_r\ge c/(rL)`$, so $`|\delta_r|\le C(q^2\lambda+e)p\le p/2`$. Thus all profiles are admissible.

Their weak phases are $`\pm\vartheta_r+\nu b_r`$ to exponential accuracy. For $`\nu=1`$ this gives the exact linear signal up to exponentially small total error,

```math
p\cos\vartheta_r\sin b_r+\delta_r\sin\vartheta_r\cos b_r
       =s\lambda v'_r+O((p+|\delta_r|)^3).
```

Indeed take the difference of $`\sin A_r\sin B'_r=2\kappa s\lambda\sum_{l\le r}v'_l`$ across one cell, use the product of sines as a difference of cosines, and replace $`\sin(\kappa(p\pm\delta_r))`$ by $`\kappa(p\pm\delta_r)`$. The sum of the cubic errors is exponentially small.

### Changes of the projected vectors

Use $`R_\nu=\Pi_\nu P_\nu`$, $`Y_\nu=\Pi_\nu V^\dagger F_\nu`$ and $`T_\nu`$ for the three draws with coupled square-root signs. For any such sequence denote the mean of its two nonzero draws by a subscript $`\mathrm e`$ and the half-difference by $`\mathrm o`$. The following bounds are in $`\|\cdot\|_2`$,

```math
\begin{aligned}
\|R_0\|_2 &\lesssim_* e^2,\\
\|R_{\rm e}-R_0\|_2&\lesssim_* e^4,\\
R_{\rm o}&=-2c_y s e\sum_j\epsilon_j A'_j+
                       O_2(\exp(-c_1 L)),\\
\|R_{\rm o}\|_2&\lesssim_* e,\\
\|Y_{\rm o}\|_2+\|T_\pm-T_0\|_2&\lesssim_* e^3,\\
Y_{\rm e}-Y_0&=s^2 Y^{(2)}+O_2(q^2 e^3),\quad
\|Y^{(2)}\|_2\lesssim_* e^2 .
\end{aligned}                                                       \tag{7}
```

Here $`c_1\gt 0`$ and $`O_2`$ denotes a bound in $`\|\cdot\|_2`$. The same $`Y^{(2)}`$ works at both values of $`s`$. Discard off-diagonal terms involving weak indices as in (3). The remaining terms involving only the root and middle are unchanged. The formula for $`R_{\rm o}`$ follows from the exact linear signal, since the coefficients agree on both sides and each block contributes $`2m/L`$ times its difference of means. For its norm, the Fourier multipliers of the even differences $`A'_j`$ have absolute sum bounded by a constant. Within a block use the absolute bound. Below frequency $`2^{-l_{\rm last}}`$ use cancellation at zero to gain $`O(2^{l_{\rm last}}|\omega|)`$, and above $`2^{-l_{\rm first}}`$ use summation by parts to gain $`O(1/(2^{l_{\rm first}}|\omega|))`$, where $`l_{\rm first},l_{\rm last}`$ are its first and last band. Disjointness gives the sum bound. Thus use unnormalized Parseval.

For the other estimates the following consequences of the odd multiplier proof are useful. Multiplying $`p_r(t)`$ by a sequence bounded with bounded variation on each band, uniformly for each $`S`$ and independently of $`h`$, gives odd convolution cost $`\lesssim_* \alpha`$. For the sparse summands a shell meets only a bounded number of bands. For the background summands split the kernel into dyadic bands, on each of which the supremum and variation are $`O(2^{-l}/L)`$ since $`u_r`$ decreases and $`u_r\le C/(rL)`$. With $`v_r'`$ in place of $`p_r(t)`$ the cost is $`\lesssim_*1/L`$ by the same estimate. These conclusions include any fixed choice of the block signs.

- For $`R_0`$ use the odd estimate with $`p`$. For $`R_{\rm e}-R_0`$ the odd coefficients up to a constant are $`p\sin\vartheta_r(\cos b_r-1)+\delta_r\cos\vartheta_r\sin b_r`$. They cost $`\lesssim_*e^2\alpha+e\lambda/L`$ by the variation estimates.
- For $`Y_{\rm o}`$ use the odd coefficients $`-p\sin\vartheta_r\sin b_r+\delta_r\cos\vartheta_r\cos b_r`$. For $`T_\pm-T_0`$ use $`\pm\delta_r`$ as odd coefficients in each lower block. Both cost $`\lesssim_*e\alpha+\lambda/L`$.
- For $`Y_{\rm e}-Y_0`$ the even coefficients up to a constant are $`p\cos\vartheta_r(\cos b_r-1)-\delta_r\sin\vartheta_r\sin b_r`$. Up to errors $`O(p^3)`$ they equal the successive differences of $`\sin A_r(\cos B'_r-1)/(2\kappa)`$ by the sine addition identity. Write $`z_r=2\kappa\lambda\sum_{l\le r}v'_l`$, so the numerator is $`\sqrt{\sin^2 A_r-s^2 z_r^2}-\sin A_r`$. The leading term $`-s^2 z_r^2/(2\sin A_r)`$ gives $`s^2 Y^{(2)}`$. The remainder is $`O(e^4)`$, with derivatives in $`A_r,z_r`$ bounded by $`O(e^4),O(e^3)`$ respectively. Thus its successive differences cost $`O(e^4+\lambda e^3)`$ in absolute sum. For the leading term the partial sums of differences are $`O(e^2)`$. Its successive differences split into $`p`$ times a factor $`O(e^2)`$ and $`\lambda v_r'`$ times a factor with size and variation $`O(e)`$ per band, by the segment argument above. The first part has absolute sum $`O(e^2)`$. The second therefore has partial sums $`O(e^2)`$, and size and variation $`O(\lambda e\,2^{-l}/L)`$ per band. Subtract the zero-frequency value on bands with $`2^l|\omega|\le1`$ and sum by parts above that cutoff as in the [annulus estimate](margin-radial.md#averaging-translated-profiles). This bounds the even multiplier by $`O(e^2+\lambda e/L)`$ and proves the last estimate in (7).

### Use positivity for both directions

Define $`G_\nu`$ by the same gain formula for each draw. In the contribution from $`\Delta_\nu`$ use $`-Y_\nu^\dagger T_\nu^{-1}R_\nu`$. Replacing the inverse by $`T_0^{-1}`$ costs $`\lesssim_* e^4`$ in $`\|\cdot\|_1`$ by the resolvent identity, since $`\|Y_\nu^\dagger T_\nu^{-1}\|_{\rm op}\le C\sqrt Q`$, $`\|T_0^{-1}\|_{\rm op}\le 2Q`$, $`\|T_\nu-T_0\|_2\lesssim_* e^3`$ and $`\|R_\nu\|_2\lesssim_*e`$. The baseline contribution after sign averaging costs $`O(q/L^2)`$ in each case as before. By (7) the even part of $`G_\nu`$ differs from $`G_0`$ by $`\lesssim_*e^4`$ in $`\|\cdot\|_1`$. Both gains $`G_\pm`$ are positive up to exponentially small errors, by the joint error inequality on their own real inputs. Therefore

```math
\|G_{\rm o}\|_1\le\mathbb E\operatorname{tr}_B G_{\rm e}
       +O(\exp(-c_1 L))\lesssim_* e^4 ,
```

using the balanced estimate $`g_t\lesssim_*\alpha^2`$. The odd part has form

```math
G_{\rm o}=2c_y s e\sum_j\epsilon_j\operatorname{Re}(W_t^\dagger A'_j)
       +s^3 Z'+E_s,\qquad \|E_s\|_1\lesssim_*e^4 .
```

Indeed the cubic term comes from $`-(s^2 Y^{(2)})^\dagger T_0^{-1}R_{\rm o}`$ after sign averaging and taking Hermitian parts, with coefficient $`Z'`$ independent of $`s`$. The remaining product $`Y_{\rm o}^\dagger T_0^{-1}R_{\rm e}`$ costs $`\lesssim_* e^5`$. Subtract the odd part at $`s=1`$ from eight times that at $`s=1/2`$ and divide by the linear coefficient. This gives a trace norm bound $`\lesssim_* e^3`$ on the signed sum in the leading term.

Finally use independent fair block signs, multiply the signed sum on its right by the horizontal row $`[\epsilon_j I]_j`$ and average. This gives the horizontal stack of the Hermitian parts. The row has operator norm at most $`\sqrt{L/m}`$, so the cost is $`\lesssim_* e^3\sqrt{L/m}\asymp L^{-5/4}`$ up to powers of $`q`$.

## Extrapolate to the original sparse draw

For every $`h,S`$ the matrix $`W_t^\dagger`$ has a polynomial approximation of degree at most $`Cq`$ in $`t`$, with error at most $`L^{-20}`$ in $`|\cdot|_2`$ throughout $`[0,1]`$. To see this, keep the middle sign fixed and replace $`T_t`$ and $`F_t^\dagger V\Pi_t^\dagger`$ by their weak-sign averages before taking the product. For $`T_t^{-1}`$ this replacement is valid even before averaging the middle sign. Indeed the averaged $`T_t`$ is unit lower block triangular with off-diagonal blocks of norm at most two. Its inverse is a polynomial of degree at most $`Q-1`$ in its strictly lower blocks and has norm at most $`O((1+2Q)^Q)`$, subexponential in $`L`$. Hence the resolvent identity and the exponentially small mean square differences in (3) give exponentially small cost. These blocks are affine in $`t`$ by the mass interpolation, so the inverse is polynomial in $`t`$.

In the averaged outer factor the root and middle terms are constant up to exponential accuracy, and weak terms use $`p_r(t)\cos\vartheta_r(t)`$ times bounded blocks and constants up to the same accuracy. Approximate cosine by its Taylor polynomial of degree $`\lceil q\rceil`$ on this bounded range of affine angles. Since the masses sum to a constant, the resulting error is at most $`C\sqrt Q\exp(-q\ln q+O(q))`$ before multiplication by the inverse. The inverse of the averaged matrix is within exponentially small normalized Hilbert–Schmidt norm of the true inverse in mean square as just proved. Thus its normalized Hilbert–Schmidt norm is at most $`2Q^{3/2}+1`$, sufficient since the outer approximation error is in operator norm. Average over the middle sign to obtain the claimed approximation.

Multiplying by the stacks in (6) or taking the Hermitian parts in (2) and concatenating costs at most a polynomial factor $`O(L^2)`$ in the error. The resulting matrix polynomials, regarded as functions of $`h,S`$, are bounded in the expected normalized trace norm on $`[q^{-2},1]`$ by the respective estimates above. A degree $`D`$ polynomial in a real normed space obeys the scalar Chebyshev extrapolation bound, by testing a norming linear functional at zero. For the scalar bound, map the interval to $`[-1,1]`$. A value outside it larger in absolute size than the degree $`D`$ Chebyshev polynomial times the uniform bound would, after rescaling, give a difference with one zero beyond the interval and another in every gap between consecutive extrema. This contradicts the degree bound. At $`t=0`$ the factor is

```math
\cosh\left(D\operatorname{arcosh}\frac{1+q^{-2}}{1-q^{-2}}\right)=O(1)
\qquad (D=O(q)).
```

This proves both estimates for $`W_0^\dagger`$. The [empty marker identity](margin-common.md#reading-an-unoccupied-marker) changes (6) at $`t=0`$ to (1) with exponentially small additional cost. For (2) one may use derivatives along $`(v+t|i\rangle)/\|v+t|i\rangle\|`$ even at occupied markers. In the [marker calculation](margin-common.md#reading-an-unoccupied-marker) the extra direction $`-v_i v`$ costs $`O(Q|v_i|)`$ by the product rule, exponentially small on all these bands. The other remainder still averages to exponentially little since the largest weight of any marker is exponentially small. Thus (2) also bounds the block-averaged Hermitian derivatives.
