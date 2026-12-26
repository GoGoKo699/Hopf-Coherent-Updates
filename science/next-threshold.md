# An odd direction in the next coherent response

[Next QBP step](next-qbp.md) · [Live query bounds](live-law.md) · [First column](state.md) · [Interference record](records.md)

## Lower bound

Fix $`0\lt \beta\le1/8`$, $`h=\beta^2/4`$ and $`L=\lceil\log_2(n+2)\rceil`$. Start at the all-zero old tree, with root $`x`$, and let $`U`$ be its updated frame under the old objective. For an arbitrary next real reflection $`Q`$ the desired response and record are

```math
r=U^TQUx,\qquad
 \Omega_r=(|0\rangle x+|1\rangle r)/\sqrt2 .
```

We test the literal state on the prescribed input, with joint operator error including leakage and return on every borrowed input. Count $`A=2^a`$ initialized side dimensions **including the output flag** for the record, beyond the $`n`$ data qubits supplied in state $`x`$. The borrowed dimension $`B`$ is arbitrary and finite. All known gates are free. The two calibrated devices may be queried in any fixed interleaving, including controlled calls, with no measurements or resets. Let $`q`$ be the total number of calls and suppose the number of slots for $`Q`$ is bounded independently of $`n`$. The circuit is fixed before either device is specified.

Define the positive root $`z_0`$ and the angle $`\Theta_0`$ by

```math
z_0(\pi/2+\arctan z_0)=h,\qquad
 \delta^2=\frac{1-e^{-4h}}2-2he^{-2h},\qquad
 \Theta_0=2\arctan z_0+\arcsin\delta .
```

For every fixed tolerance strictly below the applicable bound

```math
\epsilon_{\rm resp}^{-}=2\sin(\Theta_0/2),\qquad
 \epsilon_{\rm rec}^{-}=\sqrt{2-2\sqrt{1-\tfrac12\sin^2\Theta_0}},
```

we have $`qA=\Omega(L^2)`$ uniformly in $`A`$. Constants may depend on the step, tolerance and cap on fresh calls.

The proof uses possible pairs of devices, chosen together to test a uniform guarantee. A single reflection can simultaneously move the even and odd parts of the updated state. Its odd part is nearly invisible to the circuit. The desired answer nevertheless contains the sum of two angular errors in one direction.

## Signed pairs and distance bands

Use the $`n`$ markers on the root path. Choose a center $`k`$ uniformly among the $`C\asymp n`$ positions in the middle half and independent uniform signs $`\sigma_i`$ on the markers. For a fixed positive integer $`J`$ to be chosen from the tolerance, put

```math
\begin{aligned}
 S&=\lfloor(\log_2 n)/(6J)\rfloor,\quad D_0=\lceil n^{1/8}\rceil,\quad
 D_{b+1}=2^{2S}D_b,\\
 M_{bj}&=2^{S+j}D_b,\qquad
 a_j=\frac{2(S-j+1)}{S(S+1)}
 \qquad(0\le b\lt J,\ 1\le j\le S).
 \end{aligned}
```

Use band $`b`$ for integer distances $`D_b\le d\lt D_{b+1}`$. On this band define

```math
w(d)=\sum_{j=1}^S a_j(1-d/M_{bj})_+,\qquad
 H=\sum_{d=D_0}^{D_J-1}w(d)/d,\qquad
 \mu_d=\sqrt{w(d)/(2dH)} .
```

Set $`\mu_d=0`$ elsewhere. We have $`D_J\le2n^{11/24}`$. Each band contributes order $`S`$ to $`H`$ since $`w\le1`$ and $`w\ge1/2`$ up to $`2^S D_b`$ within that band. Thus $`H\asymp L`$ at large $`n`$ and the mass $`\sum_{d\text{ in } b}2\mu_d^2`$ is $`O(1/J)`$ with an absolute constant. Write $`\Delta=\max_d\mu_d^2=O(1/(D_0 H))`$.

The old objective is $`I-(x-v)(x-v)^T`$ with $`v_i=\sigma_i\mu_{|i-k|}`$ on markers and zero elsewhere. It swaps $`x`$ and the unit vector $`v`$. The update $`U`$ rotates the root against successive markers, with first rows $`(\cos\theta_i,\sin\theta_i)`$ and $`\theta_i=\beta v_i`$. In each active pair $`k-d,k+d`$, call the signed sum of their basis vectors even and the signed difference odd, using their respective signs and normalizing by $`\sqrt2`$. Include the root in the even space. Inactive directions play no role.

## Two angular contributions

Write $`y=Ux=y_{\rm e}+y_{\rm o}`$ for this orthogonal splitting, $`\delta_n=\|y_{\rm o}\|`$ and $`\lambda_n=\|y_{\rm e}\|`$. The marker entries are

```math
y_i=-\sin\theta_i\prod_{j\lt i}\cos\theta_j.
```

Divide $`[0,h]`$ into consecutive intervals of lengths $`h v_i^2`$ in marker order, with left endpoints $`u_i`$. On active positions,

```math
\frac{y_i}{\sigma_i\mu_{|i-k|}}=-\beta e^{-2u_i}+O_\beta(\Delta).
```

Indeed $`\log\cos\theta=-\theta^2/2+O(\theta^4)`$ and $`\sum\theta_i^4\le\beta^4\Delta`$. The intervals in a pair are reflections about $`h/2`$. Taking the odd part and using $`\beta^2=4h`$ therefore gives

```math
\delta_n^2\longrightarrow
 \int_0^h (e^{-2u}-e^{-2(h-u)})^2\,du=\delta^2 .
```

Set $`t_i=\tan(\theta_i/2)`$, let $`z_n\gt 0`$ solve
$`\sum_i\arctan(t_i^2/z_n)=\pi/2+\arctan z_n`$, and write

```math
\begin{aligned}
 \alpha_i&=\arctan(t_i^2/z_n),\qquad
 \phi_i=2\sum_{j\lt i}\alpha_j+\alpha_i-\sum_j\alpha_j,\\
 u_i'&=(t_i/\sqrt{z_n})\cos\alpha_i\,e^{\mathrm i\phi_i},\qquad
 N=\|\operatorname{Im}u'\|,\qquad P=\operatorname{Im}u'/N,\\
 e&=(\operatorname{Re}u'+\sqrt{z_n}\sin(\textstyle\sum_j\alpha_j)x)/N .
 \end{aligned}
```

The left side of the phase equation decreases strictly to zero and converges to $`h/z`$ at each fixed $`z\gt 0`$, so $`z_n\to z_0`$. The [critical-plane identities](endpoint.md#two-anchor-coordinates-with-the-same-sign) give orthonormal $`P,e`$ and

```math
UP=c_nP+s_ne,\quad c_n=\cos(2\arctan z_n),\quad s_n=\sin(2\arctan z_n).
```

Here $`P`$ is odd and $`e`$ even, since the phases in a pair are opposites. The normalization is bounded away from zero by $`2N^2=\|u'\|^2+z_n\sin^2(\sum_i\alpha_i)`$.

The ideal fresh reflection sends $`y_{\rm e}`$ to $`\lambda_n e`$ and $`y_{\rm o}`$ to $`\delta_n P`$ by independent Householder reflections on the two orthogonal spaces. Consequently its desired response has $`P`$ component

```math
s_n\lambda_n+c_n\delta_n\longrightarrow\sin\Theta_0 .
```

We have $`0\lt \Theta_0\lt \pi/2`$ since $`z_0\le2h/\pi`$ and $`\delta^2\le h`$. To control the cost of queries we use an arbitrarily small fixed perturbation of these reflections.

## Realize the test with bandwise constant even coefficients

A profile below means the entries on the right divided by $`\sigma_{k+d}\mu_d`$. The left entries are determined by signed parity. Each of $`P,e,y_{\rm e},y_{\rm o}`$ has a bounded profile with bounded total variation and oscillation at most $`C_\beta/J+o(1)`$ on each band. Indeed the prefix products and phase sums are monotone on either side and vary by $`O_\beta(\sum_{d\text{ in } b}\mu_d^2)`$ within a band. The other factors $`\sin(\beta\mu_d)/\mu_d`$, $`\tan(\beta\mu_d/2)/\mu_d`$ and $`\cos\alpha_{k+d}`$ are smooth functions of $`\mu_d^2`$ near zero with uniformly bounded derivatives at fixed $`\beta`$. The total variation of $`\mu_d^2`$ is at most $`2\sum_d\mu_d^2`$. All these profiles are independent of the signs and the translation $`k`$.

Fix a small $`\eta\gt 0`$. For either ideal reflection on equal-length vectors $`a,b`$, if $`\|a-b\|\le\eta`$ use the identity there. Otherwise use the unit normal $`(a-b)/\|a-b\|`$. Thus all retained normals have profile bounds depending only on $`\beta,\eta`$. Keep the odd normal $`p`$ unchanged when present. For the even normal replace its profile in each band by one value from that band, retaining the root entry, and renormalize. The change of normal is $`O_{\beta,\eta}(1/J)+o(1)`$ in Euclidean norm by the oscillation bound. A change of unit normal by $`\xi`$ changes the reflection by at most $`4\|\xi\|`$. Choose $`J`$ sufficiently large after fixing $`\eta`$. The resulting fresh reflection is

```math
Q=R-2pp^T,\qquad R=I-2gg^T,\qquad
 g=g_x x+\sum_{b}\sum_{|i-k|\text{ in } b}\sigma_i\mu_{|i-k|}\gamma_b |i\rangle ,
```

where omitted normals are zero. Both $`\gamma_b`$ and $`g_x`$ are bounded and independent of the center and signs. The new $`P`$ component differs from the ideal one by at most $`3\eta`$ for large $`n`$. In contrast with the single smooth profile in the [frame lower bound](live-law.md#centers-and-scales), two different even profiles enter this problem. Restarting the taper on every band will let us estimate their sum without assuming that the two contributions are separately small.

## Odd projections of a circuit using only the even devices

Assume $`qA\le L^2`$, since larger products already suffice. The case of no calls can be included by padding the analysis with one disabled call if $`A\le L^2`$. For any $`A`$, the no-call case also follows directly from the covariance estimate below. Consider any prefix run with the old objective and $`R`$ in place of $`Q`$. Write $`F_v`$ for its output as an isometry from the borrowed input, including the prescribed initial data and side input. Denote by $`E_i`$ the embedding of the full $`AB`$-dimensional side space at data coordinate $`i`$, using any fixed output coordinates, and use $`E_f=\sum_i f_i E_i`$ for real $`f`$. Equip matrices with

```math
\langle X,Y\rangle=B^{-1}\operatorname{Tr}(X^\dagger Y),\qquad
 \|X\|^2=\langle X,X\rangle ,
```

even for blocks with $`AB`$ columns. Use $`\|\cdot\|_{\rm op}`$ for operator norm.

For any odd unit vector $`f`$ with

```math
f_{k\pm d}=\pm\sigma_{k\pm d}\mu_d h_d ,
```

where $`h_d`$ is bounded with bounded total variation and independent of signs and center, we claim

```math
\mathcal D^2=\mathbb E\|E_f^\dagger F_v\|^2
 \le C_{\beta,\eta,J,h_d}\frac{\sqrt{qA}}{L}+o(1). \tag{1}
```

The constant uses only the uniform bounds on the profile and its variation. This covers $`P`$ and any retained $`p`$. The estimate allows arbitrary side outputs, even inside a prefix.

### Keep the unknown side vector

Set $`D_v=E_f^\dagger F_v`$ and let $`F_0`$ be the result with every call replaced by identity. Signs and translation give $`\mathbb E ff^T\preceq I/C`$, so $`\mathbb E\|E_f^\dagger F_0\|^2\le1/C`$. In particular $`\mathcal D^2`$ differs by at most $`C^{-1/2}`$ from

```math
\mathbb E\operatorname{Re}\operatorname{Tr}
 \big(E_f^\dagger(F_v-F_0)D_v^\dagger\big)/B .
```

The factor $`D_v^\dagger`$ can depend on the whole circuit and all the signs. We keep it **inside** the sign average.

Telescope with actual prefixes and identity-call suffixes $`V_t`$ in the port coordinates at slot $`t`$. The difference from identity of an enabled reflection has range in its normal tensored with the side space. Thus

```math
(F_v-F_0)D_v^\dagger
 =\sum_t V_t E_{g_t} G_t,\qquad
 \|G_t\|_{\rm op}\le2,\quad \|G_t\|\le2 .
```

Here $`g_t`$ is the unit normal $`(x-v)/\sqrt2`$ or $`g`$, with zero allowed. The $`AB`$ by $`AB`$ matrix $`G_t`$ is $`-2`$ times the enabled contraction of the actual prefix by $`E_{g_t}^\dagger`$, followed on the right by $`D_v^\dagger`$. Both factors are contractions and the product factors through $`B`$ dimensions. This proves the normalized norm bound without a cost of $`\sqrt A`$.

### Match the weak indices

Let $`M_{t,ij}=E_i^\dagger V_t E_j`$, with input $`E_j`$ in slot coordinates. Write $`\gamma_{tb}`$ for the marker coefficient of $`g_t`$ after removing $`\sigma_i\mu_d`$ on band $`b`$. Set

```math
\begin{aligned}
 Y_{ik}&=\mathbb E_\sigma[\sigma_i E_i^\dagger(F_v-F_0)D_v^\dagger\mid k],\\
 Z^b_{ik}&=\sum_t \gamma_{tb} M_{t,ii}\,\mathbb E_\sigma[G_t\mid k].
 \end{aligned}
```

Each $`Z^b`$ is defined on the **entire rectangle** of markers and centers. Its rank is at most $`qAB`$ by the displayed factorization through the slot side spaces. Its blocks have normalized norm $`O(q)`$. On $`d=|i-k|`$ in band $`b`$, the matched term of $`Y_{ik}`$ is exactly $`\mu_d Z^b_{ik}`$.

In the norm that sums squares on all active rows and averages over centers, the mismatch costs

```math
O\big(q(\sqrt{\Delta}+\sqrt{A D_J/C})\big)=o(L^{-m})
```

for every fixed $`m\gt 0`$. To see this, for one slot and one center set $`G'_{ij}=\mathbb E_\sigma[\sigma_i\sigma_j G_t\mid k]`$. Sign orthogonality up to reversal gives $`\sum_{i\ne j}\|G'_{ij}\|^2\le8`$. The row contraction $`\sum_j M_{t,ij}M_{t,ij}^\dagger\preceq I`$ bounds the sum of squared mismatches from distinct marker indices by $`O(\Delta)\sum_{i\ne j}\|G'_{ij}\|^2`$. For the root use $`\sum_i\|M_{t,ix}\|^2\le A`$, the operator bound on $`G_t`$ and at most $`2D_J`$ eligible centers per row. These are the [unmatched-term estimates](live-law.md#discard-the-unmatched-terms) with no exceptional position.

Since $`\|(F_v-F_0)D_v^\dagger\|\le2`$, Jensen's inequality gives

```math
\mathcal B_b=\frac1C\sum_{k,\,i:\,d\text{ in } b}\mu_d^2\|Z^b_{ik}\|^2,
 \qquad \sum_b\mathcal B_b\le4+o(1).
```

The trace pairing with the unit $`f`$ also tolerates this mismatch. Indeed the mismatch blocks need not have rank $`B`$, so applying Cauchy–Schwarz to their normalized traces can cost $`\sqrt A`$. This factor is at most $`L`$ when $`q\ge1`$ and the mismatch is smaller than every fixed negative power of $`L`$.

### Count windows separately on each band

Let $`K^b_{ik}=h_d/(i-k)`$ on band $`b`$, zero elsewhere. Its operator norm on every restriction is bounded by the [odd convolution estimate](live-law.md#a-bounded-odd-convolution). Substituting the matched term in the pairing gives

```math
\begin{aligned}
 \mathcal D^2&=\frac1{2H}\sum_b\sum_{j=1}^S a_j T_{bj}+o(1),\\
 T_{bj}&=\frac1C\sum_{i,k}(1-d/M_{bj})_+ K^b_{ik}
 \operatorname{Re}\operatorname{Tr}(Z^b_{ik})/B .
 \end{aligned}
```

For $`M=M_{bj}`$ define

```math
E_{bj}'=\frac1{CM}\sum_{i,k}(1-d/M)_+\|Z^b_{ik}\|^2 .
```

By the [sliding window estimate](live-law.md#slide-a-window-over-rows-and-columns),

```math
|T_{bj}|\le C_1\sqrt{qA E_{bj}'} .
```

In detail, in a length-$`M`$ interval the absolute trace pairing divided by $`B`$ is at most the norm of $`K^b\otimes I_{AB}`$ times $`\sqrt{qAB}/B`$ times the ordinary Frobenius norm of the restricted $`Z^b`$. Sum over at most $`2n`$ intervals, use Cauchy–Schwarz and count $`M-d`$ intervals through a pair at distance $`d\lt M`$.

Set $`b_j=((S-j+1)/S)^2`$. The same taper sum gives

```math
\sum_j b_j E_{bj}'\le 32H\mathcal B_b+O(q^2 2^{-S}),
 \qquad \sum_j a_j^2/b_j\le4/S .
```

For $`d`$ in the band, $`\sum_j b_j(1-d/M_{bj})_+/M_{bj}\le16w(d)/d`$ by the geometric widths and the linear taper. For $`d\lt D_b`$ use the full-rectangle block bound $`O(q)`$ and $`\sum_j 1/M_{bj}\le2^{-S}/D_b`$. No pair with $`d\ge D_{b+1}`$ contributes. This is why the energy of $`Z^b`$ is only needed on its own band. Cauchy–Schwarz now proves (1) since $`J`$ is fixed and $`H,S`$ are both of order $`L`$.

## Restore the odd part of the fresh reflection

Suppose along a subsequence that $`qA=o(L^2)`$. In a telescope replacing $`R`$ by $`Q`$ at each fresh slot, use prefixes still run with $`R`$ and suffixes run with $`Q`$. Each difference has norm at most $`2\|E_p^\dagger F_v\|`$ on the prefix in port coordinates, even with an enabling projector. By (1) the root mean square cost is $`o(1)`$ for each of the boundedly many slots. Apply (1) also at the final output with $`f=P`$. The actual circuit therefore has vanishing mean squared projection onto $`P`$ tensored with the entire side space. The record test can further restrict this projection to flag one.

The target projection has norm at least $`\sin\Theta_0-3\eta-o(1)`$ for the response, or this quantity divided by $`\sqrt2`$ for the record. If the limiting lower estimate on that norm is $`a_0\gt 0`$, the expected real overlap with the target is at most $`\sqrt{1-a_0^2}+o(1)`$ by Cauchy–Schwarz on the two orthogonal parts. The joint guarantee requires real overlap at least $`1-\epsilon^2/2`$ on every pair of devices, by squaring the distance between isometries and taking the normalized trace. For any fixed tolerance strictly below the claimed bound, choose $`\eta`$ sufficiently small and then $`J`$ sufficiently large. This yields a contradiction, proving $`qA=\Omega(L^2)`$. The argument does not assume a separately correct forward or inverse implementation.

## Matching the expansion through order six

Write $`\epsilon_{\rm f}`$ and $`\epsilon_{\rm st}`$ for the [full-frame](threshold.md#the-sharp-infimum) and [state-only](state.md#state-theorem) bounded-call infima with no initialized helpers. Define

```math
\Theta_1=2\arcsin(\epsilon_{\rm f}/2)+2\arcsin(\epsilon_{\rm st}/2),\qquad
 d_{\rm r}(t)=2\sin(t/2),\quad
 d_{\rm c}(t)=\sqrt{2-2\sqrt{1-\sin^2(t)/2}}.
```

The bounded-call infima for the arbitrary next probe, with no initialized helpers beyond any required output flag, obey

```math
d_{\rm r}(\Theta_0)\le\epsilon_{\rm resp}\le d_{\rm r}(\Theta_1),
 \qquad
 d_{\rm c}(\Theta_0)\le\epsilon_{\rm rec}\le d_{\rm c}(\Theta_1).
```

The lower bounds above allow any fixed number of additional initialized helpers. The upper bounds use one fresh call.

For the upper bound prepare the updated **state** with an arbitrary fixed positive error slack, apply $`Q`$, then run the inverse of an independently chosen updated **frame** circuit with its own fixed slack. For any unit borrowed input, including an external reference, use the sphere angle defined by the real part of the inner product. The state and decoder angle errors add by unitarity and the triangle inequality. The inverse of a full-space unitary approximation has the same error. This proves the response claim by taking the slacks to zero.

For the record let $`t`$ be the angle bound with those slacks, small enough that $`\cos t\gt 0`$. Use branch amplitudes proportional to $`(1,\cos t)`$ and run the preceding procedure only on branch one. Its overlap with the balanced target is at least

```math
\frac{1+\cos^2 t}{\sqrt{2(1+\cos^2 t)}}=\sqrt{1-\sin^2(t)/2}.
```

The slight change in flag amplitude optimizes this guaranteed overlap. No second initialized control is required. In the [state construction](state-implementation.md#join-the-rows-and-implement-the-rotation) the query-dependent rotations conjugate known middle rotations. Enable just the middle ones, leaving any conjugating circuits unconditional. In the [frame construction](order.md#exponentiating-without-initialized-work) all elementary objective exponentials use the [borrowed control identity](initialization.md#four-conjugates-per-group), a known rotation conjugated by a circuit and its inverse. Enable that rotation and the remaining known gates in the word. At the fresh slot use the physical branch as the control. On the inactive branch each unconditional conjugation then cancels identically. This proves the record upper bound.

To estimate the gaps, the [frame phase estimate](threshold.md#why-the-maximum-has-one-exceptional-position) gives $`z_*(\pi/2+\arctan z_*)=h+O(h^4)`$, hence $`z_*-z_0=O(h^4)`$. For the state use the [chain derivatives and maximum](state-chain.md#the-unique-exceptional-mass). The optimal exceptional mass is $`O(h^2)`$, changing $`T`$ by $`O(h^4)`$ and the sum denoted by $`D`$ there by $`O(h^6)`$. Since $`R_T=O(h^2)`$ and $`R_D=O(1)`$, $`R_*(h)-R(h,0)=O(h^6)`$.

The diffuse state loss $`R(h,0)`$ is four times the integral of the squared deviation of $`e^{-2u}`$ from its mean on $`[0,h]`$. The odd part about the midpoint contributes exactly $`\delta^2`$. The even part has oscillation $`O(h^2)`$, so its contribution is $`O(h^5)`$. Since $`\delta^2=e^{-2h}(\sinh(2h)-2h)\sim4h^3/3`$, taking square roots and arcsines costs $`O(h^{7/2})`$ in the difference. We conclude that

```math
0\le\Theta_1-\Theta_0=O(\beta^7).
```

Both chord functions are Lipschitz here. In particular the response infimum satisfies

```math
\begin{aligned}
 \epsilon_{\rm resp}
 &=\frac{\beta^2}{\pi}+\frac{\beta^3}{4\sqrt3}
 -\frac{\beta^4}{\pi^3}-\frac{\beta^5}{16\sqrt3}\\
 &\quad+\left(\frac{2}{\pi^5}-\frac1{8\pi^3}\right)\beta^6
 +O(\beta^7).
 \end{aligned}
```

This follows by substituting the series for $`z_0`$ from its defining equation and $`\delta=(2/\sqrt3)h^{3/2}(1-h+O(h^2))`$. The exact finite-step infima and their equality costs remain open.

## The reference branch changes the benchmark

At the raw vector tolerance $`\beta^2/4`$ the response needs order $`L^2`$ calls with no initialized helpers. The balanced record with its output flag needs only bounded calls at that **same numerical tolerance**. In fact even with equal branch amplitudes its error infimum is at most

```math
\frac{\epsilon_{\rm f}+\epsilon_{\rm st}}{\sqrt2}
 \le \frac{\beta^2}{\sqrt2}
 \left(\frac1{\pi\cos^2(1/16)}+\frac{\sqrt{2.72}}{64}\right)
 \lt \frac{\beta^2}{4}.
```

The frame inequality uses $`h/z\ge(\pi/2)\cos^2(1/16)`$ from the phase bound. For the state use $`R_*(h)\le1.36 h^3`$, $`2-2\sqrt{1-R}\le2R`$ and $`\beta\le1/8`$. The strict gap allows fixed positive slack. Zero calls cannot work even for a repeated objective. On the zero tree, swap the root with either sign of the first marker. The two updated responses to their own objectives have opposite marker entries of magnitude $`\cos(2\beta)`$, so the records are $`\sqrt2\cos(2\beta)`$ apart.

At the matched tolerance $`\beta^2/(4\sqrt2)`$ the [repeated-device lower bound](next-profile.md#consequences-for-coherent-circuits) restores the order $`L^2`$ cost with a single supplied flag. This factor is a normalization effect, independent of the initialized-space tradeoff.
