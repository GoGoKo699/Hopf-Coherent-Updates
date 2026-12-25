# Optimal live calls below the initialization threshold

[Science guide](README.md) · [Threshold](threshold.md) · [Matching construction](live-construction.md) · [Finite checks](../verification/verify_live_law.py)

How many objective calls does it take to cross the threshold by a fixed amount? With zero initialized helpers the answer is **order $`\log^2 n`$**. Initializing $`\log_2\log_2 n+O(1)`$ helpers saves a factor of order $`\log n`$. After that there is a long interval where adding helpers leaves the order unchanged.

## The call law

Use the [real ordinary live update](threshold.md#the-sharp-infimum). Fix $`0\lt\beta\le1/8`$ and $`0\lt\epsilon\lt\epsilon_*(\beta)`$. Put $`L=\log_2(n+2)`$ and $`A=2^a`$ for $`a`$ initialized helpers beyond the input. Minimize the worst-case number of calls over circuits and arbitrary finite borrowed dimension $`B`$. The circuit knows the old signed tree before receiving the unknown reflection. It has unrestricted known gates and no measurements, resets or extra sources of purity. Each call, controlled call or inverse costs one. The lower bounds allow arbitrary enabling projectors outside the port.

**Theorem.** For large $`n`$ the following bounds hold uniformly in $`a`$. Constants depend only on the fixed step and tolerance.

| Side dimension | Optimal calls | Construction |
|---|---|---|
| $`1\le A\le L`$ | $`\Theta(L^2/A)`$ | Batch the comparisons |
| $`L\le A\le n/L`$ | $`\Theta(L)`$ | Use batches of order $`L`$ rows |
| $`n/L\le A\le n`$ | $`\Theta(n/A)`$ | Store a short address |
| $`n\le A`$ | $`\Theta(1)`$ | Use a bounded number of blocks |

Even the all-zero old tree requires these rates. The [upper bound](live-construction.md) covers every tree with $`\log_2 L+O_{\beta,\epsilon}(1)`$ borrowed qubits. This proves optimality of the [simpler circuit](borrowed-scaling.md) at error $`\beta^2/4`$ with zero initialization. The theorem gives no native gate budget. Its constants need not be uniform as the tolerance approaches the threshold.

We prove two necessary inequalities. The first limits how much a query can see of the root and the unknown response. The second limits how much of the marker order a circuit can encode.

```math
\begin{aligned}
q&=\Omega_{\beta,\epsilon}(\min\{L,n/A\}),\\
qA&=\Omega_{\beta,\epsilon}(L^2).
\end{aligned}
```

Opposite single-marker responses give targets $`2\sin\beta`$ apart, so $`q\ge1`$. Taking the maximum gives the four lower bounds. At [equality](endpoint.md#a-family-of-closely-spaced-directions) the fixed difference in overlap vanishes. The estimates below still control how much a nearly optimal circuit can change.

## The error test

Absorb known changes of frame. For a response $`v`$ in old coordinates let $`C_v`$ be the live circuit, $`U=W^T W'_O`$ the desired update and $`J`$ the inclusion with initialized helpers zero. We require $`\|C_vJ-JU\|_{\rm op}\le\epsilon`$, suppressing identity factors on borrowed work. This tests literal phase, leakage and joint return on every input, including entangled inputs. We may choose a different test input for each objective. The physical objective is $`W O_v W^T`$.

Fix $`F(z)=\pi/2+\arctan z`$, $`z_*=z(\beta)`$ and the [maximizing middle half-angle](threshold.md#why-the-maximum-has-one-exceptional-position) $`b`$ at the original step. In particular $`0\lt b^2\lt .004\beta^2/4`$.

## Centers and scales

Take a block of $`N`$ consecutive markers with a common unit anchor $`u`$ orthogonal to them. For the call law take $`N=n`$ on the leftmost path of the zero tree, $`u=x`$, $`g=\beta`$. In the equality proof $`u`$ is tilted and $`.99\beta\le g\le\beta`$. The query root is always $`x`$. Take $`N`$ large. Use $`P_0=\lceil N^{1/8}\rceil`$, $`M_1=\lceil N^{1/3}\rceil`$, $`M_j=2^{j-1}M_1`$ up to the last $`M_s\le N^{2/3}`$. Define

```math
\begin{aligned}
r_j&=s-j+1,\quad a_j=\frac{2r_j}{s(s+1)},\\
w(d)&=\sum_{j=1}^s a_j(1-d/M_j)_+,\\
H&=\sum_{d\ge P_0}w(d)/d.
\end{aligned}
```

Both $`s,H`$ have order $`\ln N`$. Indeed $`w\ge1/2`$ up to $`M_1/2`$ and vanishes from $`M_s`$ onward. The linear taper in each summand will count sliding windows exactly.

Choose $`k`$ uniformly in the middle half of the block, a set of size $`C\asymp N`$. Given $`k`$, choose a middle marker $`m`$ uniformly within distance $`\lfloor P_0/2\rfloor`$ of $`k`$. Draw independent uniform signs $`\sigma_i`$ for all positions. For weak distances $`P_0\le d\lt M_s`$ put

```math
\begin{aligned}
\mu_d&=\sqrt{w(d)/(2dH)},\\
\tau&=\sqrt{1-4b^2/g^2},\\
v_m&=\sigma_m\,2b/g,\\
v_{k\pm d}&=\sigma_{k\pm d}\tau\mu_d.
\end{aligned}
```

The remaining entries of $`v`$ vanish. Thus $`v`$ is unit, with covariance bounded by $`I/C`$ since signs remove cross terms and each translated squared profile has sum one. In old coordinates the objective is $`O_v=I-(x-v)(x-v)^T`$, swapping $`x`$ and $`v`$. The target chain has angles $`\theta_i=g v_i`$ with first rows $`(\cos\theta_i,\sin\theta_i)`$. Moving the middle slot within the gap preserves the order of nonzero angles.

## The phase root

Set $`t_i=\tan(\theta_i/2)`$. Define $`z`$ by $`\sum_i\arctan(t_i^2/z)=F(z)`$ and $`\zeta`$ by

```math
(g^2/4-b^2)/\zeta+\arctan(\tan^2 b/\zeta)=F(\zeta).
```

The [limiting root comparison](endpoint.md#how-little-the-first-input-loses) puts $`\zeta`$ uniformly inside $`[.14\beta^2,.18\beta^2]`$. On this interval a weak summand is $`\theta_i^2/(4z)+O_\beta(\theta_i^4)`$. The maximum weak square is $`O(1/(P_0 H))`$, so monotonicity and the positive lower bound for $`F'`$ give $`z=\zeta+O_\beta(1/(P_0H))`$. At $`g=\beta`$ we have $`\zeta=z_*`$.

## The real test and its profile

Use the [critical-plane identities](endpoint.md#two-anchor-coordinates-with-the-same-sign). Put $`\alpha_i=\arctan(t_i^2/z)`$, $`\phi_i=2\sum_{j\lt i}\alpha_j+\alpha_i-F(z)`$, $`y_i=(t_i/\sqrt z)\cos\alpha_i\,e^{\mathrm i\phi_i}`$. Write

```math
\begin{aligned}
D_y&=\|\operatorname{Im} y\|,\quad P=\operatorname{Im} y/D_y,\\
f&=\operatorname{Re} y/D_y,\\
\rho&=\sqrt z\sin F(z)/D_y,\\
c&=(1-z^2)/(1+z^2),\\
s_z&=2z/(1+z^2),\\
UP&=cP+s_z(f+\rho u),\\
U^TP&=cP-s_z(f-\rho u).
\end{aligned}
```

Here $`P,f`$ live on the markers, $`P_m=0`$ by symmetry, and $`\langle P,UP\rangle =c`$. We have $`2D_y^2=\|y\|^2+z\sin^2 F(z)`$, bounded away from zero for fixed $`\beta`$. The weak entries have the form

```math
P_{k\pm d}=\pm\sigma_{k\pm d}\mu_d h_d .
```

The scalar sequence $`h_d`$ is uniformly bounded and has bounded total variation. Indeed the phase increases on the right, while $`|t_i|/\mu_d`$ and $`\cos\alpha_i`$ there are bounded monotone functions of $`\mu_d`$. Products preserve bounded variation. Also $`|(UP)_i|\le C_\beta|P_i|`$ on weak positions since $`|\phi_i|\ge\alpha_m`$ there and $`|\phi_i|\le F(z)\lt 1.58`$. As with $`v`$, $`\mathbb E PP^T\preceq I/C`$.

## A bounded odd convolution

The matrix $`K_{ik}=h_{|i-k|}/(i-k)`$, set to zero outside the weak band, has norm $`O_\beta(1)`$, also on any row and column restrictions. The same holds with $`w(|i-k|)`$ included. First bound $`\sum_{d=p}^q\sin(d\theta)/d`$ uniformly over positive integer intervals. For $`0\lt \theta\le\pi`$ the portion up to $`1/\theta`$ costs at most one. On the remainder, partial sums of exponentials have modulus at most $`\pi/\theta`$. Summation by parts gives a bound of $`\pi`$. Use oddness for negative frequencies. A second summation by parts against $`h_d`$ or $`h_dw(d)`$ bounds the multiplier. Integrating squared Fourier polynomials of zero-extended vectors proves the claim, also for Hilbert-space-valued entries.

## Averaging the baseline

From here on use $`\langle X,Y\rangle =B^{-1}\operatorname{Tr}(X^\dagger Y)`$ for matching maps. Divide squared Frobenius norms by $`B`$ even for rectangular blocks with $`AB`$ columns. A ket denotes its tensor product with $`I_B`$ when viewed as a map. Covariances such as $`\mathbb E PP^T`$ use the original real vectors. Write $`V`$ for the identity-query circuit. Sign averaging $`\langle VJP,J(UP-cP)\rangle`$ retains a weak diagonal against a translated profile. Its entries are $`P_i(UP-cP)_i`$. They sum to zero by $`\langle P,UP\rangle=c`$ and their absolute sum is at most one by Cauchy–Schwarz. The coefficients from $`V`$ are normalized traces of diagonal blocks of $`J^\dagger VJ`$ and have modulus at most one. Shifting a center average by at most $`M_s`$ costs at most $`2M_s/C`$. Hence this expected inner product is $`O(N^{-1/3})`$.

## Remove all root projections at once

Let $`V_t`$ be the identity-query prefix just before slot $`t`$, in its port coordinates. Let $`E_i`$ embed the side space of dimension $`AB`$ at port ket $`i`$. Write $`\Pi`$ for the orthogonal projection, inside the block marker space tensored with the borrowed space, onto the common kernel of $`E_x^\dagger V_tJ`$ for $`1\le t\le q`$. Its codimension there is at most $`qAB`$. One $`AB`$-dimensional side space is exposed by each root projection. The covariance bound gives

```math
\mathbb E\|(I-\Pi)P\|^2\le qA/C.
```

The squared loss is the trace of the excluded projection against $`\mathbb E PP^T\otimes I_B`$, divided by $`B`$. We charge this loss once, before telescoping. Every identity prefix now has zero root amplitude on $`J\Pi P`$.

## The projection onto the unknown response

Let $`I_i`$ embed the borrowed space at input marker $`i`$. Put $`L_{ji}=E_j^\dagger V_tJ\Pi I_i`$, so $`\sum_j\|L_{ji}\|^2\le1`$. We bound $`E_v^\dagger V_tJ\Pi P=\sum_{j,i}v_j P_i L_{ji}`$ in root mean square. Write $`W_k`$ for the weak positions.

- For $`j=m`$, signs give the sum of $`|v_m P_i|^2\|L_{mi}\|^2`$. Averaging the middle slot costs at most $`1/P_0`$ by the column bound.
- For distinct weak positions, products of signs are orthogonal apart from reversed pairs. The second moment is at most $`2\max_{j\in W_k}|v_j|^2`$ by the same column bound.
- The weak diagonal is $`\tau/(2H)`$ times the [odd convolution](#a-bounded-odd-convolution) with the weight $`w`$, up to orientation, applied to $`L_{ii}`$. The sum of their squared norms is at most $`N`$. Averaging over $`C`$ centers gives second moment $`O_\beta(H^{-2})`$.

The difference from identity of each enabled query is bounded on a vector by $`\sqrt2`$ times the sum of its root and response projections. Telescope using identity prefixes and actual suffixes. Returning to $`P`$ costs at most twice its projection loss. Thus

```math
\begin{aligned}
\big(\mathbb E\|(C_v-V)JP\|^2\big)^{1/2}\\
{}\le C_\beta q/H+2\sqrt{qA/C}.
\end{aligned}
```

For $`g=\beta`$ the required real overlap with $`JUP`$ is at least $`1-\epsilon^2/2`$. The baseline is at most $`c+O(N^{-1/3})`$. Their limiting difference is $`(\epsilon_*^2-\epsilon^2)/2\gt 0`$. With $`N=n`$ this proves $`q=\Omega_{\beta,\epsilon}(\min\{L,n/A\})`$.

## A low-rank matrix from a nonlinear circuit

For the second lower bound assume $`q\ge1`$, $`qA\le 10(\log_2 N)^2`$. Larger products already suffice. Use the adjoint difference on the desired output and define the real gain

```math
\begin{aligned}
Y&=J^\dagger(C_v^\dagger-V^\dagger)JUP,\\
G&=\mathbb E\operatorname{Re}\langle P,Y\rangle\\
&=\mathbb E\operatorname{Re}\langle JUP,(C_v-V)JP\rangle.
\end{aligned}
```

Here we use $`P`$ directly, without the common kernel projection. Taking adjoints in the original telescoping sum gives

```math
\begin{aligned}
Y&=\sum_{t=1}^q J^\dagger V_t^\dagger(E_v-E_x)G_t,\\
\|G_t\|_{\rm op}&\le\sqrt2 .
\end{aligned}
```

Indeed the difference of a call from identity factors as $`(E_v-E_x)`$ times the enabling projector times $`(E_x-E_v)^\dagger`$. Everything on its right in the adjointed expansion enters $`G_t`$, an $`AB`$ by $`B`$ matrix allowed to depend on all signs and the location of the middle.

Set $`D_{t,ij}=I_i^\dagger J^\dagger V_t^\dagger E_j`$. Use all block rows and centers for $`R`$, and only weak rows for $`Y_{ik}`$. Define

```math
\begin{aligned}
R_{ik}&=\tau\sum_t D_{t,ii}\mathbb E[G_t\mid k],\\
Y_{ik}&=\mathbb E[\sigma_i I_i^\dagger Y\mid k].
\end{aligned}
```

The block matrix $`R`$ has rank at most $`qAB`$ since each term factors through $`AB`$ coordinates. Each block of $`R`$ has norm at most $`\sqrt2q`$. For $`i\in W_k`$ the term matched to $`v_i`$ is exactly $`\mu_{|i-k|}R_{ik}`$ since $`\sigma_i^2=1`$. The matrix $`R`$ uses the same conditional mean even on rows outside $`W_k`$. This extends it to a rectangle without imposing a band mask that could raise its rank.

## Discard the unmatched terms

Use the norm from summing normalized squares over weak rows and averaging over centers. At one call, fix $`k,m`$ and put $`G_{ij}'=\mathbb E_\sigma[\sigma_i\sigma_jG_t]`$. For each $`i`$, $`\sum_jD_{t,ij}D_{t,ij}^\dagger\preceq I`$. Thus the off-diagonal weak sum has squared norm at most

```math
\max_{j\in W_k}|v_j|^2\sum_{i\ne j}\|G_{ij}'\|^2\le4\max_{j\in W_k}|v_j|^2
```

by orthogonality of sign products up to reversal. For the middle let $`K_0=2\lfloor P_0/2\rfloor+1`$ and apply the row contraction to $`\sum_m D_{t,im}G'_{im}/K_0`$, using the appropriate conditional matrix for each $`m`$. For fixed $`m`$, $`\sum_i\|G'_{im}\|^2\le2`$ over weak $`i`$. Thus, omitting the scalar $`2b/g\le1`$,

```math
\begin{aligned}
\sum_i\left\|K_0^{-1}\sum_m D_{t,im}G'_{im}\right\|^2\\
{}\le K_0^{-2}\sum_{i,m}\|G'_{im}\|^2\le 2/K_0.
\end{aligned}
```

For the root use $`\sum_i\|D_{t,ix}\|^2\le A`$ and $`\|G_t\|_{\rm op}\le\sqrt2`$. Each $`i`$ occurs for at most $`2M_s`$ centers, so the squared cost is at most $`4AM_s/C`$.

## A rank estimate that retains small gains

In the preceding norm the total mismatch is $`O(q(P_0^{-1/2}+\sqrt{AM_s/N}))`$, smaller than $`H^{-b'}`$ for any fixed $`b'\gt 0`$ eventually. With $`d=|i-k|`$ and $`\operatorname{tr}_B=\operatorname{Tr}/B`$, put

```math
\mathcal B=\frac1C\sum_k\sum_{i\in W_k}\mu_d^2\|R_{ik}\|^2 .
```

By Jensen and unitarity,

```math
\begin{aligned}
\sqrt{\mathcal B}
&\le\Big(\mathbb E_k\sum_{i\in W_k}\|Y_{ik}\|^2\Big)^{1/2}\\
&\quad+o(H^{-4})\le2+o(1).
\end{aligned}
```

The input $`P`$ uses only first powers of the signs. Its pairing with $`Y`$ therefore depends only on the blocks $`Y_{ik}`$. Replacing them by $`\mu_d R_{ik}`$ costs $`o(H^{-4})`$ since $`P`$ is unit. Using $`\mu_d^2=w(d)/(2dH)`$ gives

```math
\begin{aligned}
G&=\frac1{2H}\sum_j a_j T_j+o(H^{-4}),\\
T_j&=\frac1C\sum_{i,k}(1-d/M_j)_+K_{ik}\\
&\qquad{}\cdot\operatorname{Re}\operatorname{tr}_B R_{ik}.
\end{aligned}
```

## Slide a window over rows and columns

For $`M=M_j`$ set $`E_j'=(CM)^{-1}\sum_{i,k}(1-d/M)_+\|R_{ik}\|^2`$, including distances below $`P_0`$. In one length-$`M`$ integer interval, restrict both indices to it. The absolute trace pairing divided by $`B`$ is at most

```math
C_\beta\sqrt{qA}\left(\sum_{i,k\ {\rm inside}}\|R_{ik}\|^2\right)^{1/2}.
```

Indeed $`K\otimes I_B`$ has bounded operator norm and the nuclear norm of the restricted $`R`$ is at most $`\sqrt{qAB}`$ times its ordinary Frobenius norm. Sum over all sliding intervals meeting the block, at most $`2N`$ of them. Each pair occurs $`(M-d)_+`$ times. Cauchy–Schwarz and division by $`CM`$ give $`|T_j|\le C_\beta\sqrt{qA E_j'}`$.

Set $`b_j=(r_j/s)^2`$. Then

```math
\begin{aligned}
\sum_j b_j E_j'&\le 32H\mathcal B+O(q^2P_0/M_1),\\
\sum_j a_j^2/b_j&\le4/s.
\end{aligned}
```

For $`d\ge P_0`$ let $`j`$ be the first index with $`M_j\gt d`$, ignoring pairs beyond all windows. If $`j\lt s`$, later windows give $`w(d)\ge r_j(r_j-1)/(2s(s+1))\ge b_j/8`$ since their tapers are at least $`1/2`$. Also $`\sum_{\ell\ge j} b_\ell/M_\ell\le2b_j/M_j`$. If $`j=s`$, keep the final taper on both sides and use $`b_s\le a_s`$. This bounds the combined coefficient by $`16w(d)/d`$. For $`d\lt P_0`$ there are at most $`2P_0`$ rows per center, each block has squared norm at most $`2q^2`$ and $`\sum_j b_j/M_j\le2/M_1`$.

Apply Cauchy–Schwarz to the sum of $`(a_j/\sqrt{b_j})(\sqrt{b_j}T_j)`$. Since $`H\asymp s`$, this gives

```math
|G|\le C_\beta\sqrt{qA\mathcal B}/H+o(H^{-3}).
```

 At fixed subthreshold error the baseline estimate gives $`G`$ bounded away from zero, so $`qA=\Omega_{\beta,\epsilon}(L^2)`$. Together with the [root and response bound](#the-projection-onto-the-unknown-response) and $`q\ge1`$, this proves the lower half of the call law. The [construction](live-construction.md) matches it in each range.
