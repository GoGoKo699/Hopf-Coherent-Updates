# Why both budgets cannot stay fixed at the threshold

[Live threshold](threshold.md) · [Initialization](initialization.md) · [Science guide](README.md) · [Finite checks](../verification/verify_endpoint.py)

With zero initialized helpers, bounded calls can attain every fixed tolerance above the [infimum](threshold.md#the-sharp-infimum). **They cannot attain the infimum itself.** The same holds for any fixed number of initialized helpers.

**Theorem.** Fix $`0\lt\beta\le1/8`$ in the [real ordinary update](model.md#the-update). Let $`q`$ cap objective calls and let $`a`$ count initialized helpers beyond the input. Put $`\theta_\beta=\pi\tan(\pi\beta^2/8)`$. To reach $`\epsilon_* = d(z(\beta))`$ on every old tree of depth $`n`$, any family must satisfy

```math
\liminf_{n\to\infty}
\frac{q(n)\,2^{a(n)}}{\log_2\log_2 n}\ge\frac{\ln 2}{\theta_\beta}.
```

Every fixed pair of budgets leaves a [positive asymptotic gap](#consequences-for-resource-budgets), even with unlimited borrowed space. At step $`1/8`$ the coefficient is about **35.96**. For [uniform slack](#a-uniform-tolerance-above-the-threshold) the corresponding coefficient is half as large. The [full tradeoff](endpoint-tradeoff.md) matches both orders for every helper budget, including [zero initialization](endpoint-rate.md) and [bounded calls](endpoint-helpers.md).

**Idea.** The [middle-marker input](threshold.md#a-hard-input-with-a-middle-marker) on an all-zero tree reaches the threshold in the limit. We insert small known rotations. Each tilts the incoming direction for a long block of splits. We first space the tilts geometrically for a gap at every fixed budget, then [sample them more densely](#a-family-of-closely-spaced-directions) for the asymptotic constants. In the latter argument the circuit must gain enough overlap to compensate for the tilt. A [rank estimate](live-law.md#slide-a-window-over-rows-and-columns) bounds this gain. The loss in the first input's squared error bound is quadratic in the tilt. A second input, almost invisible to the same queries, produces an interference term large enough to cover that loss.

## One tree with many incoming directions

Use the [live circuit model](threshold.md#the-sharp-infimum). The circuit and controls can depend on the whole old tree, and are fixed before the objective is chosen. Allow arbitrary known unitaries and enabling projectors outside the query port, with no measurements, resets or extra purity.

Put $`x=|0^n\rangle`$, $`K=4(q2^a+1)`$ and take the largest integer $`m`$ with $`K(1+2^{m+1})\le n`$. We only need large $`m`$ with $`a\le m/2`$. On the leftmost path, for each $`j=1,\ldots,K`$ in order, insert a rotation at input marker $`w_j`$ with positive cosine and sine $`\delta_j=(\beta/16)2^{j-K}`$. Follow it by a block of $`2^{m+1}`$ zero angles. All other old angles vanish.

Write $`A_k=\prod_{j\le k}\sqrt{1-\delta_j^2}`$ for the amplitude entering block $`k`$. Pull its left anchor back through the old prefix. Each new rotation multiplies the preceding direction by its cosine and subtracts $`\delta_k w_k`$. Hence

```math
\begin{aligned}
u_k&=A_k x-\sum_{j\le k}\delta_j(A_k/A_j)w_j,\\
1-A_k^2&\le\sum_{j\le k}\delta_j^2\le\tfrac43\delta_k^2 .
\end{aligned}
```

For a real unit vector $`v`$ supported on one of the blocks, choose physical objective $`O=W O_v W^T`$, where $`W`$ is the old frame and

```math
O_v=I-(x-v)(x-v)^T,\qquad O_vx=v .
```

Absorb the known conjugations at each query and apply $`W^T`$ at the output. Only the selected block changes. Cancel the old suffix and conjugate the changed rotations by their common old prefix. The target $`U=W^TW'_O`$ is the [ordered chain](chain.md#exact-factorization) between $`u_k`$ and the active markers $`m_i`$, with first rows $`(\cos\theta_i,\sin\theta_i)`$ for $`\theta_i=g v_i`$, $`g=\beta A_k`$. This sign includes the negative gradient step. The orthogonal complement is fixed.

## A second input that misses the root

Write $`C_v`$ for the circuit in old coordinates. Let $`B`$ be the borrowed dimension and $`J`$ append the zeros. For maps with $`B`$ columns use the norm from the inner product $`\langle X,Y\rangle=B^{-1}\operatorname{Tr}(X^\dagger Y)`$. A data ket $`p`$ also denotes the map $`\xi\mapsto p\otimes\xi`$. Suppress tensor identities. This is the [purified borrowed test](initialization.md#averaging-the-identity-prefixes). Joint operator error at most $`\epsilon`$ implies

```math
\|C_v JX-JUX\|\le\epsilon\|X\|
```

for every such map, including leakage. The columns may mix borrowed labels arbitrarily.

Replace the queries by identities. Write $`V_t`$ for each known prefix just before slot $`t`$ in its port coordinates and $`V`$ for the final unitary. Inside the span of the $`w_j`$ tensored with the borrowed space, project by $`\Pi`$ onto the common kernel of

```math
\begin{aligned}
&(\langle x|\otimes I_{2^a B})V_tJ\quad(1\le t\le q),\\
&(\langle x|\otimes I_B)J^\dagger VJ .
\end{aligned}
```

The final constraint uses only the output with the helpers returned to zero. The codimension in this $`KB`$-dimensional space is at most $`(q2^a+1)B`$. Taking the normalized trace gives $`\sum_j\|(I-\Pi)w_j\|^2\le K/4`$. Thus some $`k`$ satisfies

```math
\begin{aligned}
 Z&=\Pi w_k,\qquad \|Z-w_k\|\le\tfrac12,\\
 \|Z\|&\le1,\qquad\|Z\|_{\rm op}\le1.
\end{aligned}
```

Use this block throughout. Set $`u=u_k`$, $`\delta=\delta_k`$ and $`D=\|u-A_kx\|\le1.16\delta`$. Both $`Z`$ and $`w_k`$ are orthogonal to $`x`$, and the coefficient of $`w_k`$ in $`u`$ is $`-\delta`$. Therefore

```math
\gamma=\operatorname{Re}\langle u,Z\rangle
\le-\delta+D/2\le-0.40\delta .
```

For fixed $`\beta`$ the tree depends only on the budgets and depth. The choice of $`k,Z`$ uses the identity circuit. Only now do we vary the reflection and the first input.

## How little the first input loses

Fix the maximizing middle half-angle $`b`$ at the original step $`\beta`$. Use $`h=\beta^2/4`$, $`z_*=z(\beta)`$, $`F(z)=\pi/2+\arctan z`$ and $`d(z)=2z/\sqrt{1+z^2}`$. The [scalar estimates](threshold.md#why-the-maximum-has-one-exceptional-position) give

```math
\begin{aligned}
0.158\beta^2&\lt z_*\lt0.16\beta^2,\qquad
\epsilon_*\lt0.32\beta^2,\\
b^2&\le2.1z_*^2\lt0.004h .
\end{aligned}
```

Keep $`b`$ fixed when $`g=\beta A_k`$ decreases. Put $`H=g^2/4-b^2\gt0.24\beta^2`$. Use $`M`$ weak markers, half before and half after the middle. Their half-angle magnitudes are $`\sqrt{H/M}`$ and the middle one is $`b`$. Give the angles independent uniform signs $`\sigma_i`$. Then $`v_i=\theta_i/g`$ gives a unit vector. The finite phase root $`z_M`$ solves

```math
\begin{aligned}
 F(z_M)={}&M\arctan\frac{\tan^2\sqrt{H/M}}{z_M}\\
 &+\arctan\frac{\tan^2 b}{z_M}.
\end{aligned}
```

Let $`\zeta`$ solve the limiting equation with first term $`H/\zeta`$. Set $`\lambda=H/(h-b^2)`$. At $`\lambda z_*`$ the limiting first term equals the original weak term at $`z_*`$, the middle term can only increase and $`F`$ can only decrease. Monotonicity gives $`\lambda z_*\le\zeta\le z_*`$. Since $`d(\lambda z_*)\ge\lambda d(z_*)`$ and

```math
1-\lambda=\frac{1-A_k^2}{1-b^2/h}
\le\frac{4\delta^2}{3(1-0.004)},
```

we have $`d(\zeta)^2\ge\epsilon_*^2(1-3\delta^2)`$. On $`[0.15\beta^2,0.17\beta^2]`$ the first term converges uniformly with error $`O_\beta(1/M)`$ by Taylor expansion. The limiting roots stay uniformly inside this interval and $`F'`$ is bounded below. Thus $`z_M=\zeta+O_\beta(1/M)`$ and

```math
d(z_M)^2\ge\epsilon_*^2(1-3\delta^2)-O_\beta(1/M).
```

## Two anchor coordinates with the same sign

Use the [finite phase identities](chain.md#phase-and-critical-plane) at $`z=z_M`$. Denote the complex phase vector there by $`y`$ to distinguish it from the anchor $`u`$. With $`t_i=\tan(\theta_i/2)`$, $`r=t/\sqrt z`$, $`\alpha_i=\arctan r_i^2`$ and $`\Phi=\sum_i\alpha_i=F(z)`$, they give

```math
\begin{aligned}
\phi_i&=2\sum_{j\lt i}\alpha_j+\alpha_i-\Phi,\\
y_i&=r_i\cos\alpha_i\,e^{\mathrm i\phi_i},\\
r^Ty&=\sin\Phi,\qquad \mathrm i Sy=(I+tt^T)y .
\end{aligned}
```

Here $`S_{ij}=\operatorname{sgn}(i-j)r_i r_j`$. Since $`y^TSy=0`$ and $`t^Ty`$ is real,

```math
\begin{aligned}
N^2&=\|\operatorname{Im}y\|^2\\
&=\|\operatorname{Re}y\|^2+z\sin^2\Phi\gt0 .
\end{aligned}
```

Define

```math
\begin{aligned}
P&=\operatorname{Im}y/N,\quad f=\operatorname{Re}y/N,\\
\rho&=t^Tf=\sqrt z\sin\Phi/N,\\
c&=(1-z^2)/(1+z^2),\quad s=2z/(1+z^2).
\end{aligned}
```

The middle entry of $`P`$ vanishes by symmetry. We also have $`P\perp f`$ and $`t^TP=0`$. Substituting $`-SP=f+\rho t`$ and $`Sf=P`$ in the [exact chain factorization](chain.md#exact-factorization) yields

```math
\begin{aligned}
UP&=cP+s(f+\rho u),\\
U^TP&=cP-s(f-\rho u).
\end{aligned}
```

Both anchor coordinates equal $`s\rho`$. Thus for $`T=U-I`$,

```math
\begin{aligned}
\|TP\|^2&=d(z)^2,\\
\langle TP,Tu\rangle
&=-\langle UP,u\rangle-\langle P,Uu\rangle\\
&=-2s\rho .
\end{aligned}
```

For large $`M`$, $`0.15\beta^2\le z\lt0.003`$. We have $`N^2\le\sum_i r_i^2\le h/(z\cos^2(1/16))\lt1.68`$. Using $`\sin\Phi=1/\sqrt{1+z^2}`$ gives $`c\gt0.99`$ and $`s\rho\gt0.08\beta^3`$.

## Why both inputs evade the queries

Number the selected block's slots from one. Use its $`2^m`$ even slots as possible weak positions. Choose a uniform level $`\ell=0,\ldots,L-1`$ with $`L=\lfloor m/2\rfloor`$, then a uniform dyadic interval of $`M=2^{m-\ell}`$ even slots there. Use the odd slot between its halves as the middle. Now draw the signs. In particular

```math
\begin{aligned}
M&\ge 2^{m/2},\qquad 2^a\mathbb E(1/M)\le 1/L,\\
\|\mathbb E\,vv^T\|_{\rm op}&\le 1/L .
\end{aligned}
```

The first line uses $`a\le m/2`$ and $`\mathbb E(1/M)=(2^L-1)/(L2^m)`$. For the second, signs remove off-diagonals. Each even position has expected squared weight at most $`2^{-m}`$. Each possible middle divides a unique dyadic interval, so it occurs with probability at most $`1/L`$.

On weak positions write $`P_i=\sigma_i F_i/\sqrt M`$ and $`(UP)_i=\sigma_i G_i/\sqrt M`$. These profiles are bounded with adjacent differences $`O_\beta(1/M)`$ within each half. Indeed the phase increments there have that order, $`\sqrt M|r_i|`$ stays bounded and $`N`$ is bounded below for fixed $`\beta`$. The profile $`F_i`$ has mean zero by antisymmetry.

For $`P`$, apply the [identity-prefix estimates](threshold.md#what-fixed-query-prefixes-can-detect) on these levels. The sums of squared block norms in each row are at most $`2^a`$ even with routing. The column sums of squared norms equal one. Thus the root and middle projections of $`V_tJP`$ have second moments $`O_\beta(2^a\mathbb E(1/M))`$. In the weak projection onto $`v`$, pairing equal or reversed off-diagonal indices costs $`O_\beta(\mathbb E(1/M))`$ in second moment. The weighted dyadic estimate applied to $`F_i`$ bounds the diagonal by $`O_\beta(1/L)`$ in second moment.

For $`Z`$ the root projection vanishes exactly at each identity prefix. Its mean squared projection onto $`v`$ is at most $`1/L`$ by the covariance bound, since $`V_tJZ`$ is fixed. Restoring a call costs at most $`\sqrt2`$ times the sum of the two projection norms, even with an enable. Telescope with identity prefixes and actual suffixes, using the same random draw for all calls. For $`X=P,Z`$ this gives

```math
\big(\mathbb E\|(C_v-V)JX\|^2\big)^{1/2}
=O_\beta(q/\sqrt L).
```

## The interference term

Write $`L_0=VJ-J`$, $`D_X=VJX-JUX`$ and $`R^2=\mathbb E\|L_0P\|^2`$. Retain the cost of moving $`P`$. Expanding the squares gives

```math
\begin{aligned}
\|D_P\|^2={}&d(z_M)^2+c\|L_0P\|^2\\
&-2\operatorname{Re}\langle VJP,J(UP-cP)\rangle .
\end{aligned}
```

Signs remove the anchor, middle and off-diagonals from the last term in expectation. The remaining diagonal has entries $`\langle VJm_i,Jm_i\rangle`$ of modulus at most one and weights $`F_i(G_i-cF_i)`$ of mean zero because $`\langle P,UP\rangle=c`$. These weights meet the same dyadic bounds. Consequently

```math
\begin{aligned}
\mathbb E\|D_P\|^2\ge{}&
\epsilon_*^2(1-3\delta^2)+0.99R^2\\
&-O_\beta(1/\sqrt L).
\end{aligned}
```

Assume $`\epsilon\le0.01`$. The allowed objective $`O=I`$ gives no update, hence $`\|L_0\|_{\rm op}\le\epsilon`$. The final kernel constraint gives $`\langle Jx,L_0 Z\rangle=0`$, so $`|\langle Ju,L_0 Z\rangle|\le D\epsilon`$. This is where the extra output constraint saves a factor of the tilt.

Since $`Z`$ is supported on the old rotation markers, $`TZ=(Tu\otimes I_B)Y`$ with $`Y=(\langle u|\otimes I_B)Z`$. Replacing $`u`$ by $`u-A_k x`$ in $`Y`$ leaves it unchanged. Hence $`\|Y\|\le D`$ and $`\operatorname{Re}\operatorname{Tr}(Y)/B=\gamma`$. Moreover $`\|Tu\|^2=2(1-\prod_i\cos\theta_i)\le g^2`$ by summing the cosine losses.

Set $`\mu=\mathbb E(s\rho)\ge0.08\beta^3`$. Sign averaging gives $`\mathbb E P=0`$ and $`\mathbb E TP=\mu u`$. The target cross term $`\mathbb E\operatorname{Re}\langle TP,TZ\rangle`$ equals $`-2\mu\gamma`$. Expanding both errors as $`D_X=L_0X-JTX`$ gives $`\mathbb E\langle L_0P,L_0Z\rangle=0`$. Bound the other two pairings by $`\mu D\epsilon`$ and $`RgD`$, the latter by Cauchy–Schwarz. Thus

```math
\begin{aligned}
\mathbb E\operatorname{Re}\langle D_P,D_Z\rangle
&\ge -2\mu\gamma-\mu D\epsilon-RgD\\
&\ge 0.78\mu\delta-1.16 R\beta\delta .
\end{aligned}
```

Test $`P+\delta Z`$, of squared norm at most $`1+\delta^2`$ by disjoint support. The input can depend on the reflection because the guarantee covers every input for each objective. By the query estimate and bounded norms, replacing $`C_v`$ by $`V`$ in the expected squared error costs $`O_\beta(q/\sqrt L)`$. Drop the nonnegative term $`\delta^2\mathbb E\|D_Z\|^2`$ to get

```math
\begin{aligned}
\epsilon^2(1+\delta^2)
&\ge\epsilon_*^2(1-3\delta^2)+1.56\mu\delta^2\\
&\quad+0.99R^2-2.32 R\beta\delta^2\\
&\quad-O_\beta((q+1)/\sqrt L).
\end{aligned}
```

Completing the square in $`R`$ costs at most $`1.37\beta^2\delta^4`$. Subtract $`\epsilon_*^2(1+\delta^2)`$. Since $`\delta\le\beta/16`$ and $`\beta\le1/8`$, the remaining coefficient of $`\delta^2`$ is at least

```math
\begin{aligned}
&1.56(0.08)\beta^3-4(0.32)^2\beta^4-1.37\beta^2\delta^2\\
&\qquad\gt0.07\beta^3 .
\end{aligned}
```

After division by $`1+\delta^2`$ we obtain the uniform estimate

```math
\epsilon^2\ge\epsilon_*^2+0.03\beta^3\delta^2
-C_\beta(q+1)/\sqrt L .
```

## Consequences for resource budgets

**Fixed calls and initialization.** Let $`E_n(q,a)`$ be the infimum worst-case error over compilers with these caps and arbitrary finite borrowed space. For any selected block $`\delta\ge(\beta/16)2^{1-K}`$. Taking the lower limit at fixed budgets therefore gives

```math
\begin{aligned}
\liminf_{n\to\infty} E_n(q,a)^2
&\ge\epsilon_*^2+\frac{0.03\beta^5}{256}\,4^{1-K},\\
K&=4(q2^a+1).
\end{aligned}
```

Errors above $`0.01`$ satisfy the bound trivially. Thus even $`\epsilon_*+o(1)`$ is impossible with fixed budgets. For tolerance $`\epsilon_*+\nu`$ uniform in depth, caps depending on the slack must satisfy $`q2^a=\Omega_\beta(\log(1/\nu))`$ as $`\nu\downarrow0`$.

## A family of closely spaced directions

Now let the error be at most $`\epsilon_*+\nu`$ on every old tree of depth $`n`$. Use $`\nu=0`$ for equality. For the uniform-slack result, the budgets depend on $`\nu`$ and we take $`n`$ as large as needed. Write $`A=2^a`$ at the chosen budget. Zero calls fail already on the all-zero tree, since opposite responses on one path marker give targets separated by $`2\sin\beta\gt 2(\epsilon_*+\nu)`$ for small $`\nu`$. Write $`r=qA+1`$. The fixed-budget gap forces $`r\to\infty`$ as $`n\to\infty`$ at equality or $`\nu\downarrow0`$ with uniform budgets, since $`q\ge1`$. At equality it suffices to consider subsequences with $`r=O_\beta(\log\log n)`$. Set $`K=r^2`$, fix $`d_0\gt\theta_\beta`$, take $`\theta=d_0/r`$ and

```math
\begin{aligned}
s_0&=0,\quad s_k=r^{-1}e^{\theta(k-K)},\\
A_k&=(1+s_k^2)^{-1/2},\\
\delta_k&=A_k\sqrt{s_k^2-s_{k-1}^2}\quad(1\le k\le K).
\end{aligned}
```

Use these old sines on the leftmost path, each followed by a block of $`N=\lfloor n/K\rfloor-1`$ zero angles. Set all other angles to zero. Since $`\sqrt{1-\delta_k^2}=A_k/A_{k-1}`$, the incoming amplitude is $`A_k`$. Write $`D_k=A_ks_k`$. The pulled-back anchor is $`u_k=A_kx-D_k d_k`$, where

```math
\begin{aligned}
d_k&=s_k^{-1}\sum_{j\le k}\sqrt{s_j^2-s_{j-1}^2}\,w_j, \\
 \Gamma_{ij}&=\langle d_i,d_j\rangle=e^{-\theta|i-j|}.
\end{aligned}
```

Here $`w_j`$ are the old rotation markers. The inner product for $`i\le j`$ telescopes to $`s_i/s_j`$, so this Gram matrix is exact. Let $`\Pi'`$ be **any** orthogonal projector of codimension at most $`rB`$ on $`\operatorname{span}\{w_1,\ldots,w_K\}\otimes\mathbb C^B`$. Call this the old marker space. It excludes all markers inside the blocks. For $`p_k=\|\Pi' d_k\|^2`$ in normalized Hilbert–Schmidt norm, its codimension bound $`rB`$ gives

```math
\frac1K\sum_k p_k\ \ge\ \frac1K\sum_{j\gt r}\lambda_j(\Gamma).
```

Projecting out $`rB`$ directions removes at most the sum of the largest $`rB`$ eigenvalues, by expanding the trace in an eigenbasis. Each descending Gram eigenvalue occurs $`B`$ times in $`(\sum_k d_k d_k^T)\otimes I_B`$.

## How much survives the projection?

By multiplication, $`\Gamma^{-1}`$ is tridiagonal with off-diagonal $`-1/(2\sinh\theta)`$, diagonal $`\coth\theta`$ and endpoint diagonals $`1/(1-e^{-2\theta})`$. Raising the endpoints to $`\coth\theta`$ gives a matrix with sine eigenvectors. This increases the inverse in positive order. Inverting gives

```math
\lambda_j(\Gamma)\ge\frac{\sinh\theta}{\cosh\theta-\cos(\pi j/(K+1))}.
```

Sum first over $`r\lt j\le Tr`$ for fixed $`T\gt 1`$. After division by $`K`$ the bound is a Riemann sum in $`j/r`$ by uniform Taylor expansion. Letting $`T\to\infty`$ gives

```math
\begin{aligned}
\liminf_{r\to\infty}K^{-1}\sum_k p_k\\
{}\ge\int_1^\infty\frac{2d_0\,dt}{d_0^2+\pi^2t^2} \\
{}=\frac2\pi\arctan(d_0/\pi)\gt h=\beta^2/4 .
\end{aligned}
```

The last inequality is precisely the choice $`d_0\gt\theta_\beta`$. The projector can depend on the circuit. In particular, it need not be the common kernel projector itself.

## Project after accounting for the baseline circuit

Use the notation of the [call law](live-law.md#averaging-the-baseline). Write $`V`$ for the identity-query circuit, $`V_t`$ for its prefix and $`E_x`$ for the side-space embedding at the query root. Map norms divide the Frobenius norm by $`\sqrt B`$, with operator norms marked explicitly.

Let $`\mathcal N`$ be the joint kernel in the old marker space of the $`q`$ prefix root projections $`E_x^\dagger V_tJ`$ and the clean output root projection $`(\langle x|\otimes I_B)J^\dagger VJ`$. Its codimension is at most $`rB`$. Put $`L_0=VJ-J`$, $`Q`$ the compression of $`J^\dagger VJ`$ to that marker space and $`M=(I+Q)/2`$. The identity objective leaves the target unchanged, so $`\|L_0\|_{\rm op}\le\epsilon_*+\nu`$ with $`\nu=0`$ for equality. For inputs in the old marker space,

```math
\|MZ\|^2\ge\|Z\|^2-\tfrac12\|L_0 Z\|^2.
```

Expand $`M=I+(Q-I)/2`$ and use unitarity of $`V`$. In particular $`M`$ is invertible with inverse norm below two for small $`\nu`$.

Project by $`\Pi'`$ onto $`M\mathcal N`$. Choose $`p_0`$ strictly between $`h`$ and the Gram lower limit bound. Some block has $`p=\|\Pi'd_i\|^2\ge p_0`$. Write $`d=d_i`$ (keeping $`d(z)`$ for the scalar threshold function), $`\delta=A_i s_i`$ and $`u=\sqrt{1-\delta^2}\,x-\delta d`$. Take

```math
\begin{aligned}
Z&=M^{-1}\Pi'd/\sqrt p,\\
\operatorname{Re}\langle d,MZ\rangle&=\sqrt p,\\
\epsilon_*^2\|Z\|^2-\|L_0Z\|^2&\le\epsilon_*^2 .
\end{aligned}
```

Here $`Z\in\mathcal N`$, $`\|Z\|\le2`$ and $`\|MZ\|=1`$. In the normalized map norm $`\|Z\|^2\le1+\|L_0Z\|^2/2`$. Retaining the cost of moving $`Z`$ lets us use the full projected overlap in the mixed term.

## The exact loss of the first input

Use the [reciprocal-distance profile](live-law.md#centers-and-scales) inside this block with $`g=\beta\sqrt{1-\delta^2}`$. The physical objective is $`W O_v W^T`$. The target changes only in this chain. Write $`t_b=\tan^2 b`$. As $`\delta\to0`$, $`D_y\to D_*`$ and $`s_z\rho\to\mu_*`$ with

```math
\begin{aligned}
2D_*^2&=\frac{h-b^2}{z_*}+\frac{t_b z_*}{z_*^2+t_b^2}+\frac{z_*}{1+z_*^2},\\
\mu_*&=\frac{2z_*^{3/2}}{D_*(1+z_*^2)^{3/2}} .
\end{aligned}
```

Use the [normalization of $`y`$](live-law.md#the-real-test-and-its-profile) and sum weak contributions to first order. The derivative in $`z`$ of the left side minus the right side of the [limiting equation](live-law.md#the-phase-root) is $`-2D_*^2/z_*`$ at zero tilt. Differentiating that equation in $`\delta^2`$ at zero gives $`\zeta'(0)=-h/(2D_*^2)`$. Thus

```math
\begin{aligned}
d(z)^2&=\epsilon_*^2-\Lambda\delta^2\\
&\quad+O_\beta(\delta^4+1/(P_0H)),\\
\Lambda&=\frac{4hz_*}{D_*^2(1+z_*^2)^2},\\
\frac{\epsilon_*^2\Lambda}{4\mu_*^2}&=h.
\end{aligned}
```

## How much gain the circuit must supply

Let $`R_0^2=\mathbb E\|L_0P\|^2`$. In this regime $`H\asymp\ln n`$. The [response bound](live-law.md#the-projection-onto-the-unknown-response) gives root mean square cost $`O_\beta(q/H)`$ for restoring the queries on $`P`$. Its root loss is negligible since $`qA\le r=O_\beta(\ln\ln n)`$. For $`Z`$ the root projection vanishes and $`\mathbb E vv^T\preceq I/C`$, so the cost is $`O(q/\sqrt N)`$. Using the [baseline average](live-law.md#averaging-the-baseline) and retaining the actual gain $`G`$ from the [adjoint expansion](live-law.md#a-low-rank-matrix-from-a-nonlinear-circuit) gives

```math
\begin{aligned}
\mathbb E\|(C_vJ-JU)P\|^2\\
{}=d(z)^2+cR_0^2-2G+O(N^{-1/3}).
\end{aligned}
```

Put $`T=U-I`$ and $`D_X=L_0X-JTX`$. Since $`Z`$ is supported on the old tilt markers, $`TZ`$ is $`Tu`$ times the $`u`$-coordinate of $`Z`$, of norm at most $`2\delta`$. The [two anchor identities](#two-anchor-coordinates-with-the-same-sign) imply $`\mathbb E TP=s_z\rho u`$ and $`\langle TP,Tu\rangle =-2s_z\rho`$. Consequently

```math
\begin{aligned}
&\mathbb E\operatorname{Re}\langle D_P,D_Z\rangle\\
&=2s_z\rho\delta\,\operatorname{Re}\langle d,Z\rangle\\
&\quad-s_z\rho\,\operatorname{Re}\langle Ju,L_0Z\rangle+O(R_0\delta)\\
&=2s_z\rho\delta\,\operatorname{Re}\langle d,MZ\rangle +O(R_0\delta)\\
&=2s_z\rho\delta\sqrt p+O(R_0\delta).
\end{aligned}
```

Indeed the mixed $`L_0`$ term vanishes by $`\mathbb E P=0`$, and the output kernel removes the root component in the second term. The term with $`L_0P`$ against $`JTZ`$ costs $`O(R_0\delta)`$ by Cauchy–Schwarz. Also $`\mathbb E\|D_Z\|^2\ge\|L_0 Z\|^2-O(\delta)`$.

Test $`P+t\delta Z`$ with $`t=2\mu_*\sqrt{p_0}/\epsilon_*^2`$. Its squared norm is $`1+t^2\delta^2\|Z\|^2`$. Restoring actual calls in the cross term and $`Z`$ square costs $`O_\beta(\delta q/H)`$. Use the bound on $`\epsilon_*^2\|Z\|^2-\|L_0 Z\|^2`$ and charge the extra tolerance by $`O_\beta(\nu)`$. We obtain

```math
\begin{aligned}
2G&\ge cR_0^2\\
&\quad+(4t\mu_*\sqrt{p_0}-t^2\epsilon_*^2-\Lambda-o(1))\delta^2\\
&\quad-O_\beta(R_0\delta^2+\delta q/H+\nu)\\
&\quad-O_\beta(N^{-1/3}+1/(P_0H)).
\end{aligned}
```

The limiting coefficient equals $`4\mu_*^2(p_0-h)/\epsilon_*^2\gt 0`$. Absorb the mixed terms by completing squares, using $`\delta\le1/r\to0`$. Both $`N^{-1/3}`$ and $`1/(P_0H)`$ are $`o(H^{-2})`$ and $`q\ge1`$. With constants allowed to depend on $`\beta,d_0,p_0`$,

```math
\boxed{G\ge c_1(R_0^2+\delta^2)-C_1(q^2/H^2+\nu).}
```

## A uniform tolerance above the threshold

Fix $`d_0,p_0`$ through the limit. For each sufficiently small $`\nu\gt 0`$ take $`n`$ so large that $`q/H\le\nu`$ and $`r\le\ln\ln n`$. Then $`|G|=O_\beta(q/H)`$ and $`\delta^2=O(\nu)`$. Since $`\delta\ge e^{-d_0r}/(2r)`$, taking logs gives $`2d_0r+O(\ln r)\ge\ln(1/\nu)`$. Let $`d_0\downarrow\theta_\beta`$ after taking the lower limit. This proves

```math
\liminf_{\nu\downarrow0}\frac{q2^a}{\log_2(1/\nu)}
\ge\frac{\ln 2}{2\theta_\beta}.
```

## Near saturation controls the accessible matrix

Return to $`\nu=0`$. Set $`A_v=J^\dagger C_v J`$, $`c_*=1-\epsilon_*^2/2`$, $`G_+=\max(G,0)`$ and

```math
\begin{aligned}
\mathcal F_v&=\operatorname{Re}(U^\dagger A_v)-c_*I,\\
\operatorname{Re} X&=(X+X^\dagger)/2.
\end{aligned}
```

The full joint error bound gives $`0\preceq\mathcal F_v\preceq2I`$. The baseline calculation gives $`\mathbb E\langle P,\mathcal F_vP\rangle \le G_++O_\beta(\delta^2+H^{-3})`$. Use $`\mathcal F_v^2\preceq2\mathcal F_v`$ and the exact identity

```math
\begin{aligned}
&A_v^\dagger UP-(UP-2s_z\rho u)\\
&=2\mathcal F_vP-U^\dagger(A_v-I)P\\
&\quad-2(c-c_*)P,
\end{aligned}
```

obtained from $`2cP-U^\dagger P=UP-2s_z\rho u`$. Since $`\mathbb E\|(A_v-I)P\|^2\le2R_0^2+O_\beta(q^2/H^2)`$, the expected squared norm of the left side is bounded by

```math
C_\beta(G_++\delta^2+R_0^2+q^2/H^2).
```

Take the [conditional coefficients](live-law.md#a-low-rank-matrix-from-a-nonlinear-circuit) against $`\sigma_i`$ for each weak row $`i`$. The pure anchor has no weak coordinates. In the term from $`J^\dagger(V^\dagger-I)JUP`$, averaging with $`\sigma_i`$ removes all but the $`i`$th input term. Its norm is bounded by $`C_\beta |P_i|\|L_0 I_i\|`$ since $`|(UP)_i|\le C_\beta|P_i|`$ and $`\|(V^\dagger-I)JI_i\|=\|(V-I)JI_i\|`$. Summing squares gives $`O_\beta(R_0^2)`$ by sign averaging. Hence Jensen's inequality and the [negligible coefficient mismatch](live-law.md#a-rank-estimate-that-retains-small-gains) give

```math
\mathcal B\le C_\beta(G_++\delta^2+R_0^2+q^2/H^2).
```

By the [gain inequality](#how-much-gain-the-circuit-must-supply) the right side is $`O(G_++q^2/H^2)`$. The [sliding-window inequality](live-law.md#slide-a-window-over-rows-and-columns) and completing the square therefore give

```math
\begin{aligned}
G_+&\le C_2\sqrt{r(G_++q^2/H^2)}/H\\
&\quad+o(H^{-3}),\\
G_++R_0^2+\delta^2&=O((r+q^2)/H^2).
\end{aligned}
```

Use the lower bound on $`\delta`$ again. Now $`d_0r+O(\ln r)\ge\ln H`$. Since $`\ln H\sim(\ln2)\log_2\log_2 n`$, letting $`d_0\downarrow\theta_\beta`$ proves the stated bound at equality.

## A consequence just below the threshold

The following direct consequence is useful for comparison. [Testing the displacement](endpoint-margin.md#use-the-circuit-displacement-as-a-test) removes the $`q^2`$ term. On the zero tree, if the achieved error is $`\epsilon_n\le\epsilon_*`$, then for large $`n`$

```math
\epsilon_*^2-\epsilon_n^2\ \le\ C_\beta\,\frac{q^2+qA}{\ln^2 n}.
```

Indeed for $`qA\le10(\log_2 n)^2`$ set $`\delta=0`$ and $`N=n`$ in the [first-input identity](#how-much-gain-the-circuit-must-supply). It gives $`2G\ge\epsilon_*^2-\epsilon_n^2+cR_0^2-O_\beta(H^{-3})`$. The saturation estimate above still holds with $`c_*`$ unchanged. The first identity controls $`R_0^2`$ by $`O(G_++H^{-3})`$, so $`\mathcal B=O_\beta(G_++q^2/H^2)`$. Substitution in the sliding-window estimate gives $`G_+=O_\beta((qA+q^2)/H^2)`$. For larger $`qA`$ the bound is immediate.

## What remains open

For zero initialization the worst-case call order at equality is [exactly $`\Theta_\beta(\log\log n)`$](endpoint-rate.md). The [all-zero old tree alone](endpoint-chain.md#the-all-zero-tree) admits bounded calls. For $`L=\lceil\log_2(n+2)\rceil`$, the [stronger deficit estimate](endpoint-margin.md#how-far-below-the-threshold-can-a-circuit-go) gives $`O_\beta((\ln L)/L^2)`$ improvement at the general call order. [Grouping depths in multiple borrowed bases](margin-digits.md) gives $`\Omega_\beta((\ln L)^4/(L^3\ln\ln L))`$. The optimum with zero initialization remains open.

For a fixed positive call cap, at least $`\log_2\log_2\log_2 n-O_{\beta,q}(1)`$ initialized helpers are necessary. The [matching construction](endpoint-helpers.md) reaches this count up to an additive constant for each sufficiently large fixed cap. The smallest such cap and the optimal additive term remain open. See also the [finite checks](../verification/verify_live_law.py).
