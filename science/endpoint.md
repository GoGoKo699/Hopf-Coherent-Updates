# Why both budgets cannot stay fixed at the threshold

[Live threshold](threshold.md) · [Initialization](initialization.md) · [Science guide](README.md) · [Finite checks](../verification/verify_endpoint.py)

With zero initialized helpers, bounded calls can attain every fixed tolerance above the [infimum](threshold.md#the-sharp-infimum). **They cannot attain the infimum itself.** The same holds for any fixed number of initialized helpers.

**Theorem.** Fix $`0\lt\beta\le1/8`$ in the [real ordinary update](model.md#the-update). Let $`q`$ cap objective calls and let $`a`$ count initialized helpers beyond the input. To reach $`\epsilon_* = d(z(\beta))`$ on every old tree of depth $`n`$, any family must satisfy

```math
\liminf_{n\to\infty}
\frac{q(n)\,2^{a(n)}}{\log_2\log_2 n}\ge\frac{\ln 2}{6\beta^2}.
```

Every fixed pair of budgets leaves a [positive asymptotic gap](#consequences-for-resource-budgets), even with unlimited borrowed space. At step $`1/8`$ the lower-limit constant exceeds 7.39. The [bounded-call](endpoint-upper.md) and [zero-initialization](borrowed-scaling.md) constructions leave both optimal growth rates open.

**Idea.** The [middle-marker input](threshold.md#a-hard-input-with-a-middle-marker) on an all-zero tree reaches the threshold in the limit. We insert small known rotations. Each tilts the incoming direction for a long block of splits. We first space the tilts geometrically for a gap at every fixed budget, then [sample them more densely](#a-family-of-closely-spaced-directions) for the asymptotic constants. The loss in the first input's squared error bound is quadratic in the tilt. A second input, almost invisible to the same queries, produces an interference term large enough to cover that loss.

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

Now suppose the error is at most $`\epsilon_*`$ on every old tree of depth $`n`$. Zero calls fail already on the all-zero tree, since opposite responses on one path marker give targets separated by $`2\sin\beta\gt 2\epsilon_*`$. Write $`r=q2^a+1`$. The fixed-budget gap forces $`r\to\infty`$ since $`q\ge1`$. It suffices to consider subsequences with $`r=O_\beta(\log\log n)`$. Set $`K=r^2`$, $`d_0=1.5\beta^2`$, $`\theta=d_0/r`$ and

```math
\begin{aligned}
s_0&=0,\quad s_k=r^{-1}e^{\theta(k-K)},\\
A_k&=(1+s_k^2)^{-1/2},\\
\delta_k&=A_k\sqrt{s_k^2-s_{k-1}^2}\quad(1\le k\le K).
\end{aligned}
```

Use these old sines before the same $`K`$ blocks of $`2^{m+1}`$ zero angles, taking $`m`$ maximal with $`K(1+2^{m+1})\le n`$. Since $`\sqrt{1-\delta_k^2}=A_k/A_{k-1}`$, the incoming amplitude is $`A_k`$. Write $`D_k=A_ks_k`$. The pulled-back anchor is $`u_k=A_kx-D_k d_k`$, where

```math
\begin{aligned}
d_k&=s_k^{-1}\sum_{j\le k}\sqrt{s_j^2-s_{j-1}^2}\,w_j, \\
 G_{ij}&=\langle d_i,d_j\rangle=e^{-\theta|i-j|}.
\end{aligned}
```

Here $`w_j`$ are the old rotation markers. The inner product for $`i\le j`$ telescopes to $`s_i/s_j`$, so this Gram matrix is exact. Let $`\Pi`$ be the common kernel projection for the identity prefixes and final root output. For $`p_k=\|\Pi d_k\|^2`$ in normalized Hilbert–Schmidt norm, its codimension bound $`rB`$ gives

```math
\frac1K\sum_k p_k\ \ge\ \frac1K\sum_{j\gt r}\lambda_j(G).
```

Projecting out $`rB`$ directions removes at most the sum of the largest $`rB`$ eigenvalues, by expanding the trace in an eigenbasis. Each descending Gram eigenvalue occurs $`B`$ times in $`(\sum_k d_k d_k^T)\otimes I_B`$.

## How much survives the projection?

By multiplication, $`G^{-1}`$ is tridiagonal with off-diagonal $`-1/(2\sinh\theta)`$, diagonal $`\coth\theta`$ and endpoint diagonals $`1/(1-e^{-2\theta})`$. Raising the endpoints to $`\coth\theta`$ gives a matrix with sine eigenvectors. This increases the inverse in positive order. Inverting gives

```math
\lambda_j(G)\ge\frac{\sinh\theta}{\cosh\theta-\cos(\pi j/(K+1))}.
```

Sum first over $`r\lt j\le Tr`$ for fixed $`T\gt 1`$. After division by $`K`$ the bound is a Riemann sum in $`j/r`$ by uniform Taylor expansion. Letting $`T\to\infty`$ gives

```math
\begin{aligned}
\liminf_{r\to\infty}K^{-1}\sum_k p_k\\
{}\ge\int_1^\infty\frac{2d_0\,dt}{d_0^2+\pi^2t^2} \\
{}=\frac2\pi\arctan(d_0/\pi)\gt .303\beta^2 .
\end{aligned}
```

The limit is along the chosen subsequence. The last strict inequality uses $`\arctan x\ge x-x^3/3`$ and $`d_0\le 3/128`$.

## The projected second input

Pick $`k`$ with $`p=p_k\gt .303\beta^2`$ and put $`D=D_k`$, $`u=u_k`$, $`Z=\Pi d_k/\sqrt p`$. Then $`\|Z\|=1`$, $`\operatorname{Re}\langle u,Z\rangle=-D\sqrt p`$ and $`\|(\langle u|\otimes I_B)Z\|\le D`$. For $`V_tJZ`$ the root projection vanishes, and the expected squared projection on $`v`$ is at most $`1/L`$ by $`\|\mathbb E vv^T\|_{\rm op}\le1/L`$. This uses only the normalized norm of $`Z`$, so the rescaling by $`1/\sqrt p`$ costs nothing. The output kernel gives $`|\langle Ju,L_0Z\rangle|\le D\epsilon_*`$ for $`L_0=VJ-J`$ by the identity objective.

Use the [same random dyadic block](#why-both-inputs-evade-the-queries) and signed middle-marker test $`P`$ at $`g=\beta A_k`$. Here $`m\sim\log_2 n`$, $`L=\lfloor m/2\rfloor`$, $`a\le m/2`$ eventually and $`M\ge2^{m/2}`$. All profile and finite phase bounds are uniform since $`D\le1/r`$ and $`g\to\beta`$ uniformly. For $`h=\beta^2/4`$ and the original maximizing $`b`$, the limiting root comparison has $`1-\lambda=D^2/(1-b^2/h)`$. Thus $`b^2/h\lt .004`$ gives

```math
d(z_M)^2\ge\epsilon_*^2(1-2.01D^2)-O_\beta(M^{-1}).
```

Also $`z=z_M\to z_*\gt .158\beta^2`$ and $`\sum_i r_i^2\le h/(z\cos^2(1/16))\lt 1.58`$ eventually, since $`h/z_*\le F(z_*)\lt \pi/2+.0025`$. The phase identities give $`2N^2=\|y\|^2+z\sin^2\Phi\lt 1.584`$. Hence

```math
\mu=\mathbb E(s\rho)=\mathbb E\frac{2z^{3/2}}{N(1+z^2)^{3/2}}\gt .14\beta^3.
```

## Scale the superposition to the whole tilt

Set $`D_X=VJX-JUX`$ and $`R^2=\mathbb E\|L_0P\|^2`$. The [sign average and mixed term](#the-interference-term) now give

```math
\begin{aligned}
\mathbb E\|D_P\|^2&\ge\epsilon_*^2(1-2.01D^2)\\
&\quad +.99R^2-O_\beta(L^{-1/2}),\\
\mathbb E\operatorname{Re}\langle D_P,D_Z\rangle&\ge\mu D(2\sqrt p-\epsilon_*)-R\beta D.
\end{aligned}
```

Indeed the first line retains the term $`c\|L_0P\|^2`$ while the mean-zero weighted diagonal contributes $`O_\beta(L^{-1/2})`$. For $`T=U-I`$, the identities $`\mathbb E TP=\mu u`$, $`\langle TP,Tu\rangle=-2s\rho`$ and $`TZ=(Tu)(\langle u|\otimes I_B)Z`$ give the mixed target contribution $`2\mu D\sqrt p`$. The two cross terms with $`L_0`$ cost at most $`\mu D\epsilon_*`$ and $`R\beta D`$, since $`\|Tu\|\le\beta`$. The remaining term vanishes by $`\mathbb E P=0`$.

Test $`P+tDZ`$ with $`t=1.42`$. Its squared norm is $`1+t^2D^2`$. Restore the calls at cost $`O_\beta(q/\sqrt L)`$ in expected squared error, discard $`t^2D^2\mathbb E\|D_Z\|^2`$ and complete the square in $`R`$ at cost $`O_\beta(D^4)`$. Using $`\epsilon_*\lt .32\beta^2\le.04\beta`$ gives

```math
\begin{aligned}
c_0&=2t(.14)(2\sqrt{.303}-.04)\\
&\quad -(2.01+t^2)(.32)^2,\\
c_0\beta^4D^2&\le O_\beta(D^4+(q+1)/\sqrt L).
\end{aligned}
```

The coefficient $`c_0`$ exceeds $`.009`$. Absorb the fourth power since $`D\to0`$. As $`D\ge e^{-d_0 r}/(2r)`$ and $`q\lt r`$, we get $`2d_0r+O_\beta(\ln r)\ge\tfrac12\ln L`$. Now $`\ln L\sim(\ln2)\log_2\log_2 n`$, proving the claimed lower limit since $`4d_0=6\beta^2`$.

## A uniform tolerance above the threshold

For budgets uniform in depth at error $`\epsilon_*+\nu`$, the fixed-budget gap forces $`r\to\infty`$ as $`\nu\downarrow0`$. Choose $`n`$ so $`\log_2\log_2 n\ge r`$ and $`(q+1)/\sqrt L\le\nu`$. The mixed estimate loses $`2t\mu\nu D^2`$ after rescaling, and the final error test adds $`(2\epsilon_*\nu+\nu^2)(1+t^2D^2)`$. Together they add only $`O_\beta(\nu)`$, so $`e^{-2d_0r}/(4r^2)\le C_\beta\nu`$. Taking logs gives $`\ln(1/\nu)\le 2d_0r+2\ln r+O_\beta(1)`$, hence

```math
\liminf_{\nu\downarrow0}\frac{q2^a}{\log_2(1/\nu)}
\ge\frac{\ln 2}{3\beta^2}.
```

At equality, zero initialization requires $`\Omega_\beta(\log\log n)`$ calls. A fixed positive call cap requires at least $`\log_2\log_2\log_2 n-O_{\beta,q}(1)`$ initialized helpers. See the [upper bounds](threshold.md#the-sharp-infimum) and [finite checks](../verification/verify_scaling.py). Attainment with fixed budgets on the [all-zero old tree alone](threshold.md#what-equality-would-force) remains a separate question.
