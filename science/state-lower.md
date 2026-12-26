# What the first column reveals about order

[State theorem](state.md) · [Live call law](live-law.md) · [Query model](model.md)

A first-column guarantee lets us test the circuit on just one input. We use a random signed vector at the **output** and run the query argument backwards. The two sides of the marker profile need different masses to make this work.

## The bound

Take the all-zero tree, $`0\lt \beta\le1/8`$ and $`h=\beta^2/4`$. For any fixed $`0\lt u\lt h`$ put

```math
\begin{aligned}
 W&=h-u,\quad p=\tan^2\sqrt u,\quad D=(1-p)/(1+p),\\
 c&=D e^{-2W},\qquad m=(1-c)/(W+p),\\
 R&=1-c^2-(1-c)^2/(W+p).
 \end{aligned}
```

Use the [live model](live-law.md#the-error-test) with $`A=2^a`$ initialized side dimension, arbitrary finite borrowed dimension $`B`$ and inclusion $`J`$ appending the initialized zeros. Write $`x`$ for the root ket and $`y_v`$ for the desired first column. A ket in a map expression includes the identity on borrowed work. Suppose a single circuit $`C_v`$ with oracle $`v`$ inserted with $`q`$ calls satisfies

```math
\|C_vJx-Jy_v\|_{\rm op}\le\epsilon,
 \qquad \epsilon\lt \sqrt{2-2\sqrt{1-R}}
```

for every objective in the family below. With $`L=\log_2(n+2)`$ we prove

```math
q=\Omega(\min\{L,n/A\}),\qquad qA=\Omega(L^2).
```

The constants may depend on $`\beta,u,\epsilon`$. All estimates allow arbitrary enabling projectors outside the port.

## Place the exceptional marker

Use the $`n`$ ordered markers on the root path. The objective $`I-(x-v)(x-v)^T`$ swaps $`x`$ with a real unit marker vector $`v`$. Put $`z_i=h v_i^2`$ and $`\sigma_i=\operatorname{sgn}v_i`$ on its support. The angle in the first row of each rotation is $`\beta v_i`$. Thus

```math
(y_v)_x=\prod_i\cos(2\sqrt{z_i}),\qquad
 (y_v)_i=-\sigma_i\sin(2\sqrt{z_i})\prod_{j\lt i}\cos(2\sqrt{z_j}).
```

Reserve mass $`u`$ for the exceptional marker. Measure position $`t`$ by cumulative weak mass, from $`0`$ to $`W`$. Place the exception at the unique $`b`$ with

```math
\frac{2e^{-2b}}{1+p}=m.
```

In fact $`e^{-2b}=[1+p-(1-p)e^{-2W}]/[2(W+p)]`$ lies strictly between $`e^{-2W}`$ and $`1`$ by $`1-e^{-2W}\lt 2W\lt e^{2W}-1`$.

Define $`F(t)=2e^{-2t}`$ to the left of $`b`$ and $`F(t)=2D e^{-2t}`$ to the right. The limiting unsigned exceptional amplitude is $`m\sqrt p`$. Direct integration gives

```math
\int_0^W F=1-c-mp=mW,\qquad
 \int_0^W F^2=1-c^2-m^2p.
```

Consequently $`f=F-m`$ has integral zero and $`\int_0^W f^2=R`$. Its left and right limits at $`b`$ are $`mp`$ and $`-mp`$. It is strictly positive on the left and strictly negative on the right. In particular $`R\gt 0`$.

## Balance the signed integrals at every distance

For $`0\le s\le W`$ let $`[\ell(s),r(s)]`$ be the interval of length $`s`$ containing $`b`$ on which $`f`$ has integral zero. For $`0\lt s\lt W`$ sliding the interval from its leftmost to its rightmost allowed position decreases the integral strictly from a nonnegative to a nonpositive value. At $`s=0`$ both endpoints are $`b`$, and at $`s=W`$ use the entire interval. Differentiating the integral on the two sides gives

```math
\ell'=\frac{f(r)}{f(\ell)-f(r)},\qquad
 r'=\frac{f(\ell)}{f(\ell)-f(r)}.
```

Take the respective one-sided values at $`b`$. Both $`-\ell'`$ and $`r'`$ are bounded above and below by positive constants. The implicit equation using the two smooth branches gives bounded second derivatives up to the endpoints.

Use the [centers and scales](live-law.md#centers-and-scales) with $`N=n`$. In detail, $`P_0=\lceil n^{1/8}\rceil`$, $`M_1=\lceil n^{1/3}\rceil`$ and $`M_j=2^{j-1}M_1`$ up to the last $`M_S\le n^{2/3}`$. Put

```math
\begin{aligned}
 a_j&=\frac{2(S-j+1)}{S(S+1)},\qquad
 w(d)=\sum_{j=1}^S a_j(1-d/M_j)_+,\\
 H&=\sum_{d\ge P_0}w(d)/d,\qquad
 s_d=W\sum_{e=P_0}^d w(e)/(eH).
 \end{aligned}
```

Here $`H\asymp S\asymp L`$. Choose $`k`$ uniformly among the $`C\asymp n`$ centers in the middle half. Choose the exceptional index $`j_*`$ uniformly within distance $`\lfloor P_0/2\rfloor`$ of $`k`$. Give all positions independent uniform signs. For each $`P_0\le d\lt M_S`$ assign the weak intervals

```math
I_{k-d}=[\ell(s_d),\ell(s_{d-1})],\qquad
 I_{k+d}=[r(s_{d-1}),r(s_d)] .
```

They partition $`[0,W]`$ in marker order. Set $`z_i=|I_i|`$ there, $`z_{j_*}=u`$ and all other masses to zero. Use $`v_i=\sigma_i\sqrt{z_i/h}`$. On weak positions $`z_i\asymp w(d)/(dH)`$, with maximum $`\Delta=O(1/(P_0H))`$.

Write $`\bar f_i`$ for the interval mean. Define the unit output test $`P`$ by

```math
R_n=\sum_{\rm weak} z_i\bar f_i^2,\qquad
 P_i=-\sigma_i\sqrt{z_i}\,\bar f_i/\sqrt{R_n}
```

on weak positions and zero elsewhere. Then $`R_n\to R`$ and

```math
\langle P,y_v\rangle=\sqrt{R_n}+O(\Delta).
```

Indeed $`\log\cos(2\sqrt z)=-2z+O(z^2)`$ on weak positions, so each weak prefix product differs from its exponential by $`O(\sum z_i^2)=O(\Delta)`$, summing only weak squares and retaining the exact exceptional factor when present. The weak entries are therefore $`-\sigma_i\sqrt{z_i}(m+\bar f_i+O(\Delta))`$. The constant term cancels exactly.

The key equality is

```math
v_i P_i=\frac{w(d)}{H}K_{ik},\qquad
 K_{ik}=\frac{\lambda_d}{i-k},\qquad d=|i-k|.
```

Use zero off the weak band. Here $`\lambda_d`$ is $`W/\sqrt{hR_n}`$ times the secant slope of $`s\mapsto\int_{\ell(s)}^b f`$ on $`[s_{d-1},s_d]`$. The two increments have opposite integrals by construction. The slopes are bounded with uniformly bounded total variation since that function has bounded second derivative. The [odd convolution estimate](live-law.md#a-bounded-odd-convolution) thus bounds the operator norms of both $`K`$ and $`wK`$ by a constant, also for Hilbert-space-valued entries. The signs and translation give $`\mathbb E PP^T\preceq I/C`$.

## Run the query argument backwards

Use $`\langle X,Y\rangle=B^{-1}\operatorname{Tr}(X^\dagger Y)`$ and its norm for maps, including rectangular blocks. Let $`V`$ be the identity-query circuit. Set

```math
Y=J^\dagger(C_v-V)Jx,\qquad G=\mathbb E\operatorname{Re}\langle P,Y\rangle .
```

The baseline term vanishes by sign averaging. Decompose $`y_v`$ along $`P`$ and orthogonal to it. The error guarantee and Cauchy–Schwarz on the orthogonal component give

```math
1-\epsilon^2/2\le \sqrt R\,G+\sqrt{1-R}+o(1).
```

Hence $`G`$ is bounded away from zero. This argument also rules out zero calls.

Consider the identity-query prefixes $`V_t`$ of $`C_v^\dagger`$ in port coordinates and let $`E_j`$ embed the $`AB`$ side coordinates at port ket $`j`$. On the markers tensored with borrowed work project by $`\Pi`$ onto the common kernel of $`E_x^\dagger V_tJ`$. Its codimension is at most $`qAB`$, so $`\mathbb E\|(I-\Pi)P\|^2\le qA/C`$. The [response projection calculation](live-law.md#the-projection-onto-the-unknown-response) now gives

```math
|G|\le\big(\mathbb E\|(C_v^\dagger-V^\dagger)JP\|^2\big)^{1/2}
 \le O(q/H)+2\sqrt{qA/C}.
```

Indeed on $`J\Pi P`$ the root projections vanish. In the squared response projection, distinct weak indices cost $`O(\Delta)`$ by sign orthogonality up to reversal and the squared column bound. The random $`j_*`$ costs $`O(1/P_0)`$ by the same column bound, since $`P`$ is independent of its location given $`k`$ and the signs. The diagonal costs $`O(H^{-2})`$ by the $`wK`$ estimate applied to the diagonal blocks of $`V_tJ\Pi`$. Restoring each call costs at most $`\sqrt2`$ times the response projection in norm. This proves the first bound.

## The rank cost of the output overlap

Assume $`qA\le L^2`$, since otherwise the second bound follows. Telescope the reverse circuit as above, now without $`\Pi`$, and take adjoints. Factoring the enabled query difference gives

```math
Y=\sum_{t=1}^q J^\dagger V_t^\dagger(E_v-E_x)G_t,\qquad
 \|G_t\|_{\rm op}\le\sqrt2.
```

The $`AB`$ by $`B`$ matrices $`G_t`$ can depend on the entire objective. Write $`U_i`$ for the inclusion at marker $`i`$ before $`J`$ and set

```math
\begin{aligned}
 D_{t,ij}&=U_i^\dagger J^\dagger V_t^\dagger E_j,\\
 Z_{ik}&=\sum_t D_{t,ii}\,\mathbb E[G_t\mid k],\qquad
 Y_{ik}=\mathbb E[\sigma_i U_i^\dagger Y\mid k].
 \end{aligned}
```

Keep $`Z`$ on **all** marker rows and centers. It has rank at most $`qAB`$ and each block has norm at most $`\sqrt2 q`$. On weak rows the matched term of $`Y_{ik}`$ is exactly $`\sqrt{z_i/h}\, Z_{ik}`$.

Sum squared block norms over weak rows and average over centers. In the resulting norm the [unmatched terms](live-law.md#discard-the-unmatched-terms) cost

```math
O\big(q(\sqrt\Delta+P_0^{-1/2}+\sqrt{AM_S/C})\big)=o(1).
```

For clarity, fix a call and condition on $`k,j_*`$. Put $`G'_{ij}=\mathbb E_\sigma[\sigma_i\sigma_jG_t]`$. The row contraction $`\sum_jD_{t,ij}D_{t,ij}^\dagger\preceq I`$ bounds the weak mismatch squared by $`(\Delta/h)\sum_{i\ne j}\|G'_{ij}\|^2\le4\Delta/h`$ by sign orthogonality. For the exception apply the row contraction **after** averaging over its $`K_0=2\lfloor P_0/2\rfloor+1`$ possible indices. The cost squared is at most $`K_0^{-2}\sum_{j_*}\sum_i\|G'_{i j_*}\|^2\le2/K_0`$, using the corresponding conditioning for each $`j_*`$. For the root use $`\sum_i\|D_{t,ix}\|^2\le A`$ and at most $`2M_S`$ eligible centers per row.

Jensen's inequality and $`\|Y\|\le2`$ now imply

```math
\mathcal B=\frac1C\sum_{k,i\ {\rm weak}}\frac{w(d)}{dH}\|Z_{ik}\|^2=O(1)
```

by comparability with $`z_i/h`$. Since $`P`$ is unit and linear in the signs, substitution in the overlap costs $`o(1)`$. The exact odd kernel gives

```math
\begin{aligned}
 G&=H^{-1}\sum_j a_j T_j+o(1),\\
 T_j&=C^{-1}\sum_{i,k}(1-d/M_j)_+ K_{ik}\operatorname{Re}\operatorname{Tr}(Z_{ik})/B.
 \end{aligned}
```

Apply the [sliding window estimate](live-law.md#slide-a-window-over-rows-and-columns) with

```math
E'_j=\frac1{CM_j}\sum_{i,k}(1-d/M_j)_+\|Z_{ik}\|^2,\qquad
 b_j=((S-j+1)/S)^2 .
```

In each window the trace pairing is bounded using the operator norm of $`K`$ and the rank bound on $`Z`$. Counting the $`M_j-d`$ windows through each pair at distance $`d\lt M_j`$ gives $`|T_j|=O(\sqrt{qA E'_j})`$. The same taper sum gives $`\sum_j b_j E'_j=O(H\mathcal B+q^2P_0/M_1)`$, where the second term covers $`d\lt P_0`$. Since $`\sum_j a_j^2/b_j\le4/S`$, Cauchy–Schwarz yields

```math
|G|=O(\sqrt{qA}/H)+o(1).
```

The positive overlap required on the root alone forces $`qA=\Omega(L^2)`$.

## The cost of treating one marker differently

Drop the strict tolerance hypothesis. The exceptional marker gives a bound for **every** $`\epsilon\ge0`$ with at least one call. With the notation above and $`r=qA\ge1`$, there are positive constants $`c_1,C_1`$ depending only on $`\beta,u`$ such that for all sufficiently large $`n`$

```math
\boxed{\displaystyle
 \epsilon^2\ge 2-2\sqrt{1-R}+\frac{c_1}{r}-C_1\frac{r}{L^2}.}
```

It suffices to prove this for $`r\le L^2`$. For larger $`r`$ increase $`C_1`$. Choose $`j_*=k`$ deterministically, an allowed subfamily of the preceding test. Recompute $`G,Y,Z`$ under this distribution. In what follows, negligible means $`o(L^{-b'})`$ for every fixed $`b'\gt 0`$, uniformly for $`1\le r\le L^2`$. In particular any fixed polynomial in $`L`$ times a negative power of $`n`$ is negligible.

Write $`\gamma=\sqrt{1-R}`$. Define a unit column $`Q`$ by

```math
Q_x=c/\gamma,\qquad
 Q_i=\alpha v_i\ \ (i\ {\rm weak}),\qquad Q_k=\alpha_* v_k,
 \qquad
 \alpha=-m\sqrt h/\gamma,\qquad
 \alpha_*=\alpha\sqrt{p/u},
```

with other entries zero. Indeed $`c^2+m^2(W+p)=\gamma^2`$. Crucially $`\delta=\alpha_*-\alpha\ne0`$ since $`\tan\sqrt u\gt \sqrt u`$. The weak prefix estimate and the exceptional amplitude give

```math
y_v=\gamma Q+\sqrt{R_n}P+O(\Delta),\qquad P^TQ=0
```

in Euclidean norm. Put $`\mathcal D^2=\mathbb E\|C_vJx-JQ\|^2`$ in the normalized map norm. Taking the real overlap with the first column gives

```math
\epsilon^2\ge 2-2\gamma+\gamma\mathcal D^2-2\sqrt{R_n}\,G-O(\Delta).
```

We will prove $`\mathcal D^2\gtrsim1/r`$ and $`|G|\lesssim\sqrt r\,\mathcal D/L`$ up to negligible errors.

### Retain only the cross term of the mismatch

Use the same $`Y_{ik},Z_{ik}`$ with the exceptional index now fixed by the center. Set $`Z'_{ik}=Z_{ik}-\alpha I_B`$ on the entire rectangle. This subtracts a matrix of rank $`B`$, so $`\operatorname{rank}Z'\le(r+1)B`$. Each block has operator norm $`O(q)`$. On weak rows write

```math
Y_{ik}-\alpha\sqrt{z_i/h}\,I_B
 =\sqrt{z_i/h}\,Z'_{ik}+M_{ik}+N_{ik}.
```

Here $`N`$ comprises the root and unmatched weak terms. Its norm, from summing squares over weak rows and averaging over centers, is negligible by the earlier estimates. The remaining mismatch is

```math
M_{ik}=\sqrt{u/h}\sum_t D_{t,ik}\,\mathbb E_\sigma[\sigma_i\sigma_k G_t\mid k].
```

We no longer average over the location of the exception. For each $`k,t`$,

```math
\sum_i\|D_{t,ik}\|^2\le A,\qquad
 \sum_{i\ {\rm weak}}\|\mathbb E_\sigma[\sigma_i\sigma_kG_t\mid k]\|^2\le2.
```

The first bound counts the $`AB`$ columns in the side space. The second uses orthogonality of the sign products. Thus for any blocks $`T_i`$ of operator norm at most $`K`$,

```math
\left|\sum_{i\ {\rm weak}}\langle T_i,M_{ik}\rangle\right|
 \le Kq\sqrt{2A}
```

by Cauchy–Schwarz, moving $`T_i^\dagger`$ onto $`D_{t,ik}`$ inside the trace.

By Jensen's inequality the left side of the weak-row decomposition has summed and averaged squared norm at most $`\mathcal D^2`$. Indeed the sign average removes the identity-query baseline. In the square on the right discard the nonnegative square of $`M+N`$. Pair $`M`$ with $`T_i=\sqrt{z_i/h}\,Z'_{ik}`$, for which $`K=O(q\sqrt\Delta)`$. This cross term is negligible. The term with $`N`$ is negligible too since the matched part has norm $`O(q)`$. We obtain

```math
\mathcal B'=\frac1C\sum_{k,i\ {\rm weak}}\frac{w(d)}{dH}\|Z'_{ik}\|^2
 \le O(\mathcal D^2)+o(L^{-10}).
```

In $`G`$ the constant coefficient $`\alpha`$ cancels since $`P^Tv=0`$. For the term with $`M`$ use $`T_i=\sigma_i P_i I_B`$, independent of the signs, with $`K=O(\sqrt\Delta)`$. The same sliding windows applied to $`Z'`$ now give

```math
|G|\le O(\sqrt{r\mathcal B'}/H)+o(L^{-4})
 \le O(\sqrt r\,\mathcal D/L)+o(L^{-3}).
```

Here $`q^2P_0/M_1`$ in the window estimate is negligible.

### Every scale pays for the diagonal

At row $`i=k`$ the matched term of $`Y_{kk}`$ is $`\sqrt{u/h}\,Z_{kk}`$. The unmatched weak terms have norm $`O(q\sqrt\Delta)`$ by row contraction and sign orthogonality. The root term has root mean square $`O(q\sqrt{A/C})`$ over $`k`$. Extracting the coefficient of $`\sigma_k`$ in the output error therefore gives

```math
\left(\frac1C\sum_k\|Z'_{kk}-\delta I_B\|^2\right)^{1/2}
 \le \sqrt{h/u}\,\mathcal D+o(L^{-4}).
```

Write $`\operatorname{tr}_B=\operatorname{Tr}/B`$. For each power of two $`M`$ between $`n^{1/5}`$ and $`n^{1/4}`$, partition the center interval into consecutive pieces of length $`M`$, allowing a shorter final piece. On each piece restrict both indices of $`Z'`$ to that piece. Its absolute trace divided by $`B`$ is at most $`\sqrt{r+1}`$ times the square root of the sum of the normalized block squares, by the rank bound. Sum over at most $`2C/M`$ pieces and use Cauchy–Schwarz. This yields

```math
\left|\frac1C\sum_k\operatorname{tr}_B Z'_{kk}\right|^2
 \le \frac{2(r+1)}{CM}\sum_{k,\,|i-k|\lt M}\|Z'_{ik}\|^2 .
```

Distances $`d\lt P_0`$ contribute $`O(r q^2 P_0/M)`$, negligible at every chosen scale. Average over the $`\asymp L`$ powers of two. For any remaining pair the sum of $`1/M`$ over $`M\gt d`$ is at most $`2/d`$, and $`w(d)\ge1/2`$ throughout these distances. Since $`H\asymp L`$, the right side averages to at most $`O(r\mathcal B')+o(L^{-4})`$. The diagonal estimate then forces

```math
0\lt |\delta|\le O(\mathcal D+\sqrt{r\mathcal B'})+o(1),
 \qquad \mathcal D^2\gtrsim1/r.
```

In the first-column error inequality absorb the bound on $`G`$ using half of $`\gamma\mathcal D^2`$ and $`O(r/L^2)`$. The remaining half pays at least a positive constant times $`1/r`$. This proves the boxed bound.

In particular at $`\epsilon=\sqrt{2-2\sqrt{1-R}}`$ we need $`qA=\Omega(L)`$. At this tolerance plus $`0\lt \nu\le\nu_0(\beta,u)`$ we need $`qA=\Omega(\min\{L,1/\nu\})`$. Zero calls are excluded for sufficiently small $`\nu_0\gt 0`$ since averaging over the signs then gives expected real overlap at most $`c+O(\Delta)`$, and $`c\lt \gamma`$. Both conclusions use only the first column of the all-zero tree.
