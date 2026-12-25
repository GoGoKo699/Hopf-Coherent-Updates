# Many unknown splits obstruct recovery of the real phase vector

[One unknown split](margin-variable.md#cost-of-recovering-the-real-component) · [Cosine comparison](margin-cosine.md) · [Improvement bounds](endpoint-margin.md)

A circuit that recovers the real phase vector at a fixed divisor must respond to curvature at many independent scales. A single call exposes only one copy of the borrowed space. Summing the curvature tests over scales gives a polynomial call lower bound for this intermediate operation.

## Statement

Fix $`0\lt \beta\le1/8`$, $`n=2^L-2`$ and $`q=\lceil\ln L\rceil`$. Use the zero tree with root $`x`$ and markers numbered $`1,\ldots,n`$. For a real unit response $`u`$ on the markers the objective is the reflection $`I-|x-u\rangle\langle x-u|`$. A unitary circuit $`C_u`$ has zero initialized helpers, arbitrary finite borrowed dimension $`B`$, arbitrary known gates and $`Q`$ calls including controlled and inverse calls. Each call has one data port and an enabling projector on the side space of dimension $`B`$. The known gates and controls are fixed independently of $`u`$.

Let $`z_*=z(\beta)`$ and $`x_*`$ be the [threshold root and exceptional mass](threshold.md#the-sharp-infimum). In particular $`0\lt x_*\lt 1`$ and

```math
\alpha(X)=\arctan\frac{\tan^2(\beta\sqrt X/2)}{z_*},\qquad
\kappa=\frac{\beta^2}{4z_*},\qquad
\alpha(x_*)+\kappa(1-x_*)=\pi/2+\arctan z_*\lt 1.6 .
```

Write $`x_i=u_i^2`$, $`\alpha_i=\alpha(x_i)`$ and $`\phi_i=\sum_l\operatorname{sgn}(i-l)\alpha_l`$. Let $`c_d(i)`$ denote the depth-$`d`$ prefix of the $`L`$-bit address of $`i`$. Put $`m_{dc}=\sum_{i:c_d(i)=c}x_i`$. For a response with exceptional marker $`h`$ of mass $`x_*`$ use the [real phase vector](margin-cosine.md#predict-the-real-component) and the mass statistic

```math
(v_0)_{dc}=L^{-1/2}\sum_{i:c_d(i)=c}\sin\alpha_i\cos\phi_i,\qquad
D=\frac1L\sum_{d=1}^L\sum_{c\ne c_d(h)}m_{dc}^2 .
```

The coordinates run over all prefixes at depths $`1,\ldots,L`$.

Let $`\Gamma(y)`$ be linear in real $`y`$, with Hermitian generators on the borrowed space satisfying

```math
\Gamma(y)\Gamma(y')+\Gamma(y')\Gamma(y)=2(y\cdot y')I_B .
```

A representation on a factor tensored with the identity on all other borrowed registers is allowed. Let $`J_{\rm in},J_{\rm out}`$ be arbitrary fixed isometries from $`\mathbb C^B`$ to the entire data and borrowed space. The extracted matrix $`X_u=J_{\rm out}^\dagger C_u J_{\rm in}`$ thus acts on the **full** borrowed register. Both isometries and the representation are independent of the response.

**Theorem.** Fix $`B_0\ge1`$, $`C_{\rm err}\gt 0`$ and $`a\ge0`$ independently of $`L`$. There are families of symmetric squared profiles with arbitrary signs on the square roots and $`D\ge c_\beta q^2/L^2`$ such that satisfying

```math
\|X_u-\Gamma(v_0)/B_0\|_{\rm op}\le C_{\rm err}q^a\sqrt D
\tag{1}
```

on every draw requires

```math
\boxed{Q=\Omega_{\beta,B_0,C_{\rm err},a}\big((L/q^{1+a})^{1/16}\big).}
```

In fact the proof only needs (1) with the normalized trace norm in place of the operator norm. The estimate excludes logarithmic call cost for this recovery task even with fixed powers of $`\ln L`$ in the tolerance.

## Independent redistributions at separated scales

Let $`\eta\gt 0`$ be a small fixed constant to be chosen and set

```math
M=\left\lfloor\eta\sqrt{L/q^{1+a}}\right\rfloor,\qquad
K=\left\lfloor L/(12M)\right\rfloor,\qquad b=\lfloor K/q^2\rfloor .
```

Take $`M`$ consecutive disjoint windows of $`K`$ band indices each, starting at $`\lceil L/3\rceil`$. They lie in $`[L/3,2L/3]`$ for large $`L`$. Band $`\ell`$ contains distances $`2^\ell\le r\lt 2^{\ell+1}`$. In window $`j`$ use the first $`b`$ and the last $`b`$ bands. Define $`s_j(\ell)`$ to be $`1`$ on the first group, $`-1`$ on the last and zero elsewhere. Put

```math
w=\frac{1-x_*}{4Mb}\asymp_\beta q^2/L,\qquad
\delta=bw=\frac{1-x_*}{4M},\qquad
H_\ell=\sum_{r=2^\ell}^{2^{\ell+1}-1}\frac1r .
```

Choose $`h`$ uniformly among the integers in $`[2^{L-2},3\cdot2^{L-2})`$. Choose independent $`t_j`$ equal to $`0`$ with probability $`1/2`$ and to each of $`\pm1`$ with probability $`1/4`$. Take $`x_h=x_*`$ and, on either used group of window $`j`$, set

```math
x_{h+r}=x_{h-r}=\frac{w}{rH_\ell}\left(1+\frac{t_j s_j(\ell)}2\right).
```

Other masses are zero. Both sides stay in the marker range. Each window has total mass $`4\delta`$ counting both sides. Multiply the square roots by independent fair signs $`\omega_i`$. All choices of center, splits and signs are independent. Couple different splits using the same center and signs. The largest weak mass is at most $`Cw2^{-L/3}`$.

For each used band $`\ell`$, the corresponding cells of size $`2^\ell`$ containing the band lie off the path of $`h`$. At most four such cells suffice. Their total mass is at least $`w`$, so $`D\ge 2Mb w^2/(4L)`$. We also have, uniformly in the splits,

```math
\mathbb E_h D\le C Mb w^2/L\le C_\beta q^2/L^2 . \tag{2}
```

Indeed at cell size $`2^k`$ let $`Y_{k\ell}`$ be the off-path vector of masses from band $`\ell`$ alone. If $`\ell\ge k`$, each entry is $`O(w2^{k-\ell})`$ and their sum is $`O(w)`$. If $`\ell\lt k`$, any off-path contribution requires $`h`$ within $`2^{\ell+1}`$ of a cell boundary. This has probability at most $`C2^{\ell-k}`$ by counting centers, including when $`k=L-1`$. Thus

```math
(\mathbb E_h\|Y_{k\ell}\|^2)^{1/2}\le Cw2^{-|k-\ell|/2}.
```

Sum over the used bands by the triangle inequality. The square of the sum of their geometric factors is at most a constant times the same sum. Summing over $`0\le k\lt L`$ gives (2).

## Curvature required by the target

Write $`\chi_j=1`$ when $`|t_j|=1`$ and $`\chi_j=-1`$ when $`t_j=0`$. Let $`l_j`$ be the first band index of window $`j`$ and let $`S_j`$ consist of the integers $`k`$ in $`[l_j+K/3,l_j+2K/3]`$. Define $`e_j(h)`$ to be the unit vector uniform on the path coordinates $`(L-k,c_{L-k}(h))`$ for $`k\in S_j`$ and zero elsewhere. These vectors are orthonormal for each $`h`$.

For $`k\in S_j`$ the prefix of size $`2^k`$ containing $`h`$ contains all distances from the nearer groups through the first group of window $`j`$, except on a set of centers of probability $`O(2^{-K/5})`$. Indeed it suffices that $`h`$ be at distance at least $`2^{l_j+b}`$ from the boundaries. All farther groups are excluded by their distances. On this event the retained list is symmetric about $`h`$. Its phase cells $`[\phi_i-\alpha_i,\phi_i+\alpha_i]`$ concatenate in order, and their union in the prefix is a symmetric interval of radius $`A=\sum_{\rm prefix}\alpha_i`$. Integrating $`\cos`$ over it gives exactly $`\sqrt L(v_0)_{L-k,c_{L-k}(h)}=\sin A`$. Since $`\alpha(X)=\kappa X+O_\beta(X^2)`$ at zero,

```math
A=\theta_j+\kappa\delta t_j+O_\beta(e^{-cL}),\qquad
\theta_j=\alpha(x_*)+\kappa(4(j-1)\delta+2\delta).
```

The bound on the largest weak mass pays for the sum of Taylor remainders. Always $`|\sqrt L(v_0)_{dc}|\le1`$ by the same interval integration. The numbers $`\sin\theta_j`$ are bounded below by a positive constant at fixed $`\beta`$. Therefore

```math
-\mathbb E_{t_j}\chi_j\sin(\theta_j+\kappa\delta t_j)
=\tfrac12\sin\theta_j(1-\cos(\kappa\delta))\ge c_\beta\delta^2 .
```

The exceptional probability is $`o(\delta^2)`$ uniformly for these $`k`$. Using $`|S_j|\asymp L/M`$ gives

```math
-\mathbb E_{h,t}\chi_j\, e_j(h)\cdot v_0\ \ge\ c_\beta\delta^2/\sqrt M . \tag{3}
```

Use $`\operatorname{tr}_B=\operatorname{Tr}/B`$ and define

```math
\mathcal T(X)=-\mathbb E_{h,t,\omega}\operatorname{Re}\operatorname{tr}_B
 \left[\left(\sum_j\chi_j\Gamma(e_j(h))\right)X_u\right].
```

Cyclicity of trace and the Clifford identity give $`\operatorname{tr}_B\Gamma(y)\Gamma(y')=y\cdot y'`$. The matrix multiplying $`X_u`$ has operator norm exactly $`\sqrt M`$ on every draw, by squaring it. Thus (1)–(3) imply

```math
\mathcal T(X)\ge \sqrt M\left(c_\beta\delta^2/B_0-C'_\beta C_{\rm err}q^{1+a}/L\right)
\ge c_{\beta,B_0}\sqrt M\,\delta^2 . \tag{4}
```

Choose $`\eta`$ small enough for the second inequality, using $`\delta=(1-x_*)/(4M)`$. This use of a single joint test keeps the cost of the errors proportional to $`\sqrt M`$.

## Curvature available to any fixed circuit

We prove the following estimate for the same distribution without assuming (1).

```math
|\mathcal T(X)|\le C Q^4\delta^2+O(e^{-cL})\qquad (1\le Q\le L). \tag{5}
```

A zero-call block has $`\mathcal T(X)=0`$ by centering. Only $`Q\le L`$ needs consideration for the theorem.

For a rectangular matrix use $`|Y|_2^2=\operatorname{tr}_B(Y^\dagger Y)`$ and $`|Y|_1=\operatorname{tr}_B\sqrt{Y^\dagger Y}`$, dividing by $`B`$ even on stacks with $`QB`$ columns. Then $`|YZ|_1\le |Y|_2|Z|_2`$. Call an error negligible in mean square if $`(\mathbb E |Y|_2^2)^{1/2}=O(e^{-cL})`$ for some $`c\gt 0`$. Polynomial factors in $`L`$ can be absorbed by decreasing $`c`$.

### Express a block in terms of query projections

Let $`V`$ be the identity-query circuit, $`V_p`$ its prefix just before call $`p`$ in port coordinates and $`E_p`$ the enabling projector. With rows stacked in call order, put

```math
\Pi_p=E_p(\langle x-u|\otimes I_B)V_p,\quad
T=I+\operatorname{strictLower}(\Pi\Pi^\dagger),\quad
R=\Pi J_{\rm in},\quad W=\Pi V^\dagger J_{\rm out}.
```

The strictly lower operation retains only blocks with row index exceeding column index. The [stacked query identity](margin-tilt.md#control-the-nonlinear-circuit) gives

```math
X_u=J_{\rm out}^\dagger VJ_{\rm in}-W^\dagger T^{-1}R,\qquad
\|T^{-1}\|_{\rm op}\le2Q,\qquad
\|W^\dagger T^{-1}\|_{\rm op},\ \|T^{-1}R\|_{\rm op}\le\sqrt{2Q}. \tag{6}
```

For completeness write $`S_p=I-\Pi_p^\dagger\Pi_p`$. These are unitary reflections since $`\Pi_p\Pi_p^\dagger=2E_p`$. The actual circuit equals $`VS_Q\cdots S_1`$. Forward substitution gives row $`p`$ of $`T^{-1}\Pi`$ as $`\Pi_p S_{p-1}\cdots S_1`$. Telescoping the product proves the first formula. Backward substitution gives column $`p`$ of $`\Pi^\dagger T^{-1}`$ as $`S_Q\cdots S_{p+1}\Pi_p^\dagger`$. Each row or column so obtained has norm at most $`\sqrt2`$. The inverse itself has identity diagonal and blocks $`-\Pi_p S_{p-1}\cdots S_{r+1}\Pi_r^\dagger`$ for $`p\gt r`$, of norm at most two. These observations imply (6).

### Reduce changes to translated diagonal sums

For each $`j`$ hold the other splits fixed and let subscripts $`0,+,-`$ indicate $`t_j=0,1,-1`$. The baseline in this notation may differ from window to window. The changes of $`R,W`$ are negligible in mean square over signs, uniformly in $`h,t`$. Indeed for either fixed isometry $`J=J_{\rm in},V^\dagger J_{\rm out}`$ the blocks $`A_i=(\langle i|\otimes I_B)V_pJ`$ satisfy $`\sum_i |A_i|_2^2\le1`$. The weak part of the projection has mean square at most $`\max_{i\ne h} x_i`$ by sign orthogonality. The root and exceptional terms do not change.

For $`p\gt r`$ write $`D_{il}`$ for the data blocks of $`V_p V_r^\dagger`$, with $`E_p`$ and $`E_r`$ applied on the left and right. For this pair of calls the matrices $`D_i=D_{ii}`$ are contractions fixed independently of $`h,t,\omega`$. Up to negligible mean square errors,

```math
T_\pm-T_0=\pm F_j,\qquad
(F_j)_{pr}=\sum_{\ell:s_j(\ell)\ne0}\frac{w s_j(\ell)}{2H_\ell}
   \sum_{r'=2^\ell}^{2^{\ell+1}-1}\frac{D_{h+r'}+D_{h-r'}}{r'} . \tag{7}
```

The other blocks of $`F_j`$ vanish. In the Gram expansion all terms involving only $`x,h`$ cancel. Terms pairing a weak index with either of them have mean square $`O(\max_{i\ne h}x_i)`$ since the squared normalized block norms in any row or column sum to at most one. For distinct weak indices, sign orthogonality up to reversal bounds the mean square by $`2\sum_{i\ne l}x_i x_l|D_{il}|_2^2`$ over weak pairs, again $`O(\max_{i\ne h}x_i)`$. The weak diagonal gives (7) exactly. Summing over at most $`Q^2`$ blocks preserves negligibility.

### Bound the sum of squared changes

For each fixed pair $`p\gt r`$ extend $`D_i`$ by zero outside the markers. The multiplier of the translation in (7) is

```math
m_j(\xi)=w\sum_{\ell:s_j(\ell)\ne0}\frac{s_j(\ell)}{H_\ell}
       \sum_{r'=2^\ell}^{2^{\ell+1}-1}\frac{\cos(r'\xi)}{r'},\qquad -\pi\le\xi\le\pi .
```

It vanishes at zero because the two groups have equal lengths. Each normalized band sum has modulus at most one. For $`\xi\ne0`$ put $`y=\log_2(1/|\xi|)`$. If $`y\ge l_j+K`$, subtract the value at zero on every band. Using $`|1-\cos v|\le C|v|`$ gives $`|m_j(\xi)|\le C\delta 2^{l_j+K-y}`$. If $`y\le l_j`$, summation by parts against geometric sums bounded by $`\pi/|\xi|`$ bounds a normalized band sum by $`C2^{y-\ell}`$. Thus $`|m_j(\xi)|\le C\delta 2^{y-l_j}`$ there. Inside the window the trivial bound is $`2\delta`$. Since the intervals $`[l_j,l_j+K]`$ have disjoint interiors and integer lengths at least one,

```math
\sup_\xi\sum_j |m_j(\xi)|^2\le C\delta^2 .
```

Parseval entry by entry, $`\sum_i|D_i|_2^2\le n`$ and the center count comparable to $`n`$ give

```math
\sum_j\mathbb E_h |F_j|_2^2\le C Q^2\delta^2 . \tag{8}
```

Here we summed first over windows for the same sequence of diagonal blocks, then over pairs of calls. In particular (8) uses a circuit independent of $`h`$.

### Cancel the first-order term

Put $`\Delta_\pm=T_\pm-T_0`$. In (6) we may replace the outer $`W_\pm,R_\pm`$ by $`W_0,R_0`$ with negligible expected $`|\cdot|_1`$ error, since their operator norms are at most $`\sqrt{2Q}`$, they have $`B`$ columns and $`\|T_\pm^{-1}\|_{\rm op}\le2Q`$. Use the exact identity

```math
T_\pm^{-1}=T_0^{-1}-T_0^{-1}\Delta_\pm T_0^{-1}
 +T_0^{-1}\Delta_\pm T_\pm^{-1}\Delta_\pm T_0^{-1}.
```

In the average of the two changes the linear terms are negligible by (7), (6) and $`|Y|_1\le\sqrt Q|Y|_2`$ on $`QB`$ columns. After sandwiching by the baseline $`W_0^\dagger,R_0`$, each quadratic term has normalized trace norm at most $`4Q^2|\Delta_\pm|_2^2`$ by (6) and the product inequality. Consequently

```math
\sum_j\mathbb E_{h,t_{-j},\omega}
 \left|\frac{X_++X_-}{2}-X_0\right|_1
 \le C Q^4\delta^2+O(e^{-cL})
```

by (7)–(8), where $`t_{-j}`$ lists all the other splits. Conditional expectation of $`\chi_j X_u`$ over $`t_j`$ gives half the displayed difference. Testing against each $`\Gamma(e_j(h))`$ of norm one proves (5).

Combining (4) and (5) gives $`Q^4\ge c\sqrt M`$ and hence the stated bound.

## Scope

The same proof works for recovery of just the path coordinates, setting every other coordinate to zero. It also covers any fixed-divisor surrogate with total error as in (1). The proof uses the full borrowed dimension in the input and output blocks. It gives no such estimate for a selected small subspace of borrowed inputs, or for initialized helpers. A circuit for the original update only needs joint accuracy on that update. It can use a different comparison, combine several factors without exposing this block, or exploit a signed gain directly. This lower bound leaves the unrestricted improvement rate open.
