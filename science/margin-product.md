# A lower bound for cancelling the cosine commutator

[Many unknown splits](margin-many.md) · [Cosine comparison](margin-cosine.md#remove-the-real-skew-term) · [General bounds](endpoint-margin.md)

One could try to cancel the skew part of a product directly, without first recovering the real phase vector. We give a call lower bound for this weaker requirement. A second set of redistributions changes the right factor in the product. Randomizing their signs lets us measure its full contribution while bounding the fourth moment of the corresponding query matrices.

## Statement

Use the zero tree with $`0\lt \beta\le1/8`$, $`n=2^L-2`$, $`q=\lceil\ln L\rceil`$, root $`x`$ and markers numbered $`1,\ldots,n`$. Use the [threshold root and exceptional mass](threshold.md#the-sharp-infimum) $`z_*,x_*`$. For a real unit response $`u`$ on the markers and distinguished marker $`h`$ with $`u_h^2=x_*`$ put

```math
x_i=u_i^2,\quad \alpha(X)=\arctan\frac{\tan^2(\beta\sqrt X/2)}{z_*},\quad
\alpha_i=\alpha(x_i),\quad \phi_i=\sum_l\operatorname{sgn}(i-l)\alpha_l .
```

For each nonempty bit prefix $`c`$ at depth $`1\le d\le L`$ let $`c_d(i)`$ be the prefix of marker $`i`$ at that depth, $`h_d=c_d(h)`$, and $`m_{dc}=\sum_{i:c_d(i)=c}x_i`$. The vectors and statistic are those of the cosine comparison,

```math
(v_0)_{dc}=\frac1{\sqrt L}\sum_{i:c_d(i)=c}\sin\alpha_i\cos\phi_i,\qquad
b_{dc}=\frac1{\sqrt L}\operatorname{sgn}(c-h_d)m_{dc},\qquad D=\|b\|^2 .
```

Here $`c`$ is compared to $`h_d`$ in binary order.

Take any zero-initialization unitary circuit $`C_u`$ with $`Q`$ calls to $`I-|x-u\rangle\langle x-u|`$, arbitrary known unitaries and finite borrowed dimension $`B`$. Inverse calls and arbitrary enabling projectors on the side space of dimension $`B`$ are allowed. Let $`X_u=J_{\rm out}^\dagger C_u J_{\rm in}`$ for fixed isometries from $`\mathbb C^B`$ into the full space. Let $`\Gamma`$ be linear on real vectors with Hermitian matrices satisfying

```math
\Gamma(y)\Gamma(z)+\Gamma(z)\Gamma(y)=2(y\cdot z)I_B .
```

Unused borrowed registers can appear as identity factors. All $`B`$ columns and rows are tested. The circuit, isometries and representation are fixed before the response is chosen. Write $`\operatorname{tr}_B=\operatorname{Tr}/B`$, $`[A,H]=AH-HA`$ and $`|A|_1=\operatorname{tr}_B\sqrt{A^\dagger A}`$.

**Theorem.** Fix $`B_0\ge1`$, $`C_{\rm err}\gt 0`$ and $`a\ge0`$. There are symmetric squared profiles with arbitrary signs on the square roots and $`D\ge c_\beta q^2/L^2`$ on which the requirement

```math
\left| X_u-X_u^\dagger-\frac{[\Gamma(v_0),\Gamma(b)]}{B_0}\right|_1
\le C_{\rm err} q^a D \tag{1}
```

for every draw forces

```math
\boxed{ Q=\Omega_{\beta,B_0,C_{\rm err},a}
       \left(\frac{L^{1/48}}{q^{(9+a)/48}}\right). }
```

Matching the product $`\Gamma(v_0)\Gamma(b)/B_0`$ to this accuracy in operator norm would imply (1) up to a factor of two. This obstruction also applies when only the skew part is prescribed.

## Two sets of redistributions

Take $`\eta\gt 0`$ fixed and small, with

```math
M=\left\lfloor\eta\sqrt{L/q^{1+a}}\right\rfloor,\quad
K=\lfloor L/(12M)\rfloor,\quad b_1=\lfloor K/q^2\rfloor,\quad
N=\lfloor L/(100q^2)\rfloor .
```

Choose $`h`$ uniformly among the integers in $`[2^{L-2},3\cdot2^{L-2})`$. Use mass $`x_*`$ at $`h`$. Each of the following two lists carries mass $`(1-x_*)/2`$. All choices are independent, including independent fair signs on the square roots. Couple all comparisons using the same center and signs on the square roots.

**Long windows.** Take $`M`$ consecutive windows of $`K`$ band indices starting at $`\lceil L/3\rceil`$, writing $`l_j`$ for the start of window $`j`$. Band $`\ell`$ is $`2^\ell\le r\lt 2^{\ell+1}`$. Write $`s_j(\ell)=1`$ on the first $`b_1`$ bands of that window, $`-1`$ on the last $`b_1`$ and zero elsewhere. In each used band of window $`j`$ put

```math
x_{h\pm r}=\frac{w}{rH_\ell}(1+t_js_j(\ell)/2),\qquad
H_\ell=\sum_{r=2^\ell}^{2^{\ell+1}-1}1/r,\qquad
w=\frac{1-x_*}{8Mb_1},\quad \delta=b_1w .
```

Independently take $`\Pr(t_j=0)=1/2`$, $`\Pr(t_j=\pm1)=1/4`$ for each sign. Write $`\chi_j=2t_j^2-1`$.

**Short windows.** For integers $`S\gt 0`$ use the triangular kernel $`p_S(r)=(1-|r|/S)_+/S`$ on all integers. It has sum one. Take

```math
f_S(r)=\sum_{i=0}^3 c_i p_{2^i S}(r),\qquad
\sum_{i=0}^3 c_i y^i=(y-1)(y-1/2)(y-1/4).
```

Then $`\sum_r f_S(r)=0`$. Both the constant and linear terms in $`|r|`$ vanish for $`|r|\le S`$, so $`f_S`$ is supported on $`S\lt |r|\lt 8S`$. On $`4S\le |r|\le6S`$ only the last triangle contributes and $`f_S(r)\ge1/(32S)`$. Thus $`Z_S=\sum_r|f_S(r)|`$ is bounded above and below by positive constants.

For $`1\le l\le N`$ let $`S_l=2^{\lceil3L/5\rceil+4(l-1)}`$. The supports are disjoint, above the long windows and within distances $`2^{2L/3}`$ for large $`L`$. Take independent fair signs $`\sigma_l`$ and put, for signed distances in the corresponding support,

```math
x_{h+r}=\frac{w'}{Z_{S_l}}\big(|f_{S_l}(r)|+\tfrac12\sigma_l f_{S_l}(r)\big),
\qquad w'=\frac{1-x_*}{2N}.
```

All other masses are zero. In particular each list is symmetric about $`h`$, and both $`w,w'`$ have order $`q^2/L`$. The largest weak mass is exponentially small in $`L`$.

The long windows alone give $`D\ge c_\beta q^2/L^2`$ since at cell size $`2^\ell`$ the used band is off the path in at most four cells with total mass at least $`w`$. Also

```math
\mathbb E_h D\le C_\beta q^2/L^2 . \tag{2}
```

Indeed each occupied band $`\ell`$ has total mass $`O(w)`$ and point masses $`O(w2^{-\ell})`$. At cell size $`2^k`$ the expected sum of squared off-path masses from that band alone is $`O(w^2 2^{-|k-\ell|})`$. For $`k\le\ell`$ use the maximum mass per cell. Otherwise a contribution requires a center within $`2^{\ell+1}`$ of a boundary, an event of probability $`O(2^{\ell-k})`$. Sum the square roots over occupied bands before squaring. The sum of the geometric factors $`2^{-|k-\ell|/2}`$ is bounded, and there are $`O(L/q^2)`$ occupied bands. Summing over $`k`$ and dividing by $`L`$ proves (2).

## A joint test for the skew part

Let $`e_j(h)`$ be the unit vector uniform on the path coordinates at cell sizes $`2^k`$ with $`l_j+K/3\le k\le l_j+2K/3`$. As in the [many-split test](margin-many.md), except with probability $`O(2^{-K/5})`$ for each such $`k`$, the cell includes all earlier long windows and just the nearer group of window $`j`$. The distance to the closest boundary need only be at least $`2^{l_j+b_1}`$. Short windows never enter. On this event the phase intervals $`[\phi_i-\alpha_i,\phi_i+\alpha_i]`$ of the cell concatenate to a symmetric interval of radius

```math
\theta_j+\kappa\delta t_j+O(e^{-cL}),\qquad
\theta_j=\alpha(x_*)+\kappa(4(j-1)\delta+2\delta),\qquad
\kappa=\beta^2/(4z_*).
```

This uses $`\alpha(X)=\kappa X+O_\beta(X^2)`$ at zero. Hence $`\sqrt L(v_0)_{dc}`$ is the sine of that radius by integration of cosine. For arbitrary centers its magnitude is at most one by integration over the cell. Since $`0\lt \alpha(x_*)\le\theta_j\le\pi/2+\arctan z_*\lt 1.6`$, averaging the sine against $`-\chi_j`$ gives at least $`c_\beta\delta^2`$ on good centers up to exponentially small error, by the factor $`(1-\cos(\kappa\delta))/2`$. In particular

```math
-\mathbb E_{h,t}\chi_j\,e_j(h)\cdot v_0\ge c_\beta\delta^2/\sqrt M. \tag{3}
```

All these path coordinates are independent of $`\sigma`$ even on bad centers, since the short windows have equal phase totals on both sides and are entirely outside these cells.

Choose a prefix cell of size $`S_l`$ contained in $`[h+4S_l,h+6S_l)`$, taking the first aligned one. Denote its coordinate unit vector by $`v_l(h)`$. The vectors $`v_l(h)`$ are orthonormal and off the path. Set

```math
y=\frac1{\sqrt N}\sum_l\sigma_l v_l(h),\qquad e=\sum_j\chi_j e_j(h).
```

Then $`\|y\|=1`$, $`\|e\|=\sqrt M`$ and $`e\cdot y=e\cdot b=0`$. The sign average of $`y\cdot b`$ is a scalar $`d_0(h)`$ independent of $`t`$. Each selected cell contains $`S_l`$ points at which $`f_{S_l}\ge 1/(32S_l)`$, with $`f_{S_l}\le C/S_l`$ everywhere. Writing $`I_l`$ for this cell gives

```math
d_0(h)=\frac{w'}{2\sqrt{NL}}\sum_l\frac{1}{Z_{S_l}}
  \sum_{i\in I_l} f_{S_l}(i-h)
\asymp_\beta w'\sqrt{N/L}\asymp_\beta q/L .
```

Multiplying the good-center sine estimate by $`d_0(h)`$ and bounding the bad-center cost with the upper bound gives

```math
-\mathbb E_{h,t,\sigma} (e\cdot v_0)(y\cdot b)
\ge c_\beta\sqrt M\,\delta^2 q/L . \tag{4}
```

Test the extracted block by

```math
\mathcal T(X)=-\mathbb E\operatorname{Re}\operatorname{tr}_B\Gamma(y)\Gamma(e)X_u .
```

The testing matrix is skew-Hermitian of operator norm $`\sqrt M`$, so this tests $`(X_u-X_u^\dagger)/2`$. Anticommuting the generators and using cyclicity of trace gives

```math
\operatorname{tr}_B \Gamma(y)\Gamma(e)[\Gamma(v_0),\Gamma(b)]/2
=(e\cdot v_0)(y\cdot b)-(y\cdot v_0)(e\cdot b).
```

The last term vanishes. By (1), (2) and (4),

```math
\mathcal T(X)\ge \sqrt M\left(
 c_\beta\delta^2 q/(B_0 L)-C'_\beta C_{\rm err}q^{2+a}/L^2\right)
\ge c_{\beta,B_0}\sqrt M\,\delta^2 q/L . \tag{5}
```

Here $`\delta=(1-x_*)/(8M)`$, and $`\eta`$ is chosen sufficiently small.

## Query matrices

We prove the converse estimate, for $`1\le Q\le L`$,

```math
|\mathcal T(X)|\le C Q^6 M^{1/4}\delta^2 w'+O(e^{-cL}). \tag{6}
```

For $`Q=0`$ the test vanishes by centering. Larger budgets than $`L`$ already meet the theorem.

Use $`|Y|_2^2=\operatorname{tr}_B Y^\dagger Y`$ and $`|Y|_4^4=\operatorname{tr}_B[(Y^\dagger Y)^2]`$, keeping denominator $`B`$ on every stack. Call errors negligible if their root mean squared $`|\cdot|_2`$ is $`O(e^{-cL})`$ for some $`c\gt 0`$, allowing polynomial factors by decreasing $`c`$. We recall the details of the [many-split reduction](margin-many.md) needed here.

Let $`V`$ be the identity-query circuit, $`V_p`$ its prefix in port coordinates and $`E_p`$ the enabling projector at call $`p`$. Stack rows $`\Pi_p=E_p(\langle x-u|\otimes I_B)V_p`$ and put

```math
T=I+\operatorname{strictLower}(\Pi\Pi^\dagger),\qquad R=\Pi J_{\rm in},\quad W=\Pi V^\dagger J_{\rm out}.
```

Then

```math
X_u=J_{\rm out}^\dagger VJ_{\rm in}-W^\dagger T^{-1}R,\quad
\|T^{-1}\|_{\rm op}\le2Q,\quad
\|W^\dagger T^{-1}\|_{\rm op},\ \|T^{-1}R\|_{\rm op}\le\sqrt{2Q}. \tag{7}
```

Indeed the circuit in prefix coordinates is the product of $`I-\Pi_p^\dagger\Pi_p`$ in call order. Forward substitution gives row $`p`$ of $`T^{-1}\Pi`$ as $`\Pi_p`$ times the preceding reflections. Telescoping proves the formula. Backward substitution gives column $`p`$ of $`\Pi^\dagger T^{-1}`$ as the later reflections times $`\Pi_p^\dagger`$. The inverse itself has identity diagonal and blocks below it equal to $`-\Pi_p`$ times the intervening reflections times $`\Pi_r^\dagger`$ for $`r\lt p`$, each of norm at most two.

Vary $`t_j`$ with other long splits fixed and replace the short signs simultaneously by $`\nu\sigma`$ for $`\nu=\pm1`$. Write $`T_{t_j,\nu}`$ for the actual matrices. Up to negligible errors over the signs on the square roots, $`R,W`$ do not change and

```math
T_{\pm1,\nu}-T_{0,\nu}=\pm F_j,\qquad
T_{s,+}-T_{s,-}=2G_\sigma\quad(s=0,\pm1).
```

For each block $`p\gt r`$ take the diagonal data blocks $`D_i`$ of $`V_p V_r^\dagger`$ multiplied by $`E_p,E_r`$ on the left and right. Extend by zero off the markers. In that block $`F_j`$ is the long-window sum

```math
(F_j)_{pr}=\sum_{\ell:s_j(\ell)\ne0}\frac{w s_j(\ell)}{2H_\ell}
  \sum_{v=2^\ell}^{2^{\ell+1}-1}\frac{D_{h+v}+D_{h-v}}{v},
```

and the short-window sum is

```math
(G_\sigma)_{pr}=\frac{w'}2\sum_l\frac{\sigma_l}{Z_{S_l}}\sum_{v\in\mathbb Z} f_{S_l}(v)D_{h+v}.
```

Both stacks vanish on and above the diagonal. To justify the reduction, a fixed isometry with $`B`$ columns has squared normalized row-block norms summing to one. Sign averaging therefore bounds the mean squared weak contribution to each row of $`R,W`$ by the largest weak mass. For a Gram block the sum of squared normalized block norms in each row or column of $`V_p V_r^\dagger`$ is one. Hence terms pairing a weak index to the root or $`h`$ have the same bound up to a constant. For distinct weak indices, sign orthogonality up to reversal gives at most twice the sum of squared normalized block norms weighted by $`x_i x_{i'}`$, again exponentially small. Terms involving only the root and $`h`$ are unchanged. The weak diagonal terms are exactly the sums displayed.

The long-window estimates are

```math
\|F_j\|_{\rm op}\le C Q\delta,\qquad
\sum_j\mathbb E_h |F_j|_2^2\le C Q^2\delta^2 . \tag{8}
```

For the first use absolute summation. For the second, at frequency $`0\lt |\xi|\le\pi`$ put $`z=\log_2(1/|\xi|)`$. The multiplier of each long convolution is bounded by $`C\delta 2^{-\operatorname{dist}(z,[l_j,l_j+K])}`$. Indeed use the absolute sum inside, subtract the zero-frequency value when $`z`$ exceeds the window and use $`|1-\cos(v\xi)|\le C|v\xi|`$. When $`z`$ is below the window, summation by parts against geometric sums of modulus at most $`\pi/|\xi|`$ bounds each normalized band by $`C2^{z-\ell}`$. At zero the multiplier vanishes. The squared bounds sum to $`O(\delta^2)`$ by disjoint interiors. Parseval entry by entry with $`\sum_i |D_i|_2^2\le n`$ and a center count comparable to $`n`$ proves (8) after summing the blocks.

## A fourth moment on the short windows

The key extra bound is

```math
\mathbb E_{h,\sigma}|G_\sigma|_4^4\le C Q^4 (w')^4 . \tag{9}
```

First treat one block. Choose a common uniform integer translation of the nested grids of dyadic intervals, modulo the largest length $`8S_N`$. For the translated grid write $`P_s D`$ for the average of $`D`$ in the length-$`s`$ cell containing the argument. Two integers separated by $`v`$ are in the same cell with probability $`(1-|v|/s)_+`$. Thus averaging $`P_s D`$ over translations gives exactly convolution by $`p_s`$. Since $`\sum c_i=0`$, the combination $`\sum_{i=0}^3 c_i P_{2^i S_l}D`$ is a bounded linear combination of the three differences

```math
P_{2^i S_l}D-P_{2^{i+1} S_l}D,\qquad 0\le i\le2 .
```

We can bound the fourth moment before averaging over translations and one difference at a time. Indeed $`|\mathbb E A|_4^4\le\mathbb E|A|_4^4`$ follows from $`(\mathbb E A)^\dagger(\mathbb E A)\preceq\mathbb E A^\dagger A`$, monotonicity of the trace of the square on positive matrices and Cauchy–Schwarz. The same bound with an absolute factor holds for three summands.

For a fixed grid sum over all complete largest cells intersecting the markers. Their total length is at most $`n+16S_N=O(n)`$ and they contain all centers. The average of a nonnegative quantity over $`h`$ is at most a fixed constant times its average over these cells. Let $`\mathbb E_*`$ denote uniform averaging over their union. In this paragraph denote the block sequence $`i\mapsto D_i`$ by $`A`$. In order from coarse to fine, write $`A_m`$ for its conditional cell averages down to singletons. The differences $`d_m=A_m-A_{m-1}`$ have conditional mean zero at the previous depth. Each has norm at most two. Given the cell at depth $`m`$, the conditional sum of future squares satisfies

```math
\mathbb E_*\left[\sum_{i\gt m}d_i^\dagger d_i\ \middle|\ \text{depth }m\right]
=\mathbb E_*[A^\dagger A\mid\text{depth }m]-A_m^\dagger A_m\preceq I_B.
```

This follows by expanding each square and taking the previous cell average. The same inequality holds with adjoints reversed. In particular $`\sum_m \mathbb E_*|d_m|_2^2\le1`$. In the trace of $`(\sum_m d_m^\dagger d_m)^2`$ the diagonal terms cost at most four in expectation. Pairing each earlier square with the sum of later squares costs at most one by conditioning. Therefore

```math
\mathbb E_*\operatorname{tr}_B\left[\left(\sum_m d_m^\dagger d_m\right)^2\right]\le6,\qquad
\mathbb E_*\operatorname{tr}_B\left[\left(\sum_m d_m d_m^\dagger\right)^2\right]\le6 .
```

These bounds apply up to a constant to any subsequence with bounded scalar multipliers by positivity and monotonicity of the trace of the square.

For each of the three differences the weighted matrices $`U_l`$ are such a subsequence, since the scales for different $`l`$ are distinct and $`1/Z_{S_l}`$ is bounded. Expanding $`|\sum_l \sigma_l U_l|_4^4`$ and averaging the signs leaves only pairings. The adjacent and outer pairings are controlled by the traces of the two squared sums just bounded. For the crossing pairing use

```math
|\operatorname{tr}_B(U_i^\dagger U_j U_i^\dagger U_j)|
\le |U_i^\dagger U_j|_2^2
```

by Cauchy–Schwarz and sum to obtain the second squared sum again. Counting the nonnegative fully diagonal terms more than once is harmless. This proves the block estimate $`C(w')^4`$.

Finally, for compatible square matrices,

```math
|AB|_2^2=\operatorname{tr}_B(A^\dagger A B B^\dagger)\le |A|_4^2|B|_4^2 .
```

Expanding the fourth moment of the stack gives at most $`Q^4`$ traces of products of four blocks. Apply Cauchy–Schwarz to the two halves of each product, the last inequality and Cauchy–Schwarz in expectation to bound each by $`C(w')^4`$. This proves (9).

## Two long differences and one short difference

Condition on the other long splits and the base signs $`\sigma`$. For $`\nu=\pm1`$ let

```math
Y_\nu=(X_{1,\nu}+X_{-1,\nu})/2-X_{0,\nu}.
```

Averaging against $`\chi_j`$ gives $`Y_\nu/2`$. The vector $`y`$ changes sign under $`\sigma\mapsto-\sigma`$. Since $`\Gamma(y)\Gamma(e_j(h))`$ has norm one, it follows that

```math
|\mathcal T(X)|\le \frac14\sum_j\mathbb E|Y_+-Y_-|_1 . \tag{10}
```

In (7) freeze $`W,R`$ throughout this comparison at their values for $`(0,+)`$. This costs negligible expected trace norm by the row estimates, since $`W,R`$ have operator norms at most $`\sqrt{2Q}`$ and $`B`$ columns. Write $`H_{s,\nu}=T_{s,\nu}^{-1}`$. For $`\Delta=T_{s,\nu}-T_{0,\nu}`$ use the exact expansion

```math
H_{s,\nu}=H_{0,\nu}-H_{0,\nu}\Delta H_{0,\nu}
        +H_{0,\nu}\Delta H_{s,\nu}\Delta H_{0,\nu}.
```

Substituting $`\Delta=s F_j`$ for $`s=\pm1`$ leaves negligible errors. Indeed all other operator norms grow at most polynomially and $`|Z|_1\le\sqrt Q|Z|_2`$ on stacks of $`QB`$ columns. The linear term cancels. Thus $`Y_\nu`$ is, up to negligible expected trace norm, the negative average over $`s=\pm1`$ of

```math
W^\dagger H_{0,\nu} F_j H_{s,\nu} F_j H_{0,\nu}R .
```

Subtract the two $`\nu`$ values by telescoping the three inverse factors. At the changing slot use

```math
H_{r,+}-H_{r,-}=-H_{r,+}(T_{r,+}-T_{r,-})H_{r,-}
                 =-2 H_{r,+}G_\sigma H_{r,-}
```

up to negligible errors, with $`r=0`$ or $`s`$. Each resulting product contains the three matrices $`F_j,F_j,G_\sigma`$ in some order. There are two interior inverses of norm at most $`2Q`$. Each outer inverse together with $`W^\dagger`$ or $`R`$ has norm at most $`\sqrt{2Q}`$ by (7) after restoring the matching outer projection, again with negligible expected trace cost.

The normalized trace norm of each product is therefore bounded, apart from these errors, by

```math
C Q^3 |F_j|_2\,|F_j|_4\,|G_\sigma|_4
\le C Q^3 (Q\delta)^{1/2}|F_j|_2^{3/2}|G_\sigma|_4 .
```

Indeed pair $`G_\sigma`$ with an adjacent $`F_j`$ across the intervening inverse, using $`|AB|_2\le |A|_4|B|_4`$. Pair the result with the other $`F_j`$ using $`|AB|_1\le |A|_2|B|_2`$. Multiplication by a bounded factor costs at most its operator norm in these inequalities. Finally $`|F_j|_4^4\le\|F_j\|_{\rm op}^2|F_j|_2^2`$ and (8) give the second bound.

By Hölder's inequality in the randomness and then the sum over $`j`$,

```math
\sum_j\mathbb E |F_j|_2^{3/2}|G_\sigma|_4
\le \left(\sum_j\mathbb E |F_j|_2^2\right)^{3/4}
      \left(M\mathbb E|G_\sigma|_4^4\right)^{1/4}
\le C (Q\delta)^{3/2} M^{1/4}Q w' .
```

This proves (6) by (10). Combining with (5) and $`w'\asymp_\beta q^2/L`$ yields $`Q^6\ge c M^{1/4}/q`$. Substitution of $`M`$ proves the theorem.

## Scope of the cancellation requirement

In the [single cosine comparison](margin-cosine.md#remove-the-real-skew-term) the uncorrected real term on the two critical directions has opposite signs and is proportional to $`\mathrm i[\Gamma(v_0),\Gamma(b)]`$. If one cancels it by subtracting a single fixed-divisor block with skew part $`X_u-X_u^\dagger`$, positivity on both directions forces (1) whenever the common positive term and other errors are $`O(q^aD)`$ in operator norm. Indeed if $`H\pm \mathrm i Z\succeq0`$ with $`Z`$ skew-Hermitian and $`\|H\|_{\rm op}\le C q^a D`$, then $`\|\mathrm i Z\|_{\rm op}\le C q^a D`$. For the displayed comparison the common dot product is $`O(D)`$ on these profiles, since off the path each sine coordinate is bounded by $`C m_{dc}/\sqrt L`$.

This conclusion assumes a single commutator on the full borrowed space and a matching skew block at the stated normalization. A sum of differently conjugated comparisons might cancel errors only after addition. A different comparison may have no such term at all. The proof gives no lower bound for those alternatives or for the unrestricted update.
