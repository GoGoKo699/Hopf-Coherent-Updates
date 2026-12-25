# How much of a chain's order matters?

[Sharp threshold](threshold.md) · [Simulation without initialized helpers](order.md) · [Science guide](README.md)

Apply real rotations against successive markers, each with root row $`(\cos\theta_j,\sin\theta_j)`$. This sign convention absorbs the minus in the [update](model.md#the-update). Put $`g=\|\theta\|_2\le1/8`$ and let $`U`$ be the product.

**Chain estimate.** For any fixed $`\delta\gt0`$ there is a continuous real orthogonal approximation $`\widehat U`$ whose largest absolute relative eigenangle is at most $`A(g)+\delta`$, uniformly in the length. Here $`A(g)=2\arctan z(g)`$ comes from the [scalar equation](threshold.md#the-sharp-infimum). The approximation compares the order of two entries only when both have magnitude bounded away from zero by a constant depending on the tolerance.

The idea is to remove two equal rotations involving the root. The unexplained order then lies entirely on the markers. Only one complex direction can violate the required positive matrix inequality. We correct its error with a sum over ordered pairs, keeping control of all orthogonal directions.

## Exact factorization

For $`b_j=\theta_j/2`$ and $`t_j=\tan b_j`$, use any $`z\gt0`$ and set

```math
\begin{aligned}
r&=t/\sqrt z,\qquad p_j=r_j^2,\\
S_{ij}&=\operatorname{sgn}(i-j)r_i r_j,\\
T&=\begin{pmatrix}0&t^T\\-t&0\end{pmatrix},\\
C(Y)&=(I+Y)(I-Y)^{-1}.
\end{aligned}
```

Let $`D=(I+tt^T)^{-1/2}`$ and $`H=(I+T)(I-T^2)^{-1/2}`$. Then $`H^2=C(T)`$ and

```math
\begin{aligned}
G&=T-\operatorname{diag}(0,zS),\\
U&=C(G)\\
&=H\operatorname{diag}(1,C(-zDSD))H.
\end{aligned}
```

For input $`x`$ and output $`y`$ let $`v_j`$ be the root after step $`j`$. The half-angle formulas give

```math
\begin{aligned}
v_j-v_{j-1}&=t_j(x_j+y_j),\\
y_j-x_j&=-t_j(v_j+v_{j-1}).
\end{aligned}
```

The sum of the two root values is $`x_0+y_0`$ plus the increments before $`j`$ minus those after $`j`$. Substitution gives $`y-x=G(y+x)`$.

For $`Q=C(T)^TC(G)`$ multiply $`Q\pm I`$ on the left by $`I+T`$ and on the right by $`I-G`$. The results are $`2(I-TG)`$ and $`2(G-T)`$ respectively. Thus, with $`L=H^T\binom{0}{I}=\binom{-t^T}{I}D`$,

```math
\begin{aligned}
&(Q-I)(Q+I)^{-1}\\
&=(I+T)^{-1}(G-T)(I-TG)^{-1}(I+T)\\
&=L(-zDSD)L^T .
\end{aligned}
```

Here $`I-TG`$ is block upper triangular with lower block $`I+tt^T`$. Conjugate back to get the factorization.

## Phase and critical plane

Use $`\mathrm i`$ for the imaginary unit. Set

```math
\begin{aligned}
\alpha_j&=\arctan p_j,\quad R=\sum_j\alpha_j,\\
a_j&=2\sum_{k\lt j}\alpha_k-R,\quad \phi_j=a_j+\alpha_j,\\
u_j&=r_j\cos\alpha_j\,e^{\mathrm i\phi_j}.
\end{aligned}
```

The identity $`2\mathrm i r_j u_j=e^{\mathrm i a_{j+1}}-e^{\mathrm i a_j}`$ telescopes. Hence $`r^Tu=\sin R`$ and $`(\mathrm i Su)_j=u_j-r_j\cos R`$. When $`\sin R\ne0`$,

```math
M_0=I-\cot R\,rr^T-\mathrm i S,\qquad M_0u=0 .
```

For real $`c`$ and $`s\gt0`$ put $`P=\prod_j(1+\mathrm i p_j/s)`$. Then

```math
\det(I+c rr^T-\mathrm i S/s)
=\operatorname{Re}P+cs\operatorname{Im}P.
```

Indeed every size-$`k`$ principal minor of the matrix with entries $`c-\mathrm i\operatorname{sgn}(i-j)/s`$ equals $`(-1/s^2)^{\lfloor k/2\rfloor}`$ times $`1`$ for even $`k`$ or $`c`$ for odd $`k`$. Subtract successive rows from the bottom up, leaving two entries $`-\mathrm i/s`$ in each changed row, and expand the first row. Summing the minors with their weights $`\prod p_j`$ gives the identity.

For $`M=I+zrr^T-\mathrm i S`$, the sign of a leading determinant is the sign of $`\cos R_j+z\sin R_j`$ at its partial phase sum. Thus $`M\succeq0`$ if $`R\le F(z)=\pi/2+\arctan z`$, by strict positivity below the threshold and continuity from scaling $`r`$ up to equality.

At equality $`M=M_0`$ and $`DMD=I-\mathrm i DSD`$. Hence $`D^{-1}u`$ is an eigenvector of $`-zDSD`$ with eigenvalue $`\mathrm i z`$. Its real and imaginary parts span a plane on which $`C(-zDSD)`$ displaces each unit vector by $`d(z)=2z/\sqrt{1+z^2}`$. This is the plane used in the [hard input](threshold.md#a-hard-input-with-a-middle-marker).

## Excess phase comes from pairs

Assume $`g\gt0`$ and now take $`z=z(g)`$. We will construct a real skew correction $`E`$ for each $`0\lt\tau\lt z/10`$ satisfying

```math
M+\mathrm i E\succeq-2\tau I,\qquad
\|E\|_{\rm F}\le0.08.
```

By the [scalar estimates](threshold.md#why-the-maximum-has-one-exceptional-position), $`z\lt0.0025`$, $`\sum p_i\lt1.58`$ and $`\Delta=R-F(z)=\sum_i f_z(p_i)-\delta_*`$. Use a piecewise linear cutoff $`\eta_i`$ in $`p_i`$, zero up to $`\tau`$ and from $`2.2z`$ onward, one on $`[2\tau,2.1z]`$ and linear in the two gaps. Let

```math
\begin{aligned}
y_i&=\eta_i\sin\alpha_i,\qquad s=\sum_i y_i,\\
J&=(s^3-\sum_i y_i^3)/3.
\end{aligned}
```

We need three bounds.

```math
\begin{aligned}
\Delta&\le3.4\cdot10^{-6},\\
\Delta&\le0.15J+0.01\tau,\\
\Delta&\le0.006J+0.01\tau\quad(s\ge0.035).
\end{aligned}
```

Put $`P(y)=0.667zy^2-y^3/3`$. For $`p_i\le2.2z\le0.0055`$ the scalar bound implies $`f_z(p_i)\le P(\sin\alpha_i)`$ using $`\sin\alpha_i=p_i/\sqrt{1+p_i^2}`$. On the upper taper $`f_z\le0`$ and $`P(y_i)`$ is at least the lesser of zero and the untapered value. Larger entries contribute no positive phase. Below $`2\tau`$, $`P(y_i)\ge0`$ and the omitted cost is at most $`(4/3)z\tau\sum p_i\lt0.01\tau`$. Thus

```math
\Delta-0.01\tau\le\sum_i P(y_i)-\delta_*.
```

Without the lower cutoff, completing a square gives $`P(y)\le0.334z^2y`$ and proves the first bound. For $`s\ge0.035`$, $`3J\ge s^3(1-(0.0055/s)^2)`$ gives the third.

For the second suppose $`\Delta\gt0.01\tau`$. Then $`0.667zs^2\gt0.394z^3`$, so $`s\gt0.768z`$. Write $`v=\sum y_i^2/s^2`$ and $`r_3=\sum y_i^3/s^3`$. Cauchy–Schwarz gives $`r_3\ge v^2`$. Expanding the sum over three distinct indices gives $`1-3v+2r_3\ge0`$. With $`x=z/s`$, maximizing a cubic yields

```math
\begin{aligned}
3(\Delta-0.01\tau)/s^3
&\le 2.001xv-r_3-1.182x^3\\
&\le1.003v^{3/2}-r_3 .
\end{aligned}
```

On $`[0,1/2]`$, $`1.003v^{3/2}-0.85v^2`$ increases to less than $`0.15`$. On $`[1/2,0.95]`$, the convex function $`1.003v^{3/2}-0.85(3v-1)/2`$ is below $`0.15`$ at both endpoints. These give $`1.003v^{3/2}-r_3\le0.15(1-r_3)`$.

For $`v\gt0.95`$ a largest $`y_i`$ is at least $`vs`$. Cancel its actual $`f_z(p_i)`$ against $`\delta_*`$. The others cost at most $`0.667zs^2(1-v)^2+0.01\tau`$. Since $`r_3\le v`$, $`3J\ge s^3(1-v)`$. Together with $`s\gt0.768z`$ this proves the second bound, including $`v=1`$.

## An ordered correction

When $`\Delta\le0`$ take $`E=0`$. Otherwise $`\pi/2\lt R\lt\pi/2+0.00251`$ and $`\sin R\gt0.999`$. For the standard marker vectors $`e_i`$ and $`c=0.06`$ set

```math
\begin{aligned}
w_i&=\eta_i r_i e_i+c\,y_i\,r/\sin R,\\
V&=\sum_{i\gt j}(w_iw_j^T-w_jw_i^T).
\end{aligned}
```

The common term makes even widely separated pairs useful. Without it, markers at opposite ends can contribute negatively when their phase separation exceeds $`\pi`$.

### Gain on the critical vector

Since $`w_i^Tu=y_i(e^{\mathrm i\phi_i}+c)`$,

```math
\begin{aligned}
u^\dagger\mathrm i Vu&=2\sum_{i\gt j}y_i y_j f_{ij},\\
f_{ij}&=\sin d+c(\sin\phi_i-\sin\phi_j),\\
d&=\phi_i-\phi_j.
\end{aligned}
```

For $`i\gt j`$, $`0\le d\le2R`$ and $`|(\phi_i+\phi_j)/2|\le R-d/2`$. Hence $`f_{ij}\ge f(d)`$ where

```math
\begin{aligned}
f(d)&=(1+c\cos R)\sin d\\
&\quad+c\sin R(1-\cos d).
\end{aligned}
```

On $`[0,\pi/2]`$ this is at least $`0.999\sin d`$. On $`[\pi/2,2R]`$ the second derivative is nonpositive, including the part beyond $`\pi`$ where $`-\sin d\le0.00502`$ and $`\cos d\lt-0.999`$. Both endpoint values exceed $`0.114`$. The chord on this interval gives $`f(d)\ge0.999(2R-d)/(2R-\pi/2)`$. Thus everywhere $`f(d)\ge0.62\min(d,2R-d)`$.

For $`s=0`$, $`V=J=0`$. Otherwise pack consecutive intervals of lengths $`2y_i`$ in order. Their center separations $`d_0=y_i+y_j+2\sum_{j\lt k\lt i}y_k`$ obey $`d_0\le d`$ and $`2s-d_0\le2R-d`$ because $`y_k\le\alpha_k`$. Then

```math
\begin{aligned}
\sum_{i\gt j} y_i y_j d_0&=J,\\
\sum_{i\gt j} y_i y_j d_0^2&=sJ .
\end{aligned}
```

The first follows by expansion. For the second, subtract the mean within-interval variance $`\sum y_i^3/(3s)`$ from the variance $`s^2/3`$ of a uniform point on $`[0,2s]`$, then multiply by $`s^2`$. Now $`\min(d_0,2s-d_0)\ge d_0(2s-d_0)/(2s)`$. When $`s\le0.04`$, $`d_0\le0.08`$ and the two interval bounds give $`f(d)\ge0.995d_0`$. Consequently

```math
u^\dagger\mathrm i Vu\ge
\begin{cases}
1.99J & s\le0.04,\\
0.62J & s\gt0.04.
\end{cases}
```

### Cost in other directions

For complex coefficients $`l_i`$ use $`\eta_i^2p_i\le1.001 y_i`$ and Cauchy–Schwarz. Then

```math
\begin{aligned}
\left\|\sum_i l_i w_i\right\|^2&\le B^2\sum_i y_i|l_i|^2,\\
B&=\sqrt{1.001}+c\sqrt{1.58s}/\sin R .
\end{aligned}
```

Factor $`V`$ through the columns $`w_i/\sqrt{y_i}`$ on their nonzero support and the matrix $`\operatorname{sgn}(i-j)\sqrt{y_iy_j}`$. In $`Vu`$ each coefficient of $`w_i`$ has modulus at most $`(1+c)(s-y_i)`$. Using $`\sum y_i^3\le s\sum y_i^2`$ gives

```math
\begin{aligned}
\|V\|_{\rm F}&\le B^2s,\\
\|Vu\|^2&\le B^2(1+c)^2\sum_i y_i(s-y_i)^2\\
&\le3B^2(1+c)^2 J .
\end{aligned}
```

The positive eigenvalues $`\sigma`$ of $`\mathrm i S`$ solve $`\sum_i\arctan(p_i/\sigma)=\pi/2+k\pi`$ for nonnegative integers $`k`$, by the determinant identity at $`c=0`$. Each root is simple by strict negative derivative. The second largest eigenvalue is at most $`2\sum p_i/(3\pi)\lt0.34`$. Adding $`-\cot R\,rr^T\succeq0`$ to $`I-\mathrm i S`$ can only raise ordered eigenvalues. Since $`M_0u=0`$, $`M_0`$ is at least $`0.66I`$ on $`u^\perp`$.

Write $`M=M_0-d_1rr^T`$, with $`0\lt d_1=-\cot R-z\le1.001\Delta`$ by the mean value theorem. For $`x=\alpha u+v`$ with $`v\perp u`$, use $`r^Tu=\sin R`$, $`\|r\|^2\lt1.58`$ and the first phase bound to get

```math
d_1|r^Tx|^2\le1.012\Delta|\alpha|^2+0.0006\|v\|^2.
```

Here the squared triangle inequality uses factors $`1.01`$ and $`101`$.

### The full matrix inequality

Use $`\kappa=0.17`$ up to $`s=0.035`$ and $`\kappa=0.04`$ from $`s=0.04`$ onward, interpolating linearly. The quadratic form of $`M+\mathrm i\kappa V`$ is bounded below by

```math
\begin{aligned}
&|\alpha|^2(\kappa u^\dagger\mathrm i Vu-1.012\Delta)\\
&-2\kappa|\alpha|\|Vu\|\|v\|+b_0\|v\|^2,\\
&b_0=0.66-0.0006-\kappa B^2s .
\end{aligned}
```

For $`s\le0.04`$ and $`\kappa=0.17`$ we have $`B^2\le1.04`$, $`B^2(1+c)^2\le1.17`$, $`b_0\ge0.65`$. For $`s\ge0.035`$ and $`\kappa=0.04`$ the corresponding bounds are $`1.21`$, $`1.36`$, $`0.58`$, using $`s\le1.58`$. Completing the square costs at most $`\kappa^2\|Vu\|^2/b_0`$ in the coefficient of $`|\alpha|^2`$. The remaining gains per $`J`$ before subtracting $`1.012\Delta`$ satisfy

```math
\begin{aligned}
0.17(1.99)-\frac{0.17^2\cdot3(1.17)}{0.65}&\gt0.18,\\
0.04(0.62)-\frac{0.04^2\cdot3(1.36)}{0.58}&\gt0.013 .
\end{aligned}
```

These exceed $`1.012(0.15)`$ and $`1.012(0.006)`$ respectively. The phase bounds leave a lower bound of $`-0.011\tau|\alpha|^2`$ in both ranges, hence also throughout their overlap by convexity.

Since $`\|u\|^2\ge\sin^2R/1.58\gt0.63`$, this suffices. For $`0\lt\Delta\le\tau`$, also $`M\succeq-2\tau I`$ by the rank-one estimate. The continuous choice

```math
E=\min(1,\Delta/\tau)\kappa V\quad(\Delta\gt0)
```

therefore satisfies $`M+\mathrm i E\succeq-2\tau I`$ and $`\|E\|_{\rm F}\le0.08`$, including the transition from zero.

## Relative eigenangles without commutation

Use the approximation

```math
\begin{aligned}
X&=-zDSD,\\
Y&=-zDED/(1+z^2),\\
\widehat U&=H\operatorname{diag}(1,C(Y))H .
\end{aligned}
```

The relative angles are those of $`C(Y)^TC(X)`$ and a zero. Both skew norms are below $`0.005`$ since $`\|S\|\le\sum p_i`$. The resolvent identity gives $`\|C(X)-C(Y)\|\le2\|X-Y\|\lt0.02`$. By conjugate pairing it suffices to test $`\omega=e^{2\mathrm i\arctan s}`$ for $`0\le s\le1`$.

If $`\omega`$ is an eigenvalue, $`C(X)-\omega C(Y)`$ is singular. Multiply on the left by $`I-X`$, on the right by $`I-Y`$ and scale by $`\mathrm i/(1+\omega)`$. This gives $`\mathrm i(X-Y)+s(I-XY)`$. Right multiplication by $`(I+\mathrm i sY)^{-1}`$ gives the singular Hermitian matrix

```math
\mathcal H(s)=\mathrm i(X-Y)+s(I-Y^2)(I+\mathrm i sY)^{-1}.
```

Its derivative $`(I-Y^2)(I+\mathrm i sY)^{-2}\succeq0.98I`$. For $`y`$ an eigenvalue of $`\mathrm i Y`$ use

```math
\frac{1+y^2}{1+zy}=1-zy+\frac{(1+z^2)y^2}{1+zy}.
```

The last term is nonnegative. Hence

```math
\begin{aligned}
\mathcal H(z)&\succeq zI+\mathrm i[X-(1+z^2)Y]\\
&=zD(M+\mathrm i E)D\succeq-2z\tau I .
\end{aligned}
```

There is no singularity above $`z+3z\tau`$ up to one. This gives maximum absolute angle at most $`A(g)+6z\tau`$.

**Uniformity at zero.** Fix a small $`g_0\gt0`$, take $`\tau\lt z(g_0)/10`$ and use the construction for $`g\ge2g_0`$. Use identity for $`g\le g_0`$. In between, multiply both $`\log H`$ and $`Y`$ by $`(g-g_0)/g_0`$ before taking the exponential and Cayley transform. Throughout the formulas use $`z(\max(g,g_0))`$ and replace the divisor $`\sin R`$ by $`\max(\sin R,0.99)`$, unchanged on the active set.

Scaling an exact chain's angles from zero has speed at most $`g`$ by the [distinct rows argument](threshold.md#from-one-chain-to-the-full-tree). Also $`\|\log H\|\le\|t\|=O(g)`$ and $`\|Y\|=O(g^2)`$ in the transition. Thus the small-$`g`$ angle cost is $`O(g_0)`$ uniformly in length. Choose $`g_0`$ and then $`\tau`$ for the desired $`\delta`$. The [simulation](order.md) uses continuous coefficients throughout.

## What a single plane can achieve

There is a simpler, slightly weaker alternative. When $`g=0`$ the product is identity. Assume $`g\gt0`$ below. Let $`lF(l)=h=g^2/4`$ and $`\lambda=l(1+4l^2)`$. Replace each chain by $`C(B)`$ where $`B`$ is $`T`$ with the half-angles $`b`$ in place of $`t`$. This is a rotation of angle $`2\arctan(g/2)`$ in the plane of the anchor and the raw response. It uses just the [column generator](order.md#columns-and-their-products) times a continuous function of the squared norm, with no order comparisons. Its maximum relative angle is at most $`2\arctan\lambda`$.

To check this directly take $`S_t=zS`$ and apply the Hermitian test above with $`X=G`$, $`Y=B`$. The resolvent bound is below $`1/2`$ since $`\|t\|\lt1/15`$ and $`\|S_t\|\le\|t\|^2`$. The derivative stays positive up to one. At $`s=\lambda`$ put $`a=(1+h)/(1-\lambda^2 h)`$ and $`m=(1+\lambda^2)/(1-\lambda^2h)`$. Inverting on the anchor and $`b`$ gives the following matrix for $`\mathcal H(\lambda)`$.

```math
\begin{pmatrix}
\lambda a&\mathrm i(t-mb)^T\\
-\mathrm i(t-mb)&\lambda(I+mbb^T)-\mathrm i S_t
\end{pmatrix}.
```

Eliminate the root and divide by $`\lambda`$. The result is

```math
\begin{aligned}
&I+tt^T-\mathrm i S_t/\lambda\\
&\quad-\frac{1+\lambda^{-2}}{1+h}(t-b)(t-b)^T .
\end{aligned}
```

The last subtraction has norm at most $`e=(1+\lambda^{-2})\|t-b\|^2`$. Integrating $`\tan^2 x`$ gives $`|\tan x-x|\le0.335|x|^3`$ for $`|x|\le1/16`$. Thus $`\|t-b\|^2\le\sum b_i^6/4`$. Since $`\lambda\lt0.0025`$ and $`h/\lambda\lt1.574`$, we get $`e\le(1+\lambda^2)h(h/\lambda)^2/4\lt0.0025`$.

Put $`\mu=\lambda(1-e)`$ and $`p_j=t_j^2/\mu`$. Then $`\sum p_j\le h/(\mu\cos^2(1/16))\lt1.59`$ and $`e\le0.00064\sum p_j^3`$ by $`|b_j|\le|t_j|`$. Apply the scalar bound for $`f_\mu`$, using $`1/[3(1+1.59^2)]\gt0.093`$ and $`(2/3)\mu p-0.09p^2\le1.24\mu^2`$. It yields

```math
\begin{aligned}
\sum_j\arctan p_j
&\le h/\mu+1.24\mu^2\sum_j p_j\\
&\qquad-0.003\sum_j p_j^3 .
\end{aligned}
```

Here $`h/\mu=F(l)-4l^2h/\lambda+eh/\mu`$. The positive term $`1.24\mu^2\sum p_j`$ is at most $`1.24\lambda h/\cos^2(1/16)\lt4l^2h/\lambda`$. Also $`F(\mu)\ge F(l)-\lambda e`$ and $`(1.59+0.0025)0.00064\lt0.003`$. Hence the phase is strictly below $`F(\mu)`$ for nonzero chains.

By the determinant test $`I+tt^T-\mathrm i S_t/\mu\succ0`$. Multiply by $`1-e`$ and add $`e(I+tt^T)`$ to absorb the subtraction. This proves the angle bound. Its ratio to $`g`$ increases by the [same logarithmic derivative comparison](threshold.md#why-the-maximum-has-one-exceptional-position), using $`h=lF(l)`$ and $`d\log\lambda/d\log l\ge1`$. Thus at $`\beta=1/8`$ this method suffices above $`d(\lambda)\approx0.00496585005193`$.

**Why retuning the angle cannot suffice.** Take $`M=512`$ equal angles $`1/(8\sqrt M)`$. Any such plane rotation fixes the unit vector with zero root and marker entries proportional to

```math
\sin\!\left(3.1465583863
\left(\frac{j-1/2}{M}-\frac12\right)\right)
```

by antisymmetry. For this vector $`P`$, [integer interval arithmetic](../verification/verify_threshold.py) puts $`\|UP-P\|`$ strictly between $`0.00496573721`$ and $`0.00496573722`$. This exceeds $`\epsilon_*`$. The example constrains that plane, while the ordered correction acts on the markers too.
