# A chain approximation with room for circuit error

[Bounded calls at equality](endpoint-upper.md) · [Chain identities](chain.md) · [Finite checks](../verification/verify_scaling.py)

The [live threshold](threshold.md#the-sharp-infimum) is determined by a limiting chain with one exceptional rotation and many weak rotations. A fixed additive approximation error can consume the entire margin near such a chain. Here we make a weak order comparison on every pair, and make the error in the remaining coefficients vanish near the limiting configuration and near zero response.

Fix $`0\lt \beta\le1/8`$ and $`0\lt \lambda\le.01`$. Use $`F(z)=\pi/2+\arctan z`$, $`A(g)=2\arctan z(g)`$ for $`0\lt g\le\beta`$, and $`A(0)=0`$. The two outputs are an [angle bound](#turn-the-matrix-margin-into-an-angle) and a [weighted polynomial approximation](#polynomial-accuracy-that-follows-the-margin).

## A chain with one common anchor

Use the first rows $`(\cos\theta_i,\sin\theta_i)`$ in marker order. Put $`u_i=\theta_i/\beta`$, $`x_i=u_i^2`$, $`m=\sum x_i\le1`$, $`g=\beta\sqrt m`$. Denote the maximizing half-angle at step $`g`$ by $`b_*(g)`$ and set $`x_*(g)=4b_*(g)^2/\beta^2`$, $`x_*=x_*(\beta)`$. Omit one largest entry from sums marked by a prime. Define

```math
K=(1-m)+(x_{\max}-x_*)^2+\sum' x_i^2.
```

First suppose $`g\ge\beta/2`$. Write $`z=z(g)`$, $`t_i=\tan(\theta_i/2)`$, $`r=t/\sqrt z`$, $`p_i=r_i^2`$, $`\alpha_i=\arctan p_i`$, $`R=\sum\alpha_i`$. The [scalar estimates](threshold.md#why-the-maximum-has-one-exceptional-position) give

```math
\begin{aligned}
\Delta&=R-F(z)=\sum_i f_z(p_i)-\delta_*,\\
 f_z(p)&=\arctan p-\frac{(\arctan\sqrt{zp})^2}{z},\\
 \delta_*&=\max f_z\gt .394z^3,
\end{aligned}
```

where the maximum is over the feasible interval and $`\sum p_i\lt 1.58`$.

## Keep small entries with a linear weight

In the [ordered correction](chain.md#excess-phase-comes-from-pairs) retain the upper taper $`h_i`$, one up to $`2.1z`$, zero from $`2.2z`$, linear between. Replace the lower cutoff by

```math
\begin{aligned}
\tau&=10^{-6}z^3,\quad e_i=h_i\min(1,p_i/\tau),\\
Y_i&=e_i\sin\alpha_i,\quad s=\sum Y_i,\\
J&=(s^3-\sum Y_i^3)/3.
\end{aligned}
```

We claim $`\Delta\le .151J`$, improved to $`.007J`$ for $`s\ge.035`$, and

```math
|\Delta|+J\ge c_\beta\big((x_{\max}-x_*(g))^2+\sum' x_i^2\big).
```

Constants $`c_\beta\gt 0`$ may decrease. For $`\Delta\lt -\delta_*/2`$ all claims follow by boundedness. Otherwise $`f_z\le(2/3)zp^2`$ and $`f_z\lt 0`$ from $`2.1z`$ force some $`p_k\in(.18z^2,2.1z]`$, hence $`Y_k\gt .17z^2`$. Indeed without such a term the positive part of the sum is at most $`(2/3)(.18)(1.58)z^3\lt .197 z^3`$. Expanding gives $`J\ge Y_k^2\sum_{i\ne k}Y_i`$.
Below $`\tau`$, $`p_i^2\le1.001\tau Y_i`$. Thus the phase missed by tapering there is at most $`.668z\tau\sum_{i\ne k}Y_i\le.000024J`$. For $`P(y)=.667zy^2-y^3/3`$ the [cubic bound](chain.md#excess-phase-comes-from-pairs) now gives

```math
\Delta-.000024J\le\sum P(Y_i)-\delta_*.
```

Apply the [phase estimate](chain.md#excess-phase-comes-from-pairs) with $`v=\sum Y_i^2/s^2`$ and $`.000024J`$ replacing $`.01\tau`$. In the case $`v\gt .95`$, take $`l`$ maximizing $`Y_l`$. Cancel $`f_z(p_l)`$ against $`\delta_*`$ and charge only the others. The resulting bounds $`.15J`$ and $`.006J`$ plus the omitted cost prove the first claims.

For the last claim, $`\delta_*-f_z(p_k)\ge c_\beta(x_k-x_*(g))^2`$ by the [simple stationary maximum](threshold.md#why-the-maximum-has-one-exceptional-position), compactness and the positive derivative of $`p(x)`$. For $`i\ne k`$ below $`2.1z`$, $`\sum p_i^2\le C_\beta J`$ since $`Y_i\ge c_\beta p_i^2`$. Above it $`f_z(p_i)\le-c_\beta p_i^2`$. Since $`p_i\ge c_\beta x_i`$, the identity for $`\Delta`$ yields

```math
c_\beta\big((x_k-x_*(g))^2+\sum_{i\ne k}x_i^2\big)\le |\Delta|+C_\beta J .
```

Changing $`k`$ to a largest entry can only decrease the left side, since its only dependence on the chosen index inside the parentheses is $`-2x_k x_*(g)`$.

## Positive margin in the matrix test

Set $`S_{ij}=\operatorname{sgn}(i-j)r_i r_j`$, $`M=I+tt^T-\mathrm i S`$. For coordinate vectors $`a_i`$ use

```math
\begin{aligned}
w_i=e_i r_i a_i+.06Y_i r/\max(.99,\sin R),\\
 V=\sum_{i\gt j}(w_i w_j^T-w_j w_i^T).
\end{aligned}
```

Use $`\kappa=.17`$ up to $`s=.035`$, $`.04`$ from $`.04`$ onward, linearly interpolated. Let $`\chi`$ rise linearly from zero at $`R=\pi/2`$ to one at $`\pi/2+z/2`$, constant outside. Then

```math
M+\mathrm i\chi\kappa V\succeq c_\beta(|\Delta|+J)I.
```

## How much of the original gain remains?

For $`R\ge\pi/2`$ the [phase and pair estimates](chain.md#an-ordered-correction) apply throughout $`R\le F(z)+3.4\cdot10^{-6}`$. They use only $`0\le e_i\le1`$ and the upper support bound. Write $`y_i=r_i\cos\alpha_i\exp(\mathrm i(2\sum_{j\lt i}\alpha_j+\alpha_i-R))`$. Then

```math
\begin{aligned}
M_0&=I-\cot R\,rr^T-\mathrm i S,\\
M_0y&=0,\qquad r^Ty=\sin R,\\
M_0|_{y^\perp}&\succeq .66I,
\end{aligned}
```

For $`l=ay+v`$, $`v\perp y`$, the rank-one change from $`M_0`$ to $`M`$ costs at most $`1.012\Delta|a|^2+.0006\|v\|^2`$ if $`\Delta\gt 0`$. Otherwise $`|\Delta|\le z+\cot R\le z`$ and the change gains at least $`.49|\Delta||a|^2-.004\|v\|^2`$, using $`|b+c|^2\ge|b|^2/2-|c|^2`$.

For the two constant choices of $`\kappa`$, the [gain and cost estimates](chain.md#gain-on-the-critical-vector) give, in order,

```math
\begin{array}{c|ccc}
 &\|V\|& y^\dagger\mathrm i V y& \|Vy\|^2\\ \hline
 s\le .04&\le1.04s&\ge1.99J&\le 3(1.17)J\\
 s\ge .035&\le1.21s&\ge.62J&\le 3(1.36)J .
\end{array}
```

With $`\chi=1`$, reserve $`.01\|v\|^2`$. After the cost $`\kappa\|V\|\|v\|^2`$ the remaining coefficient of $`\|v\|^2`$ is at least $`.638`$ or $`.569`$ for the two choices of $`\kappa`$ on $`s\le.04`$ or $`s\ge.035`$, respectively. Completing the square against $`2\kappa|a|\|Vy\|\|v\|`$ leaves pair gains per $`J|a|^2`$ of at least

```math
\begin{aligned}
.17(1.99)-\frac{.17^2\cdot3(1.17)}{.638}\gt .179,\\
 .04(.62)-\frac{.04^2\cdot3(1.36)}{.569}\gt .013 .
\end{aligned}
```

Both exceed $`1.012`$ times their phase bounds. Convexity covers interpolation. The reserved term suffices since $`J,|\Delta|,\|y\|`$ are bounded.

Where $`\chi\lt 1`$, $`M`$ alone is uniformly positive. Scaling $`r`$ by $`a=1+z/10`$ adds at most $`(a^2-1)\sum p_i\lt .32z`$ to $`R`$, still below $`F(z)`$. The determinant test gives $`I+a^2(M-I)\succeq0`$, hence $`M\succeq(1-a^{-2})I`$. Convexity now proves the claim.

## A small comparison on every pair

For $`0\lt \lambda\le.01`$ put $`E=(1-\lambda)\chi\kappa V+\lambda S`$. This replaces a fraction $`\lambda`$ of the matrix test by $`I+tt^T`$, giving a margin $`c_\beta(|\Delta|+J+\lambda)`$. Below $`g=.75\beta`$ multiply all of $`E`$ by a ramp falling linearly to zero at $`.5\beta`$, then keep it zero. In formulas cap $`z`$ below by $`z(.5\beta)`$.

Use $`C(X)=(I+X)(I-X)^{-1}`$, $`D=(I+tt^T)^{-1/2}`$, $`T=\left(\begin{smallmatrix}0&t^T\\-t&0\end{smallmatrix}\right)`$, $`H=(I+T)(I-T^2)^{-1/2}`$. The [exact chain factorization](chain.md#exact-factorization) and our approximation are

```math
\begin{aligned}
U&=H\,\mathrm{diag}(1,C(-zDSD))H,\\
 \widehat U&=H\,\mathrm{diag}(1,C(Y))H,\\
 Y&=-zDED/(1+z^2).
\end{aligned}
```

Here $`\|S\|\le1.58`$, $`\|\kappa V\|\le.08`$, so both Cayley arguments have norm below $`.005`$. Indeed the column factorization of $`V`$ gives $`\|V\|\le s(\sqrt{1.001}+.06\sqrt{1.58s}/.99)^2`$. Use $`\kappa\le.17`$ up to $`s=.04`$ and $`.04`$ thereafter, with $`s\le1.58`$. The relative angles are therefore smaller than $`\pi/2`$ in modulus. With $`X=-zDSD`$, the [relative-angle test](chain.md#relative-eigenangles-without-commutation) says a positive relative angle $`2\arctan t'`$ requires singularity of

```math
\mathcal H(t')=\mathrm i(X-Y)+t'(I-Y^2)(I+\mathrm i t'Y)^{-1}.
```

Indeed, multiply $`C(X)-e^{2\mathrm i\arctan t'}C(Y)`$ on the left by $`I-X`$, on the right by $`(I-Y)(I+\mathrm i t'Y)^{-1}`$ and rescale. Real orthogonality pairs the two angle signs.

## Turn the matrix margin into an angle

For $`g\ge.75\beta`$ we have

```math
\begin{aligned}
\mathcal H(z)&\succeq zI+\mathrm i(X-(1+z^2)Y)\\
&=zD(M+\mathrm i E)D,
\end{aligned}
```

using $`(1+b^2)/(1+zb)\ge1-zb`$ on eigenvalues $`b`$ of $`\mathrm i Y`$. The derivative $`(I-Y^2)(I+\mathrm i t'Y)^{-2}`$ lies between $`.98I`$ and $`1.02I`$ for $`0\le t'\le1`$. Thus its largest possible singular parameter drops below $`z`$ by at least $`c_\beta(|\Delta|+J+\lambda)`$, by integration. The maximum absolute relative eigenangle drops by the same order below $`A(g)`$.

The [logarithmic derivative bounds](threshold.md#why-the-maximum-has-one-exceptional-position) give $`A(g)\le A(\beta)m^{.99}`$. For $`m\ge.9`$ the difference to $`A(\beta)m^{3/4}`$ controls $`1-m`$, and $`x_*(g)`$ is smooth by the simple stationary equation. This proves the first bound below.

For $`g\le .75\beta`$, if $`S\ne0`$ its top frequency satisfies $`\sum_i\arctan(p_i/\|S\|)=\pi/2`$. Thus in all cases $`2z\|S\|\le\beta^2m/(\pi\cos^2(1/16))`$. This bounds the angle of $`C(X)`$ since $`\|D\|\le1`$. On the ramp add $`2z(.08+1.58\lambda)`$ for $`C(Y)`$ by the spherical triangle inequality. These angle bounds sum to at most $`1.12A(\beta)m`$ by $`.158g^2\lt z(g)\lt .16g^2`$ for $`g\gt 0`$. The inequality $`1.12\sqrt{.75}\lt 1`$ gives the required power of $`m`$ here. In the intermediate range $`.75\beta\le g\lt\sqrt{.9}\beta`$, use $`m^{.99}\le m^{3/4}`$.

**Angle bound.** The maximum absolute eigenangle of $`U^T\widehat U`$ is at most

```math
\begin{cases}
 A(\beta)m^{3/4}-c_\beta(K+\lambda), & m\ge .9,\\
 A(\beta)m^{3/4}, & m\lt .9 .
 \end{cases}
```

## Polynomial accuracy that follows the margin

For each $`\eta\gt 0`$ a fixed polynomial in weighted marker labels approximates $`\widehat U`$ to operator error $`\eta m^2(K+\lambda)`$. Keep $`\lambda`$ exact throughout. The degree and sum of absolute coefficients over contraction patterns are bounded independently of chain length and $`\lambda`$. A pattern includes its internal sums over labels. Expanding those sums into separate monomials could give a length-dependent coefficient sum. Apart from the identity each endpoint is the anchor or a marker $`i`$ carrying $`u_i`$. Each summed internal marker carries $`x_i`$. These patterns use equality tests on labels, strong order comparisons with two repeated labels, and weak order comparisons carrying $`\lambda`$. See the [implementation](endpoint-upper.md#three-different-comparisons).

Let $`b`$ now denote a vector of scalar parameters with $`\|b-b_*\|^2=O_\beta(K)`$, starting with $`m`$ and $`m_*=1`$. For any Lipschitz coefficient $`L(x,b)`$ smooth near $`(0,b_*)`$ and $`(x_*,b_*)`$, approximate it on a compact box with error at most

```math
\epsilon\big[x^2(x-x_*)^2+\|b-b_*\|^2\big].
```

Indeed match the Taylor polynomials through order two at both points by polynomial interpolation, using univariate weights in $`x`$ constant through second order there. Divide the residual by the bracket, extend by zero at its two zeros and approximate uniformly by a polynomial. For any $`x_i`$ the bracket is $`O_\beta(K)`$.

For $`B=\sum x_i L(x_i,b)`$ take $`B_*=x_*L(x_*,b_*)+(1-x_*)L(0,b_*)`$. The largest entry costs $`O_\beta(\sqrt K)`$ and replacing each remaining argument by zero costs $`O_\beta(\sum' x_i^2)`$. Thus $`B`$ can join $`b`$. The approximation error is $`O_\beta(\epsilon K)`$ since $`\sum x_i\le1`$. One can work on slightly enlarged boxes by smooth extension near the interpolation points and continuous extension elsewhere. The rule iterates. Choose the outer polynomial first, then the earlier tolerances using the bounded derivative of that polynomial on a slightly larger box. Scalar functions alone use the same proof at one point.

Also match through order two at the zero response $`x=m=0`$ with its limiting moments. Multiply the error weight by the squared distance to this third point. Polynomial interpolation at finitely many distinct points follows by separating them with a linear functional. Keep $`m`$ in every parameter list. The only dependence on $`\sqrt m`$ in these coefficients is through the capped $`z`$ and the ramp, both constant near zero. The coefficients are smooth there. As $`x_i\le m`$ and moments differ from their zero values by $`O_\beta(m)`$, this adds a factor $`m^2`$ to coefficient errors.

## Check the label factors

This applies to $`t_i/u_i`$, $`r_i/u_i`$, $`e_ir_i/(u_ix_i)`$, $`Y_i/x_i^2`$, $`\alpha_i/x_i`$, and to the moments $`R,s,\|t\|^2`$. Quotients extend smoothly at zero. At the centers $`s_*\lt .006`$, $`R_*=F(z(\beta))`$ and $`.76z\lt p_*=\tan^2 b_*(\beta)/z\lt 2.1z`$ at $`z=z(\beta)`$ by the scalar bounds. Hence all tapers are smooth there. The direct pair in $`V`$ carries $`u_i x_i u_j x_j`$ and the cross term $`u_k x_i^2 u_j x_j`$ with $`i`$ internal. These supply both extra weights for the [ordered products](order.md). The other comparison uses $`\lambda\operatorname{sgn}(i-j)`$ directly. Matrix errors follow from the Frobenius bound on $`|u_i u_j|`$, column errors from $`\|u\|\le1`$.

Finally $`D=I-tt^T/[q(1+q)]`$ for $`q=\sqrt{1+\|t\|^2}`$ and $`H=(I+T)\mathrm{diag}(1/q,D)`$. Write $`1/q-1=-\|t\|^2/[q(1+q)]`$ so even the anchor diagonal correction carries a factor $`\sum x_i L(x_i,b)`$. Products preserve the label rule since contracting two marker endpoints supplies another $`x_i`$.

Since $`\|w_i\|=O_\beta(x_i^{3/2})`$, Cauchy–Schwarz gives $`\sum'\|w_i\|=O_\beta(\sqrt K)`$. Every pair uses a tail, so $`\|Y\|^2=O_\beta(K+\lambda^2)`$. Truncate $`C(Y)=I+2\sum_{j\ge1}Y^j`$ at fixed degree, using $`\|Y\|\lt .005`$. The discarded tail is bounded by $`2\|Y\|^2(.005)^{d-1}/(1-.005)`$ at degree $`d\ge1`$. It vanishes for $`m\le1/4`$ and otherwise $`1\le16m^2`$. Choose $`d`$, then coefficient tolerances, to get the stated error.
