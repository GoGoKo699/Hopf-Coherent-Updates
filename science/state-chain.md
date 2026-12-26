# The worst first column on a chain

[State theorem](state.md) · [Physical implementation](state-implementation.md) · [General trees](state-tree.md)

## What information is lost by ignoring order?

Fix $`0\lt \beta\le1/8`$. Let $`a`$ be a unit anchor, with fresh orthonormal markers $`e_i`$ perpendicular to it in order. Use the angles $`\theta_i`$ in generators $`\theta_i(ae_i^T-e_i a^T)`$. Write

```math
g_i=\theta_i/2,\quad z_i=g_i^2,\quad s=\sum z_i\le h=\beta^2/4\le1/256,
 \qquad t_i=\tan g_i,\quad p_i=t_i^2 .
```

Use the functions and sums

```math
\begin{aligned}
 p(u)&=\tan^2\sqrt u,\qquad d(u)=\operatorname{atanh}p(u)-p(u),\\
 T&=\sum p_i,\quad D=\sum d(z_i),\quad
 c=\prod\cos\theta_i=e^{-2(T+D)},\qquad M=(1-c)/T .
 \end{aligned}
```

Use continuous limits at zero. The desired first column is $`ca-\sum_i t_i\phi_i e_i`$ where

```math
\phi_i=\frac{2}{1+p_i}\prod_{j\lt i}\cos\theta_j,\qquad
 \sum p_i\phi_i=1-c,\qquad \sum p_i\phi_i^2=1-c^2 .
```

The first sum telescopes and the second is normalization. Projecting onto the anchor and the signed tangent vector $`t`$ loses squared length

```math
R(T,D)=1-c^2-(1-c)^2/T .
```

Define

```math
R_*(s)=\max_{0\le u\le s} R(s-u+p(u),d(u)),\qquad
 F(s)=2-2\sqrt{1-R_*(s)} .
```

This considers one mass $`u`$ with the rest divided into infinitesimal pieces. Finite chains can have larger projection loss. We give a correction below. The [finite check](../verification/verify_state.py) exhibits the excess for 256 equal masses at step $`1/8`$.

## The unique exceptional mass

On this domain $`s\le T\le1.004s\le.004`$ and $`0\le D\le T^3/(3(1-T^2))`$. Differentiation gives

```math
R_T=(M-2c)^2,\qquad R_D=4c(c-M),\qquad
 1.98T\le M-2c\le2.02T,\quad 0\lt -R_D\lt 4.1.
```

Indeed at $`D=0`$ the difference $`M-2c`$ is $`T^{-1}\int_0^{2T}x e^{-x}\,dx`$. Increasing $`D`$ changes it by at most $`(2/T+4)D`$. In particular $`R\le R(T,0)\le4T^3/3\le1.36s^3`$. For fixed $`u`$ the derivative in $`s`$ is at least $`3.9s^2`$, so $`R_*(s)/s^2`$ increases by comparison at the old maximizer. Convexity of the squared chord as a function of loss gives

```math
F(s)\le (s/h)^2 F(h).
```

At $`s=h`$ change variable to $`p=p(u)`$ and write

```math
T=h-u+p,\quad \xi=h-u+\operatorname{atanh}p,\quad
 v=\frac{du}{dp}=\frac{\arctan\sqrt p}{\sqrt p(1+p)},\quad
 r=\frac{e^{2\xi}-1}{2T}-1.
```

For $`p\gt 0`$ the sign of the derivative of the loss in $`p`$ is the sign of

```math
\frac{r^2}{1+2r}-G(p),\qquad G(p)=\frac{p^2}{(1-p^2)(1-v)} .
```

This follows from $`M=2c(1+r)`$ and $`D'=p^2/(1-p^2)`$. The function $`(1-v)/p`$ decreases from $`4/3`$ by integrating $`(1+t^2+pt^2)/((1+p)(1+pt^2))`$ from zero to one. Hence $`G'\ge3/4`$. Meanwhile $`0\lt r\lt .005`$ and

```math
r'=\frac{(e^{2\xi}-1-r)(1-v)+e^{2\xi}p^2/(1-p^2)}{T}\le4p
```

using $`p\le T`$ and $`e^{2\xi}-1\le2.02 T`$. The derivative of the first term is less than $`.001`$. The difference starts positive and ends negative since at $`u=h`$ we have $`r=p/(1-p)`$. Thus the maximum is unique, interior and nondegenerate. Denote it by $`u_*`$. The bounds above give $`p_*\le(4/3)(1.03h)^2`$, in particular $`u_*/h\lt .006`$. Expanding at the crossing gives $`u_*\sim4h^2/3`$ as $`h\downarrow0`$. From $`R(h,0)=4h^3/3+O(h^4)`$ and $`T-h=O(h^4)`$, $`D=O(h^6)`$ at the maximum we obtain

```math
\sqrt{F(h)}=\frac{\beta^3}{4\sqrt3}+O(\beta^5).
```

## Correct the order of large rotations

Fix a small constant $`\kappa\gt 0`$. Set

```math
\begin{aligned}
 \eta_i&=\min(1,p_i/\kappa),\quad y_i=p_i\eta_i,\quad P=\sum y_i,\\
 J&=(P^3-\sum y_i^3)/3,\qquad v_i=\eta_i\sum_j y_j\operatorname{sgn}(j-i).
 \end{aligned}
```

Then $`\sum p_i v_i=0`$, $`\sum p_i v_i^2\le J`$ and $`\sum p_i\phi_i v_i\ge2cJ`$. For the square, integrate $`(P-2x)^2`$ over intervals of lengths $`y_i`$ and subtract the within-interval variances. For the last inequality use

```math
\phi_i-\phi_j\ge2c\left(p_i+p_j+2\sum_{i\lt k\lt j}p_k\right)\qquad(i\lt j).
```

Indeed $`\phi_i`$ is the sum of the prefix products immediately before and after position $`i`$, whose difference is $`p_i\phi_i\ge2cp_i`$. Replace $`p`$ by $`y`$ on the right and sum against $`y_i y_j`$. The resulting cubic without $`2c`$ is $`J`$.

Use the marker vector and rotation

```math
w_i=t_i(M+2c v_i),\qquad b^2=M^2T+4c^2J,\qquad
 a_0=\frac{\arctan(b/c)}b,\qquad
 S(w)=\exp\big(a_0(aw^T-wa^T)\big).
```

Both normalization factors depend only on unordered sums. We have $`\|w\|\le b`$ and $`\sum t_i\phi_i w_i\ge b^2`$. By monotonicity of cosine and sinc on the angles in use, the overlap of $`S(w)a`$ with the true column is at least

```math
c\cos(a_0 b)+b\sin(a_0 b)=\sqrt{1-R(T,D)+4c^2J}.
```

## Uniform slack and the cost of deviating from the maximum

Here and below positive constants may depend on the fixed step. Write $`m=s/h`$, let $`z_{\max}`$ be a largest mass and omit one such index in primed sums. Define

```math
K=1-m+(z_{\max}-u_*)^2+\sum' z_i^2 .
```

Set $`z_{\max}=0`$ for an empty group. We show that the squared column error is at most $`m^2F(h)+C\kappa m`$ globally and at most $`F(h)-c_0 K`$ for $`m`$ sufficiently close to one, with $`c_0\gt 0`$ independent of sufficiently small $`\kappa`$.

Call positions with $`p_i\ge\kappa`$ strong. Use $`U=(\sum_{\rm strong} z_i^2)^{1/2}`$, $`T_0=s-U+p(U)`$ and denote restrictions by subscripts $`\mathrm{s},\mathrm{w}`$ for strong and weak. The positive Taylor series of $`p`$ and the power mean bound $`\sum_{\rm strong} z_i^k\le U^k`$ for $`k\ge2`$ give

```math
T\le T_0+C\sum_{\rm weak}p_i^2,\qquad
 0\le d(U)-D_{\rm s}\le .35\big(U^3-\sum_{\rm strong}z_i^3\big)\le .35J_{\rm s}.
```

For the middle inequality write $`r_i=z_i/U`$ on the strong set when $`U\gt 0`$. Then $`1-\sum r_i^k\le(k-2)(1-\sum r_i^3)`$ for $`k\ge3`$ by factoring $`1-r_i^{k-2}`$. Sum the positive series for $`d`$ using $`Ud'(U)-2d(U)\le .35 U^3`$, which follows from $`p(U)\le1.004U`$, $`p'(U)\le1.006`$, $`d'(U)\le1.015U^2`$ and $`d(U)\ge U^3/3`$. Finally $`U^3\le(\sum_{\rm strong} z_i)U^2`$ and the mixed cubic terms are bounded by $`J_{\rm s}`$.

Drop weak $`D`$, change $`T`$ to $`T_0`$, then change $`D_{\rm s}`$ to $`d(U)`$. The derivative bounds apply on each segment since $`T_0\ge p(U)`$. As $`4c^2\gt 3.9`$, this yields

```math
R-4c^2J\le R(T_0,d(U))-2J+C h^2\sum_{\rm weak}p_i^2 .
```

This proves the global estimate. If $`P_{\rm s}\ge u_*/4`$ then $`J-J_{\rm s}\ge P_{\rm s}^2\sum_{\rm weak}p_i^2/\kappa`$, which absorbs the last error for small $`\kappa`$, leaving at least $`J`$ slack. Moreover $`J_{\rm s}\ge P_{\rm s}(P_{\rm s}^2-\sum_{\rm strong}p_i^2)/3`$ controls the sum of all nonlargest strong squares. Thus $`J`$ controls $`\sum' z_i^2`$ and $`(U-z_{\max})^2`$. Comparing first with $`s=h`$ at fixed $`U`$, then using the nondegenerate maximum and compactness, supplies additional slack at least a constant times $`1-m+(U-u_*)^2`$ for $`m\ge .99`$. If $`P_{\rm s}\lt u_*/4`$, then $`U\le u_*/4`$, giving a fixed gap from the maximum at $`h`$ that absorbs the weak loss for sufficiently small $`\kappa`$. Passing to squared chords proves both claims.

Finally, for fixed $`\kappa`$ and sufficiently small $`K`$ there is exactly one strong index and $`J=O(K)`$ since the remaining $`y_i`$ sum to $`O(K)`$. In particular $`\|w-Mt\|=O(\sqrt K)`$.
