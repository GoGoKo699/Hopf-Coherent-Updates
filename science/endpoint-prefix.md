# Comparing prefixes at the exact threshold

[Call law](endpoint-rate.md) · [Column operations](endpoint-words.md) · [Prefix checks](../verification/verify_endpoint_prefix.py) · [Rotation checks](../verification/verify_endpoint_rotation.py)

A binary prefix picks out a consecutive interval of critical phases. The integral of the phase itself over that interval has the same sign as the integral of its sine, even if both almost cancel. We use this fact to correct the two critical directions with one circuit of fixed call cost.

The [centered comparison](endpoint-comparison.md) gives a separate construction supported on the markers alone. Here the correction can couple the markers to the root. That allows the real phase component to cancel by symmetry.

## What the correction supplies

Use the [common-anchor notation](endpoint-rate.md#common-anchor-estimates) at fixed $`0\lt\beta\le1/8`$, with $`L=\lceil\log_2(n+2)\rceil`$. The high path $`H`$ consists of the splits with incoming probability above $`1/2`$. The circuit uses the entire response $`\rho_H`$ on that path. Write $`m_H=\|\rho_H\|^2`$. In the concentration argument alone, use the padded list $`u_i=\sqrt p\,\rho_i`$ on the dominant bin and zero elsewhere on $`H`$, where $`p=p_{\rm top}`$. Thus

```math
\begin{aligned}
&x_i=u_i^2,\quad m=\sum_i x_i,\quad h\in\arg\max_i x_i,\\
&J=\sum_{i\ne h}x_i^2,\quad K=1-m+(x_h-x_*)^2+J .
\end{aligned}
```

The [exceptional mass](threshold.md#the-sharp-infimum) is $`x_*=4b_*^2/\beta^2`$ for the maximizing half-angle $`b_*`$. The circuit never selects $`h`$ or the dominant bin.

**Claim.** With $`t=1/(M_\beta L)`$ for a sufficiently large fixed $`M_\beta`$, the ideal correction is

```math
I-tG+O_\beta(t^2\|G\|^2)
```

on the full space, for a uniformly bounded real skew matrix $`G`$. In concentration there is a scalar $`\sigma`$ satisfying

```math
\begin{aligned}
&.3/L\le\sigma\le C,\quad \|G\|\le C(\sigma+\sqrt K),\\
&s\,b_s^\dagger\mathrm iG b_s\succeq(c\sigma^2-CK)I,
\qquad s=\pm1 .
\end{aligned}
```

At any fixed accuracy $`\eta\gt0`$, the physical correction costs $`O_{\beta,\eta}(1)`$ objective calls and adds at most $`\eta m_H(1-m_H)`$ in joint operator error. Constants $`c,C`$ may depend on $`\beta`$. All borrowed registers are arbitrary, possibly entangled. Vectors on data also denote maps tensoring them with the whole borrowed register.

## A linear moment on each interval

Number the path starting at one using $`L`$ bits. Use one coordinate for each nonempty binary prefix, so the dimension is $`N=2^{L+1}-2`$. For bit $`d_\ell`$ of $`i`$ with preceding string $`w_\ell`$ let $`e_{w d}`$ index the extended prefix. Define real unit vectors

```math
\begin{aligned}
g_i&=L^{-1/2}\sum_\ell e_{w_\ell d_\ell},\\
f_i&=L^{-1/2}\sum_\ell(1-2d_\ell)e_{w_\ell(1-d_\ell)} .
\end{aligned}
```

Only the first differing bit contributes, so $`L g_i\cdot f_j=\operatorname{sgn}(i-j)`$ including the zero diagonal. Put

```math
\begin{aligned}
&r_i=\tan(\beta u_i/2)/\sqrt z,\quad
\alpha_i=\arctan r_i^2,\\
&\Phi=\sum_i\alpha_i,\qquad
\phi_i=\sum_j\operatorname{sgn}(i-j)\alpha_j,\\
&v=\sum_i\sin\alpha_i\sin\phi_i\,g_i,\quad
b=\sum_i\alpha_i\phi_i\,g_i .
\end{aligned}
```

Here $`v,b`$ are prefix vectors, distinct from the response and the critical outputs $`b_s`$. For small $`K`$, $`1.54\le\Phi\le1.6`$ and $`\max_i\alpha_i\lt .01`$ by the [phase estimate](endpoint-chain.md) and the bounds on $`z,x_*`$ in the [tree argument](endpoint-rate.md#the-gain-of-a-signed-square-root). The cells $`[\phi_i-\alpha_i,\phi_i+\alpha_i]`$ partition $`[-\Phi,\Phi]`$ in order. A prefix $`B`$ selects an interval $`I_B`$ of consecutive cells. Empty and zero-length intervals contribute zero. Exactly

```math
\begin{aligned}
\sqrt L\,v_B&=\tfrac12\int_{I_B}\sin r\,dr,\\
\sqrt L\,b_B&=\tfrac12\int_{I_B}r\,dr .
\end{aligned}
```

Cancel the symmetric part of any interval crossing zero by oddness. On the remainder reflect if needed and use $`r/2\le\sin r\le r`$ for $`0\le r\le1.6`$. The signs agree and $`|v_B|\le|b_B|\le2|v_B|`$. Hence with $`\sigma=\|v\|`$,

```math
v\cdot b\ge\sigma^2,\qquad \|b\|\le2\sigma .
```

Test $`v`$ against $`F=\sum_j\alpha_j f_j`$ of norm at most $`\Phi`$. Integrating $`r^2`$ over the same cells gives the last equality below.

```math
\begin{aligned}
L v\cdot F&=\sum_i\sin\alpha_i\sin\phi_i\,\phi_i\\
&\ge .495\sum_i\alpha_i\phi_i^2\\
&=\tfrac{.495}3\left(\Phi^3-\sum_i\alpha_i^3\right).
\end{aligned}
```

Since $`\sum_i\alpha_i^3\le .01^2\Phi`$, we have $`.3/L\le\sigma\le\Phi`$. No lower bound on individual cell widths is needed.

## A symmetric operator on arbitrary borrowed inputs

The endpoint needs a bilinear matrix $`\mathcal M(w,z')`$ that factors as a fixed sum of products, is symmetric as a matrix on every real pair, and is uniformly positive on $`(v,b)`$. Symmetry will cancel an unwanted real part before we estimate any error.

Take $`N\ge64`$, $`k=\lfloor N/64\rfloor`$ and the exterior power $`\mathcal H=\bigwedge^k\mathbb R^N`$ of dimension $`D=\binom Nk\ge N`$. Ordered coordinate wedges are orthonormal. Let $`a^\dagger(w)`$ denote left exterior multiplication by $`w`$ and $`a(w)`$ its transpose between the corresponding degrees. On a wedge the transpose deletes each factor in turn, weighting deletion of the $`j`$th vector $`u`$ by $`(-1)^{j-1}w\cdot u`$. Applying this to $`z'\wedge\omega`$ gives

```math
a(w)a^\dagger(z')+a^\dagger(z')a(w)
=(w\cdot z')I .
```

In a basis starting with a unit $`w`$, $`a^\dagger(w)a(w)`$ projects onto the wedges containing $`w`$. Its rank is $`r=\binom{N-1}{k-1}=kD/N`$. Both maps have norm at most $`\|w\|`$ by scaling. Form the difference through the two neighboring degrees,

```math
\begin{aligned}
M(w,z')&=a(w)a^\dagger(z')-a^\dagger(w)a(z')\\
&=(w\cdot z')I-a^\dagger(z')a(w)\\
&\qquad{}-a^\dagger(w)a(z').
\end{aligned}
```

This matrix is real symmetric. A single copy fails the positivity test. At $`z'=w`$ of unit norm every occupied input gives eigenvalue $`-1`$.

### A fixed average works in all directions

There exist $`q_c=1000`$ real orthogonals $`U_j`$ on $`\mathcal H`$ such that for every real $`w,\xi`$,

```math
\frac1{q_c}\sum_j\|a(w)U_j\xi\|^2
\le .1\|w\|^2\|\xi\|^2 .
```

Choose independent Haar orthogonals. For fixed real unit $`w,\xi`$, $`X=\|a(w)U_j\xi\|^2`$ is the squared projection of a uniform unit vector onto $`r`$ dimensions. Its moments are $`\mathbb E X^m=(r/2)_m/(D/2)_m`$ with rising factorials. Indeed a standard Gaussian has uniform direction independent of its radius. Its squared length in $`s`$ coordinates has generating function $`(1-2t)^{-s/2}`$ by the Gaussian integral. Divide its moments for $`s=r`$ by those for $`s=D`$.

Using $`(D/2)_m\ge(D/2)^m`$ in the exponential series gives $`\mathbb E e^{DX/4}\le2^{r/2}`$. Since $`r/D\le1/64`$, independence gives

```math
\begin{aligned}
&\Pr\left\{q_c^{-1}\sum_j X_j\gt1/16\right\}\\
&\quad\le\exp[-q_c D(1/64-(\ln2)/128)] .
\end{aligned}
```

Use $`1/10`$-nets on both unit spheres, with at most $`21^{N+D}`$ pairs by packing disjoint balls of radius $`1/20`$. The union bound is below one since $`N\le D`$ and $`q_c(1/64-(\ln2)/128)\gt2\ln21`$. The bilinear map $`(w,\xi)\mapsto (a(w)U_j\xi)_j/\sqrt{q_c}`$ has norm at most $`1/4`$ on net pairs. Its supremum $`S`$ on unit pairs satisfies $`S\le1/4+.2 S`$ by replacing one argument at a time. Thus $`S^2\le(.25/.8)^2\lt .1`$.

Let $`\overline M`$ be the average of $`U_j^T M U_j`$. Cauchy–Schwarz on the two lists of annihilated vectors now gives

```math
\|\overline M(w,z')-(w\cdot z')I\|
\le .2\|w\|\|z'\| .
```

It suffices to test real unit vectors because the matrix is real symmetric. The operator bound then holds on the entire complex register. The rotations are chosen before the objective is supplied. We implement the sum coherently.

### Compression to a whole register

Fix a real isometry $`J_0`$ from dimension $`D_0`$, the largest power of two at most $`D`$, into $`\mathcal H`$. On the physical qubits use

```math
\begin{aligned}
\mathcal M(w,z')&=J_0^T\overline M(w,z')J_0,\\
\mathcal M(v,b)&\succeq .6\sigma^2 I .
\end{aligned}
```

The last bound uses $`v\cdot b\ge\sigma^2`$ and $`\|b\|\le2\sigma`$. The two intermediate dimensions divided by $`D`$ are $`(N-k)/(k+1)`$ and $`k/(N-k+1)`$, both at most 64. Split each intermediate identity as $`\sum_\ell S_\ell^T S_\ell`$ by partitioning the basis into blocks of at most $`D_0`$ coordinates. Each $`S_\ell`$ embeds its block in the physical register and vanishes elsewhere. Since $`D\lt2D_0`$, there are at most 128 blocks per degree. The positive product for one block uses the factors

```math
J_0^T U_j^T a(w) S_\ell^T,\qquad
S_\ell a^\dagger(z') U_j J_0 .
```

Combining all rows, signs and blocks gives real linear maps into square matrices with

```math
\begin{aligned}
\mathcal M(w,z')&=\sum_\ell c_\ell A_\ell(w)B_\ell(z'),\\
\|A_\ell(w)\|,\|B_\ell(w)\|&\le\|w\| .
\end{aligned}
```

There are at most $`256q_c`$ terms and $`\sum_\ell |c_\ell|\le256`$. The sector only defines known matrices. There is no preparation or projection of an input into a chosen particle state.

## The exceptional marker without an index oracle

For $`0\le X\le1`$ let

```math
D_\beta(X)=\frac1X\arctan
\frac{\tan^2(\beta\sqrt X/2)}{z}
```

with its smooth value at zero. Interpolate $`D_\beta`$ affinely at $`0,x_*`$ by $`\widehat D`$. Define

```math
\begin{aligned}
\widetilde\alpha_i&=x_i\widehat D(x_i),\\
\widetilde b(u)&=\sum_{i,j}\widetilde\alpha_i
\widetilde\alpha_j\operatorname{sgn}(i-j)g_i .
\end{aligned}
```

The weight error is at most $`C x_i^2`$ off $`h`$ and $`C|x_h-x_*|`$ at $`h`$. Thus $`\|\widetilde\alpha-\alpha\|_1+\|\widetilde b(u)-b\|\le C\sqrt K`$. Both lists of weights have bounded absolute sum. On the whole real unit ball $`\widetilde b`$ is bounded and Lipschitz independently of $`L`$. Indeed coordinatewise squares satisfy $`\|u^2-(u')^2\|_1\le 2\|u-u'\|_2`$, and expanding the difference in the two weight lists costs only the entrywise bound one on the sign kernel.

For a list of real contractions $`T_i`$, define

```math
\begin{aligned}
\mathcal C_u[T]&=\sum_i |e_i\rangle\otimes u_i T_i,\\
H_u(T)&=x_*^{-2}\sum_i x_i^2 T_i .
\end{aligned}
```

Here $`e_i`$ denotes the data marker. Both maps are bounded and Lipschitz in $`u`$, using the same bound on squares and orthogonality of the markers. In concentration $`\|H_u(T)-T_h\|\le x_*^{-2}(|x_h^2-x_*^2|+J)`$, of order $`O_\beta(\sqrt K)`$.

Use symmetric real Clifford matrices $`\Gamma_i`$ on a separate borrowed register with $`\Gamma_i\Gamma_j+\Gamma_j\Gamma_i=2\delta_{ij} I`$. For example put Pauli $`Z`$ on earlier qubits, $`X`$ on qubit $`i`$ and identities after it. Then $`\|\sum_i z_i\Gamma_i\|=\|z\|_2`$ for real coefficients and at most $`\sqrt2\|z\|_2`$ for complex ones by splitting real and imaginary parts.

For each left factor let $`T_i=A_\ell(g_i)`$ and put

```math
\begin{aligned}
a_0&=\frac{\beta}{2\sqrt z},\qquad
\Delta=\frac{\tan(\beta\sqrt{x_*}/2)}{\sqrt{zx_*}}-a_0,\\
F_\ell(u)&=a_0\mathcal C_u[T]\\
&\quad+\Delta\,\mathcal C_u[\Gamma]H_u(\Gamma)H_u(T).
\end{aligned}
```

The second term places the varying matrix $`T_i`$ inside the selector. This leaves **scalar coefficients** in the Clifford sum at the endpoint. For $`y_i=r_i\cos\alpha_i\,e^{\mathrm i\phi_i}`$ we have $`|y_i|\le C|u_i|`$, so

```math
\left\|\sum_{i\ne h}\bar y_i u_i\Gamma_i\right\|
\le C\sqrt J .
```

Replacing the selectors by their leading terms and using $`\Gamma_h^2=I`$ gives $`\bar y_h u_h T_h+O_\beta(\sqrt K)`$ for the projection of the second column before multiplication by $`\Delta`$. Off $`h`$, $`|r_i-a_0 u_i|\le C |u_i|^3`$, costing $`O_\beta(J)`$ in projection. At $`h`$ the ratio $`r_h/u_h`$ is smooth in $`x_h`$ near $`x_*`$ and equals $`a_0+\Delta`$ there for either sign. Consequently

```math
y^\dagger F_\ell(u)
=\sum_i\bar y_i r_i A_\ell(g_i)+O_\beta(\sqrt K).
```

## Use the physical root and the whole high path

Define $`b'=\widetilde b(\rho_H)`$ and

```math
\begin{aligned}
C_H&=\sum_\ell c_\ell F_\ell(\rho_H) B_\ell(b'),\\
G&=C_H\langle x|-|x\rangle C_H^\dagger .
\end{aligned}
```

Here $`x`$ is the physical root. The column misses $`x`$, so $`\|G\|=\|C_H\|`$. Both are uniformly bounded on all responses. In concentration $`m_H\ge m`$ and

```math
\|\rho_H-u\|^2\le (1-\sqrt p)^2+1-m\le2K ,
```

using $`\sum_i\rho_i^2\le1`$ and $`m\le p`$. By the Lipschitz estimates, $`\|b'-b\|\le C\sqrt K`$, so $`\|b'\|\le2\sigma+C\sqrt K`$. This gives $`\|G\|\le C(\sigma+\sqrt K)`$ because each right factor is linear in $`b'`$.

The projected estimate for $`F_\ell`$ still holds at $`\rho_H`$ with an additional $`O_\beta(\sqrt K)`$ error. Keep **the same $`b'`$ in both terms**. Since $`r_i^2\cos\alpha_i=\sin\alpha_i`$,

```math
\begin{aligned}
v_0&=\sum_i\sin\alpha_i\cos\phi_i\,g_i,\\
y^\dagger C_H&=\mathcal M(v_0,b')-\mathrm i\mathcal M(v,b')\\
&\qquad{}+O_\beta(\sqrt K\|b'\|).
\end{aligned}
```

The first matrix is exactly real symmetric even at $`b'`$. The second dominates $`(.6\sigma^2-C\sigma\sqrt K)I`$ by bilinearity. For the bin anchor $`a`$ we have $`x^Ta=\sqrt p`$ and $`\|a-x\|^2=2(1-\sqrt p)\le2K`$. Thus $`\|a^\dagger C_H\|\le C\sqrt K(\sigma+\sqrt K)`$ even when $`a`$ has earlier marker components.

Put $`d=\sqrt z\sin\Phi`$, $`N_0^2=\|y\|^2+d^2`$. The [critical output](endpoint-rate.md#common-anchor-estimates) is $`b_+=(da+y)/N_0`$ because $`r^T y=\sin\Phi`$. Subtracting the adjoint cancels the entire first matrix. Hence

```math
\begin{aligned}
b_+^\dagger\mathrm i G b_+
&=\frac{2\sqrt p\,d}{N_0^2}\mathcal M(v,b')\\
&\quad{}+O_\beta(\sigma\sqrt K+K)\\
&\succeq(c\sigma^2-CK)I .
\end{aligned}
```

The prefactor is bounded below for fixed $`\beta`$. Absorb $`\sigma\sqrt K`$ by a small multiple of $`\sigma^2`$ plus a constant times $`K`$. Realness gives the same lower bound for $`-b_-^\dagger\mathrm i G b_-`$. Estimating the real term before cancellation could lose $`O(\sqrt K)`$ alone, too large for this argument.

## Realize the normalized column

Now evaluate all weights on $`\rho_H`$ itself. Apply the [compressed column construction](endpoint-words.md#internal-sums-as-compressed-columns) to $`H`$ with known scale one. It supplies $`\mathcal C_{\rho_H}[T]`$ and internal sums $`\sum_i x_i T_i`$ up to fixed divisors. Write $`\{A,B\}=AB+BA`$. On a fresh Clifford register use

```math
\begin{aligned}
X&=\sum_i x_i T_i\otimes\gamma_i,\\
Y=\sum_j x_j I\otimes\gamma_j,\\
\tfrac12\{X,Y\}&=\sum_i x_i^2 T_i\otimes I .
\end{aligned}
```

This implements the selectors and the weighted sums with $`\widetilde\alpha_i`$. For a separate Clifford family $`\gamma(w)=\sum_i w_i\gamma_i`$, use

```math
\begin{aligned}
X_\ell&=\sum_i\widetilde\alpha_i B_\ell(g_i)
             \otimes\gamma(g_i),\\
Y_f&=\sum_j\widetilde\alpha_j I\otimes\gamma(f_j),\\
B_\ell(b')\otimes I&=\tfrac L2\{X_\ell,Y_f\}.
\end{aligned}
```

The last line follows from $`L g_i\cdot f_j=\operatorname{sgn}(i-j)`$. The second operator acts trivially on the factor register. Use independent registers when nesting these sums. All the contractions act on the entire borrowed space. The resulting column has a bounded number of terms of bounded length, with total absolute coefficient $`O_\beta(L)`$.

Consequently there is an ideal unitary $`Y_0`$ fixing $`x`$ with a designated column $`J_r=Y_0|r\rangle`$ whose active part on the high markers is $`Z=t C_H`$. Here $`r`$ is a spare data label and $`t=1/(M_\beta L)`$ for a sufficiently large constant $`M_\beta`$. To relocate the root and markers, conjugate the original restricted rotation by a known change of labels. This preserves the response to the original root. A tagged column followed by an untagged inverse, routing the residual root output aside first, supplies an internal sum divided by four. Split and rejoin the terms with amplitudes proportional to square roots of absolute coefficients, including the fixed divisors. Route unused normalization weight to inactive labels.

The call counts add across all terms. The fixed number of copies needs $`O_\beta(n+1)`$ data labels, available among $`2^n`$ for large $`n`$. Each label carries the whole borrowed register. The selected column specifies how to conjugate a known rotation. No input label is assumed empty or initialized.

## Four rotations and all inactive inputs

Write $`J_r=Z+F`$ and let $`S`$ fix the root and active labels and negate the complement. Then $`SJ_r=Z-F`$. Regard $`x`$ as the isometry onto the root label. Put $`s_\theta=\sin\theta=1/4`$, $`\delta=1-\cos\theta`$ with $`\cos\theta\gt0`$. Conjugating the known rotation between $`r`$ and $`x`$ by $`Y_0`$ gives

```math
\begin{aligned}
D&=I-\delta(xx^\dagger+J_r J_r^\dagger)\\
 &\qquad{}-s_\theta(J_r x^\dagger-xJ_r^\dagger).
\end{aligned}
```

Put $`R_1=DSDS`$ and $`P=R_1-I`$. Since replacing $`J_r`$ by $`-J_r`$ gives $`D^\dagger`$, subtraction yields

```math
\begin{aligned}
P&=D(SDS-D^\dagger)\\
 &=2D\big[Z(\delta F^\dagger-s_\theta x^\dagger)\\
 &\qquad{}+(\delta F+s_\theta x)Z^\dagger\big].
\end{aligned}
```

The first term maps root and inactive labels to active ones. The second maps in the reverse direction. Thus $`\|P\|\le2\sqrt{2\delta}\|Z\|`$, using $`\delta^2+s_\theta^2=2\delta`$. For $`T=Z^\dagger Z`$ we have $`J_r^\dagger Z=T`$ and $`J_r^\dagger F=I-T`$. Expanding gives

```math
\begin{aligned}
P={}&-2s_\theta(Zx^\dagger-xZ^\dagger)\\
 &+2\delta(ZF^\dagger-FZ^\dagger)+R_2,\\
R_2={}&-4\delta ZZ^\dagger+2(-\delta J_r+s_\theta x)T\\
 &\qquad{}\times[\delta(F^\dagger-Z^\dagger)-s_\theta x^\dagger] .
\end{aligned}
```

The two factors around $`T`$ each have norm $`\sqrt{2\delta}`$, so $`\|R_2\|\le8\delta\|Z\|^2`$. Conjugation by $`S`$ reverses the second skew and preserves the first. In $`R_1 S R_1 S-I=P+SPS+PSPS`$ we therefore obtain

```math
\|R_1 S R_1 S-I+tG\|
\le24\delta\,t^2\|C_H\|^2 .
```

This uses $`4s_\theta=1`$. The product also equals $`D S D^2 S D`$, so the two middle rotations can be combined. A single pair would leave a first-order term on inactive inputs.

Finally, each [restricted response rotation](endpoint-words.md#restrict-the-response-to-a-set-of-markers) can be replaced with joint error at most $`\eta' m_H(1-m_H)`$ at any fixed $`\eta'\gt0`$. There are only a fixed number of such occurrences, including inverses. Choose $`\eta'`$ small enough for their telescope to cost at most $`\eta m_H(1-m_H)`$. The physical replacement need not fix the root. This proves the claim used in the [final tree estimate](endpoint-rate.md#closing-the-gap-left-by-the-cutoff).
