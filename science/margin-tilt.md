# A necessary test from redistributing weak mass

[Improvement bounds](endpoint-margin.md) · [Base distribution](live-law.md#centers-and-scales) · [Spread condition](margin-zero.md#which-levels-carry-the-mass)

A circuit that reaches the threshold on the zero tree must also pass a test on the **even** part of its response around the random center. The test uses both directions of a mass transfer. The circuit in the conclusion is evaluated only on the original, balanced distribution.

## Statement

Use zero initialized helpers, arbitrary finite borrowed dimension $`B`$ and $`1\le q\le C_0\ln L`$ calls, with $`L=\lceil\log_2(n+2)\rceil`$ and fixed $`0\lt \beta\le1/8`$. Assume joint operator error at most $`\epsilon_*(\beta)`$ on every reflection for the depth-$`n`$ zero tree. Use the [random centers and signs](live-law.md#centers-and-scales) with $`N=n`$, $`g=\beta`$, anchor $`x`$, center $`k`$, middle position $`m`$ and $`H\asymp L`$. On the two weak positions $`k\pm d`$ write $`p_d=\tau^2\mu_d^2`$ for the mass **on each side**. Let $`C_v`$ be the circuit in old coordinates and $`V`$ its value with identity queries. Use the [real test](live-law.md#the-real-test-and-its-profile)

```math
F=f+\rho x,\qquad UP=cP+s_z F .
```

For a fixed real array $`r`$ on the weak distances assume

```math
\sum_d p_d r_d=0,\qquad
 \|r\|_\infty+\sup_j\operatorname{Var}_{[2^j,2^{j+1})}(r)\le 1 .
```

Variation sums absolute adjacent differences within the indicated part of the band. In particular arbitrary bounded weights on the dyadic annuli can be centered and rescaled to fit. Put

```math
Z_r=\sum_{d,\pm}v_{k\pm d}r_d |k\pm d\rangle,\qquad
 \mathcal R_r=\operatorname{Re}\mathbb E_\sigma
 \big[F^\dagger(C_v-V)Z_r\mid k,m\big].
```

Here data vectors include the borrowed identity, $`\operatorname{Re}`$ denotes Hermitian part and $`\operatorname{tr}_B=\operatorname{Tr}/B`$. Then

```math
\boxed{\mathbb E_{k,m}\operatorname{tr}_B|\mathcal R_r|
          \le C_{\beta,C_0}(q/H)^{3/2}.} \tag{1}
```

The bound is uniform in the choice of the fixed array. The expectation is taken before any supremum over arrays. In particular the signed test can distinguish individual radial bands even when a scalar trace would cancel across the borrowed inputs.

## Choose a transfer that gives the desired test

Write $`v(t)`$ for the response with the same signs and middle entry, replacing the weak masses by

```math
p_d(1\pm t a_d)\quad\text{at }k\pm d,\qquad \sum_d p_d a_d=0 .
```

We choose $`a`$ bounded with bounded variation on each dyadic annulus, with constants depending only on $`\beta`$. Work at sufficiently small $`|t|`$ so each multiplier is between $`1/2`$ and $`3/2`$. A subscript $`t`$ on $`P,F,U`$ or a phase quantity indicates the corresponding test. Unsubscripted quantities refer to $`t=0`$. The opposite transfers keep the total mass on both sides equal by centering of $`a`$. Thus the middle phase remains zero up to negligible errors from the weak fourth moments.

Here and below negligible means $`o(H^{-M})`$ for every fixed $`M`$. For the [phase equation](live-law.md#the-phase-root), the root stays at $`z_* = z(\beta)`$ up to negligible error since $`\max p_d`$ is negligible. The same accuracy holds for the changes to $`D_y,\rho,c,s_z`$ by $`2D_y^2=\|y\|^2+z\sin^2 F(z)`$ and the weak Taylor estimates. In this identity $`F(z)`$ denotes the scalar phase function of the base proof. In particular the real test formulas still apply when the two lists differ, by the [critical plane identities](endpoint.md#two-anchor-coordinates-with-the-same-sign).

Set $`\kappa=\beta^2/(4z_*)`$ and $`\lambda=\beta/(2\sqrt{z_*}D_y)`$. Write $`\alpha_m`$ for the original middle cell radius. Let

```math
A_d=\alpha_m+2\kappa\sum_{j\le d}p_j,\qquad
 B_d=\frac{2\kappa\sum_{j\le d}p_j r_j}{\sin A_d},
 \qquad a_d=\frac{B_d-B_{d-1}}{2\kappa p_d}.
```

Use empty sums at the left boundary. The radii range from $`\alpha_m`$ to $`\pi/2+\arctan z_*`$ up to negligible error, so $`\sin A_d`$ stays bounded below at fixed $`\beta`$. The last $`B_d`$ is zero. Thus $`a`$ is centered. To check its variation, expand its difference quotient as

```math
a_d=\frac{r_d}{\sin A_d}
 +\left(2\kappa\sum_{j\lt d}p_j r_j\right)
 \int_0^1 (\csc)'(A_{d-1}+u(A_d-A_{d-1}))\,du .
```

The partial sum has bounded total variation and the integral does too by smoothness and monotonicity of the interpolated arguments. This gives the asserted bounds on $`a`$.

Put $`\theta_d=(A_d+A_{d-1})/2`$ and $`b_d=(B_d+B_{d-1})/2`$. The phase at $`k\pm d`$ is $`\pm\theta_d+t b_d`$ up to negligible error by summing the phase increments from the middle. Taking the difference of $`B_d\sin A_d`$ across a cell gives

```math
a_d\sin\theta_d+b_d\cos\theta_d=r_d+O_\beta(p_d).
```

Define $`\widetilde P_t,\widetilde F_t`$ by multiplying the weak entries of $`P_t,F_t`$ by $`v(t)_i/v_i`$ and keeping all other entries. In these transported vectors the weak entries are, up to negligible total Euclidean error,

```math
\lambda v_{k\pm d}(1\pm t a_d)
 \begin{cases}
 \sin(\pm\theta_d+t b_d)&\text{for }\widetilde P_t,\\
 \cos(\pm\theta_d+t b_d)&\text{for }\widetilde F_t .
 \end{cases}
```

This follows from $`\tan(\beta u/2)=\beta u/2+O_\beta(|u|^3)`$ and the weak phase estimates. The other entries are constant to the same accuracy. Consequently

```math
\begin{aligned}
 \widetilde P_t&=P+t\lambda Z_r+t^2 P_2+t^3 P_3+O(t^4),\\
 \widetilde F_t&=F+t F_1+t^2 F_2+t^3 F_3+O(t^4).
 \end{aligned} \tag{2}
```

All coefficients are bounded in operator norm, and negligible errors are suppressed throughout. On weak positions the entries of $`P,P_2,F_1`$ divided by $`v_i`$ are **odd** about $`k`$, bounded with bounded variation on each annulus. Any nonweak entries of these three vectors are negligible.

## Control the nonlinear circuit

Write $`\|D\|_2^2=\mathbb E\operatorname{tr}_B D^\dagger D`$ also for rectangular or stacked matrices, and $`\|D\|_1=\mathbb E\operatorname{tr}_B|D|`$. The trace in both definitions is the ordinary trace divided by $`B`$ even on a stack with $`qB`$ columns. The expectation includes all random variables still present. In particular $`\|D^\dagger E\|_1\le\|D\|_2\|E\|_2`$.

For the identity-query prefix $`V_j`$ at call $`j`$ and its enabling projector $`E_j`$ on the side space put

```math
(\Pi_t)_j=E_j(\langle x-v(t)|\otimes I_B)V_j,\qquad
 T_t=I+\operatorname{strictLower}(\Pi_t\Pi_t^\dagger).
```

Stack the $`q`$ rows and keep only the strictly lower blocks in the second term. Then

```math
\Delta_t=C_{v(t)}-V=-V\Pi_t^\dagger T_t^{-1}\Pi_t,\qquad
 \|T_t^{-1}\|_{\rm op}\le 2q,\qquad
 \|T_t^{-1}\Pi_t\|_{\rm op},\ \|\Pi_t^\dagger T_t^{-1}\|_{\rm op}\le\sqrt{2q}.
 \tag{3}
```

Indeed in identity-prefix coordinates call $`j`$ is $`Q_j=I-(\Pi_t)_j^\dagger(\Pi_t)_j`$, a unitary reflection. The rows of $`T_t^{-1}\Pi_t`$ are $`(\Pi_t)_jQ_{j-1}\cdots Q_1`$ by forward substitution. Subtracting the successive displacements proves the formula for $`\Delta_t`$. Column $`j`$ of $`\Pi_t^\dagger T_t^{-1}`$ is $`Q_q\cdots Q_{j+1}(\Pi_t)_j^\dagger`$ by backward substitution. The inverse has diagonal $`I`$ and block $`i\gt j`$ equal to $`-(\Pi_t)_i Q_{i-1}\cdots Q_{j+1}(\Pi_t)_j^\dagger`$, of norm at most two.

For $`W=I,V^\dagger`$ and $`D=P,P_2,F_1`$ we have

```math
\|\Pi_0 WD\|_2=O(\sqrt q/H),\qquad
 \|T_t-T_0\|_2=O(q|t|/H). \tag{4}
```

Also $`\Pi_t P_t=\Pi_0\widetilde P_t`$ and $`\Pi_t V^\dagger F_t=\Pi_0 V^\dagger\widetilde F_t`$ up to negligible $`\|\cdot\|_2`$ error. Here are the details.

- In a block contraction against a fixed unitary, terms with at least one weak index off the diagonal cost negligible root mean square. For two distinct weak indices, sign orthogonality up to reversal bounds the squared cost by $`C\max_d p_d`$, by summing squared blocks along a row or column. The same estimate holds with one weak and one fixed root or middle index by the same contraction bound. This argument also applies with enabling projectors. For transport the weak diagonal products match exactly, and the root and middle products are unchanged.
- For (4) the surviving diagonal is a sum of differences between positions $`k+d`$ and $`k-d`$ with weights $`p_d`$ times a bounded array of bounded variation on each annulus. For a Gram block the weight is $`t p_d a_d`$ and the nonweak terms cancel. The off-diagonal differences for that block also have the factor $`O(|t|)`$ by smoothness of the square roots.
- Use the [odd convolution estimate](live-law.md#a-bounded-odd-convolution) on the sequence of diagonal blocks. Local variation suffices. At frequency $`0\lt |\omega|\le\pi`$ the contribution of the annulus $`[2^j,2^{j+1})`$ before division by $`H`$ is bounded by $`C\min(2^j|\omega|,1/(2^j|\omega|))`$. Use the linear sine bound or sum by parts against partial exponential sums, including the monotone taper in the weights. These bounds sum geometrically. The diagonal block squares sum to at most $`n`$ in normalized trace, and the center count is comparable to $`n`$. This gives the stated root mean squares after summing $`q`$ rows or $`q^2`$ blocks.

Define the sign-averaged gain

```math
G_t=\operatorname{Re}\mathbb E_\sigma[F_t^\dagger\Delta_t P_t\mid k,m].
```

We may replace this by $`\operatorname{Re}\mathbb E_\sigma[\widetilde F_t^\dagger\Delta_0\widetilde P_t\mid k,m]`$ at $`\|\cdot\|_1`$ cost

```math
O(q^3|t|/H^2+q^2t^2/H). \tag{5}
```

In (3) first transport the input projection. For the change of inverse use $`T_t^{-1}(T_0-T_t)T_0^{-1}`$. The left factor $`F_t^\dagger V\Pi_t^\dagger T_t^{-1}`$ has operator norm $`O(\sqrt q)`$. The right factor $`T_0^{-1}\Pi_0\widetilde P_t`$ has $`\|\cdot\|_2`$ at most $`C(q^{3/2}/H+\sqrt q|t|)`$ by (3), (4) and (2). Apply (4) to the middle factor and Cauchy–Schwarz. Now transport the other projection. All suppressed transport errors remain negligible by (3).

Set $`\eta=(qH)^{-1/2}`$. For $`t=\pm\eta,\pm2\eta`$ there is a common Hermitian matrix $`G^{(3)}`$ depending on $`k,m`$ such that

```math
G_t=G_0+t\lambda\mathcal R_r+t^3G^{(3)}+D_t,\qquad
 \|D_t\|_1=O(q/H^2). \tag{6}
```

Indeed (5) fits this bound since $`q=O(\ln H)`$. Expand the transported expression by (2). The other linear term $`F_1^\dagger\Delta_0P`$ costs $`O(q^2/H^2)`$ before multiplication by $`t`$, using (4) on both sides of (3). Every quadratic term has at least one of $`P,P_2,F_1`$ on the appropriate side, so costs $`O(q^2/H)`$ before multiplication by $`t^2`$. The remainder after retaining the cubic term costs $`O(t^4)`$ since $`\|\Delta_0\|_{\rm op}\le2`$.

## Use both signs before eliminating the cubic term

At the original distribution the [displacement and gain bounds](endpoint-margin.md#use-the-circuit-displacement-as-a-test) give

```math
\|(V-I)P\|_2^2+\|\Delta_0P\|_2^2=O(q/H^2),
 \qquad \mathbb E\operatorname{tr}_B G_0=O(q/H^2).
```

For the second estimate substitute $`UP=cP+s_zF`$ in the original gain and use $`2\operatorname{Re} P^\dagger\Delta_0P=P^\dagger[(V-I)^\dagger(V-I)-(C_v-I)^\dagger(C_v-I)]P`$.

At every tested $`t`$, the joint error inequality on $`P_t`$ implies

```math
s_{z_t}\operatorname{Re} F_t^\dagger(C_{v(t)}-I)P_t
 \succeq \tfrac12 c_t P_t^\dagger(C_{v(t)}-I)^\dagger(C_{v(t)}-I)P_t
```

up to negligible error because $`2(1-c_t)=\epsilon_*^2`$ to that accuracy. The sign-averaged contribution of $`V-I`$ on the left costs $`O(q/H^2)`$ in $`\|\cdot\|_1`$. Indeed the root cross term vanishes and each weak diagonal coefficient $`f_{t,i}P_{t,i}`$ is bounded by $`Cp_d`$ in magnitude. On a marker embedding $`I_i`$ use $`2\operatorname{Re}I_i^\dagger(V-I)I_i=-I_i^\dagger(V-I)^\dagger(V-I)I_i`$. At the base draw $`|P_i|^2\ge c_\beta p_d`$ on weak positions since the positive phases start at $`\alpha_m`$ and end below $`1.6`$. The original bound on $`\|(V-I)P\|_2^2`$ therefore pays this cost. The middle coefficient is negligible. Since $`s_{z_t}`$ stays positive, $`G_t\succeq -N_t`$ for positive matrices with $`\|N_t\|_1=O(q/H^2)`$.

For $`u=\eta,2\eta`$ put $`J_u=u\lambda\mathcal R_r+u^3G^{(3)}`$. Apply the inequality for $`G_{-u}`$ on the positive spectral subspace of $`J_u`$ and that for $`G_u`$ on its complement. Add the two traces using (6). This gives

```math
\|J_u\|_1\le\mathbb E\operatorname{tr}_B G_0+
 \sum_{t=\pm u}(\|N_t\|_1+\|D_t\|_1)=O(q/H^2).
```

Finally $`8J_\eta-J_{2\eta}=6\eta\lambda\mathcal R_r`$, proving (1).

## Scope of the test

Every transfer used here retains at least half of every original weak mass. The [spread proof](margin-zero.md#the-upper-bound-family-satisfies-the-promise) therefore still applies with a smaller fixed constant. One circuit already achieves order $`q/L^2`$ improvement on this entire family at the stated logarithmic call order. The estimate constrains the Hermitian part of the response and leaves its skew part uncontrolled. It does not improve the general upper exponent.
