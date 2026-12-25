# A common anchor reaches the exact threshold

[General trees](endpoint-rate.md) · [Circuit primitives](endpoint-words.md) · [Finite checks](../verification/verify_endpoint_chain.py)

**Theorem.** In the [real live model](threshold.md#the-sharp-infimum), the all-zero old tree admits error $`\epsilon_*(\beta)`$ with zero initialized helpers and $`O_\beta(1)`$ objective calls. This is a uniform joint operator bound. It also covers any tree with a probability-one path all the way to a leaf.

The [limiting obstruction](threshold.md#what-equality-would-force) has one exceptional marker and many weak ones. A fixed additive error can erase the entire margin. We match the exceptional marker to first order and correct the remaining order effect with a comparison whose cost in other directions can be absorbed. The argument also supplies the two signed estimates used on general trees.

## The exceptional configuration

Use the [maximizing mass](chain-margin.md#a-chain-with-one-common-anchor) $`x_*=4b_*^2/\beta^2`$, $`F(z)=\pi/2+\arctan z`$, $`A=2\arctan z`$ and $`\epsilon_*=2\sin(A/2)`$. Write $`f_z(p)=\arctan p-(\arctan\sqrt{zp})^2/z`$ and $`\delta_*=\max f_z`$ on the [feasible interval](threshold.md#why-the-maximum-has-one-exceptional-position). Write $`C(Y)=(I+Y)(I-Y)^{-1}`$. Tensor ordinary data matrices with the identity on borrowed work.

Fix $`0\lt \beta\le1/8`$, $`z=z(\beta)`$ and $`\Phi=F(z)`$. Consider the chain $`\theta_i=\beta u_i`$, $`x_i=u_i^2`$, $`m=\sum x_i\le1`$. Let $`h`$ index any largest mass and set

```math
\begin{aligned}
&J=\sum_{i\ne h}x_i^2,\\
&D=1-m+(x_h-x_*)^2,\quad K=D+J .
\end{aligned}
```

Until the [global construction](#a-uniform-circuit-for-a-common-anchor), the local estimates concern $`K\le K_0(\beta)`$ sufficiently small. The formulas used by the circuit do not select $`h`$. Norms of blocks include the borrowed system.

Use $`t_i=\tan(\theta_i/2)`$, $`r=t/\sqrt z`$, $`p_i=r_i^2`$, $`\alpha_i=\arctan p_i`$, $`R=\sum\alpha_i`$, $`\phi_i=2\sum_{j\lt i}\alpha_j+\alpha_i-R`$, $`y_i=r_i\cos\alpha_i e^{\mathrm i\phi_i}`$. By the [chain identities](chain.md) and the [spectral estimate](chain-margin.md), $`r^T y=\sin R`$, $`S_{ij}=\operatorname{sgn}(i-j)r_i r_j`$, $`M=I+tt^T-\mathrm i S`$. The matrix $`M_0=I-\cot R\,rr^T-\mathrm iS`$ annihilates $`y`$ and dominates $`.66 I`$ on its complement. Here $`R\gt \pi/2`$ for sufficiently small $`K`$. To see this before applying the spectral estimate, use

```math
\begin{aligned}
&R-\Phi=-\frac{\beta^2}{4z}(1-m)\\
&\qquad + f_z(p_h)-\delta_*+\sum_{i\ne h}f_z(p_i).
\end{aligned}
```

The nondegenerate maximum at $`x_*`$ and $`f_z(p_i)=O_\beta(x_i^2)`$ give $`|R-\Phi|=O_\beta(K)`$ and $`R-\Phi\le-c_\beta D+C_\beta J`$. Write a marker vector $`w=y\xi+v`$ with $`y^\dagger v=0`$ and $`\xi`$ in the borrowed space. Since $`(z+\cot R)\sin^2R=\Phi-R+O_\beta(K^2)`$, bounding the mixed term by $`.01\|v\|^2+O_\beta(K^2)\|\xi\|^2`$ yields

```math
\begin{aligned}
&w^\dagger M w\ge .64\|v\|^2\\
&\quad +(c_\beta D-C_\beta J-O_\beta(K^2))\|\xi\|^2.
\end{aligned} \tag{1}
```

## A root column with scalar squared norm

Let $`\Gamma_i`$ be real symmetric anticommuting involutions on borrowed qubits, for example $`X_i\prod_{j\lt i} Z_j`$. Put $`L=\sum_i x_i\Gamma_i`$, $`Q=\sum_i x_i^2`$, so $`L^2=QI`$. Write $`\tau=\beta/2`$ and $`l(x)=\tan(\tau\sqrt x)/\sqrt x-\tau`$ by continuity. Choose a polynomial $`c`$ so $`x c(x^2)`$ agrees with $`l(x)`$ through first order at $`x_*`$ and $`|c|\le .01`$ on $`[0,1]`$. Indeed the value $`c_*`$ at $`Q_*=x_*^2`$ is at most $`.335\tau^3`$ in magnitude. For the required slope $`c_*'`$ use $`c(Q)=c_*+c_*'(Q-Q_*)(1-(Q-Q_*)^2)^M`$ with sufficiently large fixed $`M`$. Define

```math
\begin{aligned}
&b_i=u_i(\tau I+c(Q)\Gamma_i L),\\
&b^\dagger b=[m\tau^2+2\tau c(Q)Q+mc(Q)^2Q]I .
\end{aligned}
```

In particular the Gram scalar differs from its limiting value by $`O_\beta(\sqrt K)`$. We claim

```math
\begin{aligned}
&\|b-t\|\le .001 z,\\
&\|(b-t)^\dagger y\|\le C_\beta(\sqrt J+K).
\end{aligned} \tag{2}
```

Indeed $`|l(x)|\le .335\tau^3 x`$ by integrating $`\tan^2 t\le t^2/\cos^2(1/16)`$ from zero. The limsup of $`\|b-t\|`$ is at most $`2(.335)\tau^3x_*\lt .001z`$, since $`x_*\lt .004`$ and $`z\gt .158\beta^2`$. At $`h`$, $`x_h c(Q)-l(x_h)=O_\beta(K)`$ and $`\|L-x_h\Gamma_h\|=\sqrt J`$. On the other labels $`\sum' |u_i y_i| |l(x_i)|=O_\beta(J)`$ and $`\|\sum' u_i y_i \Gamma_i\|=O_\beta(\sqrt J)`$ by taking real and imaginary parts. This proves (2).

## Internal moments with arbitrary tags

A tagged column has blocks $`u_i U_i`$, and contracting columns inserts $`\sum x_i U_i`$ for arbitrary known orthogonal tags. We can also form $`\sum x_i^k U_i`$ exactly as a polynomial in such internal sums whenever $`k\ge2`$. Take a fresh bank disjoint from the $`U_i`$, with both $`\Gamma_i=X_i\prod_{j\lt i}Z_j`$ and the commuting involutions $`P_j`$ that commute with $`\Gamma_i`$ for $`i=j`$ and anticommute otherwise, for example $`P_j=\prod_{i\ne j} Z_i`$. Taking the anticommutator with $`\sum x_j P_j`$ and dividing by two multiplies the term $`\Gamma_i P_i^a U_i`$ by $`x_i P_i`$. Start with $`\sum x_i\Gamma_i P_i^{k-2} U_i`$, iterate $`k-2`$ times and finally take half the anticommutator with $`\sum x_i\Gamma_i`$. All auxiliary tags cancel.

Use the polynomial $`H_0(x)=4(x/x_*)^3-3(x/x_*)^4`$ and write

```math
\begin{aligned}
&H(U)=\sum_i H_0(x_i) U_i=U_h+O_\beta(K),\\
&A(U)=\sum_i x_i(1-H_0(x_i))U_i .
\end{aligned}
```

The first estimate follows from $`H_0'(x_*)=0`$ and $`\sum' x_i^3\le J^{3/2}`$. The second sum equals $`\sum' x_i U_i+O_\beta(K)`$.

## A uniform tag estimate

Fix $`0\lt \eta\lt 1`$. Use $`s=1,\ldots,q_0`$ rows with $`q_0=O(\eta^{-2})`$ sufficiently large. Choose real orthogonal tags $`U_{si},V_{si}`$ on a common borrowed register of dimension $`d`$, a power of two chosen large enough. Set $`T_{si}=X_i\otimes U_{si}`$ on adjoining commuting Pauli $`X_i`$ and this register. For any exceptional index $`h`$ and arbitrary coefficient vectors $`a,b`$ on $`i\ne h`$ we may ensure

```math
\begin{aligned}
&L_s=\sum_{i\ne h} a_i T_{si}^\dagger,\\
&R_s=\sum_{j\ne h} b_j (I-V_{sh}^\dagger V_{sj})T_{sj},\\
&\left\|\operatorname{avg}_s L_s R_s-\sum_{i\ne h}a_i b_i I\right\|\\
&\hspace{6em}\le\eta\|a\|_2\|b\|_2.
\end{aligned} \tag{3}
```

The same holds omitting the parenthesis $`I-V_{sh}^\dagger V_{sj}`$. Each individual weighted factor has norm at most a universal constant times the coefficient norm. This last statement also holds with $`U_{si}`$ alone, including unrestricted sums.

To prove these estimates, diagonalize all $`X_i`$ at once, absorbing their signs into both coefficient lists. Choose independent uniform orthogonal matrices for every label and row of both families. It suffices to handle real coefficients of norm one, reducing the target tolerance by an absolute factor to allow complex coefficients. For fixed vectors, a bilinear form of a uniform orthogonal matrix has exponential moment bounded by $`\exp(t^2\|x\|^2\|y\|^2/(2d))`$ by the sphere moment formula. Indeed the even moments of one coordinate are $`(2k-1)!!/[d(d+2)\cdots(d+2k-2)]`$, by writing a standard Gaussian as an independent length times a uniform direction. The odd moments vanish. Conditional on the $`V`$ matrices, each weighted sum of $`U`$ matrices thus has bounded operator norm simultaneously over all coefficients with probability tending to one. Use fixed mesh $`1/10`$ nets on the two $`d`$-spheres and the coefficient sphere, of size $`\le21^{2d+n}`$, and choose a sufficiently large absolute norm bound, with $`d\gg n+\log q_0`$. Approximation by nets costs a bounded factor by multilinearity.

Separate the products in (3) into diagonal and off-diagonal terms. On the diagonal only the $`U_{si}^\dagger V_{sh}^\dagger V_{si}U_{si}`$ errors remain. Conditioning on all $`U`$ and on $`V_{sh}`$ in each row gives an average of linear forms with variance proxy at most $`1/(q_0 d)`$ because $`\sum |a_i b_i|^2\le1`$. For off-diagonal terms take four times the expectation of the sum restricted to $`i\in F,j\notin F`$, with each label placed in $`F`$ independently with probability $`1/2`$. Fix $`F`$ and condition on all $`V`$ and all $`U_{sj}`$ outside $`F`$. Where the right factors are bounded, the remaining scalar bilinear forms are sums of independent linear forms in the left tags, with variance proxy $`O(1/(q_0d))`$. Apply the tail bound only on this conditioning event, and absorb its complement by the preceding simultaneous norm bound. Union over all $`F`$, all $`h`$ and nets of size $`21^{2d+2n}`$ controls the average for every such choice by $`O(q_0^{-1/2})`$, choosing a large constant. The case without $`V`$ is identical. This proves existence before seeing the objective.

## The ordered correction

For each row abbreviate $`T_i=T_{si}`$, $`V_i=V_{si}`$, and put $`Q_j'=\prod_{k\lt j}Z_k`$ on the $`X`$ bank. Define

```math
\begin{aligned}
F_{s,i}^\dagger&=u_i (I-H(V)^\dagger V_i) T_i,\\
M_s&=H(Q') A(T)^\dagger H(Q')^\dagger,\\
L_1^\dagger&=\operatorname{avg}_s M_s F_s^\dagger,\qquad
N=\operatorname{avg}_s M_s A(T).
\end{aligned}
```

The $`X_i`$ of $`T_i`$ act on a different bank from those used for evaluating moments. Here $`F_s^\dagger`$ is a sum of endpoint adjoints preceded on their left by internal factors. Indeed its second term uses the local tag $`V_i T_i`$ followed in the execution by $`H(V)^\dagger`$. Conjugating $`X_i`$ by $`Q_h'`$ changes its sign exactly for $`i\lt h`$. Thus $`M_s=\sum' \operatorname{sgn}(i-h)x_i T_i^\dagger+O_\beta(K)`$ and $`\|M_s\|+\|A(T)\|=O_\beta(\sqrt J+K)`$. Also $`F_s^\dagger y=\sum' u_i y_i (I-V_h^\dagger V_i) T_i+O_\beta(K)`$ has the same bound. By (3),

```math
\begin{aligned}
L_1^\dagger y&=\sum'\operatorname{sgn}(i-h)x_i u_i y_i I
\\ &\qquad +O_\beta(\eta J+K^{3/2}),\\
N&=\sum'\operatorname{sgn}(i-h)x_i^2 I\\ &\qquad +O_\beta(\eta J+K^{3/2}),\\
\|L_1\|&=O_\beta(\eta\sqrt J+K^{3/4}).
\end{aligned} \tag{4}
```

For the last estimate apply (3) to each endpoint separately. At $`i\ne h`$ the block norm is bounded by $`|u_i|(x_i+O_\beta(\eta\sqrt J+K))`$, and the block at $`h`$ is $`O_\beta(K^{3/2})`$. Sum squares using $`\sum' x_i^3\le J^{3/2}`$.

Write $`a=\tau/\sqrt z`$, $`r_*=\tan(\tau\sqrt{x_*})/\sqrt z`$, $`\alpha_*=\arctan r_*^2`$, $`d_*=\sqrt{x_*}r_*\cos\alpha_*`$. For any one row let $`C_U`$ have blocks $`u_i U_i`$, $`C_I`$ blocks $`u_i I`$. Define

```math
\begin{aligned}
&W^\dagger=H(U)C_U^\dagger/d_*,\\
&(\sin\Phi)P^\dagger=a C_I^\dagger\\
&\qquad +(r_*-a\sqrt{x_*})r_*\cos\alpha_* W^\dagger.
\end{aligned}
```

The heavy summand in $`H(U)C_U^\dagger y`$ equals $`u_h y_h U_h U_h^\dagger+O_\beta(K)`$ and the tail is $`O_\beta(\sqrt J)`$ by the individual weighted norm bounds. Thus $`W^\dagger y=e^{\mathrm i\phi_h}I+O_\beta(\sqrt K)`$, including either sign of $`u_h`$. The identity $`r^T y=\sin R`$ and $`r_i=a u_i+O_\beta(|u_i|^3)`$ give $`P^\dagger y=I+O_\beta(\sqrt K)`$. Put

```math
\begin{aligned}
&Z^\dagger=W^\dagger+.06P^\dagger,\\
&B^\dagger=L_1^\dagger/a+.06 N P^\dagger,\\
&E_0=BZ^\dagger-ZB^\dagger.
\end{aligned}
```

Then $`\|Z\|=O_\beta(1)`$, $`\|B\|+\|E_0\|=O_\beta(\eta\sqrt J+K^{3/4})`$. Using (4) and $`u_i y_i=a x_i e^{\mathrm i\phi_i}+O_\beta(x_i^2)`$ for $`i\ne h`$ gives

```math
\begin{aligned}
&B^\dagger y=\sum_{i\ne h}\operatorname{sgn}(i-h)x_i^2\\
&\qquad\quad{}\times(e^{\mathrm i\phi_i}+.06)I\\
&\qquad+O_\beta(\eta J+K^{3/2}).
\end{aligned}
```

Consequently

```math
y^\dagger\mathrm i E_0 y\succeq [c_\beta J-O_\beta(\eta J+K^{3/2})] I. \tag{5}
```

Indeed each leading summand is $`2 x_i^2`$ times the [ordered sine gain](chain.md) at distance $`d=|\phi_i-\phi_h|`$. This gain is $`\sin d+.06\,\operatorname{sgn}(i-h)(\sin\phi_i-\sin\phi_h)`$, hence at least $`(1+.06\cos R)\sin d+.06\sin R(1-\cos d)`$ by $`|(\phi_i+\phi_h)/2|\le R-d/2`$. Its angular separation is at least $`\alpha_h\ge\alpha_*/2`$. On $`[\alpha_*/2,\pi/2]`$ the gain is at least $`.999\sin(\alpha_*/2)`$, and on $`[\pi/2,2R]`$ it exceeds $`.11`$. The constants implicit here are independent of $`\eta`$.

## A Schur test allowing arbitrary borrowed blocks

Take the target and approximation to be $`C(G)`$ and $`C(Y)`$ with

```math
\begin{aligned}
&G=\begin{pmatrix}0&t^\dagger\\-t&-zS\end{pmatrix},\\
&Y=\begin{pmatrix}0&b^\dagger\\-b&-z E\end{pmatrix},\\
&E=\kappa E_0.
\end{aligned}
```

Use $`k=1+z^2`$. The [relative-angle test](chain.md#relative-eigenangles-without-commutation) holds on the enlarged real space. For $`0\le s\le1`$ it tests singularity of $`\mathrm i(G-Y)+s(I-Y^2)(I+\mathrm i sY)^{-1}`$ at a positive eigenangle $`2\arctan s`$. Its derivative $`(I-Y^2)(I+\mathrm i sY)^{-2}`$ has fixed positive lower and upper bounds for $`\|Y\|\lt .1`$. Both skew norms are below $`.1`$ for small $`K`$, so the relative unitary is less than one from identity and realness pairs the two signs. At $`z`$ this gives

```math
\mathcal H=\mathrm iG-I/z+(z+1/z)(I+\mathrm i zY)^{-1}.
```

Here $`G,Y`$ have small norm for sufficiently small $`K_0`$ at fixed $`\kappa`$. Put $`T=(I-\mathrm i z^2E-z^2bb^\dagger)^{-1}`$. The root block is $`z(I+k b^\dagger T b)\succ0`$. With $`A_0=T^{-1}+kbb^\dagger=I-\mathrm i z^2E+bb^\dagger`$, the Schur complement divided by $`z`$ is

```math
\begin{aligned}
&-\mathrm i S+z^{-2}\big[-I-tt^\dagger\\
&\qquad +k(I+t b^\dagger)A_0^{-1}(I+b t^\dagger)\big].
\end{aligned}
```

To see the order of factors, the off-diagonal block of $`\mathcal H`$ is $`\mathrm i(t^\dagger-k b^\dagger T)`$ and its lower diagonal block is $`-z\mathrm iS-I/z+kT/z`$. Eliminate the root using

```math
A_0^{-1}=T-kTb(I+k b^\dagger T b)^{-1}b^\dagger T .
```

This derivation allows noncommuting borrowed entries. Apply $`X^\dagger A_0^{-1}X\succeq X+X^\dagger-A_0`$ to $`X=I+b t^\dagger`$. Thus the Schur complement divided by $`z`$ is bounded below by

```math
M+\mathrm i k E-(1+z^{-2})(t-b)(t-b)^\dagger . \tag{6}
```

On $`w=y\xi+v`$, (2) bounds the final subtraction by $`.001\|v\|^2+C_\beta(J+K^2)\|\xi\|^2`$. Indeed

```math
\begin{aligned}
\|(t-b)^\dagger w\|^2
&\le 2\|(t-b)^\dagger y\|^2\|\xi\|^2\\
&\quad+2\|t-b\|^2\|v\|^2.
\end{aligned}
```

For the skew in (5), the mixed term after multiplication by $`k\kappa`$ costs $`.1\|v\|^2+O_\beta(\kappa^2(\eta^2J+K^{3/2}))\|\xi\|^2`$. Its complementary quadratic term costs at most $`.1\|v\|^2`$ after shrinking $`K_0`$.

Use (1) and choose $`\kappa`$ first large enough to dominate every constant multiplying $`J`$ in (1) and (2). Then choose $`\eta`$ small enough, followed by $`K_0`$ small enough, to retain a bound $`c_\beta(K\|\xi\|^2+\|v\|^2)`$. The root elimination has inverse factors bounded in terms of $`\beta`$ alone (the root block is at least $`zI`$ and the off-diagonal is bounded), so $`\mathcal H\succeq c_\beta K I`$. The derivative in the relative-angle test is positive definite and uniformly bounded. Consequently the test is still positive at a parameter smaller than $`z`$ by a fixed multiple of $`K`$, and at every larger parameter up to one. This gives angle at most $`A(\beta)-c_\beta K`$.

## The two critical directions

Let $`U=C(G)`$, $`V=C(Y)`$, and $`\omega=e^{\mathrm i A}`$. Write

```math
\begin{aligned}
&p=\binom{-t^\dagger y}{y}/N_0,\quad p^\prime=\binom{t^\dagger y}{y}/N_0,\\
&N_0^2=\|y\|^2+|t^\dagger y|^2.
\end{aligned}
```

Here $`N_0`$ and its reciprocal are bounded. Directly $`V p=p'+O_\beta(\sqrt K)`$ since $`(I\mp Y)\binom{0}{y}`$ differ from $`N_0p,N_0p'`$ by $`O_\beta(\sqrt K)`$ by (2), (4). Also $`U p=\omega p'+O_\beta(K)`$ by $`My=(z+\cot R)r\sin R=O_\beta(K)`$ and multiplication by $`I-G`$. The conjugate relations hold as well. We next keep these estimates while making the correction implementable.

## A uniform circuit for a common anchor

We now cover the full range $`0\le m\le1`$. In this section $`T=C(G)`$ is the exact ordered chain and $`V_f`$ is the [chain approximation with margin](chain-margin.md) with the weak coefficient set to zero by continuity. It is real on data, supported on the anchor and markers, and extended by identity on borrowed work. It satisfies

```math
\begin{aligned}
&\operatorname{angle}(V_f^\dagger T)\le A m^{3/4}-c_\beta K\,\mathbf 1_{m\ge.9},\\
&\|V_f-T\|\le C_\beta m .
\end{aligned}
```

Here and below angle means the largest absolute principal eigenangle. The second inequality follows since for $`m\le1/4`$ this is the bare star $`V_*=C(\left(\begin{smallmatrix}0&t^T\\-t&0\end{smallmatrix}\right))`$ and $`\|zS\|\le\|t\|^2`$. Also $`\|V_f-V_*\|=O_\beta(\sqrt K)`$ at the exceptional configuration by the pair bound at the end of that proof.

## A near approximation on the whole domain

Use the bounded version of $`c`$ from the root-column calculation. The nonnegative scalar

```math
\Delta=1-m+(Q-x_*^2)^2+\sum_i x_i^2(x_i-x_*)^2
```

is a fixed internal polynomial. Uniformly $`c_\beta K\le\Delta\le C_\beta K`$. For the upper bound separate the largest entry. For the converse as $`\Delta\to0`$, $`Q\to x_*^2`$ forces a largest entry bounded below since $`Q\le x_h`$. Its distance squared from $`x_*`$ is $`O_\beta(\Delta)`$. Hence $`J=o(1)`$, all remaining entries are below $`x_*/2`$ and their squared sum is $`O_\beta(\Delta)`$. Away from zero use boundedness of $`K`$.

Write $`Y_0`$ for the root star with $`b`$ in place of $`t`$. Write $`q I=b^\dagger b`$, with $`q_*`$ its value at $`(m,Q)=(1,x_*^2)`$. Put

```math
D=I+(-Y_0+Y_0^2)\big(\frac{1}{1+q_*}-\frac{q-q_*}{(1+q_*)^2}\big).
```

This approximates $`(I+Y_0)^{-1}`$ to $`O_\beta(K)`$ since $`Y_0^3=-qY_0`$. The columns $`B,Z`$ in the ordered correction are extended by zero on the anchor. Set $`h_0=(1-\Delta/C_0)^M`$ for $`C_0\gt \sup\Delta`$ and a sufficiently large fixed integer $`M`$. Our near unitary is

```math
\begin{aligned}
&B_D=DB,\qquad Z_D=DZ,\\
&V_{\rm near}=C(Y_0)\exp\!\big[-2z\kappa h_0\\
&\qquad\qquad{}\times(B_D Z_D^\dagger-Z_D B_D^\dagger)\big].
\end{aligned}
```

The exponential is on the right. Indeed the derivative of $`C`$ in the direction $`\delta Y`$ is $`2(I-Y_0)^{-1}\delta Y(I-Y_0)^{-1}`$. Multiplying it on the left by $`C(Y_0)^\dagger`$ gives $`2(I+Y_0)^{-1}\delta Y(I+Y_0)^{-\dagger}`$. With $`\delta Y=-z\kappa E_0`$ on markers, the two Taylor remainders cost $`O_\beta(\kappa^2\|B\|^2)`$ and using $`D,h_0`$ costs $`O_{\beta,M}(K^{3/2})`$. These errors preserve the $`c_\beta K`$ angle margin, first choosing $`\kappa`$, then the tag error sufficiently small, then $`M`$, then a sufficiently small neighborhood. In this order the lower constant in the Schur bound can be fixed before the tag error is decreased. The angular cost of an operator perturbation $`e`$ between unitaries is at most $`2\arcsin(e/2)`$.

Globally $`\|B\|\le C_\beta\sqrt{mK}`$ and $`\|Z\|\le C_\beta\sqrt m`$ by the preceding estimates and their endpoint factors. Hence a fixed $`M`$ makes the exponent as small as desired uniformly. We have $`\|b\|\le .08\sqrt m`$ and can ensure $`\|V_{\rm near}-I\|\lt .2`$. At $`m\to0`$, $`b_i=\tau u_i I+O_\beta(|u_i|m)`$, $`B=O_\beta(m^{3/2})`$ by the factors in $`M_s`$ and $`A(T)`$, and $`\|V_{\rm near}-V_f\|=O_\beta(m^{3/2})`$.

## Join the two approximations

Let $`D_0=\log(V_f V_{\rm near}^\dagger)`$, principal branch. Its series about identity converges uniformly since $`\|V_f-I\|\lt .2`$ by the star and correction bounds. For a continuous scalar switch $`w(\Delta)`$ in $`[0,1]`$, zero near zero and one beyond a slightly larger cutoff, use

```math
V=\exp(wD_0)V_{\rm near} .
```

Choose the upper cutoff within the neighborhood where $`K`$ is small and $`m\ge.9`$. Throughout the transition both ends have angle margin $`c_\beta K`$. This passes to the whole arc. Indeed, for two unitaries $`U_1,U_2`$ with real parts $`\succeq aI`$, $`a\gt 0`$, their midpoint $`U_c=U_1(U_1^\dagger U_2)^{1/2}`$ satisfies $`U_1+U_2=2U_c P`$ with $`0\prec P\preceq I`$. Test on eigenvectors of $`U_c`$ to get the same real-part bound. Iterate at dyadic points and use continuity, applying the argument after multiplying by the inverse target.

Here are uniform estimates independent of the choice of switch in a small fixed neighborhood. Use $`p,p'`$ from the Schur proof and set $`p_+=p`$, $`b_+=p'`$, $`p_-=\bar p`$, $`b_-=\bar p'`$. Then

```math
\begin{aligned}
&Vp_s=b_s+O_\beta(\sqrt K),\\
&\sin A\,I-s\operatorname{Im}(V^\dagger T)\\
&\qquad\succeq c_\beta(K I+I-(p_sp_s^\dagger)\otimes I).
\end{aligned}
```

At $`V_{\rm near}`$ the vector estimate follows from the Schur proof, and at $`V_f`$ from proximity to $`V_*`$. It passes to the arc since $`\|(\exp(wD_0)-I)d\|\le\|(\exp D_0-I)d\|`$ on each vector by spectral calculus.

For the second estimate we detail a gap argument valid even on the transition. Relative to the bare star the exact chain has Cayley argument $`-zL_0 D_t S D_t L_0^T`$ by the [exact factorization](chain.md), where $`D_t=(I+tt^T)^{-1/2}`$, $`L_0=\binom{-t^T}{I}D_t`$. Within this isometry $`p`$ corresponds to the normalized $`D_t^{-1}y`$. The matrix $`D_t M D_t`$ is $`I-\mathrm iD_t S D_t`$ and differs from $`D_t M_0 D_t`$ by $`O_\beta(K)`$. The latter dominates $`.64 I`$ on the complement of its null vector by the minimum singular value of $`D_t`$ and the $`.66`$ gap. For example apply the nonzero singular value bound to $`M_0^{1/2}D_t`$ on its range via the reversed Gram product. Thus for $`J_0=\mathrm iD_t S D_t`$,

```math
\sin A\, I-2z J_0(I+z^2J_0^2)^{-1}
```

has compression at least $`z I`$ on that complement for small $`K`$, using $`\|J_0\|\le1.58`$ and $`z\lt .00251`$. The untouched directions have gap $`\sin A`$. The opposite sign follows by conjugation. Now $`\|V_{\rm near}-V_*\|\le .002z+O_\beta(\sqrt K)`$ by (2) and the Cayley identity. Along the arc the triangle inequality gives at most $`.004z+O_\beta(\sqrt K)`$. This preserves a fixed complementary gap. The vector estimates and $`Tp_s=e^{\mathrm i sA}b_s+O_\beta(K)`$ bound the off-diagonal by $`O_\beta(\sqrt K)`$. Completing a square and combining a small fraction of the result with the full angle margin proves the claim. Here $`\operatorname{Im}Q=(Q-Q^\dagger)/(2\mathrm i)`$.

## Implement the interpolation

Use the [star interpolation](endpoint-words.md#from-a-column-to-a-unitary) at $`\sqrt{q_*}/\alpha`$ for $`b`$, choosing a common normalization $`\alpha`$. The cost in ideal operator error is at most $`\epsilon mK`$ for arbitrary fixed $`\epsilon\gt 0`$. The two columns $`DB,DZ`$ are finite expressions because inner endpoint contractions insert internal sums. Place the factor $`h_0`$ on $`DB`$. The [bracket construction](endpoint-words.md#from-a-column-to-a-unitary) realizes the near exponential with error $`\epsilon mK`$ plus a separate spectator unitary at distance at most $`\epsilon m\sqrt K`$ from identity, by fixed dilution. Its labels are disjoint from the chain support. All these exponential constructions use the ideal query rotations at this stage. Fixed known contractions inside a column require no oracle calls.

To implement the remaining exponential it suffices to approximate the skew

```math
\frac{w(\Delta)D_0}{m\Delta}
```

uniformly to arbitrary fixed accuracy by a finite sum of $`CD^\dagger-DC^\dagger`$ with bounded column expressions. Put it zero on the axes. Indeed $`D_0=O_\beta(m^{3/2})`$ near zero mass and the switch vanishes near zero $`\Delta`$. Cut off a small interval of $`m`$, then approximate the remaining scalar multiplier by ordinary polynomials. Truncate the log series and the near exponential. The star is a polynomial limit since its denominator is $`1+q`$. These operations preserve the indicated form after taking the skew part, since a contracted pair of endpoints is an internal sum or a fixed-label contraction. Identity terms can be restricted to the anchor and markers when multiplying supported differences. Indeed $`V_f V_{\rm near}^\dagger-I`$ is the sum of $`V_f-I`$, $`V_{\rm near}^\dagger-I`$ and their ordered product, so no standalone dense marker identity is required in the skew sum. If a tag is given as a linear combination, its known normalization and signs can be included in the column split. Formula lengths can depend on the fixed switch and accuracy.

For clarity the far factor admits exactly the uniform approximation just used. In the [weighted polynomial description](chain-margin.md) at weak coefficient zero every strong signed comparison has a repeated copy of each label. Equivalently the direct marker term carries $`u_i x_i u_j x_j`$ times a continuous coefficient, since the lower taper is linear at zero. In the cross term with a free endpoint $`k`$ the weights are $`u_k x_i^2 u_j x_j`$. Remaining scalars are uniform polynomial limits of the moments described there. Order the positions as $`i,j,i,j`$ or $`k,i,j,i,j`$, respectively. Use the [Pauli order and equality tags](order.md) with fixed row count for each match. An unmatched product has averaged norm at most the inverse square root of that count. Summing internal weights costs at most one, and endpoint errors are dominated by outer products of $`|u_i|`$ and the anchor. Products of these approximants preserve uniform accuracy by telescoping. This justifies the far factor without a dimension-dependent expansion.

Multiply the first column of each skew term by the exact internal polynomial $`m\Delta`$. The bracket construction with dilution and a fixed product formula now costs $`O(\epsilon mK)`$ in error, counting every spectator of this step. Product remainders are $`O((m\Delta)^2)`$ divided by the repetition count. Finally replace the finitely many ideal query rotations with the actual interpolated ones, choosing their accuracies last. This adds at most $`\epsilon m(1-m)`$ in joint norm by the full-space telescope.

Thus for any fixed accuracy we implement $`V`$ with joint error at most $`\epsilon mK`$, apart from the one separate spectator described above. The separate spectator is supported outside the chain, so it leaves both projected tests unchanged and keeps a fixed complementary gap when $`\epsilon`$ is small. In all other uses its entire norm cost is at most $`C\epsilon m`$.

## The all-zero tree

If the old angles are all zero, there is just one nonzero incoming path with root anchor. All other generators vanish. Near the exceptional configuration the $`K`$ margin pays for the implementation error. Outside this region the far angle bound has fixed slack, by either $`m\lt .9`$ or the strict $`K`$ saving. This proves bounded calls at equality on this tree. If a different single path has probability one throughout, its normalized incoming vectors still equal the root by nested projections. The same proof applies. For the finitely many small depths without sufficient data labels, use the [individual-generator construction](endpoint-rate.md#total-cost-and-the-open-factor).
