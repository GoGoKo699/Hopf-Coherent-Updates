# Opposite transfers on separated annuli

[Improvement bounds](endpoint-margin.md) · [Redistribution test](margin-tilt.md) · [Hidden signs](margin-hidden.md)

Consider a different way to hide the signs of cumulative mass transfers. Around a random marker, use distance bands with equal mass on each side before the transfers. Choose a direction in each run of bands. For every circuit the gain on the real critical input, averaged over the chosen directions and their simultaneous reversal, differs from the original gain by $`o(q/L^2)`$ in an averaged trace norm. Thus a circuit reaching the threshold has to pay for any large change of gain between the two draws out of its gain on the balanced draw. This test applies to unrestricted query circuits. It leaves the size of the balanced gain open.

## Distribution and statement

Use the depth-$`n`$ zero tree with $`n=2^L-2`$, fixed $`0\lt \beta\le1/8`$, zero initialized helpers and arbitrary finite borrowed dimension $`B`$. Set

```math
q=\lceil\ln L\rceil,\quad J=q/L^2,\quad k=\lfloor q/(100\ln q)\rfloor,\quad
b=q^8,\quad M=\left\lfloor\frac{L}{8kqb}\right\rfloor.
```

For large $`L`$ choose $`M`$ disjoint runs of $`b`$ consecutive indices in $`[L/3,2L/3]`$, fixed in advance. An index $`j`$ denotes the positive integer distances $`2^j\le d\lt 2^{j+1}`$. On a selected band put

```math
H_j=\sum_{d=2^j}^{2^{j+1}-1}1/d,\qquad
w=\frac{1-x_*}{2Mb}\asymp \frac{kq}{L},\qquad p_d=\frac{w}{dH_j}.
```

Set $`p_d=0`$ elsewhere. Here $`x_*`$ is the [exceptional squared mass](threshold.md#the-sharp-infimum).

Choose $`1\le f_0\le\ln q`$ and put

```math
g=\lceil\sqrt{q f_0}\rceil,\quad
m=\left\lfloor\frac{b f_0}{4\ln q}\right\rfloor,\quad
\eta=\frac{g}{2m}.
```

For each run choose a sign independently of the location and the response signs. The choices may be arbitrary and fixed. Put $`a_j`$ equal to that sign times $`\eta`$ in the first $`m`$ bands of the run and the opposite in its last $`m`$. Elsewhere put $`a_j=0`$. Write $`a(d)=a_j`$ for distances in band $`j`$. In every run $`\sum p_d a(d)=0`$ and all partial sums have absolute value at most $`gw/2`$.

Take $`h`$ uniform in the middle half of the markers. For $`\nu=0,+1,-1`$ place mass $`x_*`$ at $`h`$ and masses $`p_d(1\pm\nu a(d))`$ at $`h\pm d`$. The total is one. Multiply the square roots by independent fair signs $`\omega_i`$, using the same signs for all three responses $`v_\nu`$. Use the [swapping reflection](live-law.md#centers-and-scales) with anchor $`x`$. During the middle part of each run the cumulative transferred mass on one side has magnitude $`gw/2`$.

Take any fixed unitary circuit with $`Q\le C_0 q`$ objective calls, including controlled and inverse calls. Denote it in old coordinates by $`C_\nu`$ at these responses. Use the [real critical input](live-law.md#the-real-test-and-its-profile) $`P_\nu`$ and $`F_\nu=f_\nu+\rho_\nu x`$ with target $`U_\nu P_\nu=c_\nu P_\nu+s_\nu F_\nu`$. All data kets include the borrowed identity. Write $`\operatorname{Re}`$ for the Hermitian part, $`\operatorname{tr}_B=\operatorname{Tr}/B`$, and

```math
G_\nu(h)=\operatorname{Re}\mathbb E_\omega
      [F_\nu^\dagger(C_\nu-I)P_\nu\mid h].
```

Subscripts $`+`$ and $`-`$ mean $`+1`$ and $`-1`$. Then

```math
\boxed{\mathbb E_h\operatorname{tr}_B
\left|\frac{G_++G_-}{2}-G_0\right|
\le C_{\beta,C_0}\,q^3 g(\eta+gw)w^2=o(J).} \tag{1}
```

Indeed $`g\eta=O(q\ln q/b)`$, so the term with $`\eta`$ divided by $`J`$ is $`O(q^5 k^2\ln q/b)=o(1)`$. The term containing $`g^2w`$ is smaller than $`J`$ after including its prefactor since $`L`$ grows faster than any power of $`q`$.

In particular if the two transferred families have joint operator error at most $`\epsilon_n\le\epsilon_*(\beta)`$, then with $`s_*=2z_*/(1+z_*^2)`$,

```math
\frac{\epsilon_*^2-\epsilon_n^2}{2s_*}
+\mathbb E_h\operatorname{tr}_B\left|\frac{G_+-G_-}{2}\right|
\le \mathbb E_h\operatorname{tr}_B G_0+o(J). \tag{2}
```

The circuit is the same on the three draws. The estimate uses the same runs and sign choices throughout, with no supremum inside the expectation. We use the same circuit and sign coupling in the proof of (1).

## Phase changes

All negligible errors below are exponentially small in $`L`$, uniformly in the circuit and borrowed dimension in the indicated norms. The largest weak mass is $`O(w 2^{-L/3})`$. By the [phase root argument](live-law.md#the-phase-root), every root equals $`z_*`$ up to negligible error. Indeed the weak Taylor remainders sum to $`O_\beta(\max_d p_d)`$, and the exceptional entry and total weak mass stay fixed. The identity $`2D_y^2=\|y\|^2+z\sin^2\Phi`$ gives the same precision for the changes of $`D_y,\rho,c,s_z`$, since the weak squared magnitudes in $`\|y\|^2`$ are also linear in mass to this accuracy. Here $`\Phi`$ is the sum of the phase radii. The two side totals agree, so the middle phase is negligible.

Write $`\alpha_h`$ for the exceptional phase radius at $`z_*`$, $`\kappa=\beta^2/(4z_*)`$ and $`\lambda=\beta/(2\sqrt{z_*}D_y)`$ at the balanced draw. Define

```math
\theta_d=\alpha_h+\kappa\left(2\sum_{u\lt d}p_u+p_d\right),\qquad
\psi_d=\kappa\left(2\sum_{u\lt d}p_u a(u)+p_d a(d)\right).
```

Up to negligible errors the phases at $`h\pm d`$ are $`\pm\theta_d+\nu\psi_d`$. The [critical plane identities](endpoint.md#two-anchor-coordinates-with-the-same-sign) apply even when the two lists differ. The weak entries of $`P_\nu,F_\nu`$ are respectively $`\lambda(v_\nu)_i`$ times sine and cosine of these phases, to negligible total Euclidean error. The total variation of $`\theta`$ is bounded. The supremum of $`|\psi|`$ is $`O(gw)`$ and its variation on each band is $`O(w\eta)`$. These bounds also hold across any gaps by using the displayed formulas at zero mass.

## Averaging translated profiles

Use $`\|Y\|_2^2=\mathbb E\operatorname{tr}_B(Y^\dagger Y)`$ and $`\|Y\|_1=\mathbb E\operatorname{tr}_B |Y|`$ including the randomness still present, with the denominator $`B`$ even for stacks with $`QB`$ columns. In particular $`\|Y^\dagger Z\|_1\le\|Y\|_2\|Z\|_2`$.

For matrices $`D_i`$ of operator norm at most one on the borrowed register, consider

```math
\sum_d p_d u_d(D_{h+d}\pm D_{h-d}).
```

Here $`u_d`$ is a fixed scalar sequence independent of $`h`$. Suppose $`|u_d|`$ and its variation on each selected band are at most $`A`$. With the minus sign this sum is $`O(wA)`$ in $`\|\cdot\|_2`$ over $`h`$. With the plus sign it is $`O(wA+R)`$ if $`|\sum_{d\le d'}p_d u_d|\le R`$ at every cutoff $`d'`$.

To see this, extend $`D`$ by zero. For frequencies $`0\lt |\xi|\le\pi`$, high bands $`2^j|\xi|\ge1`$ contribute at most $`CwA/(2^j|\xi|)`$ each to the Fourier multiplier by summation by parts against the geometric sums. On low bands the odd multiplier costs at most $`CwA 2^j|\xi|`$ per band. In the even case subtract the value at zero on the low bands and use the same bound for the difference. Their zero-frequency sum costs at most $`2R`$. The bounds sum geometrically and include the zero frequency by continuity. Apply Parseval entrywise, using $`\sum_i\operatorname{tr}_B D_i^\dagger D_i\le n`$ and a center count comparable to $`n`$.

## Project the two test vectors

Let $`V`$ be the identity-query circuit. Use the [stacked identity](margin-tilt.md#control-the-nonlinear-circuit), with rows

```math
(\Pi_\nu)_j=E_j(\langle x-v_\nu|\otimes I_B)V_j,\qquad
T_\nu=I+\operatorname{strictLower}(\Pi_\nu\Pi_\nu^\dagger).
```

Here $`E_j`$ enables the call and $`V_j`$ is its identity-query prefix. Put

```math
R_\nu=\Pi_\nu P_\nu,\qquad W_\nu=\Pi_\nu V^\dagger F_\nu.
```

Then

```math
F_\nu^\dagger(C_\nu-V)P_\nu=-W_\nu^\dagger T_\nu^{-1}R_\nu,\qquad
\|T_\nu^{-1}\|_{\rm op}\le2Q,\qquad
\|W_\nu^\dagger T_\nu^{-1}\|_{\rm op}\le\sqrt{2Q}.
```

For $`Q=0`$ this contribution is zero. Write $`Y_{\rm e}=(Y_++Y_-)/2`$, $`Y_{\rm o}=(Y_+-Y_-)/2`$ and $`\delta=gw(\eta+gw)`$. We will use

```math
\begin{aligned}
\|T_\nu-T_0\|_2&\le C q\eta w,\\
\|R_0\|_2&\le C\sqrt q\,w,\quad
\|R_{\rm e}-R_0\|_2\le C\sqrt q\,w\delta,\quad
\|R_{\rm o}\|_2\le C\sqrt q\,gw,\\
\|W_0\|_2&\le C\sqrt q,\quad
\|W_{\rm e}-W_0\|_2\le C\sqrt q\,\delta,\quad
\|W_{\rm o}\|_2\le C\sqrt q\,w(\eta+gw).
\end{aligned} \tag{3}
```

In each row or Gram block, terms involving distinct weak indices are negligible in root mean square. Sign orthogonality up to reversal bounds their squared size by $`C\max p_d`$, since the sum of squared block norms along any row or column of a contraction is at most one in normalized trace. A weak index paired with $`x`$ or $`h`$ is negligible by the same bound and sign averaging. The nonweak terms alone are unchanged up to negligible errors. For $`R_0`$ they are negligible since $`P_0`$ has negligible middle entry and zero root entry. Thus changes reduce to the weak diagonals. The bound for $`W_0`$ follows directly from the row norms.

- Each strictly lower Gram block changes by an odd profile with weights proportional to $`p_d a(d)`$, costing $`O(\eta w)`$ by the odd estimate. There are at most $`Q^2`$ blocks.
- In $`R_0`$ the diagonal has odd coefficients $`\pm\sin\theta_d`$ after removing $`p_d`$ and a common bounded factor. In $`R_{\rm e}-R_0`$ they are

```math
\pm[\sin\theta_d(\cos\psi_d-1)+a(d)\cos\theta_d\sin\psi_d].
```

Their sizes and variations per band are $`O(1)`$ and $`O(\delta)`$ respectively. Apply the odd estimate.
- In $`R_{\rm o}`$ the coefficients agree on both sides and are

```math
\cos\theta_d\sin\psi_d+a(d)\sin\theta_d\cos\psi_d .
```

Their size and variation per band are $`O(\eta+gw)`$. Their weighted partial sums are $`O(gw)`$. Indeed the first summand has this bound already in absolute sum with weights $`p_d`$. In the second, replacing $`\cos\psi_d`$ by one costs $`O(\eta(gw)^2)`$ in weighted absolute sum. Use summation by parts with the bounded total variation of $`\sin\theta_d`$ and the partial sums of $`p_d a(d)`$. Thus the even estimate costs $`O(gw)`$.
- In $`W_{\rm e}-W_0`$ the coefficients are $`\cos\theta_d(\cos\psi_d-1)-a(d)\sin\theta_d\sin\psi_d`$, costing $`O(\delta)`$ by absolute summation. In $`W_{\rm o}`$ they are

```math
\pm[a(d)\cos\theta_d\cos\psi_d-\sin\theta_d\sin\psi_d].
```

The size and variation per band are $`O(\eta+gw)`$, giving the last odd estimate.

Summing the squared row bounds proves (3).

## Average before estimating the gain

Replace $`T_\nu^{-1}`$ by $`T_0^{-1}`$ in the projected expression. Using the resolvent identity, the $`\|\cdot\|_1`$ cost is at most

```math
\|W_\nu^\dagger T_\nu^{-1}\|_{\rm op}^{\rm sup}
 \|T_\nu-T_0\|_2\,\|T_0^{-1}\|_{\rm op}^{\rm sup}\,\|R_\nu\|_2
\le C q^3g\eta w^2 ,
```

where the operator bounds are uniform. Average over the two signs of the whole transfer. The difference of this average from the balanced expression, up to a common sign, is

```math
(W_{\rm e}-W_0)^\dagger T_0^{-1}R_{\rm e}
 + W_0^\dagger T_0^{-1}(R_{\rm e}-R_0)
 + W_{\rm o}^\dagger T_0^{-1}R_{\rm o}.
```

By (3) this costs $`O(q^2 w\delta)`$ in $`\|\cdot\|_1`$.

It remains to account for $`F_\nu^\dagger(V-I)P_\nu`$. After sign averaging its even difference from the balanced term has only weak diagonals up to negligible errors. Their odd coefficients after removing $`p_d`$ and a common factor are

```math
\pm[\sin(2\theta_d)(\cos(2\psi_d)-1)
    +a(d)\cos(2\theta_d)\sin(2\psi_d)] .
```

The size and variation per band are $`O(\delta)`$, giving $`O(w\delta)`$ in averaged trace norm by the odd estimate and Cauchy–Schwarz. Taking Hermitian parts and averaging the response signs do not increase the trace norm bounds. This proves (1).

Finally, the joint error inequality on $`P_\nu`$ gives

```math
s_\nu\operatorname{Re}[F_\nu^\dagger(C_\nu-I)P_\nu]
\succeq \frac{2(1-c_\nu)-\epsilon_n^2}{2}I
+\frac{c_\nu}{2}P_\nu^\dagger(C_\nu-I)^\dagger(C_\nu-I)P_\nu .
```

Average over the response signs. Up to negligible errors each $`G_+,G_-`$ dominates the scalar in (2) times identity. Test $`G_-`$ on the positive spectral subspace of $`(G_+-G_-)/2`$ and $`G_+`$ on its complement. Adding the traces and applying (1) proves (2).

The [cosine comparison](margin-cosine.md#applications-to-unknown-mass-transfers) achieves at least $`c_\beta kJ`$ on these profiles, even with uncertainty about the run positions. The test constrains the change in gain. It leaves room for a large gain common to all three draws.
