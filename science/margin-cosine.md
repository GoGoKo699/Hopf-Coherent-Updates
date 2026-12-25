# Cancel the cosine term before averaging

[General bounds](endpoint-margin.md) · [The two phase vectors](margin-small.md#starting-estimates) · [Hidden signs](margin-hidden.md) · [Opposite transfers](margin-radial.md)

A Clifford product recovers a scalar dot product exactly in its symmetric part. Its skew part can produce a large error from the real component of the critical vector. Subtracting a prediction of that component makes the skew error small. The test below allows large excursions of the imaginary component.

## A sufficient condition

Use the [ordinary real live model](threshold.md#the-sharp-infimum) at fixed $`0\lt \beta\le1/8`$ with $`L=\lceil\log_2(n+2)\rceil`$, $`q=\lceil\ln L\rceil`$, $`J=q/L^2`$ and zero initialized helpers. Use the [starting estimates](margin-small.md#starting-estimates) with cutoff $`\lambda=L^{-4}`$. In concentration use the original unpadded depths, $`h`$ the exceptional marker and $`h_d`$ its prefix. Write $`A_d,C_d`$ for the radius and center of its phase interval, $`m_{dc}`$ for the prefix masses and

```math
D_d=\sum_{c\ne h_d}m_{dc}^2,\qquad D=L^{-1}\sum_d D_d.
```

Fix a bounded real profile $`P_d(h)`$ for each candidate address, independently of the response. Let $`1\le R\le q`$ be a known integer. Assume in concentration, with fixed $`c_0,C_0\gt 0`$,

```math
|\phi_h|\le\alpha_h/2,\qquad D\ge c_0J,\qquad
\frac1L\sum_{d=1}^L\left((A_d-P_d(h))^4+C_d^4\right)\le C_0 R D.       \tag{1}
```

One circuit makes $`O_\beta(q)`$ calls and gives joint error at most $`\epsilon_*-c D`$ in concentration under (1), with fixed slack outside concentration. Constants may also depend on the displayed bounds. The additional comparison costs $`O(R)`$ calls. The [extension to an unknown mass split](margin-variable.md) allows a profile that depends on one internally computed scalar at a different comparison cost. In particular the same circuit attains order at least $`J`$ over this promised class. The last condition uses fourth powers, since the real component varies quadratically with the center at zero.

## Predict the real component

Write $`g_i=L^{-1/2}\sum_d e_{d,c_d(i)}`$ and

```math
v_0=\sum_i\sin\alpha_i\cos\phi_i\,g_i,\qquad
v=\sum_i\sin\alpha_i\sin\phi_i\,g_i,\qquad
b_{dc}=\operatorname{sgn}(c-h_d)m_{dc}/\sqrt L.
```

Thus $`\|b\|^2=D`$. Off the path, the sign of each phase agrees with the side of the prefix and its absolute value is at least $`\alpha_h/2`$. Indeed the cell for $`h`$ contains the central interval of radius $`\alpha_h/2`$, and every other cell is disjoint from its interior. Since $`\alpha_h`$ is bounded below and $`\Phi=\sum_i\alpha_i\le1.6`$, integration of sine gives $`v\cdot b\ge c_\beta D`$. On the path $`\sqrt L(v_0)_{d,h_d}=\sin A_d\cos C_d`$ by [cell integration](endpoint-prefix.md#a-linear-moment-on-each-interval).

Put $`P_d=P_d(h)`$. Use a prediction supported just on that path,

```math
\sqrt L\,p_{d,h_d}=\sin P_d+\cos P_d(A_d-P_d).
```

Taylor's theorem and the off-path estimate $`|\sqrt L(v_0)_{dc}|\le C m_{dc}`$ give

```math
\|v_0-p\|^2\le C\left(D+L^{-1}\sum_d[(A_d-P_d)^4+C_d^4]\right)
\le C' R D.                                                     \tag{2}
```

Small unknown changes in the total mass at each radius have only a second-order effect on the remaining error.

## Remove the real skew term

For symmetric real Clifford generators write $`\Gamma(a)=\sum_j a_j\Gamma_j`$. For a list of contractions $`T`$ let $`F(T)`$ be the [marker column](endpoint-prefix.md#the-exceptional-marker-without-an-index-oracle), using separate registers for the auxiliary Clifford factors. Set $`T_i=\Gamma(g_i)`$, and use $`I`$ for the constant identity list. Up to $`O(\sqrt K)`$ in operator norm,

```math
y^\dagger F(T)=\Gamma(v_0)-\mathrm i\Gamma(v),\qquad
y^\dagger F(I)=\sin\Phi\,I.
```

The second identity integrates over the whole interval. We may use the known $`\Phi_*=\alpha(x_*)+\beta^2(1-x_*)/(4z)`$ in that scalar since $`|\Phi-\Phi_*|\le C\sqrt K`$ by the weak Taylor bound. Here $`\alpha(X)=\arctan(\tan^2(\beta\sqrt X/2)/z)`$ and $`\sin\Phi_*`$ is bounded away from zero.

With physical root $`x`$ take the column and its skew

```math
W=\left[F(T)-F(I)\frac{\Gamma(p)}{\sin\Phi_*}\right]\Gamma(b),
\qquad G=W\langle x|-|x\rangle W^\dagger .
```

Both $`\Gamma(b)`$ and $`\Gamma(p)`$ are available internally with fixed divisors and error $`O(K)`$. Indeed $`\sum_i x_i g_i`$ and $`\sum_i\alpha_i g_i`$ use the [physical squared list and Hermite radii](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker). For a candidate address use diagonal contractions for the side signs and for the path projection weighted by $`\cos P_d`$. Each is the average of two orthogonals on a doubled coordinate space, padded by zeros. An orthogonal $`O`$ acts by conjugation on the Clifford generators. For example on the full real exterior algebra with $`\Gamma(u)=a(u)+a^\dagger(u)`$, use $`\bigoplus_j\wedge^j O`$. This space has power-of-two dimension. Select its two conjugating factors separately by the same polynomial selector. The remaining path term $`\Gamma(L^{-1/2}\sum_d(\sin P_d-P_d\cos P_d)e_{d,h_d})`$ is one bounded matrix per candidate and uses just a selector. These operations require no initialized address. All columns are bounded on the whole response domain.

Using the physical list and replacing the anchor as in the [root comparison](endpoint-prefix.md#use-the-physical-root-and-the-whole-high-path), we get

```math
\begin{aligned}
\|W\|&\le C(\sqrt D+K),\\
s\, b_s^\dagger\mathrm i G b_s
&=\frac{d_*}{N_0^2}
 \left[2(v\cdot b)I+s\mathrm i[\Gamma(v_0-p),\Gamma(b)]\right]
 +O(\sqrt{KD}+K),\qquad s=\pm1 .
\end{aligned}                                                   \tag{3}
```

Here $`d_*=\sqrt z\sin\Phi`$ is the root coefficient before normalization. The sine term uses the exact anticommutator. The real term is a commutator even when the prediction is imperfect. List and anchor errors of size $`O(\sqrt K)`$ multiply the right factor of size $`O(\sqrt D)`$, and the error in that factor costs $`O(K)`$.

The commutator has trace zero and norm at most $`2\|v_0-p\|\sqrt D\le C\sqrt R\,D`$. Use $`r=\lceil C_1 R\rceil`$ known orthogonal conjugations on the borrowed register. By the [Haar bound (1)](margin-zero.md#mixing-the-borrowed-labels) the norm of the average commutator is at most $`C\sqrt{R/r}\,D`$. This is simultaneous for all responses by applying the bound to a $`1/r`$-net of the norm-one real skew matrices on the original register after tensoring by a sufficiently large identity. Choose $`C_1`$ sufficiently large. Absorbing the mixed error in (3) leaves a signed gain of at least $`c D-C K`$ in the average on both critical outputs.

Use the [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) at strength $`\rho/r`$ per row for small fixed $`\rho`$. In concentration the displacement is $`O(\rho(\sqrt D+K))`$ and the product remainder is $`O(\rho^2(D+K))`$, by summing the column norms before squaring. Substitution of the physical restricted rotations costs $`O(\rho K)`$ in total. As in the [endpoint conversion](endpoint-rate.md#add-the-correction-on-the-left), the linear gain has the additional positive factor $`\cos A_*`$. The mixed endpoint cost is $`O(\rho(\sqrt{D\Xi}+\Xi))`$ with $`\Xi=K+E+\lambda`$. Pay it with a small fraction of $`\rho D`$ and $`O(\rho\Xi)`$. The complementary square costs $`O(\rho^2(D+\Xi))`$. Taking $`\rho`$ sufficiently small leaves a margin $`c(K+E+D)-C\lambda`$ and preserves the fixed slack outside concentration. This proves the error assertion since $`\lambda=o(J)`$. The argument controls the whole borrowed register.

## Applications to unknown mass transfers

Consider the [radial runs](margin-radial.md#distribution-and-statement) with $`M`$ runs of $`b`$ bands and mass $`2w`$ per band. More generally, let each run move arbitrarily within its own prescribed disjoint cell of band indices, one run per cell. All cells are known to the circuit. The run positions, transfer directions, location $`h`$ and signs of the entries are unknown. The conclusion below is uniform, including for exceptionally long strings of equal bits in $`h`$.

At depth $`d`$ let $`s=2^{L-d}`$ be the prefix size. Write $`P_d`$ for $`\alpha(x_*)`$ plus $`\beta^2/(4z)`$ times the weak mass at distances less than $`s`$ in a fixed reference placement of the runs. Changing the placement changes this mass by at most $`2bw`$ since only one cell can straddle the cutoff. All entries within the prefix have distance less than $`s`$. The missing entries at those distances belong to at most two neighboring prefixes and have mass at most $`\sqrt{2D_d}`$. The total weak Taylor errors are exponentially small, so

```math
|A_d-P_d|\le C(bw+\sqrt{D_d}),\qquad |C_d|\le C(gw+\sqrt{D_d})
```

up to those errors. For the latter bound the imbalance at distances at least $`s`$ is at most $`gw`$ by cancellation in complete runs. The middle phase is exponentially small.

At each selected band $`[s,2s)`$ the mass $`2w`$ is off the path and lies in at most four prefixes of size $`s`$. Hence

```math
D\ge Mb\,w^2/L\asymp kJ .
```

Since $`b,g,wL`$ grow at most polynomially in $`q`$, $`(bw)^4+(gw)^4=o(J)`$ and $`D_d^2\le D_d`$. This proves (1) with $`R=1`$, so the improvement is at least $`c_\beta kJ`$. The same argument allows arbitrary mass distributions inside the two halves of each band with the same totals and sum of squared weak masses $`O(J)`$, since the latter contributes $`O(J)`$ to the radius and center estimates. This application leaves the balanced gain in the [necessary test](margin-radial.md) free to exceed $`J`$.

For the [paired clusters](margin-hidden.md#random-positions-and-adjacent-pairs), the analogous estimate holds when each cell has a prescribed total mass with at most $`O(bw)`$ error in cumulative mass through any cell boundary. Use the prescribed cumulative totals to predict the path radius. The [address-bit construction](margin-lookahead.md) dispenses with that extra hypothesis. Neither construction proves the general rate when the cumulative profile and the conditional distributions below the siblings are both unrestricted.
