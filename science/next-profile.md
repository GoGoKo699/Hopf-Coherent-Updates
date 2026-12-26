# Repeating the same objective exposes the order

[Next QBP step](next-qbp.md) · [State-only lower bound](state-lower.md) · [Measured outputs](next-measurement.md)

The first call family below consists of signed swaps. Use the **very same reflection** in the second step. Thus the new device gives no other kind of access. All calls count, including any made while emulating the second step.

## The hidden vector

Use the [centers and scales](live-law.md#centers-and-scales) with $`N=n`$ path markers on the zero-angle tree. Omit the middle atom. Write $`x`$ for the data root, $`k`$ for the random center and $`d=|i-k|`$. On the weak bands let

```math
\mu_d^2=\frac{w(d)}{2H d},\qquad v_i=\sigma_i\mu_d,\qquad
 t_i=\sum_{j\lt i}v_j^2+v_i^2/2 .
```

Elsewhere $`v_i=0`$. Here the $`\sigma_i`$ are independent uniform signs. The response is unit and $`\Delta=\max v_i^2=O(1/(n^{1/8}H))`$. Define

```math
P_i=v_i(t_i-1/2)/D,\qquad D^2=\sum v_i^2(t_i-1/2)^2 .
```

On all other data labels set $`P`$ to zero. The mass intervals with midpoints $`t_i`$ partition the unit interval, so $`D^2=(1-\sum v_i^6)/12`$ by integrating the squared distance to $`1/2`$. In particular $`P`$ is unit, $`P^Tv=0`$ and $`D\to1/\sqrt{12}`$. On the two bands we have $`P_i=\sigma_i b_{ik}`$ with

```math
b_{ik}=\operatorname{sgn}(i-k)\mu_d h_d ,
```

where $`h_d`$ is bounded and monotone in distance. This odd profile is the one hidden from a small circuit.

## The target and its weighted version

Use $`O_v=I-(x-v)(x-v)^T`$ in both steps. Write $`U`$ for the updated frame, $`y=Ux`$, $`r=U^TO_v y`$ for the next response and $`g_i=a_i' r_i`$ for the next half-gradient on the path. All off-path marker amplitudes of $`r`$ vanish since the signed swap and the update fix the complementary subspace. The rotations have first rows $`(c_i,s_i)=(\cos(\beta v_i),\sin(\beta v_i))`$. Write $`C_I`$ for a product of cosines over an interval, with $`C`$ for the whole product. We have

```math
\begin{aligned}
 y_x&=C,\quad y_i=-s_i C_{\lt i},\quad a_i'=C_{\lt i},\\
 \alpha_n&=(x-v)^T y=C+\sum_i v_i s_i C_{\lt i},\\
 r&=x-\alpha_n U^T(x-v),\\
 r_i&=\alpha_n\left(v_i c_i-s_i\left(C_{\gt i}
              +\sum_{j\gt i} v_j s_j C_{(i,j)}\right)\right).
 \end{aligned}
```

For the last line start a column at marker $`i`$. Its contribution to the root after split $`i`$ is $`s_i`$. Each later split takes its sine times the remaining root with a minus sign.

Put $`\lambda=\beta^2/2`$ and $`\alpha=e^{-\lambda}+(2/\beta)(1-e^{-\lambda})`$. On nonzero markers, uniformly in signs and center,

```math
\begin{aligned}
 \alpha_n&=\alpha+O_\beta(\Delta),\\
 r_i/v_i&=\alpha[-1+(2-\beta)e^{-\lambda(1-t_i)}]+O_\beta(\Delta),\\
 g_i/v_i&=\alpha[(2-\beta)e^{-\lambda}-e^{-\lambda t_i}]+O_\beta(\Delta).
 \end{aligned}
```

Indeed $`\log c_i=-\lambda v_i^2+O_\beta(v_i^4)`$ and $`s_i/v_i=\beta+O_\beta(\Delta)`$. For example the inner sum in $`r_i`$ is $`\beta\int_{t_i}^1 e^{-\lambda(t-t_i)}\,dt+O_\beta(\Delta)`$ by summing on the mass intervals. All errors remain uniform since $`\sum v_i^4\le\Delta`$.

The limiting coefficients along $`P`$ are therefore

```math
\begin{aligned}
 I_\beta&=\sqrt{12}\int_0^1(t-1/2)e^{-\lambda(1-t)}\,dt,\\
 M_r&=\lim P^T r=\alpha(2-\beta) I_\beta,\\
 M_g&=\lim P^T g=\alpha I_\beta .
 \end{aligned}
```

Integration by parts gives $`I_\beta=(\sqrt{12}\lambda/2)\int_0^1 t(1-t)e^{-\lambda(1-t)}\,dt\ge\lambda e^{-\lambda}/\sqrt{12}`$. Since $`\alpha\ge1`$ and $`0\lt \beta\le1/8`$, we have $`M_r\gt .26\beta^2`$ and $`M_g\gt .14\beta^2`$. Their leading terms are $`\beta^2/\sqrt{12}`$ and $`\beta^2/(2\sqrt{12})`$. Multiplying by the new incoming amplitudes reduces the signal and leaves it visible.

## Consequences for coherent circuits

Use the [live error test](state.md#state-theorem) on the input root, with $`A=2^a`$ initialized side dimension and arbitrary borrowed dimension $`B`$. For the response test take $`P`$ as output test vector. For the physical record use $`|1\rangle P`$ in the branch register and count that supplied zero bit in the physical side dimension. Thus the limiting target projection $`m`$ is $`M_r`$ or $`M_r/\sqrt2`$ respectively. Neither test requires a guarantee on any other input.

For either target, if the joint error is a fixed

```math
\epsilon\lt d(m),\qquad d(m)=\sqrt{2-2\sqrt{1-m^2}},
```

the required average real overlap with the test vector is bounded below by a positive constant. In fact the real overlap with the whole target must be at least $`1-\epsilon^2/2`$. Its component perpendicular to the test contributes at most $`\sqrt{1-m^2}+o(1)`$ by Cauchy–Schwarz. Use the normalized trace on borrowed work for this necessary condition.

Apply the [reverse query proof](state-lower.md#run-the-query-argument-backwards) and its [rank estimate](state-lower.md#the-rank-cost-of-the-output-overlap). The identity-query term vanishes by sign averaging. The covariance of $`P`$ is at most $`I/C_{\rm ctr}`$ for $`C_{\rm ctr}`$ centers, by translation and the signs. The exceptional-index terms are absent. The matched coefficient is exactly $`\mu_d`$ times the rectangular rank-$`qAB`$ matrix in that proof. The only kernel required is

```math
v_iP_i=\frac{w(d)}{2H}\frac{h_d}{i-k},
```

whose odd convolution is bounded by the [sine sum argument](live-law.md#a-bounded-odd-convolution). The branch embedding is a fixed isometry, so the same proof applies there. Consequently the two necessary bounds are

```math
q=\Omega_{\beta,\epsilon}(\min\{L,n/A\}),\qquad
 qA=\Omega_{\beta,\epsilon}(L^2),\qquad L=\lceil\log_2(n+2)\rceil.
```

In particular zero calls cannot succeed. A single extra readout bit changes these rates by at most a constant factor.

The [full-frame construction](live-construction.md) with error $`\epsilon/3`$ suffices, since the stated tolerances divided by three lie below the frame threshold. Use it on the root, call the next reflection, then undo the circuit. For the inverse use $`\|C^\dagger J-JU^\dagger\|=\|C J-JU\|`$, by multiplication by unitaries. For the record, prepare a balanced flag and control only the middle reflection. The inactive branch returns exactly. This proves both four-range laws with a single next evaluation.
