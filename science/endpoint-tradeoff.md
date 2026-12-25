# Calls versus initialized helpers at the exact threshold

[Threshold](threshold.md#the-sharp-infimum) · [Lower bound](endpoint.md) · [One-chain construction](endpoint-helpers.md) · [Zero-helper construction](endpoint-rate.md) · [Positive slack](#positive-slack)

**Theorem.** Fix $`0\lt\beta\le1/8`$ and put $`L=\lceil\log_2(n+2)\rceil`$. For the ordinary real live update let $`q_a(n)`$ be the least worst-case objective-call cap at error $`\epsilon_*(\beta)`$ with at most $`a`$ initialized helper qubits beyond the input. On general signed trees of depth $`n`$,

```math
\boxed{q_a(n)=\Theta_\beta\!\left(\max\left\{1,\frac{\ln L}{2^a}\right\}\right).}
```

The constants and starting depth are uniform over all integers $`a\ge0`$. The same bounds hold throughout $`[\epsilon_*-c_\beta/L^3,\epsilon_*]`$ for some $`c_\beta\gt0`$.

For example, $`a=\lfloor(\log_2\ln L)/2\rfloor`$ gives $`\Theta_\beta(\sqrt{\ln L})`$ calls. In the other direction, for any cap $`q\ge Q_\beta`$ with $`Q_\beta`$ sufficiently large, the minimum helper count is

```math
a_q(n)=\max\{0,\log_2((\ln L)/q)\}+O_\beta(1).
```

Indeed if the upper bound has constant $`C_\beta`$, take $`q\ge C_\beta`$ and round $`\log_2(C_\beta(\ln L)/q)`$ up to a nonnegative integer. The lower bound gives the reverse inequality up to a constant. This includes caps varying with depth.

**Model.** For each known old tree, fix a circuit before receiving the real reflection $`O`$. Each ordinary, calibrated controlled or inverse objective call counts once. With $`J`$ adjoining the initialized zeros, the [joint error test](threshold.md#the-sharp-infimum) at equality is

```math
\sup_O\|C_OJ-J(W'_O\otimes I_{\rm borrowed})\|_{\rm op}
\le\epsilon_*(\beta).
```

This includes phase, leakage and return on every input. Arbitrary known unitaries and finite borrowed space are allowed. There are no measurements, resets or other initialized inputs.

## Necessity

The [two-input bound](endpoint.md) gives every feasible family

```math
\begin{aligned}
\liminf_{n\to\infty}\frac{q(n)2^{a(n)}}{\log_2\log_2 n}
&\ge\frac{\ln 2}{\theta_\beta},\\
\theta_\beta&=\pi\tan(\pi\beta^2/8).
\end{aligned}
```

If the ratio fell below half this constant for some budgets at arbitrarily large depths, use those budgets on a subsequence and the [zero-helper circuit](endpoint-rate.md) elsewhere. This contradicts the bound. Also $`q\ge1`$ since opposite responses on one path marker of the zero tree give targets separated by $`2\sin\beta\gt2\epsilon_*`$. These obstructions persist at every smaller tolerance.

## Keep one chain and split two corrections

Use the [bounded-call proof](endpoint-helpers.md), with its threshold angle $`A`$, maximizing mass $`x_*`$ and old coordinates. Write $`x`$ for the root, $`e_i`$ for the marker at split $`i`$, $`p_i`$ for its incoming probability and $`\rho_i=e_i^{\mathsf T}W^{\mathsf T}OWx`$. On the initial path $`H`$ where $`p_i\gt1/(1+D)`$, the values $`d_i=1/p_i-1`$ are nondecreasing. Put $`u_i=\sqrt{p_i}\rho_i`$, $`x_i=u_i^2`$ and $`m=\sum_H x_i`$. Then

```math
\begin{aligned}
\sum_H x_i d_i&\le1-m\le K,\\
K&=1-m+(x_{\max}-x_*)^2+\sum{}' x_i^2 .
\end{aligned}
```

The primed sum omits one maximum. The first inequality uses $`x_i(1+d_i)=\rho_i^2`$ and $`\sum_H\rho_i^2\le1`$.

Use [geometric bins](endpoint-helpers.md#geometric-bins) with $`\lambda=L^{-4}`$, $`\ell_0=0`$, $`w_h=\delta(\ell_h+\lambda)`$, $`\ell_{h+1}=\ell_h+w_h`$. Stop upon reaching $`D`$. Write $`h(i)`$ for the bin of $`d_i`$, $`s_i=(d_i-\ell_{h(i)})/w_{h(i)}`$, $`R_h=\sum_{i\in h}x_i`$ and $`a_h^*=\sqrt{\ell_h/D}`$. The number of bins is

```math
B=\left\lceil\frac{\ln(1+D/\lambda)}{\ln(1+\delta)}\right\rceil .
```

For $`0\lt D,\delta,\tau\le1/4`$, keep the [ideal path operation](endpoint-helpers.md#the-candidate-product)

```math
\Omega P e^{-\tau F} B_0\Omega^{\mathsf T},
\qquad \Omega=e^{\overline M},\qquad \overline M=\sum_h R_h M_h.
```

The common-anchor circuit $`B_0`$ (including its far version), the prefix correction $`P`$ and the fixed number of other groups stay unchanged. They use bounded calls and zero initialized helpers. Only $`F`$ and $`\overline M`$ need a growing label.

Partition the bin indices into $`s`$ batches $`\mathcal S_j`$ of at most $`b`$ bins, independently of the response. We will bound the errors with absolute constants independent of both $`s`$ and the mesh. This uniformity lets us choose $`\delta`$ after $`\tau`$.

## Count each comparison pair once

For $`i\lt k`$ in bins $`h,l`$, the [comparison and its gain](endpoint-helpers.md#why-the-correction-works-on-both-signs) are

```math
\begin{aligned}
F_{ik}&=-u_i u_k
\begin{cases}
a_l^*,& h\lt l,\\
R_h\,k_0(s_i,s_k),&h=l ,
\end{cases}\\
E&=\sum_{h\lt l} R_hR_l a_l^*
+\sum_h R_h^2\!\!\sum_{\substack{i\lt k\\ i,k\in h}}\!\! x_i x_k\sqrt{s_k-s_i}.
\end{aligned}
```

Here $`k_0`$ denotes the [fixed-rank signed square-root kernel](endpoint-helpers.md#a-comparison-without-a-frequency-register) with relative error at most $`.01`$ and zero on ties. Extend $`F`$ by skew symmetry and by zero off the markers of $`H`$.

Let $`F_j`$ keep both orientations of each pair whose **larger bin index** belongs to $`\mathcal S_j`$. This keeps pairs crossing batch boundaries. Denote entrywise absolute values in the marker basis by $`|\cdot|_{\rm e}`$ and put $`Y=|F|_{\rm e}`$, $`f=\|F\|_{\rm F}`$ on the data alone. Unsubscripted norms are operator norms. Disjoint entries give

```math
\begin{aligned}
\sum_j|F_j|_{\rm e}&=Y,\\
\sum_j\|F_j\|^2&\le\sum_j\|F_j\|_{\rm F}^2=f^2\\
&\le 1.01^2\min\{2E,m^2\}.
\end{aligned}
```

Indeed $`(a_l^*)^2\le a_l^*`$ and $`k_0(s_i,s_k)^2\le1.01^2\sqrt{s_k-s_i}`$ for ordered positions. Also each entry is at most $`1.01|u_i u_k|`$ in magnitude.

In $`U_F=\prod_{j=1}^s e^{-\tau F_j}`$ in any fixed order, the linear term is $`-\tau F`$. At degree $`d\ge2`$, the absolute coefficient is bounded entrywise by

```math
\sum_{d_1+\cdots+d_s=d}
\frac{|F_1|_{\rm e}^{d_1}\cdots |F_s|_{\rm e}^{d_s}}{d_1!\cdots d_s!}
\ \le_{\rm entry}\ Y^d .
```

Every ordered word on the left occurs in the right-hand expansion with coefficient one before collecting terms. This works for noncommuting matrices. Entrywise domination by a nonnegative matrix implies operator norm domination by testing absolute values of vectors. Since $`\|Y\|\le f`$, the geometric tail and the integral remainder for a single skew exponential give

```math
\begin{aligned}
\|U_F-e^{-\tau F}\|
&\le \frac{(\tau f)^2}{1-\tau f}+\tfrac12(\tau f)^2\\
&\le 2\tau^2 f^2 .
\end{aligned}\tag{1}
```

## Cancel the quadratic anchor error

Let $`M_h`$ generate the [shortest rotation](endpoint-helpers.md#move-the-common-anchor-without-measuring-the-bin) from $`x`$ to the first incoming unit anchor of bin $`h`$, with zero action off their plane. Set it to zero for an empty bin or coincident anchors. For the first marker $`t_h`$ we have $`\|M_h\|=\arctan\sqrt{d_{t_h}}`$. Write

```math
X_j=\sum_{h\in\mathcal S_j} R_h M_h,\qquad
S=\sum_j\|X_j\|,\qquad \sum_jX_j=\overline M.
```

The masses are nonnegative. Monotonicity of $`d_i`$ and Cauchy–Schwarz give

```math
\begin{aligned}
S&\le\sum_H x_i\sqrt{d_i}\le\min\{m\sqrt D,\sqrt{mK}\},\\
S^3&\le\sqrt D\min\{K,Dm^3\}.
\end{aligned}\tag{2}
```

A one-way product can have quadratic error, since two root rotations can have a nonzero commutator. The bound $`S^2\le mK`$ alone could exhaust the $`K`$ margin. Define a sweep of forward and reverse half steps by

```math
V(t)=e^{tX_1/2}\cdots e^{tX_s/2}e^{tX_s/2}\cdots e^{tX_1/2}.
```

We have $`V(0)=I`$, $`V'(0)=\overline M`$ and $`V(-t)V(t)=I`$. Differentiating the last identity twice at zero gives $`V''(0)=\overline M^2`$. The sum of the norms of all half generators is $`S`$. By the multinomial product rule and unitarity for real $`t`$, $`\|V^{(3)}(t)\|\le S^3`$. The same bound holds for $`e^{t\overline M}`$. The two integral remainders give

```math
\|V(\pm1)-e^{\pm\overline M}\|\le S^3/3 .\tag{3}
```

## Encode one batch

Use [one label and a fixed number of flags](endpoint-helpers.md#fit-the-construction-in-one-large-label-register). A block unitary $`U`$ for a matrix $`Z`$ satisfies $`J^\dagger UJ=Z/\alpha`$ for a known divisor $`\alpha`$. The batch index is fixed by the circuit.

**Comparison.** Restrict the feature coordinates to selected bins while retaining **every input marker in $`H`$**. For each selected $`h`$, a marker in bin $`l`$ has left and right vectors

```math
\begin{aligned}
&\sqrt{a_h^*}(\mathbf{1}_{l=h},\mathbf{1}_{l\lt h}),\\
&\sqrt{a_h^*}(\mathbf{1}_{l\lt h},-\mathbf{1}_{l=h}).
\end{aligned}
```

Their pairing selects the later bin and gives the positive sign on the lower triangle. Include the fixed features for $`-k_0`$ within each selected bin and insert $`R_h`$ on these local coordinates. Total dimension is $`O(b)`$. Feature norms are bounded independently of $`B`$ since $`\sum_h a_h^*\le C_\delta`$.

Append the right feature weighted by $`\sqrt{p_i}`$, apply $`W^{\mathsf T}OW`$ and select $`x`$, contributing $`\rho_i`$ by symmetry. On the resulting blank port insert $`R_h`$ by preparing the response, multiplying by $`p_i\mathbf{1}_{i\in h}`$ on marker $`i`$ and reversing. Act as identity on the cross-bin coordinates in this middle step. Expand with the adjoint left operation. This implements the block for $`F_j`$ in four calls.

**Anchor.** Compress the projection onto the known span of $`x`$ and the first anchors of the selected bins into the label. Its dimension is at most $`b+1`$ even when the anchors involve earlier markers. With the port now at $`x`$, prepare $`W^{\mathsf T}OWx`$, apply the known contraction $`p_iM_{h(i)}`$ conditional on a selected marker $`i`$, and zero on all other labels. Undo preparation, select $`x`$ and expand the span. This gives $`X_j`$ with weight $`p_i\rho_i^2`$ per marker in two calls.

## Reuse the label without resets

Use the [sum and product construction](endpoint-helpers.md#products-with-one-label) for $`N=I+X`$ at $`X=-\tau F_j`$ and $`N=I+X+X^2/2`$ at $`X=\pm X_j/2`$. Known contractions use flag dilations. For the quadratic product record failure before reusing the label on success. A fixed selector includes all coefficients, signs and block divisors. The number of flags within a block is fixed.

Pad to $`\alpha=1/\sin(\pi/(2r))`$ for one sufficiently large fixed odd $`r\ge3`$. For $`J^\dagger UJ=N/\alpha`$ and $`R=I-2JJ^\dagger`$, [signed amplification](endpoint-helpers.md#leakage-is-small-in-joint-norm) uses

```math
(-URU^\dagger R)^{(r-1)/2}UJ.
```

At a singular value $`y`$ of $`N`$ the clean amplitude in the polar direction is $`\sin(r\arcsin(y/\alpha))`$. For $`.9\le y\le1.1`$ the angle differs from $`\pi/2`$ by at most $`2|y-1|`$, since $`r/\alpha\le\pi/2`$ and $`\alpha\ge2`$. In that plane the squared distance to the clean polar action is $`2-2\sin(r\arcsin(y/\alpha))`$. Taking the maximum over orthogonal singular planes, adding the distance to $`N`$ and the skew Taylor remainder of degree $`k`$ gives joint error at most

```math
\begin{aligned}
&3\max_y|y-1|+\frac{\|X\|^{k+1}}{(k+1)!}\\
&\qquad\le
\begin{cases}
2\|X\|^2,&k=1,\\
\|X\|^3,&k=2.
\end{cases}
\end{aligned}\tag{4}
```

Indeed at eigenvalue $`\mathrm i v`$ of $`X`$, $`y^2`$ is $`1+v^2`$ or $`1+v^4/4`$, respectively. The bounds $`\|X\|\le1.01/4`$ and $`\|X\|\le\sqrt D/2`$ ensure the stated range. The constants in (4) are independent of the divisor.

For physical unitaries $`U_i`$ and ideal actions $`V_i`$ use

```math
\begin{aligned}
&U_2U_1J-JV_2V_1\\
&\quad=U_2(U_1J-JV_1)+(U_2J-JV_2)V_1 .
\end{aligned}
```

Thus the errors add even when a failed branch enters the next block with arbitrary contents. All batches reuse the same label and flags. For comparison the costs in (4) sum to at most $`2\tau^2 f^2`$. For either anchor sweep they sum to at most $`2\sum_j(\|X_j\|/2)^3\le S^3/4`$. Including (1)–(3), the joint costs relative to the **unsplit** ideal operations are bounded by

```math
\begin{aligned}
4\tau^2 f^2&\le9\tau^2\min\{E,m^2\},\\
\tfrac7{12} S^3&\le\sqrt D\min\{K,Dm^3\}
\quad\text{per sweep}.
\end{aligned}\tag{5}
```

## Error margins and call count

The costs in (5) fit the three cases of the bounded-call proof. As there, concentration means the group of largest mass has deficit at most a fixed small $`K_0`$.

**Concentration on $`H`$.** [Equation (12)](endpoint-helpers.md#from-the-two-signed-tests-to-the-full-operator) gives a chord margin, after reducing positive constants, of at least

```math
\begin{aligned}
&c_1K+c_2\tau E+c_3t\sigma^2-C\lambda,\\
&t=1/(M_\beta L),\quad \sigma\ge.3/L.
\end{aligned}
```

Choose $`K_0`$ small, then $`\tau`$ small, then $`D,\delta`$ small with $`(\sqrt D+\sqrt\delta)^{1/2}\ll\tau`$, then the outside width $`w`$ sufficiently small. The first two gains absorb (5), counting both sweeps. The unchanged chain and prefix substitutions cost $`O(\eta K)`$ for arbitrarily small fixed $`\eta`$. The $`L^{-3}`$ gain dominates $`\lambda=L^{-4}`$.

**[Another group concentrates](endpoint-helpers.md#when-another-group-carries-the-response).** Its deficit satisfies $`K_j\ge D/(1+D)`$ and $`m\le K_j`$. Use the $`m^2,m^3`$ alternatives in (5) so a fixed fraction of the $`K_j`$ margin survives.

**[No concentration](endpoint-helpers.md#a-fixed-gap-away-from-concentration).** The fixed gap absorbs the costs by the same choice of small $`\tau,D`$.

Restore $`W`$ on the data. Before amplification a comparison uses four calls. A half rotation uses at most $`2+4=6`$ for its linear and quadratic terms. There are two half rotations per batch per sweep and two sweeps. Including all controlled and inverse calls,

```math
q\le q_{\rm fixed}+rs(4+4\cdot6)=q_{\rm fixed}+28rs ,
```

where $`q_{\rm fixed}`$ covers the chain, prefix correction and remaining tree. Both $`q_{\rm fixed}`$ and $`r`$ depend only on $`\beta`$.

Including selectors, flags and rounding to powers of two, a batch of $`b\ge1`$ bins needs initialized dimension at most $`C_\beta b`$. When $`2^a\ge C_\beta`$, take

```math
\begin{aligned}
b&=\min\{B,\lfloor 2^a/C_\beta\rfloor\},\\
s&=\lceil B/b\rceil=O_\beta(1+(\ln L)/2^a).
\end{aligned}
```

For $`2^a\lt C_\beta`$, the [zero-helper theorem](endpoint-rate.md) gives $`O_\beta(\ln L)`$ calls within the same bound. Take the smaller of the two improvement constants. This proves the theorem.

## Positive slack

**Corollary.** For error $`\epsilon_*+\nu`$ at sufficiently large depth $`n`$ and sufficiently small $`\nu\gt0`$, put $`T=\min\{\ln L,\ln(1/\nu)\}`$. Then

```math
\begin{aligned}
q_a(n;\nu)&=\Theta_\beta\!\left(\max\{1,T/2^a\}\right),\\
\sup_n q_a(n;\nu)&=\Theta_\beta\!\left(\max\{1,\ln(1/\nu)/2^a\}\right).
\end{aligned}
```

The second line is the least cap working at every depth. The constants and cutoffs are independent of $`a,n,\nu`$ in these ranges.

**Upper bound.** Take the cheaper of the exact circuit and the following variant. Omit $`P`$ and allow $`0\lt\lambda\le1`$. The [drift estimate](endpoint-helpers.md#the-drift-bound) uses $`\lambda`$ only through the bin widths, and the feature bounds require no minimum spacing. With $`t=0`$ the [two signed tests](endpoint-helpers.md#keep-both-gains) in concentration on $`H`$ leave a sine margin of at least $`c(K+\tau E)-C\lambda`$.

For clarity about a possibly negative margin, the ideal relative unitary $`Q`$ stays within distance one of identity. The common-chain error is below $`.01`$ in the chosen neighborhood, and [equation (11)](endpoint-helpers.md#close-the-exact-error-bound-on-the-initial-path) with $`t=0`$ makes the perturbation smaller than $`1/2`$ uniformly since $`E\le m^2/2\le1/2`$. Thus the absolute eigenangles are below $`\pi/3`$. On $`[0,\sin(\pi/3)]`$ the derivative of $`u\mapsto2\sin(\arcsin(u)/2)`$ lies in $`[1,2]`$. The ideal chord error is at most

```math
\epsilon_* - c(K+\tau E)+2C\lambda .
```

For a nonnegative margin use the lower derivative bound. For a negative margin use the upper one and discard the extra saving. Absorb (5) and the unchanged substitutions as before. The other cases retain fixed slack. The total error is at most $`\epsilon_*+C'_\beta\lambda`$.

Set $`\lambda=\nu/(1+C'_\beta)`$. There are $`O_\beta(1+\ln(1/\nu))`$ bins. For $`2^a\lt C_\beta`$ use the [zero-helper uniform bound](endpoint-rate.md#uniform-slack-above-the-threshold). The chain uses $`O_\beta(n+1)`$ data labels per group and the batch label is separate. Thus the finitely many [small depths handled individually](endpoint-rate.md#total-cost-and-scope) are independent of $`\nu`$.

**Lower bound.** Take $`\nu`$ below both $`.01-\epsilon_*`$ and $`\sin\beta-\epsilon_*`$. Then $`q\ge1`$ by the single-marker test and the [finite two-input estimate](endpoint.md#the-interference-term) applies at the indicated tolerance. Put $`r'=q2^a+1`$. Failure of the claimed lower bound would give a sequence with $`T\to\infty`$ and $`r'=o(T)`$.

Use [geometric tilts](endpoint.md#one-tree-with-many-incoming-directions) with $`K'=4r'`$ blocks. For the largest integer $`m'`$ satisfying $`K'(1+2^{m'+1})\le n`$, we have $`m'=\log_2 n-O(1+\log r')\asymp L`$ and $`a\le\log_2 r'\le m'/2`$ eventually. Some tilt $`\Delta\ge(\beta/16)2^{1-4r'}`$ forces

```math
\begin{aligned}
(\epsilon_*+\nu)^2
&\ge\epsilon_*^2+.03\beta^3\Delta^2\\
&\quad-C_\beta(q+1)/\sqrt{\lfloor m'/2\rfloor}.
\end{aligned}
```

Here $`\lfloor m'/2\rfloor`$ counts dyadic levels in that estimate. Consequently

```math
4^{-4r'}\le C_\beta'(\nu+r'/\sqrt L)
\le C_\beta'(1+r')e^{-T/2}.
```

Taking logarithms contradicts $`r'=o(T)`$. For the all-depth lower bound choose depths with $`L\ge1/\nu`$.

## Scope and checks

The [improvement below equality](endpoint-margin.md) at this call order is sharp for $`2^a\ge L`$. For $`2^a=o(L)`$ a gap remains. The leading constants, smallest sufficient constant call cap and efficient native implementation are open. The [integer checks](../verification/verify_endpoint_coefficients.py) test ordered coefficients, cancellation and capacity. The [matrix checks](../verification/verify_endpoint_batches.py) test both sweeps, comparison and coherent reuse with synthetic unitary completions. The uniform estimates above are analytical.
