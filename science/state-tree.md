# A uniform state circuit on signed trees

[State theorem](state.md) · [Chain bound](state-chain.md) · [Implementation](state-implementation.md) · [Full-frame tree estimates](endpoint-rate.md)

Write $`L=\lceil\log_2(n+2)\rceil`$. For $`1/L\le\lambda\le1`$ we construct circuits using $`O_\beta(1/\lambda)`$ calls and zero initialized helpers. For positive constants $`b,B`$ independent of $`n,\lambda`$, the squared state error is at most

```math
F(h)-b/L+B\lambda .
```

The coefficient $`B`$ can be made smaller than $`b/2`$ by increasing the call constant. The sign of the $`1/L`$ term matters at equality.

## Geometry and fresh markers

Work before the final known frame $`W`$. The [old-frame identity](threshold.md#from-one-chain-to-the-full-tree) gives generators $`\beta\rho_i(v_i e_i^T-e_i v_i^T)`$ with $`e_i`$ fresh, $`\rho_i=e_i^T W^T OWx`$, $`x`$ the root and $`v_i=W^T\Pi_i Wx`$ on earlier coordinates. Denote the incoming probabilities by $`\pi_i=\|v_i\|^2`$. Use the [geometric bins](endpoint-rate.md#geometric-bins) with this $`\lambda`$ and fixed small $`\delta\gt 0`$. The high path $`\pi_i\gt 1/2`$ comes first. Bin its nondecreasing coordinates $`d_i=1/\pi_i-1`$ into consecutive intervals $`[l,l+w)`$ starting at zero with $`w=\delta(l+\lambda)`$. Group the remaining subtrees by the positive labels $`\lfloor\pi_i/w_0\rfloor`$, $`\delta/2\lt w_0\lt \delta`$, discarding label zero. There are $`O_\delta(1)`$ low groups. Respect ancestry within this order.

Round each retained group to its top vector $`\sqrt{\pi_{\rm top}}a`$ and use the [chain construction](state-chain.md) for angles $`\theta_i=\beta\sqrt{\pi_{\rm top}}\rho_i`$. Thus $`m_G=\pi_{\rm top}\sum_{i\in G}\rho_i^2`$ and $`\sum_G m_G\le1`$. A group only sees its own fresh markers and its anchor on earlier coordinates. Consider two ideal real products of these group rotations starting at $`x`$. If the inputs to a group are $`\xi,\zeta`$ then its contribution to the **increase** in squared distance is exactly

```math
(a^T\xi)(a^T\zeta)\,\|\mathcal U_G a-\mathcal V_G a\|^2 .
```

Indeed neither input has a fresh component and both maps fix the part of the earlier space perpendicular to $`a`$. The contribution is at most the squared column error, even for overlapping anchors.

Compare the rounded target with the ideal scalar stars first, omitting the comparison term. Write $`m=\max m_G`$ (zero if empty). By the chain estimates the squared distance is at most $`m F(h)+C\kappa`$. For $`m`$ close to one, set $`R_0=1-m`$ and take $`K`$ from the largest group. The better bound is

```math
F(h)-c_0 K+R_0^2 F(h)+C\kappa R_0 .
```

First fix a sufficiently small neighborhood of $`m=1`$, then choose $`\kappa`$ small enough for both estimates. This leaves a fixed gap outside that neighborhood and at least $`c_0 K/2`$ inside. In particular there is a fixed gap outside any sufficiently small fixed neighborhood $`K\le K_0`$ of the worst configuration in a dominant group. Call $`K\le K_0`$ with $`m`$ near one the concentrated case. The dominant group must be high.

## Recover a positive order signal

For high groups only, use

```math
s_i'=\tfrac12\left((d_i-l)/w+i/n\right),\qquad
 k_{ij}=\operatorname{sgn}(j-i)/L+f(s_j'-s_i')
```

with $`i`$ numbered on the whole high path. In a bin, $`s_i'`$ increases and distinct coordinates are separated by at least $`1/(2n)`$. Use the [sine sum](endpoint-rate.md#a-single-comparison-coordinate) with $`.99\sqrt d\le f(d)\le1.01\sqrt d`$ for $`1/(2n)\le d\le1`$. Its odd extension is a dot product of two bounded real vectors indexed by $`i,j`$ using sine and cosine with square roots of the summable weights. The first term is also such a dot product by the [prefix construction](endpoint-prefix.md#a-linear-moment-on-each-interval), with $`f_i`$ at $`i`$ and $`g_j`$ at $`j`$ in that notation. Use the direct sum of the two features. Neither requires a hidden profile.

Write $`w_{\rm star}`$ for the vector called $`w`$ in the chain proof, reserving $`w`$ here for bin width. Add $`\tau B`$ to each high star vector $`a_0 w_{\rm star}`$ with

```math
B_i=g_i\sum_j a_j' k_{ij},\qquad a_j'=t_j g_j .
```

This costs $`O(\tau m_G^{3/2})`$ in norm per group. Throughout the tree the total change is $`O(\tau)`$, so a sufficiently small fixed $`\tau`$ preserves the gap outside concentration. In concentration the cost outside the dominant group is $`O(\tau R_0^{3/2})`$.

In the dominant group put

```math
E=\sum_{i\lt j} z_i z_j\sqrt{s_j'-s_i'},\qquad Y_i=t_i\phi_i .
```

Here $`Y`$ is the negative of the target marker column. We have with constants depending on the step

```math
t^T B=0,\qquad \|B\|^2\le C(E+L^{-2}),\qquad
 Y^T B\ge c_1(E+1/L) .
```

Orthogonality follows by antisymmetry. For the norm use weighted Cauchy–Schwarz, $`z_i\le a_i'\le1.004 z_i`$ and $`|k_{ij}|^2\le C(L^{-2}+\sqrt{|s_j'-s_i'|})`$. For the last estimate write the pairing as

```math
\sum_{i\lt j} a_i'a_j'(\phi_i-\phi_j)k_{ij}.
```

All terms are nonnegative. Normalize the $`z_i`$ to sum one and mark the midpoints of consecutive intervals of these lengths. For $`K_0`$ small every length is below $`.01`$ by $`u_*/h\lt .006`$. On pairs with midpoint distance at least $`.08`$ the [prefix difference](state-chain.md#correct-the-order-of-large-rotations) is bounded below by a positive constant. Such pairs have total weight bounded below. They also control $`E`$ up to a constant. For any pair the mass of third positions far from both is at least $`1-2(.16+.02)`$. Average the triangle inequality for $`\sqrt{|s_i'-s_j'|}`$ through these third positions and sum over both endpoints. This proves the lower bound.

The overlap of the star column with the target at vector $`d`$ is

```math
c\cos\|d\|+\operatorname{sinc}(\|d\|)\,Y^Td .
```

Its second derivative is uniformly bounded on our ball, by the power series, with $`\operatorname{sinc} x=\sin(x)/x`$. At $`d=a_0w_{\rm star}`$ the directional derivative along $`B`$ is at least $`c_2(E+1/L)-C\sqrt K\|B\|`$, using $`\|w_{\rm star}-Mt\|=O(\sqrt K)`$ and $`t^TB=0`$. Thus the squared column distance improves by at least

```math
c_3\tau(E+1/L)-C\tau\sqrt K\|B\|-C\tau^2\|B\|^2 .
```

Absorb the mixed term using a small portion of the $`K`$ gap and then choose $`\tau`$ small. Together with the outside-group bound and the fresh-marker identity this gives, in concentration, squared distance at most

```math
F(h)-c_4(K+E+1/L)
```

for some fixed $`c_4\gt 0`$. In using upper bounds on individual squared column errors we may always drop the input prefactor by its upper bound one.

## Charge the true incoming directions

The rounded target differs from the true target by $`O(\sqrt\delta)`$ uniformly by the [geometric bins estimate](endpoint-rate.md#geometric-bins), including the discarded rows. This suffices outside concentration. Inside, $`\pi_{\rm top}\ge m`$, so

```math
l\le 2R_0,\qquad w\le\delta(2R_0+\lambda),\qquad
 \|a-x\|=O(\sqrt{R_0}),\qquad
 \sum_{\rm outside}\rho_i^2\le R_0 .
```

The third estimate follows from $`a^Tx=\sqrt{\pi_{\rm top}}`$. It suffices to bound the change in **real overlap** against the ideal scalar product, since both states have unit norm.

First replace rounded groups outside the dominant one by their true rotations. The products before and after the dominant group separately differ from identity by $`O(\sqrt{R_0})`$ for the true and rounded targets and for the scalar stars. For the stars this follows by scaling the exponents together. In the body derivative the pulled-back anchor stays on earlier coordinates and the fresh marker vector has norm $`O(\sqrt{m_G})`$, so the squared Frobenius norms add. For either outside segment its true-minus-rounded difference is the sum of generator differences plus $`O(\sqrt\delta\,R_0)`$, and the leading sum has norm $`O(\sqrt{\delta R_0})`$, by the same geometric bins estimate. This sum has zero compression to the span of $`x`$ and the dominant markers, because each term carries an outside marker. In each leading overlap term remove the other outside products and replace the dominant anchor by $`x`$ in both rounded and scalar rotations. This costs $`O(\sqrt\delta\,R_0)`$ since the changes are $`O(\sqrt{R_0})`$. The remaining pairing vanishes by the compression. This accounts for all outside changes.

Now replace the rounded dominant rotation by the true one. Their difference has norm $`O(\sqrt w)`$ by the [bin derivative estimate](endpoint-rate.md#drift-inside-the-dominant-bin). Removing outside products in the pairing and replacing the input $`x`$ by $`a`$ costs $`O(\sqrt{wR_0})`$. It remains to pair their difference on $`a`$ with the scalar star output on $`a`$. Both test vectors have marker entries bounded by $`C|\rho_j|`$. The derivative proof there gives

```math
C\left(w+\sum_i \rho_i^2\sum_{j\lt i}|q_j\rho_j|\right)
 \le C(w+\sqrt{w E}),\qquad q_j^2=d_{j+1}-d_j .
```

Indeed after any intervening rounded subproduct or inverse the test vectors retain the entry bound, since each marker is touched at most once. In the derivative at the rounded end, incoming vectors change along $`a`$ by $`O(w)`$ and on earlier markers by $`\pi_i q_j`$ with signed $`q_j`$. The sine term in the changing direction costs one $`|\rho_i|`$ and testing the fresh coordinate supplies the other. The cosine term already has two powers. The operator Taylor remainder is $`O(w)`$ by the cited estimate. For the last inequality apply Cauchy–Schwarz with $`\sum_{j\lt i}q_j^2/\sqrt{(d_i-d_j)/w}\le2w`$, omitting zero increments. Then $`(d_i-d_j)/w\le2(s_i'-s_j')`$ and $`z_i=h\pi_{\rm top}\rho_i^2`$ with $`\pi_{\rm top}\ge.99`$.

The total squared error charge is therefore at most

```math
C(\sqrt\delta R_0+w+\sqrt{wR_0}+\sqrt{wE})
 \le C'\sqrt\delta(K+E+\lambda).
```

Choose $`\delta`$ sufficiently small after the scalar gaps are fixed.

## Charge every physical rotation

Use the [physical construction](state-implementation.md#the-required-row) with $`r_G=\lceil C_0/(l+\lambda)\rceil`$ for high bins and $`\lceil C_0\rceil`$ for low groups. Choose a common enlarged borrowed dimension, extending each group's operators by identities. The thresholds for choosing $`r_G`$ are fixed after the polynomial accuracies. The sum of $`r_G`$ is $`O_{\delta,C_0}(1/\lambda)`$ since $`l+\lambda`$ grows geometrically from $`\lambda`$ to at most two. Empty groups require no calls.

When multiplying the group circuits, a single $`Z`$ from the implementation with only scalar factors has skew borrowed blocks. Its real overlap between the real input and the true target is zero as a Hermitian matrix. Consequently the total real-overlap charge is at most

```math
C\left(\sum_G \sqrt{m_G/r_G}\right)^2+
 C'\epsilon_0\sum_G m_G K_G .
```

To see this, telescope the product, charge each remainder in norm and replace physical neighbors of each single $`Z`$ by scalar ones using another telescope. The cross terms are bounded by the square of the sum of the $`Z`$ bounds plus their sum times the total remainder bound. Take $`C_0`$ large enough that the sum of $`Z`$ bounds is at most one. This argument includes all leakage and borrowed inputs.

We have $`\sum 1/r_G\le C_\delta/C_0`$ by geometric growth and the low-group count. Globally the first term is $`O_\delta(1/C_0)`$ by Cauchy–Schwarz with constants also depending on the chosen polynomial. In concentration separate the dominant group. Its contribution to the square is $`O((R_0+\lambda)/C_0)`$ and the outside contribution is $`O_\delta(R_0/C_0)`$. The second term is uniformly $`O(\epsilon_0)`$ and in concentration $`O(\epsilon_0 K)`$ since each $`K_G`$ is bounded.

Choose $`\epsilon_0`$ small and finally $`C_0`$ large. This preserves a fixed gap outside concentration. Inside, the $`K,E`$ costs are absorbed and the coefficient of $`\lambda`$ can be as small as desired without changing the scalar gain. More explicitly, fix $`b`$ below half the smaller of the scalar gap outside and $`c_4`$ inside. Take $`\delta`$ small enough to make the rounding contribution to $`B`$ less than $`b/4`$, then take $`C_0`$ large enough to do the same for the physical contribution. The overlap estimate implies the asserted joint operator error by taking the Hermitian part on the entire borrowed register. All asymptotic statements hold for sufficiently large depth independent of $`\lambda`$ in the displayed range.
