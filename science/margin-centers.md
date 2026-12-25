# Accumulating first differences inside short blocks

[Grouped depths](margin-digits.md) · [Interval comparisons](margin-blocks.md) · [Spread comparison](margin-zero.md#sharp-guarantee-under-the-spread-condition)

The [paired clusters](margin-digits.md#a-family-close-to-the-limit-of-these-estimates) can be handled at order $`q/L^2`$, even on the common kernel input in that example. Accumulating signed masses inside short blocks recovers the phase motion between the endpoints. This comparison sees an excursion even if the two endpoint centers agree.

Use the same [zero-initialization model and starting estimates](margin-small.md#starting-estimates), $`L=\lceil\log_2(n+2)\rceil`$, $`q=\lceil\ln L\rceil`$ and $`J=q/L^2`$. All conditions below concern the concentration regime only. Use unpadded depths $`1,\ldots,L`$. For the prefix of length $`d`$ containing $`h`$, write $`C_d`$ for the phase center and $`A_d`$ for the radius, with $`C_0=0`$. Fix a partition into consecutive blocks of length at most $`C_0' q`$ for a fixed constant $`C_0'`$. Write $`a(d)`$ for the depth just before the block containing $`d`$. Define

```math
D=\frac1L\sum_{d=1}^L D_d,\qquad
U=\frac1L\sum_d C_d^2,\qquad
H=|\phi_h|^2+\frac1L\sum_d C_{a(d)}^2 .
```

Here $`D_d`$ is the [sum of squared masses off the path](margin-zero.md#which-levels-carry-the-mass). The following sufficient condition concerns the centers **at the starts** of the blocks.

**Claim.** For every fixed $`M_0`$, a single circuit with zero initialized helpers and $`O_{\beta,M_0,C_0'}(q)`$ calls achieves joint error at most $`\epsilon_*(\beta)-c_{\beta,M_0,C_0'}J`$ whenever

```math
H\le M_0 q(D+J). \tag{1}
```

The circuit may depend on the fixed partition. It receives no information about the centers. For sufficiently large $`M_0`$ this order is sharp, since the upper-bound family restricted to the [small sine norm and spread intersection](margin-zero.md#sharpness-even-when-both-conditions-hold) has $`|\phi_h|^2\le C\sigma^2`$ and $`U\le C\sigma^2`$ by the lower radius bound. Therefore $`H\le C q \sigma^2\le C' q J`$ there, counting each start at most $`C_0' q`$ times.

## A bounded linear transformation of the masses

Use the unpadded prefix vectors $`g_i`$ and the shifted coefficients $`t_i`$ from the [digit comparison](margin-digits.md#symmetry-and-the-exceptional-prefix), and write $`z'=\sum_i t_i g_i`$. For some small fixed $`\gamma\gt0`$ use a right vector $`b`$ with coordinates

```math
\sqrt L\, b_{dc}=
\begin{cases}
\operatorname{sgn}(c-h_d)m_{dc}&c\ne h_d,\\
(\gamma/q)(C_d-C_{a(d)})&c=h_d .
\end{cases}
```

For the off-path part use a diagonal contraction of $`\sum x_i g_i`$. For the other part take $`\sum \alpha_i g_i`$, select the sibling coordinate at each depth and multiply by minus its side sign. By [the center identity](margin-blocks.md#the-condition-on-blocks), this gives $`(C_d-C_{d-1})/\sqrt L`$. Apply the triangular partial sum within each block, scale by $`\gamma/q`$ and put the results on the path of $`h`$. A block of length $`m`$ has partial-sum norm at most $`m`$ by its Frobenius norm, so this transformation has norm at most $`\gamma C_0'`$.

For each candidate $`h`$ these are known real linear transformations. After a fixed divisor each is the compression of a known orthogonal on twice the dimension, by a singular value decomposition and plane rotations. To preserve the original space, average that orthogonal and its conjugate by the sign change on the added coordinates, on input padded by zero. Apply [exterior covariance and the polynomial selectors](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker), using the Hermite approximation for the phase radii. This yields the right factors for $`b`$ with $`O(K)`$ error and fixed divisors. Neither a measurement nor a prepared depth register is needed. In particular no factor of $`L`$ is incurred for computing the absolute centers.

## Gain and error

On the off-path coordinates the [shifted sine estimate](margin-digits.md#symmetry-and-the-exceptional-prefix) gives $`z'_{\rm off}\cdot b_{\rm off}\ge c D-CK`$ and $`\|z'_{\rm off}\|^2\le CD`$. On the path,

```math
\sqrt L\,z'_{d,h_d}=1.06\,\alpha_0^{-2}\sin A_d\sin C_d+O(K+|\phi_h|).
```

Since $`\sin A_d\ge c_\beta`$ and $`\sin C_d`$ has the sign of $`C_d`$ and magnitude at least $`.5|C_d|`$ on this range, multiplication by $`C_d-C_{a(d)}`$ and Young's inequality give

```math
\begin{aligned}
z'\cdot b &\ge cD+c\gamma U/q-C\gamma H/q-CK,\\
\|z'\|^2&\le C(D+U+H+K),\qquad
\|b\|^2\le D+2\gamma^2(U+H)/q^2 .
\end{aligned}
```

Here $`0\lt\gamma\le1`$, and the constants in the first line are independent of $`\gamma`$. Use $`r=\lceil C_1 q\rceil`$ [symmetric exterior comparisons](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations) with left vectors $`g_i`$ and common right vector $`b`$. Their average has a positive constant scalar multiplier and error at most

```math
\frac C{\sqrt{C_1 q}}\|z'\|\|b\|
\le \frac{C'}{\sqrt{C_1}}\big[D+(U+H)/q+K\big].
```

Each row uses the [shifted two-column construction](margin-digits.md#the-two-sides-of-the-column) with left input $`g_i`$ itself. The selector, endpoint and anchor errors therefore cost $`O(K+\sqrt K\|b\|)`$ per row. The norm of the active column and of the full skew including the spectator is at most $`C(\|b\|+K)`$. The constants in these estimates are uniform in $`r`$ since the individual exterior factorizations have fixed size.

Given any small constant $`\varepsilon\gt0`$, first choose $`\gamma`$ small depending on $`M_0,\varepsilon`$ and then $`C_1`$ large. Under (1) the averaged signed compression on either critical output is bounded below by

```math
c_1 D+c_2\gamma U/q-\varepsilon J-C_\varepsilon K .
\tag{2}
```

Indeed absorb the $`H/q`$ losses using (1) and pay a small fraction of $`D+\gamma U/q+\varepsilon J`$ for the mixed term. The coefficient $`c_1`$ can be kept independent of $`\varepsilon`$. The squared row norms in concentration are $`O_{M_0}(D+U/q+J+K)`$.

## One circuit

Use the [spread construction](margin-zero.md#sharp-guarantee-under-the-spread-condition) and append these rows at time $`\kappa/r`$ with the same small strength $`\kappa`$. Keep its mass and sibling gains $`h_\xi`$ and $`w_\xi`$ on each input as in the [union argument](margin-blocks.md#one-circuit-for-the-union). If the tail after dropping $`\lceil L/q\rceil`$ levels has mass at least $`1/4`$, then $`w_\xi\ge cJ`$. Otherwise those levels have total mass at least $`1/2`$, so $`D\ge L^{-1}\sum_d w_d^2\ge cJ`$. Thus $`D+w_\xi\ge cJ`$ on every borrowed input. Choose $`\varepsilon`$ and the spread table tolerance sufficiently small, paying also the spread loss $`C\sqrt{KJ}`$ with a small fraction of $`J`$ and a constant times $`K`$.

For detail, with $`F_\xi=h_\xi+D+U/q+J+K`$, the signed linear gain before endpoint replacement is at least $`\kappa(c' F_\xi-C'K)`$, including the positive endpoint factor. The new ideal product has displacement $`O(\kappa\sqrt{D+U/q+J+K})`$ and quadratic cost $`O(\kappa^2(D+U/q+J+K))`$ by summing the scaled column norms and using the two-column word. As in the union argument the combined squared displacement and the remainder on the test input cost $`O(\kappa^2 F_\xi)`$. The mixed terms from the starting estimates cost $`O(\kappa(\sqrt{F_\xi\Xi}+\Xi))`$ with $`\Xi=K+E+\lambda`$. Absorb them with part of the linear gain and $`O(\kappa\Xi)`$. Complete a square against the fixed complementary gap at cost $`O(\kappa^2(F_\xi+\Xi))`$. Taking $`\kappa`$ sufficiently small leaves a critical margin $`c(K+E+J)-C\lambda`$, with fixed complementary slack. The physical substitutions cost $`O(\kappa K)`$ in concentration and the total added norm elsewhere is $`O(\kappa)`$. The [same conversion](endpoint-rate.md#convert-the-margin-to-error) with $`\lambda=L^{-4}`$ proves the claim. The constants may depend on the fixed promise. There is no unconditional guarantee here from this last circuit.

## How long does the imbalance last?

Take blocks of length $`q`$ with a possibly shorter last block. The [paired clusters](margin-digits.md#a-family-close-to-the-limit-of-these-estimates) have exponentially small $`H`$ since every cluster lies entirely in one block and the centers return to zero up to the weak Taylor errors. Thus (1) handles the whole family, with no knowledge of the occupied blocks or the bits of $`h`$.

There is a simple way to escape this sufficient condition. In the same example replace $`q`$ **in the lengths** by $`b=q2^{\lfloor\log_2 q\rfloor}\asymp q^2`$. Use $`M=\lfloor\delta L/(kqb)\rfloor`$ large blocks of length $`32b`$, with one cluster of length $`2\lfloor b/8\rfloor`$ inside one aligned length-$`b`$ block. Keep $`g=\lceil\sqrt{q f}\rceil`$ excess siblings at each end, with the intervening alternation as before. The per-sibling mass is still $`w\asymp kq/L`$. The calculations of $`D_b,\sigma^2,Y`$ and the discarded rank fractions in the grouped proof are unchanged in order, since $`M b\asymp L/(kq)`$. For the interval comparisons choose the blocks by the same averaging argument. At each finer aligned scale $`k_j\lt b`$, the two end runs contribute at most $`O(gw)`$ per cluster. Each intersected subblock of the alternating part can leave one unmatched term when its length is odd. Including partial subblocks gives at most $`O((g+1+b/k_j)w)`$ per cluster up to exponentially small terms. Since $`\sum_j1/k_j\le 2/q`$ and $`Mw\asymp1/b`$, the total at these scales is $`O((\ln q)g/b+1/q)=o(1)`$. At the other scales each cluster cancels.

Now every partition with maximum length $`C_0' q`$ has block starts inside the long alternating portion, covering all but $`O(q)`$ depths of that portion by blocks starting there. Consequently $`H\gtrsim (Mb/L)g^2w^2\asymp f q D`$ and $`D\asymp kq/L^2\gg J`$. For $`f\to\infty`$ condition (1) fails. The same argument with the scalar coefficient $`1/b`$ in the path part of the right vector would recover the center changes on the longer blocks, but the gain in $`U`$ would be reduced to order $`U/b`$ while the exterior error estimate still charges order $`U/q`$. This is a limitation of the estimates. No general impossibility follows.

## Longer blocks by repeating only the path correction

The joint error claim also holds for block lengths up to $`C_0' q^2`$, with the same condition (1) on the new starts. For sharpness at these lengths use the original upper-bound distribution excluding only runs longer than $`\lceil 12\log_2 L\rceil`$. The [run estimate](margin-zero.md#sharpness-even-when-both-conditions-hold) gives $`|C_d|\le C q/L`$ simultaneously and $`\phi_h=0`$, so $`H\le C q J`$. The excluded probability is $`O(L^{-10})`$, which the same upper-bound proof allows. In particular, use the fixed aligned blocks of length $`b\asymp q^2`$ in the preceding example. All their starting centers and $`\phi_h`$ are exponentially small. This extension also gives order $`q/L^2`$ improvement on that example.

Separate the off-path and on-path vectors. Keep the off-path comparison alone in the $`r`$ rows, using the same shifted sine test. Before condition (1) its averaged gain in concentration is at least

```math
cD-\varepsilon_1 (U+H)/q-C_{\varepsilon_1}K
```

for arbitrarily small fixed $`\varepsilon_1`$, by taking $`C_1`$ sufficiently large. Its squared row norms are $`O(D+K)`$. The $`U/q`$ loss requires a separate positive term on the path.

### A small column with a large divisor

Use the regular, unshifted root comparison with endpoint blocks $`\widehat u_i A_\ell(g_i)`$, as in the [small sine norm construction](margin-zero.md#a-different-circuit-succeeds-on-the-concentrated-example). Use a **fixed** number of exterior matrices at small fixed tolerance $`\eta_1`$. Average them in one column. For a candidate exceptional marker $`h`$ set

```math
\sqrt L\, b'_{dc}=
\mathbf1_{c=h_d}\frac{C_d-C_{a(d)}}{q^2}.
```

The transformation from radii to $`b'`$ has norm at most $`C_0'`$ by the same partial-sum argument. Use the physical squared weights $`X_i=\widehat u_i^2`$ and the [Hermite radii](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) in this transformation. Define a reference word by using the actual candidate $`h`$ for its exterior transformations, with no selector errors. The word serves only to estimate the circuit. The column norm is always $`O(q^{-2})`$ for any fixed candidate since the absolute sum of the polynomial radii is bounded and each center difference sums a subset with signs. In concentration the vector error from the radii is $`O(K/q^2)`$ for the same reason.

Write $`G`$ for this reference skew coupling the root to the markers. In concentration,

```math
\begin{aligned}
\|G\|&\le C(\sqrt U+\sqrt H+K)/q^2,\\
s\,b_s^\dagger\mathrm iG b_s&\succeq
 [cU-C(H+D+K)]I/q^2 .
\end{aligned}\tag{3}
```

Indeed the projected sine vector is $`\sum_i u_i\operatorname{Im}(y_i)g_i`$. Off $`h`$ its coefficients are $`\alpha_0^{-1}\sin\alpha_i\sin\phi_i`$ up to a total $`O(K)`$, and at $`h`$ the discrepancy is $`O(|\phi_h|)`$. The same scalar multiplication as before gives $`cU-C(H+K)`$ after rescaling by $`q^2`$. The exterior error after rescaling is bounded by

```math
C\eta_1(\sqrt D+\sqrt U+\sqrt H+K)(\sqrt U+\sqrt H+K).
```

Choose $`\eta_1`$ small and apply Young's inequality. The list and anchor changes on the left cost $`C\sqrt K(\sqrt U+\sqrt H+K)`$ in these units. The real component again cancels by symmetry.

The reference word $`P_0`$ at small strength $`\rho`$ is $`I-\rho G+O(\rho^2\|G\|^2)`$ by the [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs). Its synthesis with selectors has a fixed divisor because of the normalized transformation. The small actual size of $`G`$ allows $`q`$ repetitions. We give a uniform implementation bound next. In particular we cannot simply telescope a fixed-accuracy implementation $`q`$ times.

### A phase that also protects the selectors

Form the scalar

```math
d=c_0\left[
 m_H(1-m_H)+\sum_i X_i^2(X_i-x_*)^2+
 \left(\sum_i X_i^2-x_*^2\right)^2
 \right],\qquad e=d^2(1-d^2).
```

Choose $`c_0\gt0`$ sufficiently small that $`0\le d\le1/4`$ and the scalar is realizable as an ideal active entry of a unitary from the root to a spare label. This uses the [internal moments](endpoint-chain.md#internal-moments-with-arbitrary-tags) with identity tags, compressed products and the fixed coefficient divisor. Here $`m_H=\sum X_i`$. In concentration $`d\le CK`$ by the list bounds.

For all physical lists with $`d`$ sufficiently small there is a unique $`X_i\ge x_*/2`$. In fact the smaller entries have sum of squares $`O(d)`$, every larger one is $`x_*+O(\sqrt d)`$, and the total sum of squares is $`x_*^2+O(\sqrt d)`$. This index coincides with $`h`$ in concentration after shrinking its fixed neighborhood if needed. Take it as the reference candidate and use an arbitrary candidate elsewhere. Use a fixed polynomial selector with a zero of order eight at zero and value one with derivatives through order seven vanishing at $`x_*`$. Its error on any list of contractions is $`O(d^4)`$ since $`\sum_{\rm small}X_i^8\le(\sum_{\rm small}X_i^2)^4`$. The bound extends to $`d`$ above the small cutoff by increasing its constant. Use it for each transformation separately. This use of higher moments changes only fixed divisors. The skew column changes in norm by $`O(d^4)`$. We expand the word directly with the changed column, keeping the quadratic remainder in its actual norm. No Lipschitz estimate on a chosen unitary completion is required.

Let $`X`$ now denote the root projector and $`Q`$ the conjugation of the success-label projector back by the scalar unitary, so $`XQX=d^2 X`$. For $`d\ne0`$ put $`W=(Qx-d^2x)/\sqrt e`$ using the root embedding $`x`$. As in [repetition with a phase on the root](margin-small.md#repetition-with-a-phase-on-the-root), realize a word approximating

```math
D_0=\exp\big(\mathrm i e(X-WW^\dagger)\big)
```

to error $`\eta e^2`$ for any fixed $`\eta\gt0`$. At zero use $`D_0=I`$. The bracket argument there uses only $`XQX=d^2X`$ and phases of $`X,Q`$. It applies on the identical two-dimensional blocks and on their scalar complement. Use the [interpolation lemma](endpoint-words.md#a-finite-interpolation-lemma) through order three at both ends of $`d=\sin t'`$. All ideal restricted rotations in the scalar word and the column word can be replaced with total error at most another $`\eta e^2`$ per repetition. Indeed in the same restricted rotation argument use $`C^8`$ approximation and jets through order seven. At order $`j`$ the trigonometric degree bound $`2j`$ is preserved by truncated products, inverses and logarithms. Hermite correction of the smooth quotient at both endpoints gives error an arbitrarily small constant times $`[m_H(1-m_H)]^4\le C e^2`$. The number of replacements in a single repetition is fixed before choosing their tolerances.

### Bound all repetitions

Write $`P`$ for the implemented column word and $`D_1`$ for the implemented phase. Use

```math
(D_1P)^q S(D_1P)^{-q} S,\qquad S=I-2X .
```

All inverse operations are the actual inverses. Choose $`\eta\le\rho`$. For $`e\le1/q`$ substitute $`D_0`$ and the ideal word with polynomial selectors at cost $`O(q\eta e^2)`$. The ideal column word with selectors has displacement $`O(\rho(q^{-2}+e^2))=O(\rho/q^2)`$. Moving $`D_0`$ past these words costs $`O(q^2 e\rho/q^2)=O(\rho e)`$, and $`D_0^q`$ commutes with $`S`$. The word with selectors has linear skew differing from $`G`$ by $`O(e^2)`$ and remainder $`O(\rho^2(\|G\|^2+e^4))`$. Expanding its powers, using $`SGS=-G`$, gives the implemented product

```math
I-2q\rho G+O\big(\rho^2q^2\|G\|^2+\rho e\big).
```

In particular the term from altered selectors costs $`O(q\rho e^2)\le O(\rho e)`$. This direct expansion uses the reference column only.

If $`e\ge1/q`$, then $`\|D_1P-D_0\|\le C\rho(q^{-2}+e^2)\le 2C\rho e^2`$. The root eigenvalue of $`D_0`$ is separated by at least $`e/2`$. For small fixed $`\rho`$ the [same spectral projection estimate](margin-small.md#repetition-with-a-phase-on-the-root) gives an invariant projector within $`O(\rho e)`$ of $`X`$. The whole product is therefore within $`O(\rho e)`$ of identity. Also $`q\rho\|G\|\le C\rho/q\le C\rho e`$, proving the displayed expansion in this regime as well. This argument uses only fixed unitaries and calls to the objective. No measurement of $`d`$ occurs.

### Combine with the off-path rows

Set $`\rho=\kappa\gamma/2`$. In concentration the $`O(\rho e)`$ cost is $`O(\kappa\gamma K)`$ and can be charged in joint norm. By (3) the path word adds linear gain at least $`\kappa\gamma[cU-C(H+D+K)]/q`$ before the positive endpoint factor. Its leading displacement and quadratic cost satisfy the earlier bounds with $`F_\xi`$, since $`H\le M_0 q(D+J)`$. Choose $`\gamma`$ small to absorb the $`H/q`$ loss as in (2), then take $`\varepsilon_1`$ small compared with $`\gamma`$ and choose the row count accordingly. The same square completion with the mass and sibling sweeps proves the claim at length $`C_0'q^2`$. Outside concentration the product costs $`O(\rho)`$ against fixed slack. Only one averaged path word with fixed exterior tolerance is repeated $`q`$ times. The off-path rows are each used once, so the call order is unchanged.

For a test beyond this extension take the stretched example again with $`b=q2^{\lfloor 2\log_2 q\rfloor}\asymp q^3`$ and $`M=\lfloor\delta L/(kqb)\rfloor`$. The rank and center estimates just proved for the example remain valid with these substitutions. Now $`H\asymp f qD`$ even for blocks of length at most $`C_0'q^2`$. Normalizing the partial sums by $`b`$ and repeating $`q`$ times gives only order $`qU/b`$ as a positive term, while the off-path estimate can still lose order $`U/q`$. The exact general improvement remains open.

### Spending some of the mass gain on longer blocks

More generally fix a known scale factor $`a\ge1`$, possibly growing with depth. Use lengths at most $`C_0'aq^2`$. A separate circuit at the same call order reaches improvement at least $`cJ`$ under the two conditions

```math
H\le M_0 q D,\qquad D+U/q\ge c_0' a J
```

for fixed $`M_0,c_0'\gt0`$. Divide the path transformation and its normalization in (3) by a further $`a`$, meaning that the denominator of the partial sum is now $`a q^2`$ and the synthesis divisor stays fixed. All ideal candidate bounds and reference gains acquire the factor $`1/a`$. The phase and selector error $`O(\rho e)`$ is unchanged and is still paid by $`K`$ in concentration. Run the off-path rows at $`1/a`$ times the previous strengths and omit the spread construction. The linear gain is at least a fixed positive multiple of $`\kappa(D+U/q)/a`$ up to $`O(\kappa K)`$, by the same order of choices of $`\gamma`$ and $`\varepsilon_1`$. Both squared displacement bounds decrease by $`1/a^2`$ before the joint substitution costs. Square completion as above uses $`F_\xi=(D+U/q)/a+K`$. This proves the assertion with constants independent of $`a`$.

For clusters of length comparable to $`k q^2`$ within aligned blocks of that order, with $`M`$ adjusted as above, take $`a=k`$ and place the starts at the aligned boundaries. Then $`D\asymp kJ`$ and $`H`$ is negligible. For the length-$`q^3`$ example with $`f\to\infty`$ and $`f=o(\ln q)`$, even this last sufficient condition can fail. Its second inequality forces $`a=O(f k)=o(q)`$, so all blocks have length $`o(q^3)`$ and the plateau still forces $`H/(qD)\gtrsim f`$. These limitations refer to the proved guarantees only. The [address comparison](margin-predict.md) handles even this last example. [Randomly transferring mass between adjacent levels](margin-hidden.md) gives a limitation for a broader class of estimates.
