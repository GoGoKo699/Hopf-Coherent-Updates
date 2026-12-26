# A larger guaranteed improvement with zero initialized helpers

[Bounds at the optimal call order](endpoint-margin.md) · [Earlier grouped bound](margin-digits.md) · [Polynomial restriction](margin-clip.md) · [Radius calculation](margin-sine.md) · [Center differences](margin-lags.md) · [Finite checks](../verification/verify_endpoint_strata.py)

**Research theorem.** Fix $`0\lt \beta\le1/8`$. Put $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. In the [ordinary real live model](threshold.md#the-sharp-infimum), every signed tree of depth $`n`$ admits a circuit with **zero initialized helpers**, $`O_\beta(q)`$ objective calls and worst-case joint error at most

```math
\boxed{\epsilon_*(\beta)-c_\beta\frac{q^{21/5}\ln q}{L^3}}
```

for all sufficiently large depths. This includes both signs, phase, leakage and every borrowed input. The known gates and finite borrowed dimension are unrestricted. This order is [sharp for this particular circuit](margin-ceiling.md). The upper bound on the improvement remains $`O_\beta(q/L^2)`$.

The earlier digit comparison packs order $`q/\ln q`$ depths into one label. The new circuit adds groups of order $`q^{2.2}`$ depths. On each such group we approximate the sines of all the path radii in one column. This changes the error from the unknown centers to a quadratic one. A weighted sum of differences controls sharp excursions of those centers, and a polynomial limits the correction where the remaining error would be too large. The calculation avoids [recovering the real phase vector on all depths](margin-many.md) and [cancelling a prescribed commutator there](margin-product.md).

## Starting point and budgets

Use the [starting circuit](margin-digits.md#parameters-and-starting-point) at cutoff $`\lambda=L^{-4}`$, before its grouped rows. Work in concentration, using the same dominant list, error terms $`K,E`$, exceptional marker $`h`$, endpoint vectors $`b_s`$ and phase intervals. Write $`x_i=u_i^2`$, $`h_d=c_d(h)`$ for the prefix of $`h`$, $`w_d`$ for the mass in its sibling and

```math
m_{dc}=\sum_{i:c_d(i)=c}x_i,\qquad
D_d=\sum_{c\ne h_d}m_{dc}^2,\qquad D_0=0.
```

In particular $`D_d\ge w_d^2`$ and $`\sum w_d\ge3/4`$. Write $`A_d,C_d`$ for the radius and center on the path to $`h`$. With $`Y`$ the earlier gain, we have

```math
Y\ge c\left(\frac qL\sigma^2+\frac{q^2}{L^2}\sum w_d^2\right),\qquad
\sigma^2\ge c\left(|\phi_h|^2+\frac1L\sum_{d=1}^L D_d\right).       \tag{1}
```

For the second estimate use the padded singleton copies for $`\phi_h`$. If $`|\phi_h|\le\alpha_h/2`$, every off-path cell lies to one side of the central interval of radius $`\alpha_h/2`$. Its sine integral has magnitude at least $`c m_{dc}`$ since $`\Phi\le1.6`$ and $`\alpha_h`$ is bounded below. Otherwise the singleton bound suffices since $`D_d\le1`$.

The starting margin is $`c(K+E+Y)-C\lambda`$, with fixed complementary gap and endpoint action errors $`O(\sqrt{K+E+Y+\lambda})`$. As in that proof use a small fixed concentration neighborhood, with fixed slack outside. All lists in the gates use the physical high path. We first estimate ideal restricted rotations there. Errors from implementing those rotations are charged separately.

All comparisons are made in one circuit. They use direct sums of the same call templates over any borrowed labels. A common divisor is obtained by padding contractions. All choices are independent of the objective.

## Two uses of the digit comparison

Put $`k_0=\lfloor q/(100\ln q)\rfloor`$. In the [digit proof](margin-digits.md#two-comparisons-in-a-group) take

```math
\theta=q^{-8},\qquad R=2\theta^{-k_0},\qquad T_0=q^{12}/L,\qquad t_0=1/L .
```

Then $`T_0 R^2=o(1)`$ and $`T_0\theta^2=t_0/q^4`$. The estimates (1)–(3) on that page apply with these parameters. In particular the gain weight of a group is $`t_0V_G+T_0 P_G`$ in the notation of that proof and the remaining losses are paid from $`K+Y`$ with a small common strength.

First keep the earlier partitions and ordinary bits. Take $`p_0`$ the least power of two at least $`L/k_0`$ and $`s_0=\lceil p_0/q\rceil`$. Write $`w_{(j)}`$ for the masses in decreasing order. If $`\sum_{j\le s_0} w_{(j)}\lt 1/2`$, the [hit estimate](margin-digits.md#cover-arbitrary-sets-of-depths) supplies at least $`c T_0/(q k_0 L^2)`$ on every input. We retain this comparison even when the condition fails.

Second take a deterministic grid $`\mathcal B`$ of $`q k_0`$ depths $`\lceil jL/(q k_0)\rceil`$, $`1\le j\le q k_0`$, split into $`q`$ groups of size $`k_0`$. We will obtain a scalar gain at least

```math
c\,\frac{q^{10}}{L} Z,\qquad Z=\max_{d\in\mathcal B}D_d .          \tag{2}
```

For every prefix $`c`$ at every selected depth $`d`$ take a distinct borrowed qubit. Within a computational basis sector replace bit $`b_{d_l}(i)`$ in the two codes by the bit on the qubit for $`(d_l,c_{d_l}(i))`$. Keep the side sign in the right vector equal to the original binary order sign. The earlier marker tags, internal contractions and selectors are now controlled by the sector. They leave the sector invariant in the ideal circuit. In particular the code of the candidate marker uses the very same qubits as the prefix code, and the internal factor for that code is a scalar on each sector. This incurs no extra objective calls.

On the path the two codes continue to agree through the current depth. At any off-path prefix with a different current bit from that of $`h_d`$, the scaled difference through the current digit is $`\pm1`$ modulo $`q^8`$, including all earlier disagreements. The later omitted digits have magnitude at most $`\theta/(1-\theta)`$. Hence the absolute scaled difference is at least $`1/2`$. The digit argument only uses the on-path bound and the sign of the side comparison after the code is squared. Its weight $`P_G`$ now dominates

```math
\frac1{4k_0}\sum_{d\in G}\sum_{c\ne h_d}m_{dc}^2\,\Pi_{(d,c),(d,h_d)}
```

as a diagonal operator, where $`\Pi_{a,b}=(I-Z_a Z_b)/2`$ is the projection onto unequal bits and the $`Z_a`$ are Pauli matrices.

Use three copies of each group conjugated on those qubits to test the Pauli $`X,Y,Z`$ bases. For each pair the average projection is

```math
\frac I2-\frac{X_aX_b+Y_aY_b+Z_aZ_b}{6}
=\frac{2I-\operatorname{Swap}_{ab}}3\succeq I/3 .
```

Both signed inequalities hold before the conjugations, which act only on the borrowed register. With strength proportional to $`1/(3q)`$ per copy this proves (2) by the quadratic form argument below. In that argument keep the full sector weights until after conjugation.

## Larger groups and their three comparisons

Take

```math
k=\lceil q^{2.2}\rceil,\quad r=\lceil C_0\ln q\rceil,\quad
T=q^{2.2}(\ln q)^2/L,\quad t_c=q^{1.335}/L,\quad t_p=q^{.99}/L .
```

The additional factor $`\ln q`$ in the cosine time relative to $`q^{2.2}\ln q/L`$ balances the last two cases in the proof. The [fourth-power estimate](margin-lags.md#paying-for-the-remaining-cosine-term) still has strict exponent slack. The [two timing bounds](margin-ceiling.md) explain why this change affects the actual error.

Use the stratified groups described below. Each label in a row carries a group $`G`$ with one depth in each of $`k`$ consecutive bins of lengths differing by at most one. No grid alignment is required. Set

```math
g_i=k^{-1/2}\sum_{d\in G}e_{d,c_d(i)},\quad
v_G=\sum_i\sin\alpha_i\sin\phi_i\,g_i,\quad
v_{0G}=\sum_i\sin\alpha_i\cos\phi_i\,g_i,\quad V_G=\|v_G\|^2,
```

```math
b_{dc}=k^{-1/2}\operatorname{sgn}(c-h_d)m_{dc},\quad
D_G=\|b\|^2=k^{-1}\sum_{d\in G}D_d,\quad
p=k^{-1/2}\sum_{d\in G}\sin A_d\,e_{d,h_d}.
```

The vector $`b`$ here is distinct from the two critical vectors $`b_s`$. The following estimates are per group before mixing. We use $`p`$ for this prediction vector only in the column calculation. In the coverage argument it denotes the number of labels.

### The prefix term

Use the [local prefix word](margin-digits.md#two-comparisons-in-a-group) at total time proportional to $`t_p`$. Its signed gain before a common row factor is at least $`c t_p V_G-C t_p K`$, and the scaled skew has norm $`O(t_p(\sqrt{V_G}+\sqrt K))`$. Repetition with small phases below supplies this time.

### The center term

Use the [comparison of sampled centers](margin-lags.md) at time $`t_c`$. Consecutive selected depths, including the gap from zero, are at most $`3L/k`$ apart. Write $`\mathcal E_G`$ for the mean squared difference there. We have $`\mathcal E_G\le C V_G`$. Its signed gain is at least $`c t_c\mathcal E_G-o(t_p)V_G-O(K)`$, and the squared norm of the scaled column is bounded by $`C(t_c\mathcal E_G+K)`$. This includes the errors of the symmetric exterior average.

### The cosine term

Use the [polynomial restriction](margin-clip.md) with this grid and these bins. In the rest of this proof $`P_G`$ denotes its scalar multiplier. The two bounds we need are

```math
0\le P_G\le1,\qquad
P_G\sqrt{D_G}\le q^{-1.98}+\sqrt Z .                              \tag{3}
```

Also $`P_G\ge .99`$ if $`D_G\le H/(100N^2)`$ where $`H=q^{-1.99}`$ and $`N=\lfloor q^{.995}\rfloor`$.

Use the [cosine column](margin-cosine.md#remove-the-real-skew-term) with group features and the [simultaneous radius prediction](margin-sine.md). In its notation the column before implementation errors is

```math
W_G=\left[F\big((\Gamma(g_i))_i\big)-F(I)\Gamma(p)/\sin\Phi_*\right]\Gamma(b)P_G ,
\qquad
\Phi_*=\pi/2+\arctan z .
```

Use the root skew $`W_G x^\dagger-xW_G^\dagger`$ at time $`T`$. We give the signed estimate in detail, since this comparison has to be safe even when the centers are very far from zero.

Before multiplication by $`T`$, the implemented column using ideal restricted rotations has norm at most

```math
C\big(P_G\sqrt{D_G}+L^{.16}K\big).
```

In fact the two internal divisors for the radius and polynomial are bounded by $`L^{.12}`$ and $`L^{.01}`$. Their unscaled errors are $`O(L^{.12}K+\delta)`$ and $`O(L^{.01}K)`$, where $`\delta=L^{-1}q^{-5}`$. The signed mass vector uses the internal diagonal transformation in the cosine proof with error $`O(K)`$. Telescope these factors using their divisor bounds, keeping the radius truncation against the exact remaining factors. The marker end on the physical list has bounded norm and action error $`O(\sqrt K)`$. Including also the anchor change, the signed projection differs by

```math
O\big(L^{.16}K+(\delta+\sqrt K)P_G\sqrt{D_G}\big)
```

from the ideal leading matrix

```math
\frac{d_* P_G}{N_0^2}
\left[2(v_G\cdot b)I+s\mathrm i[\Gamma(v_{0G}-p),\Gamma(b)]\right],\qquad s=\pm1 .
```

Here $`d_*=\sqrt z\sin\Phi`$ as in the cosine calculation. Use a sufficiently large **constant** number of fixed orthogonal conjugations for this term to make the averaged commutator norm at most $`\eta\|v_{0G}-p\|\sqrt{D_G}`$ for arbitrarily small fixed $`\eta`$. This is the [trace-zero estimate](margin-cosine.md#remove-the-real-skew-term) on the internal factors only, leaving the outer group label unchanged.

If $`|\phi_h|\le\alpha_h/2`$ we have $`v_G\cdot b\ge c D_G`$ by the same interval argument as in (1). Always $`|v_G\cdot b|\le C D_G`$. In the bad case the cost of allowing the positive lower estimate anyway is bounded by

```math
C T P_G D_G\le C T(q^{-1.98}+\sqrt Z)
=o(q/L)+o(q^{10}/L)Z .
```

Indeed apply $`2ab\le a^2+b^2`$ with the $`Z`$ coefficient $`q^5/L`$. The scalar $`o(q/L)`$ is $`o(Y)`$ in this case by (1).

Off the path $`\|(v_{0G})_{\rm off}\|\le C\sqrt{D_G}`$, so choose $`\eta`$ small enough to spend only a fraction of $`cTP_G D_G`$. On the path the residual coordinates are $`\sin A_d(\cos C_d-1)/\sqrt k`$. The remaining loss is at most

```math
C T(q^{-1.98}+\sqrt Z)\left(k^{-1}\sum_{d\in G} C_d^4\right)^{1/2}
\le o(t_c)\mathcal E_G+o(t_p)V_G+o(q^{10}/L)Z .
```

For the first summand use the [fourth-power estimate](margin-lags.md#paying-for-the-remaining-cosine-term). For the second use $`k^{-1}\sum C_d^4\le C V_G`$ and again take $`q^5/L`$ as the coefficient of $`Z`$. Finally the mixed truncation and list errors cost an arbitrarily small fraction of $`T P_G D_G`$ plus $`O(K+T\delta^2)`$ after scaling.

### Combined weight on a label

Consequently, for

```math
W_G^{\rm gain}=t_p V_G+t_c\mathcal E_G+T P_G D_G,\qquad
B_{\rm grid}=q^{10}Z/L ,
```

the sum of the three signed projections at the indicated times is bounded below by

```math
\big[c W_G^{\rm gain}-C K-o(Y+B_{\rm grid})-C T\delta^2\big]I .   \tag{4}
```

This estimate still holds if the prefix time is changed by bounded factors bounded away from zero. All scaled column norms, summed with the averaging weights inside this label, are $`O(\sqrt{W_G^{\rm gain}+K})`$. In particular $`T L^{.16}=o(1)`$ and $`(T P_G\sqrt{D_G})^2\le TP_G D_G`$.

The [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) for the cosine term use a divisor at most $`L^{.16}`$ and $`O_\beta(q/\ln q)`$ restricted rotations, including the $`O(q^{.995})`$ polynomial calculation. With additional small row factor $`u`$, physical substitution costs $`O(u T L^{.16}(q/\ln q)j)=o(uj)`$ where $`j=m_H(1-m_H)\le K`$ in concentration. Indeed telescope in the conjugating unitary after subtracting the identity from the middle rotation. Its norm difference from identity is proportional to the rotation angle. The center term has the same $`O(uj)`$ budget by its own calculation. Both displacements are $`O(u)`$ on the full domain.

## Repeating the local prefix word on many rows

We spell out the implementation because a fixed substitution loss on each of $`r`$ rows would exceed the earlier margin. Let $`u=\kappa/r`$ with small fixed $`\kappa\gt 0`$. In one direct sum of groups let $`P_0`$ be the ideal prefix word at time $`t=1/(M_\beta L)`$ for a sufficiently large constant $`M_\beta`$, and let $`F`$ be its skew. On each group

```math
P_0=I-tF+O(t^2(V_G+K)),\qquad \|F\|\le C(\sqrt{V_G}+\sqrt K).
```

Globally $`P_0-I=O(1/L)`$. Take $`m=\lceil q^{.99}/u\rceil`$. For $`X=xx^\dagger`$ and $`S_\pm=\exp(\pm\mathrm i u X)`$ form the product of the two words

```math
P_0^m S_\pm P_0^{-m} S_\pm^\dagger .
```

Since $`F`$ has only root-to-marker and marker-to-root blocks, the sum of the two conjugates of $`F`$ by $`S_\pm`$ is $`2\cos(u)F`$. The product is

```math
I-2(1-\cos u)mt F+O((mt)^2(V_G+K)).
```

The coefficient is comparable to $`u t_p`$. The remainder is $`O(u^2(t_p V_G+K))`$, since $`q^{.99}/L=o(u^4)`$. Thus the displacement is $`O(u\sqrt{t_p V_G+K})`$. The same expansion with a bounded global skew gives $`O(u)`$ globally.

Use the fixed physical words $`D,P`$ from [repetition with a phase on the root](margin-small.md#repetition-with-a-phase-on-the-root) in place of the powers, replacing $`P_0^m`$ by $`(DP)^m`$ and using its actual inverse. The same construction works for all the group templates since the number of restricted rotations in one local prefix word and its divisors after scaling are uniformly bounded. For fixed small $`\eta\gt 0`$, the physical word $`P`$ has error at most $`\eta j^2`$ and $`D`$ is within $`\eta j^2`$ of the phase word $`D_0`$ of that proof.

For $`j\le1/m`$ we may move every $`D_0`$ to the right in the ideal power at cost $`O(m^2j/L)`$ as $`\|D_0-I\|=O(j)`$. Its power commutes with $`S_\pm`$. Subtract $`I`$ from $`S_\pm`$ inside each conjugation when estimating differences, gaining a factor $`O(u)`$. Thus the substitution cost is $`O(u(m\eta j^2+m^2j/L))=O(uj)`$. For $`j\ge1/m`$ the [spectral projector estimate](margin-small.md#repetition-with-a-phase-on-the-root) gives a projector commuting with $`DP`$ within $`C(\eta j+1/(Lj))`$ of $`X`$. Since $`S_\pm=I+(e^{\pm\mathrm i u}-1)X`$, the physical word differs from identity by $`O(u(\eta j+1/(Lj)))`$. The ideal word differs by $`O(um/L)`$ by subtracting the identity inside the conjugation. Both costs are $`O(uj)`$ since $`m^2/L=o(1)`$. This proof permits leakage between labels in the physical words. It only uses the direct sum in the ideal estimates.

There are $`O_\beta(rm)=O_{\beta,\kappa}(q^{.99}(\ln q)^2)=o(q)`$ calls for all prefix repetitions. The other two terms take $`O_\beta(r(q/\ln q+q^{.50}))=O_\beta(q)`$ calls. Each finite coefficient calculation uses at most $`O_\beta((q+1)(n+1))`$ data labels, reusable between words. The remaining registers may be arbitrarily large and are borrowed. There is one common objective port.

## Combine the estimates on arbitrary inputs

Use the earlier two digit comparisons with a small common total strength $`\kappa`$ for each, distributed equally over their rows including the three grid bases. Use the same $`\kappa`$ for the new $`r`$ rows with $`u=\kappa/r`$. The three comparisons inside any one such row have a common group label and basis. The preceding column estimates and the four-rotation remainder give, on each label, displacement $`O(u\sqrt{W_G^{\rm gain}+K})`$ and remainder $`O(u^2(W_G^{\rm gain}+K))`$ after the linear terms. For the center average this uses the sum of the individual displacement bounds before squaring. The cosine average has a constant number of copies. The product remainders between the three comparisons obey the same bound. The two earlier digit comparisons have exactly these estimates with their own sector weights and row strengths by the [two-column proof](margin-digits.md#keep-both-comparisons-on-the-same-input).

For a unit borrowed input $`\xi`$ let $`h_\xi`$ be the sum of the three average weight quadratic forms, each conjugated back by its row basis before averaging. This includes all the grid sector weights. In particular $`h_\xi\ge cB_{\rm grid}`$. For any unit data vector tensored with $`\xi`$, the ideal product and its adjoint displace this vector by at most $`C\kappa\sqrt{h_\xi+K}`$ by telescoping and Cauchy–Schwarz. Between any two such vectors the remainder costs $`O(\kappa^2(h_\xi+K))`$. For different rows keep the first and last differences from identity on opposite vectors with unitaries between them. For one row apply the per-label remainder inside the direct sum. This proves the estimates without replacing the group weights by their operator norms.

In the signed comparison the linear gain carries the positive factor $`\cos A_*`$. The endpoint action errors cost

```math
O\big(\kappa(\sqrt{\Xi'(h_\xi+K)}+\Xi')\big),\qquad \Xi'=K+E+Y+\lambda .
```

The complementary square completion costs $`O(\kappa^2(h_\xi+\Xi'))`$ as in the [one-level proof](margin-zero.md#keep-the-gain-as-a-quadratic-form). Pay the mixed term with an arbitrarily small fraction of $`\kappa h_\xi`$ and $`O(\kappa\Xi')`$. The small loss in (4) is absorbed by (1) and (2). All physical substitutions together cost $`O(\kappa j)`$ against $`K`$ in concentration, and $`O(\kappa)`$ elsewhere. The added ideal displacements outside concentration cost $`O(\kappa)`$ against fixed slack. Fixing $`\kappa`$ sufficiently small and reserving the fixed conversion factors leaves

```math
c(K+E+Y+h_\xi)-C(\lambda+T\delta^2)                               \tag{5}
```

in the critical comparison for both signs, with a fixed complementary gap. The [conversion to joint error](endpoint-rate.md#convert-the-margin-to-error) uses the infimum over $`\xi`$. All strengths are fixed before choosing the response.

## Stratified groups cover the tail

Take $`k=\lceil q^{2.2}\rceil`$, $`r=\lceil C_0\ln q\rceil`$ for fixed $`C_0\gt 0`$ and $`p`$ the least power of two at least $`L/k`$. Partition the $`L`$ original depths into $`k`$ consecutive bins of lengths differing by at most one. In each row assign the depths of each bin injectively to the $`p`$ labels, then fill every unused slot of that bin with its first depth. A depth may thus occur on several labels. This only increases the nonnegative counts below. Write $`G_{lg}`$ for the depths assigned to label $`g`$ in row $`l`$. Thus each group uses exactly one depth from each bin. In particular the bins have length at most $`p`$, and their positions are the same in every row.

For a nonnegative array $`z`$ on the depths let $`[z]_l`$ have entry $`\sum_{d\in G_{lg}}z_d`$ on label $`g`$, tensored with identity on equal-dimensional remaining factors. Write $`z_{(1)}\ge\cdots\ge z_{(L)}`$ for the decreasing rearrangement. For a sufficiently large fixed $`A`$ put $`s_1=\lceil Ap/r\rceil`$. There are assignments and known real orthogonals $`U_l`$ such that, simultaneously for every $`z`$,

```math
\frac1r\sum_{l=1}^r U_l^T [z]_l U_l
\succeq \frac1{16p}\sum_{j\gt s_1} z_{(j)}\,I .
```

The orthogonals can act on the labels and an arbitrarily large redundant factor alone. In particular, for $`z_d=w_d^2`$ and group averages with divisor $`k`$, the right side is at least

```math
\frac1{32L}\sum_{s_1\lt j\le s_0} w_{(j)}^2\,I
```

for any $`s_0\le L`$, since $`pk\lt 2L`$. For $`s_0\asymp L\ln q/q^2`$ one has $`s_1=o(s_0)`$.

To prove this, set $`t=s_1`$ and choose each bin injection independently and uniformly in every row. Fix a set $`S`$ of $`t`$ depths. For any prescribed $`a=\lfloor t/2\rfloor`$ labels, the chance in one row that all of $`S`$ goes to these labels is at most $`(a/p)^t`$. Within each bin the assignment samples without replacement, and probabilities multiply across bins. Thus the probability that at most $`a`$ labels are hit in one row is at most

```math
\binom pa(a/p)^t\le\exp[-c t\ln r]
```

for large $`q`$, using $`a\le t/2`$ and $`p/t\sim r/A`$. If fewer than $`rt/4`$ distinct pairs of a row and a label are hit, at least half the rows have at most $`a`$ hits. Failure for some $`S`$ has probability at most

```math
\binom Lt 2^r\exp[-c r t\ln r/2]=o(1).
```

Indeed $`\ln(eL/t)=O(\ln q)`$ whereas $`r\ln r/\ln q\to\infty`$. Fix assignments succeeding for every $`S`$.

For each such $`S`$ let $`\Pi_l(S)`$ project onto the labels hit in row $`l`$. The sum $`\mu`$ of their normalized traces is at least $`rt/(4p)\ge A/4`$. Apply the [Haar estimate](margin-zero.md#mixing-the-borrowed-labels) to these possibly different projections. Its moment bounds multiply over the rows with the sum of normalized second moments equal to $`\mu`$ and a common operator norm bound of one. The sum of the conjugated projections differs from $`\mu I`$ by at most $`C(\sqrt\mu+1)`$, with failure probability exponentially small in the register dimension. Choose $`A`$ large enough to make this at most $`\mu/2`$, and enlarge the redundant factor before choosing the orthogonals to cover the finite list of sets. We obtain

```math
\frac1r\sum_l U_l^T \Pi_l(S) U_l\succeq\frac{t}{8p}I
```

for all sets of size $`t`$.

For any larger set $`H`$ split off $`\lfloor |H|/t\rfloor`$ disjoint subsets of size $`t`$. In each row the label counts $`[\mathbf1_H]_l`$ dominate the **sum** of their hit projections, even when different subsets hit the same label. Hence the averaged counts for $`|H|\ge t`$ dominate $`|H|I/(16p)`$. Integrate over $`H=\{d:z_d\gt u\}`$ for $`u\ge0`$. At each height the number of entries above $`u`$ after dropping the largest $`t`$ is $`(|H|-t)_+`$, bounded by $`|H|\mathbf1_{|H|\ge t}`$. This proves the stated simultaneous inequality.

## Finish the worst-case estimate

Let $`J_{\rm new}=q^{21/5}\ln q/L^3`$. In (5) both $`\lambda`$ and $`T\delta^2`$ are $`o(J_{\rm new})`$. If the largest $`s_0`$ masses have total less than $`1/2`$, the first digit comparison gives $`cT_0/(qk_0 L^2)\gg J_{\rm new}`$. If the largest $`s_1`$ masses have total at least $`1/4`$, then (1) gives $`Y\ge c q^2/(L^2s_1)\gtrsim J_{\rm new}`$.

Otherwise at least $`1/4`$ of the mass lies between these ranks. If any group in any row has $`D_G\gt H/(100N^2)`$ then already

```math
Y\ge c q k D_G/L^2\ge c q k H/(100 N^2 L^2)\gg J_{\rm new}
```

by (1), using distinct depths within the group. In the remaining case every group has $`P_G\ge .99`$. Apply stratified coverage to $`w_d^2`$ using $`D_d\ge w_d^2`$. On every borrowed input

```math
h_\xi\ge\frac{cT}{L}\sum_{s_1\lt j\le s_0} w_{(j)}^2
\ge\frac{c'T}{L s_0}\ge c'' J_{\rm new}.
```

The middle inequality is Cauchy–Schwarz. This exhausts the cases and proves the theorem. No case distinction is performed by the circuit.

The remaining ratio of the upper bound to this guarantee is of order $`L/(q^{16/5}\ln q)`$. The [many-split](margin-many.md) and [skew recovery](margin-product.md) obstructions concern specific internal operations. Neither bounds this ratio for a general update.
