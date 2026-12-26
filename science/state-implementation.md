# Implementing the first column without knowing its profile

[State theorem](state.md) · [Chain bound](state-chain.md) · [Averaging](state-average.md) · [Tree proof](state-tree.md)

All quantities depending on the response below are **coefficients to be realized**. A circuit is chosen from the old tree, depth and accuracy alone. A marker-dependent normalization or a comparison conditioned on a hidden large coordinate could otherwise act as an extra oracle.

## The required row

Use the [chain notation](state-chain.md), $`m=s/h`$, and allow a known matrix $`k_{ij}=V_i\cdot W_j`$ where the real vectors have uniformly bounded norms. Put $`a_j'=t_j g_j`$ and let the scalar star be

```math
d_i=a_0 w_i+\tau g_i\sum_j a_j' k_{ij},\qquad
 A=ad^T-da^T .
```

Here $`0\le\tau\le1`$ and $`k`$ may vanish. The [tree proof](state-tree.md) chooses these data. For any fixed $`\epsilon_0\gt 0`$ and sufficiently large integer $`r`$, a circuit with $`O_{\epsilon_0}(r)`$ calls, arbitrary finite borrowed space and zero initialized helpers has form

```math
e^A\otimes I+Z+R,\qquad
 \|Z\|\le C\sqrt{m/r},\qquad
 \|R\|\le C m/r+\epsilon_0 m K .
```

Every data block of $`Z`$ is real skew on borrowed work. Constants can depend on $`\beta,\kappa,\epsilon_0`$ and a fixed positive lower bound on the group's top probability. The estimates hold on the full joint space.

## Available polynomials

Here $`g_i=\sqrt h\,\sqrt{p_{\rm top}}\rho_i`$ with known $`p_{\rm top}\gt 0`$ and unknown response coordinates $`\rho_i`$. By [column compression](endpoint-words.md#internal-sums-as-compressed-columns), one can use endpoint blocks $`g_i U_i`$ followed on the right by fixed products of internal sums $`\sum_j z_j T_j`$, then add a fixed number of such expressions. The tags are arbitrary known contractions on borrowed registers, with bounded constants handled by normalization. The [tagged moment identity](endpoint-chain.md#internal-moments-with-arbitrary-tags) allows $`\sum z_j^k T_j`$ for each fixed integer $`k\ge1`$. In particular all scalar polynomials in such moments are available inside a column.

Use real Clifford matrices as in the [averaging lemma](state-average.md#two-clifford-examples). A product $`\Gamma(V_i)\sum_j z_j q(z_j)\Gamma(W_j)`$ gives the required inner product plus a real skew remainder for any fixed polynomial $`q`$. With coordinate vectors on both sides we implement any coefficient $`f(z_i)=f(0)+z_i q(z_i)`$ after factoring out $`g_i`$, up to the same type of remainder. These products will only be **added** or multiplied by scalars. We must approximate in operator norm any internal expression intended to be a single Clifford vector before taking this last product.

## Approximate the scalar functions

After dividing out $`g_i`$ symbolically, each implemented coefficient will differ from $`d_i/g_i`$ times identity plus a bounded real skew block by at most $`\epsilon_1\sqrt{s}\,K`$ in operator norm, for any fixed $`\epsilon_1\gt 0`$. Use the continuous coefficient at $`g_i=0`$. We give local and global approximations, then join them by a scalar polynomial.

Use the monitor

```math
H=1-m+\left(\sum z_i^2-u_*^2\right)^2+\sum z_i^2(z_i-u_*)^2 .
```

It satisfies $`H\le C K`$ globally and $`K\le C H`$ for small $`H`$. Indeed along any sequence with $`H\to0`$ the squared mass away from any neighborhood of $`u_*`$ tends to zero. The total square sum tends to $`u_*^2`$, so for a sufficiently small neighborhood exactly one index lies there eventually. Its squared deviation and the remaining square sum are then controlled by the last term of $`H`$. The converse follows by separating a largest index.

Locally, as $`K\to0`$, one position $`b_*`$ approaches $`u_*`$ and all other $`z_i`$ approach zero. On these neighborhoods each of

```math
p(z),\quad d(z),\quad y(z)=p(z)\min(1,p(z)/\kappa),\quad
 y(z)^3,\quad z\,f(z),\quad f(z)=\tan\sqrt z/\sqrt z
```

is smooth, with $`f(0)=1`$. Choose $`\kappa\lt p(u_*)/2`$. For each vanishing function in this list approximate its sum by the sum of a polynomial matching through second derivatives at $`0,u_*`$. The total error is $`O(K^{3/2})`$ because $`\sum' z_i^3\le(\sum' z_i^2)^{3/2}`$. The same holds with arbitrary contraction tags. Moment values differ from their limits by $`O(\sqrt K)`$, since a sum of a function $`l`$ vanishing at zero has limit $`l(u_*)+l'(0)(h-u_*)`$. Thus $`a_0 M`$ and $`2c a_0`$ admit polynomial approximations with error $`O(K^{3/2})`$ by second-order Taylor expansion about the limiting moments. The ratios are smooth there. Interpolate $`f-1`$ through second derivatives at $`0,u_*`$ and add back one. Use this endpoint polynomial for $`f`$ in $`a_0 M f(z_i)`$ and use the tagged sum for $`a_j'=z_j f(z_j)`$ in the comparison term. In each case the error in the scalar part is $`O(K^{3/2})`$ and the remainder from the Clifford product is skew.

## Order near the maximum

The remaining coefficient, up to the scalar $`2c a_0`$, is the $`i`$th coordinate of the Clifford vector

```math
D_{\rm ord}=\sum_i \ell(z_i)\Gamma_i\sum_j y(z_j)\operatorname{sgn}(j-i),\qquad
 \ell(z)=f(z)\min(1,p(z)/\kappa).
```

We implement this vector to $`O(K^{3/2})`$ in operator norm. Multiply it on the left at the endpoint by $`\Gamma_i`$ to read the coefficient plus a skew block.

Let $`\chi`$ be a polynomial vanishing to order four at zero with $`\chi-1`$ vanishing to order four at $`u_*`$. Then

```math
\mathcal S(U)=\sum_i\chi(z_i)U_i=U_{b_*}+O(K^2)
```

for arbitrary bounded tags. For each $`j`$ let $`D_j^\pm`$ be diagonal sign transformations on Clifford coordinates with entries $`\operatorname{sgn}(j-i)`$ at $`i\ne j`$ and $`\pm1`$ at $`i=j`$. They act by conjugation on Clifford vectors using known products $`U_j^\pm`$ of Pauli $`Z_i`$ on exactly the flipped positions. Write $`D_j`$ for their average action. Apply $`D_{b_*}`$ up to $`O(K^2)`$ to bounded vectors by using $`\mathcal S(U^\pm)`$ and their transposes in the two conjugations. No location is extracted.

First include all pairs $`j=b_*`$ by applying this action to $`\sum_i\ell(z_i)\Gamma_i`$ and multiplying by the scalar $`\sum_j\chi(z_j)y(z_j)`$. Next include all pairs $`i=b_*`$ by multiplying $`\sum_i\chi(z_i)\ell(z_i)\Gamma_i`$ by

```math
-\tfrac12\left\{\sum_j z_j\Gamma_j,\,
 D_{b_*}\left(\sum_j \frac{y(z_j)}{z_j}\Gamma_j\right)\right\}.
```

Here $`\{X,Y\}=XY+YX`$ and $`y(z)/z`$ vanishes at zero. The Clifford anticommutator gives exactly the desired scalar before approximation. Every function in these internal sums vanishes at zero and is smooth near the two interpolation points, so the polynomial replacements cost $`O(K^{3/2})`$. The omitted pairs, with both indices weak, have norm at most $`C(\sum' z_i^2)^{1/2}\sum' z_i^2`$ by the Clifford norm identity. This proves the local claim.

## A uniform approximation elsewhere

Globally, sums of continuous functions $`z q(z)`$ are uniformly approximable with error $`\eta s`$ for arbitrary fixed $`\eta\gt 0`$ by approximating $`q`$ uniformly. The same holds with contraction tags. For the scalar compositions note that $`D=O(T^3)`$, so $`M`$ extends continuously to $`T=0`$, with value two, and $`a_0`$ tends to one. Approximate $`a_0 M-2`$ to error $`\eta\sqrt s`$ by $`s`$ times a polynomial in the moments and $`s`$. Indeed this function is $`O(s)`$, so one can first divide by $`\max(s,\zeta)`$ for a sufficiently small fixed $`\zeta`$, then use polynomial approximation on the compact closure of the moment range and substitute moment approximations to sufficiently high fixed accuracy. Approximate $`2c a_0`$ uniformly. Use $`f(z)=1+z q(z)`$ with continuous $`q`$ for the endpoint and the preceding tagged approximation for the comparison. All errors are at most $`C\eta\sqrt s`$ after factoring out $`g_i`$.

For order, approximate $`L_0=\sum_i\ell(z_i)\Gamma_i`$ by tagged moments as $`\ell(z)/z`$ extends continuously. We require $`\sum_j y(z_j)D_j(L_0)`$. Since $`y(z)/z^2`$ also extends continuously, take a polynomial $`Q`$ approximating this quotient. For each choice of sign use

```math
\frac1d\sum_{\alpha=1}^d
 \left(\sum_j z_j Q(z_j)U_j^\pm T_{j,\alpha}\right)L_0
 \left(\sum_k z_k T_{k,\alpha}(U_k^\pm)^T\right)
```

with the [equality tags](order.md#matching-labels-without-a-clean-register) on an independent bank. Equal indices give the intended conjugations. Unequal indices cost $`O(s^3/\sqrt d)`$ in operator norm by summing absolute coefficients and using $`\|L_0\|\le C s`$. Choose $`d`$ a large fixed constant and take the average over signs. This gives the required uniform approximation to the vector and hence to its endpoint product, including all borrowed inputs.

## Join the rows and implement the rotation

Replace the local coefficient column $`B`$ (before the $`g_i`$ factor) by $`2I+(1-(1-m)^3)(B-2I)`$ so its deviation from $`2I`$ is $`O(s)`$ globally. This changes the local estimate by $`O(K^3)`$. Both columns now differ from $`2I`$ by $`O(s)`$ in full norm at small $`s`$. Take a continuous switch of $`H`$ equal to one for $`H\le t`$ and zero for $`H\ge2t`$. Choose $`t`$ small enough that the local bound meets half the desired tolerance throughout $`H\le2t`$. On $`H\ge t`$, $`K`$ is bounded below, so choose the global accuracy next. Replace the switch by a polynomial with error at most $`\eta' H`$ by approximating the switch minus one divided by $`H`$. Its extra cost is $`O(\eta' s K)`$ with constants fixed before $`\eta'`$ is chosen. This proves the row statement. All degrees, numbers of factors and normalization constants are independent of depth and response.

Restoring $`g_i`$ gives an operator error at most $`\epsilon_1 s K`$ for the column, by summing squared block norms. Skew completion with the anchor gives the same error for the generator. For the ideal row with this error removed, use [averaging](state-average.md#product-estimate) with $`b_a=1`$, $`b_i=|g_i|/\sqrt{s}`$, $`\sigma=C\sqrt{s}`$ and scalar generator $`A`$. At $`s=0`$ the column is zero. The chosen orthogonals are known gates acting on arbitrary borrowed work. Exponentiating each row for time $`1/r`$ and telescoping the removed error costs at most $`\epsilon_1 s K`$ in total.

For completeness, let the actual polynomial column be $`C_0`$ and the active part of the prepared isometry be $`Z_0=C_0/\alpha`$ with fixed normalization $`\alpha`$. Use the [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) with sine $`\alpha/(4r)\le1/4`$ and positive cosine. The expansion there gives the linear term $`-(C_0a^T-aC_0^\dagger)/r`$ and error at most $`24(1-\cos\theta)\|Z_0\|^2=O(m/r^2)`$. The same bound covers replacing the linear expression by the exponential. Each physical [restricted rotation](endpoint-words.md#restrict-the-response-to-a-set-of-markers) inside the preparing word can be chosen within $`\eta''m(1-m)`$ at constant cost. Subtract identity from the conjugated middle rotation before comparing the two preparing words. This supplies a factor $`O(1/r)`$ in the substitution error. Summing over rows and taking $`\epsilon_1,\eta''`$ sufficiently small proves the claim since $`1-m\le K`$. A fixed expression uses $`O(n+1)`$ data labels, available for all sufficiently large $`n`$. The enlarged borrowed space is finite and has no prescribed input.
