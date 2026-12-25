# Predict many prefix radii in one column

[Cosine comparison](margin-cosine.md) · [Internal sums](endpoint-words.md#internal-sums-as-compressed-columns) · [One unknown split](margin-variable.md)

The real contribution on the path to the exceptional marker is proportional to $`\sin A_d\cos C_d`$ at depth $`d`$. Here we compute the vector of $`\sin A_d`$ for many chosen depths. The centers $`C_d`$ still require separate control.

## Statement

Use the [zero-helper starting estimates](margin-small.md#starting-estimates) with fixed $`0\lt \beta\le 1/8`$, $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. For sufficiently large $`L`$, fix $`1\le k\le 2q^{2.2}`$ and a list of at most $`k`$ depths $`d_j`$ known to the circuit. Write $`c_d(i)`$ for the length-$`d`$ prefix of marker $`i`$. Include the index $`j`$ in each coordinate $`z=(j,c)`$ for a prefix $`c`$ at depth $`d_j`$. Missing slots have zero weight. With $`h`$ the exceptional marker, let

```math
g_i=\frac1{\sqrt k}\sum_j e_{j,c_{d_j}(i)},\qquad
A_{d_j}=\sum_{i:c_{d_j}(i)=c_{d_j}(h)}\alpha_i,\qquad
p=\frac1{\sqrt k}\sum_j \sin A_{d_j}\,e_{j,c_{d_j}(h)}.
```

All sums over $`j`$ use the listed depths only. Write $`\Gamma`$ for real symmetric Clifford generators on a full real exterior algebra, linear on vectors.

**Claim.** With ideal restricted rotations on the physical high-path list $`\widehat u`$, a unitary has an internal block $`P/R`$ on the entire borrowed register, where the divisor $`1\le R\le L^{.12}`$ is known. In concentration,

```math
\|P-\Gamma(p)\|\le C_\beta\big(L^{.12}K+L^{-1}q^{-5}\big).
```

The Clifford operator acts as identity on extra factors. The block construction uses $`O_\beta(q/\ln q)`$ restricted rotations and zero initialized helpers. On every response $`\|P\|\le R`$. All templates and divisors can be common for lists of the same slot count. Physical replacement of the rotations is charged by the enclosing circuit.

## Three commuting Clifford representations

Use three copies $`\Gamma_1,\Gamma_2,\Gamma_3`$ on separate factors, with $`\Gamma_2=\Gamma`$ the intended output representation. Write $`E_{lz}=\Gamma_l(e_z)`$. Within a copy, generators at distinct coordinates anticommute and each generator squares to identity. Operators from different copies commute. Consequently the products $`E_{1z}E_{2z}E_{3z}`$ are another family of symmetric anticommuting involutions.

Let $`a`$ be the projection of $`\sum_i\alpha_i g_i`$ onto the coordinates on the path to $`h`$. Its nonzero entries are $`A_{d_j}/\sqrt k`$, and $`\|a\|\le\sum_i\alpha_i\le1.6`$ in concentration. Put

```math
Y_l=\Gamma_l(a),\qquad H=\sum_z a_z E_{1z}E_{2z}E_{3z},\qquad
X=\tfrac12(Y_1H+HY_1)=\sum_z a_z^2 E_{2z}E_{3z}.
```

The last equality follows by taking the anticommutator in the first copy. Both input families have operator norm equal to the Euclidean norm of their coefficients.

Each $`Y_l`$ and $`H`$ is available as an internal factor with fixed divisor and $`O_\beta(K)`$ error before division. First apply the [Hermite weights](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) to the physical squared list with the corresponding Clifford tags for $`g_i`$. For a candidate marker use the diagonal orthogonal that is $`+1`$ on its path and $`-1`$ elsewhere. Conjugation by the exterior lift acts by those signs on the generators. For the triple products conjugate in the first copy only. Average this conjugate with the original sum to project onto the path. Replace each lift separately by the polynomial selector on all candidate lifts. The selector and weight errors are $`O_\beta(K)`$, and all products have bounded length and bounded factors. This also gives $`X`$ at fixed cost. Choose a common fixed $`B\ge 1`$ so that the available blocks $`\widetilde X,\widetilde Y_l`$ and the exact comparison matrices $`X/B,Y_l/B`$ in concentration are contractions. Their corresponding differences have norms $`O_\beta(K)`$.

## Generate all odd powers

For $`\mathcal D(Z)=(XZ+ZX)/2`$ the two Clifford relations give

```math
\mathcal D(E_{2z})=a_z^2 E_{3z},\qquad
\mathcal D(E_{3z})=a_z^2 E_{2z}.
```

Only the term at the same coordinate survives. Write $`l(m)=2`$ for even $`m`$ and $`l(m)=3`$ for odd $`m`$. Then

```math
\mathcal D^m(Y_{l(m)})=\sum_z a_z^{2m+1}E_{2z}.
```

With $`M=\lceil .52 q/\ln q\rceil`$ use

```math
P_* =\sum_{m=0}^M \frac{(-k)^m}{(2m+1)!}\mathcal D^m(Y_{l(m)}).
```

Each path entry is the sine Taylor polynomial at $`A_{d_j}`$ divided by $`\sqrt k`$. The Euclidean error, hence the operator error, is at most $`1.6^{2M+3}/(2M+3)!`$. Its logarithm is at most $`-(1.04+o(1))q`$, yielding $`O(L^{-1}q^{-5})`$.

## Two sequences of powers suffice

Left and right multiplication by $`X`$ commute. Thus the summands in $`P_*`$ expand as

```math
P_* =\sum_{r+s\le M} c_{rs}(X/B)^r(Y_{l(r+s)}/B)(X/B)^s,
\qquad
c_{rs}=\frac{(-k)^{r+s} B^{r+s+1}}{(2r+2s+1)!}\,2^{-r-s}\binom{r+s}{r}.
```

Take $`S=\sum_{r+s\le M}|c_{rs}|=\sum_{m=0}^M k^m B^{m+1}/(2m+1)!`$. Replacing $`k`$ by $`2q^{2.2}`$ gives an upper bound with increasing terms up to $`M`$ for large $`q`$. By the factorial bound,

```math
\ln S\le M(2.2\ln q-2\ln M+O_\beta(1))+O(\ln q)
=(.104+o(1))q.
```

In particular every fixed polynomial in $`M`$ times $`S`$ is eventually below $`L^{.12}`$.

Split the coefficient matrix into two matrices for the two parities of $`r+s`$, filling missing entries with zero. For each parity build the following product using [compressed columns](endpoint-words.md#internal-sums-as-compressed-columns).

1. On a continuing data label apply $`\widetilde X`$ successively $`M`$ times. Just after power $`s`$, including $`s=0`$, split amplitude $`1/\sqrt{M+1-s}`$ of the current success component to a fresh label indexed by $`s`$. Continue with its orthogonal complement. The selected blocks are $`\widetilde X^s/\sqrt{M+1}`$.
2. Apply $`\widetilde Y_l`$ separately on each of these $`M+1`$ labels, taking $`l=2`$ for the even part and $`l=3`$ for the odd part. Route the successes through the corresponding coefficient matrix divided by $`S`$. Its operator norm is at most one by the sum of absolute entries, so a known orthogonal dilation suffices.
3. Use the adjoint of a fresh copy of the first column on the resulting labels indexed by $`r`$. Its selected row consists of $`(\widetilde X^\dagger)^r/\sqrt{M+1}`$.

All failure labels are disjoint from future active labels. For the last row use fresh unused inputs outside the selected labels so that its other entries do not contribute to this block. Each step uses $`O_\beta(M+1)`$ rotations, counted individually. Known routing and tags may depend on an outer borrowed label. The copies occupy $`O_\beta((M+1)(n+1))`$ data labels and fit at large depth. Each selected label carries the whole borrowed space. Only a block of a unitary is specified, with no assumption on the actual data input.

Average the two parity products. The result is $`P/R`$ for $`R=2(M+1)S`$, with $`P`$ the displayed expansion using the available blocks and the adjoint powers on the left. Since $`X`$ is symmetric, telescoping the contractions gives $`\|P-P_*\|\le C_\beta(M+1)S K`$. This proves the claim.
