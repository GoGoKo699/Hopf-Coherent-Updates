# Comparing marker order with borrowed qubits

[Live threshold](threshold.md) · [Chain estimate](chain.md) · [Initialization](initialization.md)

Fix one known chain of at most $`n`$ markers and an anchor orthogonal to them. Its angles are $`\theta_i=\gamma\rho_i`$, where $`0\le\gamma\le\beta`$ is known and $`\rho_i=\langle m_i|W^TOW|x\rangle`$ is unknown. Put $`x_i=\rho_i^2`$, so $`\sum x_i\le1`$.

**Claim.** For fixed positive cutoffs and fixed simulation error, the [chain approximation](chain.md#relative-eigenangles-without-commutation) uses a bounded number of controlled objective calls independently of $`n`$. Every auxiliary qubit can start in an arbitrary state. The approximation is in operator norm on the whole space. Known unitaries, including large marker-controlled operations, are allowed by this [query model](initialization.md). The proof gives no native gate budget.

The difficulty is that the correction contains $`\operatorname{sgn}(i-j)`$ for unknown weighted positions. A product of Pauli operators reads this sign if each label occurs twice. We generate the extra occurrences from the response and enforce equality by averaging **generators**. All the averages below are deterministic sums implemented by product formulas.

## Columns and their products

Say a skew generator is available if its exponential at any fixed real time can be simulated to any fixed positive accuracy with such a call bound. Available uniformly bounded generators are closed under fixed real linear combinations and commutators. For $`[A,B]=AB-BA`$ use the product formula for sums and the commutator identity

```math
\begin{aligned}
&e^{tA}e^{tB}e^{-tA}e^{-tB}\\
&=I+t^2[A,B]+O(t^3).
\end{aligned}
```

At $`t=\sqrt{T/k}`$, repeating $`k`$ times costs $`O_T(k^{-1/2})`$ in error for bounded generators and positive $`T`$. Reverse the order for the opposite sign. The power-series remainders depend only on norm bounds. Use actual adjoints and telescope the implementation errors.

Let $`a`$ denote a unit anchor, and let $`U_i`$ be arbitrary known unitaries on borrowed qubits. Define the column and its skew generator

```math
\begin{aligned}
C_U&=\sum_i\rho_i|m_i\rangle\otimes U_i,\\
K_a(C)&=C\langle a|-|a\rangle C^\dagger .
\end{aligned}
```

Anchor maps include identity on the borrowed registers. The column norm is at most one. The [four conjugates](initialization.md#four-conjugates-per-group) isolate the off-diagonal block between the root and the chain. A separate borrowed control with Pauli eigenvalue $`\zeta=\pm1`$ introduces a factor $`\zeta`$ in the Hamiltonian. Phase $`\mathrm i\zeta`$ on the markers removes that sign in both sectors. This supplies $`K_x(C_I)`$ up to sign, where $`C_I`$ has identity tags. Keep the control disjoint from the tags. Known conjugations move the root to $`a`$ while fixing the markers, then apply $`U_i`$ on marker $`i`$.

Use a second anchor $`b`$ orthogonal to $`a`$ and to the markers. For a map $`L`$ write $`B_{ba}(L)=|b\rangle L\langle a|-|a\rangle L^\dagger\langle b|`$. Direct multiplication gives

```math
\begin{aligned}
L_U&=C_I^\dagger C_U=\sum_i x_i U_i,\\
[K_a(C_U),K_b(C_I)]&=B_{ba}(L_U),\\
[K_b(C),B_{ba}(L_U)]&=K_a(CL_U).
\end{aligned}
```

Swap anchors and repeat to append any fixed number of factors on the right. Closing two columns by $`[K_a(D'),K_a(C)]`$ gives marker block $`CD'^\dagger-D'C^\dagger`$ and anchor block $`C^\dagger D'-D'^\dagger C`$.

For a product of tags with two endpoints and $`k`$ internal positions use $`C=C_{U_0}L_{U_1}\cdots L_{U_k}`$ and $`D'=C_{U_{k+1}^\dagger}`$, taking the last adjoints label by label. In block $`i,j`$ of $`CD'^\dagger`$, the ordered tag product has weight

```math
\rho_i\rho_j x_{l_1}\cdots x_{l_k}
```

summed over all internal labels $`l_1,\ldots,l_k`$. There is no factor equal to the number of labels, since each internal weight sums to at most one. A single column uses one endpoint and needs no closing commutator.

## Matching labels without a clean register

For each required equality use its own bank of $`d`$ rows of borrowed qubits indexed by markers. For row $`s`$ attach the following tag to both positions, evaluated at their respective labels.

```math
T_{i,s}=X_{s,i}\prod_{t\lt s,\,k\lt i} Z_{t,k}.
```

Same-row tags commute and square to identity. If $`i=j`$ the average of $`T_{i,s}T_{j,s}`$ over $`s`$ is identity. Otherwise the products for two distinct rows anticommute, since exactly one of the two strict cross comparisons holds. Squaring the average gives $`I/d`$, hence its norm is $`1/\sqrt d`$.

Use independent row indices for separate equalities. On another bank take $`P_i=X_i`$ and $`Q_j=\prod_{k\gt j}Z_k`$. Then

```math
\begin{aligned}
P_iQ_jP_iQ_j&=\chi_{ij}I,\\
Q_iP_jQ_iP_j&=\chi_{ji}I,\\
\chi_{ij}&=(-1)^{[i\gt j]}.
\end{aligned}
```

Use $`(\chi_{ji}-\chi_{ij})/2`$ for $`\operatorname{sgn}(i-j)`$, including coincident labels. Both products use the same label order $`i,j,i,j`$. Equality tags commute with the order bank. At a position with several tests take the product of its tags on disjoint banks.

**Joint error.** In each product, matched terms are real scalars times identity. A failed equality reduces the averaged norm to at most $`1/\sqrt d`$. Before skew symmetrization the error blocks are bounded by $`|\rho_i\rho_j|/\sqrt d`$. The norm of the matrix of block norms bounds the operator norm by the triangle inequality on each row. The dominating rank-one matrix has norm at most $`1/\sqrt d`$. Taking the skew difference costs at most $`2/\sqrt d`$. A single column has the corresponding bound from $`\sum x_i\le1`$.

**The anchor also returns.** Closing the endpoints at a common index in the anchor block produces cyclic permutations of products and their adjoints. Matched scalar products are unchanged under cyclic permutation and cancel. For failed matches one must check the average again. Each equality bank still contains exactly two commuting same-row tags, so a cyclic permutation leaves that bank's product unchanged. The order bank is independent of the row choices and has norm one. The unmatched anchor residue is therefore at most $`2\sum x_i/\sqrt d`$. This argument holds with arbitrary input on every bank, including entanglement with the data or a reference.

## Realizing the correction coefficients

Use the [cutoffs and continuous extensions](chain.md#relative-eigenangles-without-commutation). Then $`g=\gamma\sqrt{\sum x_i}`$, and $`t_i,r_i`$ are $`\rho_i`$ times continuous functions of $`x_i,\gamma,g`$. Each of $`R,s,\|t\|^2`$ is a sum of terms $`x_i F(x_i,\gamma,g)`$ with continuous $`F`$. Replacing $`F`$ by a polynomial with uniform error $`e`$ on the compact box costs at most $`e\sum x_i\le e`$. This reduces the sums to finitely many moments $`\sum_i x_i^k`$ for $`k\ge1`$ and known parameters. Approximate the outer continuous functions on slightly enlarged compact boxes, extending by clamping to their domains. Uniform continuity controls the combined error.

A moment uses $`k`$ internal positions tied to one another. Additional powers of a label's $`x_i`$ use internal positions tied to that label. Thus a polynomial coefficient of a column or a marker block is available term by term. Keep the leading factors $`\rho_i`$ or $`\rho_i\rho_j`$ outside each polynomial approximation for the dimension-free bound above.

For the [ordered correction](chain.md#an-ordered-correction), put $`d_i=\eta_i r_i`$ and $`\nu=c/\sin R`$ on its active set. The term proportional to $`rr^T`$ cancels. Expanding gives

```math
\begin{aligned}
V&=\sum_{i,j}\operatorname{sgn}(i-j)(A_{ij}+B_{ij}),\\
A_{ij}&=d_i d_j e_i e_j^T,\\
B_{ij}&=\nu\,y_i d_j(r e_j^T-e_jr^T).
\end{aligned}
```

- For the direct term, the positions $`i,j,i,j`$ supply $`\rho_i^3\rho_j^3`$ with two internal positions. Use half the skew difference since the signed direct sum is already skew.
- For the first half of the cross term with free endpoint $`k`$, use $`k,i,j,i,j`$ with the comparator on its last four positions. This supplies $`\rho_k\rho_i^4\rho_j^3`$. The desired factors are $`\rho_k x_i\rho_j`$ times a continuous coefficient, summed over $`i`$. Take the full skew difference.

Both products supply an extra $`x_i x_j`$. Divide it out of the coefficient beforehand. Indeed $`p_i\le\beta^2x_i/[4 z(g_0)\cos^2(\beta/2)]`$. Both cutoffs vanish on fixed neighborhoods of the axes, so the divided coefficients extend continuously by zero. Polynomial approximation therefore works uniformly even for arbitrarily weak responses.

For $`q=\sqrt{1+\|t\|^2}`$ we have $`D=I-tt^T/[q(1+q)]`$. Since $`E`$ is skew,

```math
DED=E-\frac{tt^TE+Ett^T}{q(1+q)} .
```

Left multiplication by $`tt^T`$ converts the old first endpoint into an internal position by supplying another $`\rho_i`$ and adds a new endpoint. For a transpose, reverse the product and adjoint its tags first. Taking the skew difference of the left contraction supplies both terms. This realizes $`Y=-zDED/(1+z^2)`$ including the continuous scalar factors.

## Exponentiating without initialized work

The column construction supplies $`\log H=(\arctan\|t\|/\|t\|)T`$, with scalar limit one. For $`C(Y)`$ use

```math
\log C(Y)=2\sum_{j\ge0}\frac{Y^{2j+1}}{2j+1}.
```

The norm bound $`\|Y\|\lt0.005`$ gives a uniform finite truncation at each tolerance. In the small-$`g`$ interpolation, scale $`\log H`$ and $`Y`$ first, then evaluate the powers of the scaled $`Y`$.

Take three disjoint copies of the marker subspace inside the data space, with arbitrary input in each. Extend the notation $`B_{ba}(L)`$ to the skew map from copy $`a`$ to copy $`b`$. The bridges $`B_{ba}(I)`$ are known. If $`Y_a`$ is $`Y`$ supported on copy $`a`$, then for distinct copies

```math
\begin{aligned}
[B_{ba}(I),Y_a]&=B_{ba}(Y),\\
[B_{cb}(Y),B_{ba}(Y^k)]&=B_{ca}(Y^{k+1}).
\end{aligned}
```

Move a supported generator by known swaps. Alternating the two destinations produces any required odd power as a bridge. For odd $`k`$, the bracket $`[B_{ba}(Y^k),B_{ba}(I)]/2`$ gives $`Y^k`$ at $`a`$ and $`-Y^k`$ at $`b`$.

Average conjugations by the equality tags on copy $`b`$ alone. Its real skew matrix has zero diagonal. Each off-diagonal block is suppressed by $`1/\sqrt d`$, so the residue has norm at most

```math
\|Y^k\|_{\rm F}/\sqrt d
\le\|Y\|_{\rm F}\|Y\|^{k-1}/\sqrt d.
```

The Frobenius estimate is on the ideal real matrix before adjoining the borrowed identity. Approximation errors are charged separately in joint operator norm. There is room since $`3(n+1)\le2^n`$ for $`n\ge4`$. At smaller sizes simulate each single-marker update directly by the four conjugates and its known anchor.

First choose truncations and polynomial degrees. Then take $`d`$ large enough for the finite sum of absolute coefficients and choose the product-formula tolerances, telescoping errors through the fixed expression. These choices do not depend on the number of markers or the unknown reflection. The [tree argument](threshold.md#from-one-chain-to-the-full-tree) combines the simulated groups.

[Finite checks of the borrowed operations](../verification/verify_order.py) include the anchor block and the second copy.
