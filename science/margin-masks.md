# Limits of suppressing earlier prefixes with matrix tags

[Digit comparison](margin-digits.md#two-comparisons-in-a-group) · [Stratified construction](margin-strata.md) · [Improvement bounds](endpoint-margin.md)

The digit construction uses a small number of fixed functions of a prefix, each multiplied by an internal factor that can depend on the exceptional address. Can replacing the scalar functions by noncommuting matrices suppress all earlier path prefixes while keeping a large response on each sibling? The answer below applies even when the internal factors are supplied for free and can change with the target depth. It allows errors measured on average in normalized trace norm.

## The matrix requirement

Use $`k`$ successive binary choices, with $`h`$ uniform on the addresses $`\{0,1\}^k`$. Write $`h_j`$ for the prefix through choice $`j`$ and $`\bar h_j`$ for that prefix with its last bit flipped. One can embed these choices at any $`k`$ selected depths with the intervening bits fixed. All statements below concern this complete binary subtree.

For each prefix $`c`$ of length $`j`$ take a fixed contraction $`A_{j,c}:\mathbb C^{rB}\to\mathbb C^B`$. For each full address and each target $`d`$ take any contraction $`P_{h,d}:\mathbb C^B\to\mathbb C^{rB}`$. Here $`B`$ can be arbitrarily large. The output on a prefix is

```math
X_{j,c}(h,d)=A_{j,c}P_{h,d}.
```

In particular a sum of $`r`$ products of a fixed marker tag with an arbitrary internal matrix has this form by concatenating the first factors and stacking the second. If the individual factors are contractions, divide each stack by $`\sqrt r`$ and restore the common factor $`r`$ in the divisor. More generally all scales in the bound must be measured **after** normalizing the two stacks.

Use $`|X|_s^s=B^{-1}\operatorname{Tr}((X^\dagger X)^{s/2})`$ for $`s=1,2`$. For $`0\lt \delta\le1`$ let $`\gamma`$ be the mean fraction of singular values at least $`\delta`$ in $`X_{d,\bar h_d}(h,d)`$, averaged over $`h`$ and uniformly over $`1\le d\le k`$. Put

```math
D=r\ln(1+k/(r\delta^2)),\qquad
E_s=\frac{2}{k(k-1)}\sum_{j\lt d}\mathbb E_h |X_{j,h_j}(h,d)|_s^s.
```

**Theorem.** If $`k\ge2`$ and $`\gamma k\ln2\ge 2D`$, then

```math
\boxed{ E_s\ \ge\ \frac{(\ln2)^2}{2D}\,\delta^s\gamma^2,\qquad s=1,2 .}
```

In particular take $`L=\lceil\log_2(n+2)\rceil`$, $`L^a\le k\le L`$ for any fixed $`a\gt 0`$, $`r=O(\ln L)`$, $`\delta\ge L^{-b}`$ for fixed $`b\gt 0`$, and $`\gamma\ge(\ln L)^{-c}`$ for fixed $`c\ge0`$. Then $`E_1/\delta`$ and $`E_2/\delta^2`$ are both at least a constant times $`(\ln L)^{-2-2c}`$. Thus the relative leakage on earlier path prefixes cannot be bounded by $`L^{-\eta}`$ for any fixed $`\eta\gt 0`$, even on average. Alternatively, for fixed positive $`\gamma`$ and polynomially small relative leakage, the bound forces growth of the normalized divisor.

For exact suppression there is a separate rank bound $`\gamma k\le r`$ at every positive threshold. Along each path, flip bit $`d`$ of $`h`$ to obtain $`h^{(d)}`$. Then $`P_{h^{(d)},d}`$ has image in the common kernel of all earlier tags $`A_{j,h_j}`$. Appending $`A_{d,h_d}`$ to their vertical stack increases rank by at least $`\operatorname{rank}(A_{d,h_d}P_{h^{(d)},d})`$, by rank-nullity on that kernel. Sum the increments, bounded by $`rB`$, and average over uniform $`h`$ to obtain the bound.

The whole product matters. If one tests only its Hermitian part, use $`r=1`$ and a distinct Hermitian Clifford generator $`\Gamma_{j,c}`$ for each prefix. Set $`A_{j,c}=\Gamma_{j,c}`$ and $`P_{h,d}=\Gamma_{d,\bar h_d}`$. Earlier products are skew-Hermitian by anticommutation and the sibling product is the identity.

## Randomly retain levels

For $`\tau\gt 0`$ write

```math
F_\tau(X)=\frac1B\ln\det(I+X^\dagger X/\tau),
\quad H=\sum_d\mathbb E_h F_\tau(X_{d,\bar h_d}(h,d)),\quad
W=\sum_{j\lt d}\mathbb E_h F_\tau(X_{j,h_j}(h,d)).
```

For any $`0\lt \rho\le1`$ we claim

```math
\rho H\le r\ln(1+\rho k/(r\tau))+\rho^2 W .                       \tag{1}
```

A level is retained independently with probability $`\rho`$. Along a path $`h`$, start with $`\tau I_{rB}`$ and add $`A_{d,h_d}^\dagger A_{d,h_d}`$ at each retained $`d`$. Let $`G`$ be the positive matrix just before one such addition and $`A=A_{d,h_d}`$. For any contraction $`P:\mathbb C^B\to\mathbb C^{rB}`$ put

```math
S=\sum_{j\lt d\ {\rm retained}} P^\dagger A_{j,h_j}^\dagger A_{j,h_j}P .
```

Then $`P^\dagger GP\preceq \tau I_B+S`$, so $`G^{1/2}P(\tau I_B+S)^{-1/2}`$ is a contraction. Multiplying by its adjoint in reverse order also gives a contraction, implying $`G^{-1}\succeq P(\tau I_B+S)^{-1}P^\dagger`$. Consequently the increment in the log determinant satisfies

```math
\begin{aligned}
\ln\det(G+A^\dagger A)-\ln\det G
&=\ln\det(I_B+AG^{-1}A^\dagger)\\
&\ge \ln\det(\tau I_B+S+P^\dagger A^\dagger AP)
      -\ln\det(\tau I_B+S)\\
&\ge B F_\tau(AP)- B\sum_{j\lt d\ {\rm retained}}F_\tau(A_{j,h_j}P).
\end{aligned}
```

The first two lines use $`\det(I+UV)=\det(I+VU)`$ and monotonicity on positive matrices. The last inequality drops $`S`$ in the positive term and uses subadditivity of $`\ln\det(I+R)`$ over positive semidefinite summands. Indeed adding $`T\succeq0`$ to $`R\succeq0`$ increases this log determinant by $`\ln\det(I+T^{1/2}(I+R)^{-1}T^{1/2})\le\ln\det(I+T)`$.

Choose $`P=P_{h^{(d)},d}`$ with $`h^{(d)}`$ obtained by flipping bit $`d`$ of $`h`$. Its earlier prefixes coincide with those of $`h`$ and its sibling at level $`d`$ is $`h_d`$. The flipped address is still uniform. Taking expectations of the sum of the increments and dividing by $`B`$ therefore gives at least $`\rho H-\rho^2 W`$. The single hit probability is $`\rho`$ while a retained pair costs $`\rho^2`$.

If there are $`m`$ retained levels, the total trace added is at most $`mB`$. Concavity of the logarithm applied to the $`rB`$ eigenvalues bounds the total increment divided by $`B`$ by $`r\ln(1+m/(r\tau))`$. A second application to $`m`$ gives (1).

## From volume growth to leakage

Take $`\tau=\delta^2`$. By the definition of $`\gamma`$, $`H\ge\gamma k\ln2`$. Set $`\rho=2D/(\gamma k\ln2)\le1`$. By (1) the first term on the right is at most $`D`$, so

```math
W\ge (\gamma k\ln2)^2/(4D).
```

The inequalities $`\ln(1+t^2)\le t^s`$ for $`s=1,2`$ and $`t\ge0`$ follow by differentiation. Applied to the singular values divided by $`\delta`$ they give $`W\le k(k-1) E_s/(2\delta^s)`$. This proves the theorem.

**Scope.** This concerns a product computed on each individual prefix. The weights can depend arbitrarily on the intended target, and even leakage at the target itself was excluded from the cost. A signed comparison may exploit cancellation across many prefixes, depend on later bits of the marker, or use two coupled marker columns. The proof places no restriction on those possibilities and gives no converse for the unrestricted update.
