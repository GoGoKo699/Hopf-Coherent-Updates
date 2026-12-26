# A matching cube-root construction for an arbitrary next objective

[Weighted gradients](weighted.md) · [Lower bound](weighted-fresh.md) · [Signed trees](weighted-repeat.md) · [Checks](../verification/verify_weighted_groups.py)

The missing factor in each side branch is the old response at the split that opened it. We can supply all these factors **in expectation** using one random scalar. A direct signed sum over $`O(n)`$ possible locations would require amplification by order $`\sqrt n`$. Instead amplify a vector of group sums and take its inner product with a vector of weights determined by the group masses. Computing those weights costs order one per group.

Fix $`0\lt \beta\le1/8`$. The objective $`O`$ sets the step. Use an arbitrary real reflection $`Q`$ for the next loss. In [the tree and column formulas](weighted-repeat.md) keep $`v=W^T O W x`$ but take

```math
r=U^T Q U x,\qquad r^0=U_0^T Q U_0 x .
```

Then $`\|r-r^0\|\le\beta^2/\sqrt2`$ by the same two frame errors. The [circuit proof](weighted-circuit.md) for $`h`$ applies with $`Q`$ in the middle, as it only uses proximity to $`r^0`$. The bound on $`r-v`$ is no longer available. We replace that part of the readout.

## Reduce the missing weights to one signed sum

Use $`\mathcal H,\mathcal T,\mathcal S`$, $`A_i`$, $`t_{ik}`$ and the unique opener $`i=i(k)`$ from the [old-tree partition](weighted-repeat.md#separate-the-paths-using-only-the-old-tree). On $`\mathcal H\cup\mathcal T`$ keep $`h`$ with $`\|h-h^*\|_2\le .525\beta^4`$. On $`\mathcal S`$ the desired entries up to the geometric errors are

```math
t_{ik} A_i P_i\sin(\beta a_i v_i) r_k .
```

Replace $`P_i\operatorname{sinc}(\delta_i)`$ by one. The cosine expectation in [the moment bound](weighted-repeat.md#two-nearby-vectors) differs from one by at most $`\beta^2/2`$ using $`1-\cos x\le x^2/2`$. Thus the side column

```math
\beta a_i t_{ik} A_i v_i r_k \tag{1}
```

costs at most $`\beta^3/2`$ in Euclidean bias. A uniform scalar error multiplying $`r_k`$ gives the same bound for the whole vector.

Set $`d=\lceil n^{2/3}\rceil`$. Partition the heavy markers into $`p=\lceil|\mathcal H|/d\rceil=O_\xi(n^{1/3})`$ groups of size $`d`$. Fill the last group with distinct additional markers outside $`\mathcal H`$. They carry their **actual** entries of $`v`$. There is room for all sufficiently large $`n`$. For independent uniform classical signs $`\sigma_i`$ on these markers put

```math
M_g=\sum_{i\in g}v_i^2,\qquad X_g=\sum_{i\in g}\sigma_i v_i,\qquad
 f(m)=1-(1-m)^J,\qquad Z=\sum_g f(M_g)X_g .
```

Here $`J`$ is a fixed positive integer. We have $`\sum_g M_g\le1`$, $`0\le f(m)\le\min(1,Jm)`$ for $`0\le m\le1`$ and $`\mathbb E\|X\|_2^2\le1`$. If $`g(i)`$ is the group of $`i`$, then

```math
\mathbb E[\sigma_i Z]=f(M_{g(i)})v_i,\qquad
 |v_i|(1-M_{g(i)})^J\le\sup_{0\le m\le1}\sqrt m\,e^{-Jm}
 \le(2eJ)^{-1/2}.
```

Take $`J`$ large enough that $`\beta(2eJ)^{-1/2}\le .01\beta^2`$.

Write $`c(t)=\max(-1,\min(1,t))`$. The sum of squared coefficients of the signs in $`Z`$ is at most one. Multiplying their moment generating functions and using $`\cosh u\le e^{u^2/2}`$ gives $`\Pr(|Z|\gt t)\le2e^{-t^2/2}`$. Therefore

```math
\mathbb E|c(\beta Z)-\beta Z|
 \le2\beta\int_{1/\beta}^\infty e^{-t^2/2}\,dt
 \le2\beta^2e^{-1/(2\beta^2)} .
```

So in (1) we can use $`\sigma_i c(\beta Z)`$ in place of $`\beta v_i`$, with the two displayed losses. Even though the same scalar appears in every side output, the mean vector error has no dimension factor.

## Amplify the group sums

Let $`H=W^T O W`$ so $`v=Hx`$ includes the root component. With $`\sigma`$ fixed use the known orthonormal directions

```math
u_g=d^{-1/2}\sum_{i\in g}\sigma_i m_i,\qquad P=\sum_g u_g u_g^T ,
```

where $`m_i`$ is the marker ket. In the $`u_g`$ basis the projection of $`v`$ is $`X/\sqrt d`$. For an odd integer $`k=2t+1`$ use

```math
V=\big[(2vv^T-I)(I-2P)\big]^t H,\qquad
 PVx=\sin(k\theta)\frac{X}{\|X\|_2},\qquad
 \theta=\arcsin(\|X\|_2/\sqrt d).
```

This follows by rotating the two components in the range and kernel of $`P`$, with the zero projection interpreted as zero. The reflection about $`v`$ is $`H(2xx^T-I)H`$. Thus $`V`$ and its controlled version cost $`k`$ calls.

Choose a large fixed $`B`$ so $`\Pr(\|X\|_2\gt B)\le1/B^2`$ is small. Choose a small fixed $`\kappa\gt 0`$ and $`k`$ a nearest positive odd integer to $`\kappa\sqrt d`$. On the event $`\|X\|_2\le B`$ the column $`Y=PVx/\kappa`$ approximates $`X`$ to any desired fixed accuracy. Indeed $`\sin(k\arcsin(u/\sqrt d))/\kappa`$ converges uniformly on $`[0,B]`$ to $`\sin(\kappa u)/\kappa`$ at fixed $`\kappa`$, whose deviation from $`u`$ is at most $`\kappa^2 B^3/6`$. On every draw $`\|Y\|_2\le1/\kappa`$.

To obtain $`K_a(Y)`$ from [the column calculus](weighted-circuit.md#available-operations), borrow a bit. Conjugate a known skew coupling between $`|a,0\rangle`$ and $`|x,1\rangle`$ by $`V`$ controlled on sector one. It now couples $`|a,0\rangle`$ to $`|Vx,1\rangle`$. Project the output onto $`P`$ by sign averaging and relocate the resulting column to fixed group labels disjoint from the anchor, in sector zero. Add the duplicate conjugated by a bit flip to fill sector one and scale by $`1/\kappa`$. All of these are operations on generators. The flag can have arbitrary input. This construction takes $`O(\sqrt d)`$ calls at fixed accuracy.

## Compute all group weights with summable errors

We need the column $`D=(f(M_g))_{g=1}^p`$ on the same group labels. Its norm is at most $`J`$. The call cost must be linear in $`p`$ even if nearly all groups have tiny mass.

Use a borrowed flag as above. Choose distinct data anchors $`a,b`$ in sector zero. Write $`K_a(v)`$ locally for the skew coupling from $`|a,0\rangle`$ to $`|v,1\rangle`$. Its exponential is exact by conjugation with controlled $`H`$. For group projector $`P_g`$ on the original markers let $`v'=(I-2P_g)v`$ and put

```math
W_a(t)=e^{tK_a(v)}e^{-tK_a(v')}.
```

Since $`\|v-v'\|_2=2\sqrt{M_g}`$,

```math
W_a(t)=I+2tK_a(P_gv)+O(t^2\sqrt{M_g}).
```

Indeed differentiate the product. The derivative sandwiches $`K_a(v)-K_a(v')`$ between the two exponentials, each $`O(|t|)`$ from identity. The word is exactly identity at zero mass. The group commutator is

```math
W_a W_b W_a^\dagger W_b^\dagger
 = I+4t^2 M_g B_{ba}+O(|t|^3 M_g),
 \qquad B_{ba}=|b,0\rangle\langle a,0|-|a,0\rangle\langle b,0|.
```

To see why the error is summable, put $`E_a=W_a-I`$ and $`L_a=2t K_a(P_gv)`$, and likewise for $`b`$. The derivative estimate gives $`\|E_a\|,\|L_a\|\le2|t|\sqrt{M_g}`$ and $`\|E_a-L_a\|\le2t^2\sqrt{M_g}`$. Subtract identity from the group commutator to obtain $`[E_a,E_b]W_a^\dagger W_b^\dagger`$. Replacing the bracket by $`[L_a,L_b]`$ costs at most $`16|t|^3M_g`$. Removing the two adjoints then costs at most $`16|t|^3M_g^{3/2}`$. Comparing the resulting linear expression with $`e^{4t^2M_g B_{ba}}`$ costs at most $`8t^4M_g^2`$. Thus for $`|t|\le1`$ the total is at most $`40|t|^3M_g`$.

For a fixed time $`T`$, set $`t=\sqrt{|T|/(4R)}`$ and repeat $`R`$ times, taking adjoints for negative $`T`$. The error is at most $`5|T|^{3/2} M_g/\sqrt R`$ for $`R\ge |T|/4`$. This achieves any prescribed $`\delta M_g`$ with a repetition count independent of the number of groups and their unknown masses, including zero mass.

The same relative accuracy holds for $`f(M_g) B_{ba}`$. Indeed skew couplings on three distinct labels give $`[B_{cb},B_{ba}]=B_{ca}`$. Use nested brackets of the mass generators for each power and known permutations for the endpoints. In a bracket word of degree $`j`$ the ideal common time variable is $`t M_g`$, so the first omitted term is $`O((|t|M_g)^{j+1})`$. Repetition to a fixed total coefficient gives an error arbitrarily small times $`M_g`$ since $`M_g\le1`$. Approximate the fixed list of mass exponentials to the same relative scale, and sum the polynomial, which has no constant term. All constants here may depend on $`J`$.

Take $`b`$ to be the group label for each $`g`$ and $`a`$ a common spare anchor. The sum of generator norms is $`\sum_g f(M_g)\le J`$. A first-order product formula with $`R`$ repetitions at total time $`T`$ has error $`O(T^2 J^2/R)`$ by summing pairwise commutator bounds. After choosing $`R`$, implementation errors sum to at most $`R\delta\sum_g M_g\le R\delta`$. Add the flag-flipped copy on sector one. This makes $`K_a(D)`$ available on arbitrary borrowed input at $`O(p)`$ calls for any fixed accuracy.

## Multiply once and read out

A [two-anchor commutator](order.md#columns-and-their-products) of the completed columns $`D,Y`$ gives a scalar coupling with coefficient $`Z'=D^T Y`$. Its call cost is $`O(p+\sqrt d)`$ because the bracket is taken **after** both column simulations. Approximate $`c(\beta Z')`$ by a fixed real polynomial on $`|Z'|\le J/\kappa`$, using the same three-label brackets for powers. In the ideal calculation use the exact clipped scalar. Then

```math
\mathbb E|c(\beta Z')-c(\beta Z)|
 \le 2/B^2+\beta J\sup_{\|X\|_2\le B}\|Y-X\|_2 .
```

This can be made smaller than $`.01\beta^2`$ by choosing $`B`$, then $`\kappa`$, then taking $`n`$ sufficiently large.

Form the real column $`G`$ with entries $`h`$ on $`\mathcal H\cup\mathcal T`$ and

```math
G_k=a_i t_{ik} A_i\sigma_i c(\beta Z')r_k,\qquad k\in\mathcal S.
```

Only a fixed number of unknown chain-top factors occur in $`A_i`$. Their scalar couplings and $`r`$ are available by [the frame construction](weighted-circuit.md#incoming-scalars). The remaining signs and diagonal factors are known. With $`h^*`$ in place of $`h`$ the vector belongs to the unit ball, by disjoint support in $`r`$. Projecting $`G`$ radially to that ball therefore costs at most $`.525\beta^4`$ **relative to that comparison vector**, by nonexpansiveness of the projection.

This projection is implemented directly in the means. For a spare reference anchor $`a`$ use the supplied input moved to $`a`$. Exponentiate $`\phi(s)K_a(G)`$ with

```math
s=\|G\|_2^2,\qquad
 \phi(s)=\frac{\arcsin(\min(1,\sqrt s))}{2\sqrt s},\qquad \phi(0)=1/2.
```

Approximate $`\phi`$ uniformly on $`[0,4]`$ by a fixed polynomial as in [the normalization argument](weighted-circuit.md#normalize-without-learning-the-norm). The [sign measurement](weighted-repeat.md#one-normalized-column-and-one-measurement) using just products of the reference sign and each coordinate sign has mean $`\sin(2\phi(s)\sqrt s)\,G/\sqrt s`$, with zero at $`s=0`$. This is precisely the projection. Every coordinate is bounded by one. The same distinct-pair estimate controls the vector error from approximate synthesis.

Combining all errors before the geometric cutoff and final synthesis losses gives

```math
\beta^3/2+.525\beta^4+.02\beta^2+2\beta^2 e^{-1/(2\beta^2)}
 \lt .091\beta^2 .
```

For example take $`\xi\le\beta^2/100`$ in the [geometric estimate](weighted-repeat.md#separate-the-paths-using-only-the-old-tree), then take the total state synthesis error at most $`\beta^2/200`$. The resulting bias is at most $`(.091+(1+\beta)/100+4/200)\beta^2\lt \beta^2/8`$. The signs are independent classical choices made before the circuit, allowed in the [readout model](next-measurement.md#what-is-being-requested). There is no intermediate measurement. The bound is on the unconditional mean, with a worst-case call cap on every draw. In total we use

```math
O_\beta\big(p+\sqrt d+\log^2(n+2)\big)=O_\beta(n^{1/3})
```

calls, no initialized helper and no supplied flag. Together with [the two-device obstruction](weighted-fresh.md) this proves the matching order.
