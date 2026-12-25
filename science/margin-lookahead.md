# Reading past the current prefix

[Hidden signs](margin-hidden.md) · [Address comparisons](margin-predict.md) · [General bounds](endpoint-margin.md)

**Theorem.** A single circuit with zero initialized helpers and $`O_\beta(q)`$ objective calls achieves joint error at most

```math
\epsilon_*(\beta)-c_\beta kJ,\qquad
q=\lceil\ln L\rceil,\quad k=\lfloor q/(100\ln q)\rfloor,\quad J=q/L^2
```

on the [hidden-sign family](margin-hidden.md#random-positions-and-adjacent-pairs), for large $`L`$. The constant may also depend on the fixed density parameter $`\delta`$. The guarantee holds for every allowed address, placement, transfer sign and choice of signs of the square roots. In each occupied sibling we can even replace the uniform suffix by any distribution whose bits are unbiased and four-wise independent. Use the same swapping reflection and the same masses on the siblings.

Both tests use bits of the marker **beyond** the prefix chosen for its coordinate. The first compares signed sums of bits on blocks where the exceptional address looks like a fair string. The second keeps a sibling when its next block looks fair, even if the exceptional address fails the same test. These marker features are outside the fixed prefix masks in the [limitation on scalar estimates](margin-hidden.md#which-estimates-are-tested). The circuit needs no knowledge of which blocks pass. The [cosine comparison](margin-cosine.md) treats other profiles using different information. This is a result on a family of zero-tree responses. The unrestricted improvement remains open.

## Sizes and projections

Use the [starting estimates](margin-small.md#starting-estimates) with the unpadded marker indices, cutoff $`\lambda=L^{-4}`$ and the root comparison of the [address construction](margin-predict.md#read-the-orientation-from-the-address). Denote the length of a cluster by $`b`$, the number of clusters by $`M`$, their total length by $`N=Mb`$, the baseline sibling mass by $`w`$, and the transfer parameters by $`g,\eta`$. Then

```math
b\asymp q^3,\quad N\asymp L/(kq),\quad
w\asymp kq/L,\quad g=\lceil\sqrt{qf}\rceil,\quad
1\le f=o(\ln q),\quad \eta=O(g\ln q/b).
```

Write $`w_d`$ for the actual mass of the sibling of $`h_d`$, the prefix of the exceptional address $`h`$ of length $`d`$. Each active pair has one sibling on each side. Each of its masses is $`w(1+O(\eta))`$, with fixed pair total. The active count assumptions give $`\sum_d w_d^2\asymp Nw^2`$. Define $`D_*=Nw^2/L\asymp kJ`$.

For $`1\le v`$ up to the available suffix length, the probability that the first $`v`$ bits after the split take any specified value in one sibling is at most $`3/v^2`$. Indeed multiply the random bit signs by the desired signs and sum. The fourth moment is $`3v^2-2v`$ and the match requires sum $`v`$. Thus the sum of squared descendant masses $`v`$ steps down is at most $`Cw_d^2/(1+v)^2`$, also at $`v=0`$ by changing $`C`$. All occupied depths are in the middle third. Summing to the leaves and over all depths respectively gives

```math
K=\sum_{i\ne h}x_i^2=O(D_*/L),\qquad
D=L^{-1}\sum_{d,c\ne h_d}m_{dc}^2\asymp D_* .
```

Here $`E=0`$ as in the [zero-tree example](margin-zero.md#a-concentrated-family-that-exhausts-the-estimate). The weak radii differ from $`\beta^2 x_i/(4z)`$ by $`O(x_i^2)`$. Consequently $`|\phi_h|=O(K)`$ and $`|C_d|\le Cgw+O(K)`$ on clusters, $`O(K)`$ elsewhere. These center bounds use balance of each cluster, the bounded imbalance of complete unperturbed pairs and total transfer $`O(gw)`$ in each cluster.

For a known real marker tag $`G_i`$ of bounded norm and an internal right vector $`R`$, put

```math
Z(G)=\sum_i u_i\operatorname{Im}(y_i)G_i .
```

At the root use $`r=\lceil C_1q\rceil`$ [symmetric exterior comparisons](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations) averaged over their known conjugations. The real component cancels. Up to a common positive factor bounded above and below, the signed compression on either critical vector is at least

```math
Z(G)\cdot R-\frac{C}{\sqrt r}\|Z(G)\|\|R\|
-O(K+\sqrt K\|R\|).
\tag{1}
```

The scalar exterior coefficient is the same in all terms by padding to the same dimension. A tag of norm greater than one is divided by a fixed bound and that factor restored in the word strength. In particular the two signed terms below use the same scalar coefficient. The individual column norms are $`O(\|R\|+K)`$. We use only bounded linear transformations of known mass features on the internal side, allowed to depend on the candidate $`h`$ via [orthogonal dilation and polynomial selectors](margin-centers.md#a-bounded-linear-transformation-of-the-masses). Their norm error is $`O(K)`$. The unweighted physical list on this zero tree is exact. No marker tag on the other side invokes $`h`$.

Two elementary estimates will be used repeatedly. The sum of $`u_i\operatorname{Im}(y_i)`$ over the prefix $`h_d`$ is $`O(|C_d|+K)`$ by the [unshifted sine identity](margin-centers.md#a-small-column-with-a-large-divisor). Off $`h`$ the coefficient is $`\alpha_0 x_i\sin\phi_i+O(x_i^2)`$ with $`\alpha_0=\beta/(2\sqrt z)`$. For any occupied sibling at $`d`$ this equals

```math
-\epsilon_d\,\mu x_i+O((g+\ell)w x_i+Kx_i+x_i^2),
\tag{2}
```

where $`\epsilon_d`$ is $`+1`$ for bit one of $`h`$ and $`-1`$ for zero. The same $`\mu\ge c_\beta`$ can be used across any block of $`\ell`$ consecutive depths. Indeed a left sibling has negative phases and a right sibling positive phases. Their absolute values differ from the radius $`A_d`$ of the remaining prefix interval by $`O(gw+K+w)`$, and its radius changes by $`O(\ell w)`$ across the block. All radii on the path lie between $`\alpha_h`$ and $`1.6`$. Take $`\mu`$ to be $`\alpha_0`$ times the sine of the radius at the block start.

## Two tests on a block

Use full successive blocks $`B=(a,a+\ell]`$ of even length $`\ell=2\lfloor\sqrt q/2\rfloor`$. Ignore the last incomplete piece. Write $`p=\lfloor L/\ell\rfloor`$ and $`H=\ell^{7/8}`$. For an address $`i`$ take the partial sums of the bit signs within $`B`$, starting from zero. Call $`B`$ good for $`i`$ when

- every partial sum has absolute value at most $`H`$,
- in **each** of the two alignments of disjoint consecutive pairs contained in $`B`$, at least $`\ell/10`$ pairs have different bits.

Four-wise independent fair bits pass with probability $`1-o(1)`$. The probability that a partial sum exceeds $`H`$ is bounded after summing over all partial sums by $`O(\ell^3/H^4)`$. The unequal-pair indicators for each alignment are pairwise independent, so the other failure probability is $`O(1/\ell)`$ by the variance bound. Let

```math
\nu=\frac{\ell}{N}\#\{B:\ B\text{ lies inside a cluster and is good for }h\}.
```

This number between zero and one is used only in the proof.

### Compare a function of the whole block

Choose a smooth odd function $`\psi`$ with $`0\le\psi'\le1`$, $`\psi(x)=x`$ for $`|x|\le2`$ and constant on each tail $`|x|\ge3`$. Let $`F_B(i)=\psi(S_B(i)/H)`$ for the final bit sum in $`B`$. Use two terms in (1), with marker coordinates indexed by a block and a prefix of length $`a`$,

```math
\begin{array}{ll}
G_i(B,c)=p^{-1/2}\mathbf1_{c=i_a} F_B(i),
& R(B,c)=p^{-1/2}\mathbf1_{c=h_a} W_B/\ell,\\
G'_i(B,c)=p^{-1/2}\mathbf1_{c=i_a},
& R'(B,c)=-F_B(h) R(B,c).
\end{array}
```

Here $`W_B=\sum_{d\in B}w_d=m_{a,h_a}-m_{a+\ell,h_{a+\ell}}`$. The two arrays of endpoint masses use bounded tags with one coordinate per block scaled by $`1/\sqrt p`$. Selection, subtraction and bounded multiplication are allowed on the right. In particular both right norms are $`O(\sqrt{D_*})`$, since $`W_B\le2\ell w`$ and at most $`O(N/\ell)`$ blocks meet clusters.

In the sum of the scalar terms the marker weight is $`F_B(i)-F_B(h)`$ on $`h_a`$. It vanishes on $`h_{a+\ell}`$, so only the siblings in $`B`$ remain. The needed estimate on one block is

```math
\sum_{d\in B}\epsilon_d w_d
 \big(F_B(h)-\mathbb E_d F_B(i)\big)
\ \ge\ \frac{\ell w}{H}
 \big[c\mathbf1_{B\ {\rm inside\ a\ cluster,\ good\ for}\ h}-o(1)\big],
\tag{3}
```

where $`\mathbb E_d`$ uses the conditional sibling distribution and terms of zero mass are omitted. All errors are uniform.

To prove (3), first replace every suffix after the differing bit by independent fair bits. This changes each expectation by at most $`C\ell^2/H^4=o(1/H)`$. Expand $`\psi`$ about the fixed partial sum divided by $`H`$ through degree three. All these moments agree and the two fourth moments of the remaining bit sums are at most $`3\ell^2`$.

Follow the conditional expectation of $`F_B`$ under fair bits along $`h`$ from the start of the block. Its increment at $`j`$ is $`\epsilon_j a_j/H`$ where $`0\le a_j\le1`$, by monotonicity and the Lipschitz bound. If $`B`$ is good for $`h`$, every $`a_j\ge1/2`$ for large $`\ell`$. Indeed with probability $`1-O(\ell/H^2)`$ the remaining fair sum has absolute value at most $`H-1`$, so both choices at $`j`$ are in the linear part. The opposite choice at $`d`$ reverses the increment there. Thus the left side of (3) for the fair suffixes, multiplied by $`H`$, is

```math
\sum_{d\in B}\epsilon_d w_d\left(2\epsilon_d a_d+
                    \sum_{j\in B,\,j\gt d}\epsilon_j a_j\right).
```

Replacing each positive weight by $`w`$ costs at most $`C\eta\ell^2 w=o(\ell w)`$. In each complete active pair $`(d,d+1)`$ the two signs are opposite. Its exact contribution after replacement is $`w(2a_d+a_{d+1})`$, always nonnegative. There are at most two unmatched active depths because clusters are separated by more than $`\ell`$. Each costs at most $`C H w=o(\ell w)`$ since the sum of increments over any tail telescopes between bounded conditional expectations. In a good block inside a cluster at least $`\ell/10`$ pairs are active in the cluster alignment. This proves (3).

Apply (2) in the block. Its total error is $`O(\ell w((g+\ell)w+K))=o(\ell w/H)`$ since $`x_i\le2w`$ for weak entries. On the good blocks counted by $`\nu`$ one has $`W_B\ge c\ell w`$. Multiplying by $`W_B/(p\ell)`$ and summing gives

```math
Z(G)\cdot R+Z(G')\cdot R'\ge
(c\nu-o(1))(\ell/H)D_* .
```

More precisely the total negative term here is $`O(D_*)`$. Indeed after division by $`H`$ the unmatched cost is $`O(w)`$, the transfer cost $`O(\eta\ell^2 w/H)=o(w)`$, the Taylor cost $`O(\ell^3w/H^4)=o(w)`$, and the cost in (2) is $`o(w)`$.

On the path the unweighted coefficient at each block start is $`O(gw+K)`$ inside clusters and $`O(K)`$ elsewhere. For the weighted tag subtract $`F_B(h)`$ times that coefficient. The remaining absolute sum is at most $`C\ell w`$ on blocks meeting a cluster and zero elsewhere. Off the path, summing squared masses on block starts is at most $`LD`$. Therefore both left norms squared are $`O((g^2+\ell^2+\ell)D_*+K^2)`$. By (1) this comparison supplies signed gain at least

```math
[c\nu\ell/H-C(1+\sqrt f)]D_* .
\tag{4}
```

### Test the following block

For $`d`$ in a block $`B`$ let $`M_d(i)`$ be one if the next full block is good for $`i`$, zero otherwise. Use zero if either block is missing. Take

```math
G_i(d,c)=L^{-1/2}\mathbf1_{c=i_d} M_d(i),\qquad
R(d,c)=-L^{-1/2}\epsilon_d\mathbf1_{c=\bar h_d}w_d ,
```

where $`\bar h_d`$ is the sibling prefix. Again $`\|R\|=O(\sqrt{D_*})`$ and the right transformation is a signed coordinate selection. At an occupied sibling the following block passes with probability $`1-o(1)`$ because every tested bit is in the suffix. By (2),

```math
Z(G)\cdot R\ge (c/L)\sum_d w_d^2\ge c'D_* .
```

In the coefficient on $`h_d`$, subtract $`M_d(h)`$ times the unmasked coefficient. Only siblings removed after $`d`$ through the end of the next block can remain. Their contribution is $`O(\ell w)`$ before normalization and is supported on at most $`O(N)`$ depths. For the unmasked term, a nonnegligible center inside a cluster is retained on at most $`\nu N+O(M\ell)`$ depths. Indeed the following block is either good inside that same cluster, or the depth is within $`2\ell`$ of its end. Off the path, boundedness of the tag gives squared norm $`O(D)`$. Consequently

```math
\|Z(G)\|^2\le C[1+\ell^2+g^2(\nu+\ell/b)]D_*+C K^2.
```

Since $`\ell^2\le q`$ and $`f\ell/b=o(1)`$, (1) gives signed gain at least

```math
[c-C C_1^{-1/2}(1+\sqrt{f\nu})-o(1)]D_* .
\tag{5}
```

## Combine the gains before taking the worst case

Choose $`C_1`$ a sufficiently large fixed constant. Add (4) divided by $`\ln q`$ to (5). The uniform negative term from (4) is $`o(D_*)`$. The loss involving $`\sqrt{f\nu}`$ costs an arbitrarily small fixed constant times $`D_*`$ and a fixed multiple of $`f\nu D_*`$ by the product inequality. The latter is covered because $`\ell/(H\ln q)\gg\ln q`$. The result is at least $`c'D_*`$ for every $`\nu`$.

Run the [four-rotation words](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) at time $`\rho/(r\ln q)`$ for each row of each term of the first test and $`\rho/r`$ for the second, with small fixed $`\rho`$. All divisors are fixed and all tags are bounded. The total objective call count is $`O_\beta(q)`$. In this family $`m_H=1`$, so the restricted rotations are exact. The sum of the scaled column norms is $`O(\rho\sqrt{D_*})`$, giving a product remainder $`O(\rho^2 D_*)`$ in joint norm. As in the [signed test](margin-centers.md#one-circuit), the positive endpoint multiplier is fixed, replacement of the critical outputs costs $`O(\rho\sqrt{D_*\Xi}+\rho\Xi)`$ with $`\Xi=K+E+\lambda=o(D_*)`$, and completing a square against the complementary gap costs $`O(\rho^2D_*)`$. Choosing $`\rho`$ small leaves a positive constant times $`D_*`$ for both signs and every borrowed input. The [conversion to joint error](endpoint-rate.md#convert-the-margin-to-error) proves the theorem.
