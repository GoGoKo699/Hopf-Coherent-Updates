# One ordered term suffices for the next gradient

[Helper tradeoff](weighted-space.md) · [Measured comparisons](weighted-pairs.md) · [Finite checks](../verification/verify_weighted_proxy.py)

We separate the response into a part available at bounded call cost and a term comparing marker positions. All estimates are for fixed $`0\lt \beta\le1/8`$.

## Work in the old frame

Use the [heavy chains, terminal descendants and side branches](weighted-repeat.md#separate-the-paths-using-only-the-old-tree) with cutoffs $`\xi,w`$ as there. Denote these label sets by $`\mathcal H,\mathcal T,\mathcal S`$. Let $`v=W^T O W x`$, $`Q_0=W^T Q W`$ and let $`U=W^TW'_O`$ **on this page**. Thus $`r=U^T Q_0 Ux`$. Write $`e_i`$ for the marker kets and $`v_i,r_i`$ for their coordinates.

In the [old-frame product](live-construction.md#reduce-the-tree-to-a-bounded-number-of-chains) discard the splits outside $`\mathcal H`$ and replace the incoming vectors on chain $`G`$ by their common top vector $`\sqrt{\pi_G}u_G`$, where $`\pi_G=a_G^2`$ is the old top probability. Let $`\Pi_G`$ project onto the leaves below the top split and $`s_G`$ be the old subtree state with unit incoming amplitude. Orient the unit vector $`u_G`$ by

```math
\sqrt{\pi_G}\,u_G=W^T\Pi_G W x=a_G W^T s_G .
```

This includes the sign of $`a_G`$ even though $`\sqrt{\pi_G}`$ is positive. Each vector moves by at most $`\max(\xi,\sqrt w)=\xi`$. By the [prefix derivative estimate](borrowed-scaling.md#keep-only-a-fixed-number-of-chains) the rounded product $`U_*`$ differs from $`U`$ by at most $`(e^\beta-1)\xi`$, also for masks keeping just some chains. We use $`O(\xi)`$ only for uniform geometric errors tending to zero at fixed step.

On chain $`G`$ write $`E`$ for its marker inclusion, $`u=u_G`$, $`\gamma=\beta\sqrt{\pi_G}`$ and

```math
t_i=\tan(\gamma v_i/2),\quad T=u(Et)^T-(Et)u^T,\quad
 S(t)_{ij}=\operatorname{sgn}(i-j)t_i t_j,\quad
 C(T)=(I+T)(I-T)^{-1}.
```

Use the proxy $`B`$ obtained by applying $`B_G=C(T)`$ in chain order. Let $`z=B^T Q_0 Bx`$. The [implementation](weighted-batches.md#bounded-cost-inputs) permits any fixed small approximation error in using this proxy. Below we estimate the ideal proxy itself.

## A uniform estimate on the omitted order

Define the skew matrix $`K`$ supported on the disjoint heavy marker sets by

```math
K=\sum_G \frac{\beta^2\pi_G}{2}E S(v_G)E^T,\qquad v_G=E^Tv .
```

We claim

```math
\|(U_*-B)x\|\le .146\beta^3,\qquad
 \|r-z-Kz\|_2\le .041\beta^2+O(\xi). \tag{1}
```

The first estimate also holds if any subset of chains is kept. The second applies for every next reflection.

Let $`B_{\lt G}`$ be the preceding proxy product. Those earlier factors fix $`E`$. By the [exact chain factorization](chain.md#exact-factorization), $`B^TU_*`$ is a chronological product of $`C(-L S(t)L^T)`$ with

```math
L=E-bt^T,\qquad b=\frac{B_{\lt G}^T u+Et}{1+\|t\|^2}.
```

Indeed absorb both copies of $`(I+tt^T)^{-1/2}`$ in the relative factor there and conjugate by $`B_{\lt G}`$. In particular $`\|L\|\le1`$ and $`\|b\|\le1`$. The difference $`L S(t)L^T-E S(t)E^T`$ is the skew outer product of $`b`$ and $`ES(t)t`$ up to sign. Therefore

```math
\|L S(t)L^T-E S(t)E^T\|\le\|S(t)t\|,\quad
 3\|S(t)t\|^2=\|t\|^6-\sum_i t_i^6 .
```

For the identity integrate $`(2s-\|t\|^2)^2`$ on $`[0,\|t\|^2]`$ using consecutive intervals of lengths $`t_i^2`$. The midpoint sum is $`\|S(t)t\|^2`$ and the within-interval variances contribute $`\sum t_i^6/3`$.

Put $`J_G=2L S(t)L^T`$. Since $`1\le\tan y/y\le1.002`$ for $`|y|\le1/16`$ with the continuous convention, $`\sum_G\|t\|^2\le(1.002\beta/2)^2`$. A real skew matrix has norm at most its Frobenius norm divided by $`\sqrt2`$. Hence

```math
\sum_G\|J_G\|\le .356\beta^2,\qquad
 2\sum_G\|S(t)t\|\le .146\beta^3 .
```

The identity $`C(-J/2)-I=-(I+J/2)^{-1}J`$ bounds each displacement on $`x`$ by $`\|J_Gx\|\le2\|S(t)t\|`$. Telescope on $`x`$ to get the first claim. For the inverse product, replacing all factors by identity plus their summed linear terms costs at most $`(\sum\|J_G\|)^2/2\le .064\beta^4`$. Indeed each individual remainder costs at most $`\|J_G\|^2/2`$ and telescoping the surrounding unitaries costs at most the sum of pairwise products.

Replacing $`2E S(t)E^T`$ by the corresponding term of $`K`$ costs at most $`.00142\beta^2`$ in sum, by the skew Frobenius estimate applied to entrywise errors bounded by $`(1.002^2-1)\gamma^2|v_i v_j|/2`$. Thus

```math
\|U_*^TB-I-K\|\le .146\beta^3+.00142\beta^2+.064\beta^4 .
```

Use the first-column estimate for the forward application and this operator estimate for the inverse. Including the two rounding errors gives (1).

## Weight the proxy

For each chain top and each root $`d`$ of a terminal subtree, estimate its signed incoming amplitude by

```math
\widehat a_d=\langle W^T s_d,B_{\rm anc}x\rangle ,
```

where $`s_d`$ is the old propagated unit state at that split. The strict ancestors form a union of whole chains. A heavy child can leave its parent's chain only at its last split, and this is also where terminal subtrees start. Thus the [masked scalar identity](weighted-circuit.md#incoming-scalars) and (1) give $`|\widehat a_d-a_d'|\le .146\beta^3+O(\xi)`$ with $`|\widehat a_d|\le1`$. Let $`A_i`$ on a heavy chain be this **estimated** top amplitude times the known continuation signs as in [the geometric estimate](weighted-repeat.md#separate-the-paths-using-only-the-old-tree). Its square is constant within the chain.

Write $`c_{dk}`$ for the old relative subtree weight and $`t_{ik}`$ for the known signed leaving factor times that relative weight in the same estimate. The subscripted factor $`t_{ik}`$ is unrelated to the half-angle vector $`t`$. Use the following ideal vector $`b`$ with zero on omitted labels, writing $`i=i(k)`$ for the unique side opener.

```math
\begin{aligned}
 b_i &= A_i z_i &&(i\in\mathcal H),\\
 b_k &= \widehat a_d c_{dk} z_k &&(k\in\mathcal T),\\
 b_k &= a_i t_{ik} A_i(1-\beta^2/4)\,\beta v_i\,z_k &&(k\in\mathcal S).
 \end{aligned}
```

Only the heavy coordinates need a further term. For $`i\in G`$ put

```math
D_i=\frac{\beta^2\pi_G A_i}{2}\left(
 v_i\sum_{j\in G}\operatorname{sgn}(i-j)v_j z_j
 -z_i\sum_{j\in G,\,j\lt i}v_j^2\right).
 \tag{2}
```

Set $`D=0`$ off $`\mathcal H`$. Then the actual half-gradient satisfies

```math
\|g-b-D\|_2\le .097\beta^2+O(\xi). \tag{3}
```

Indeed first use the geometric approximation and replace the incoming scalars, still multiplying by the true $`r`$. This costs $`.146\beta^3+O(\xi)`$ in vector norm. All resulting weights have modulus at most one, so replacing $`r`$ by $`z+Kz`$ costs the second bound in (1). For heavy labels approximate the prefix cosine product by $`1-(\beta^2\pi_G/2)\sum_{j\lt i}v_j^2`$. The [fourth moment estimate](weighted-repeat.md#two-nearby-vectors) gives error at most $`\beta^4/8+\beta^2w/2`$ since $`|a_j^2-\pi_G|\le w`$. Omitting the prefix attenuation on $`Kz`$ costs at most $`\beta^2\|K\|/2\le\beta^4/4`$. For side labels $`Kz`$ vanishes. The prefix product times $`\operatorname{sinc}(\beta a_i v_i)`$ lies in $`[1-\beta^2/2,1]`$ by the same cosine expectation. Taking its midpoint costs at most $`\beta^3/4`$ after multiplication by $`\beta a_i v_i`$. Every pointwise multiplier error is charged against a vector of norm at most one. In all,

```math
.041\beta^2+(.146+1/4)\beta^3+(1/8+1/4)\beta^4
 \le .097\beta^2 .
```

The geometric error denoted by $`O(\xi)`$ in (3) is at most $`(1+\beta+3(e^\beta-1))\xi+\beta^2w/2\lt 1.53\xi`$. The terms include the [pointwise weight bound](weighted-repeat.md#separate-the-paths-using-only-the-old-tree), one masked scalar error, two frame rounding errors and the probability-bin error.
