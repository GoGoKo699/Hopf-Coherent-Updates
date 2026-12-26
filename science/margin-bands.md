# Unknown totals on distance bands

[Unknown depth masses](margin-regular.md) · [Earlier translated profiles](margin-ramps.md) · [Small groups](margin-sine.md) · [Checks](../verification/verify_endpoint_multiscale.py)

## Results

Use the [multiscale setup](margin-regular.md#the-promise-and-the-gain) with fixed $`0\lt \beta\le1/8`$, $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. In concentration let the distance band masses on the padded dominant list be

```math
\mu_j=\sum_{2^j\le |i-h|\lt 2^{j+1}}x_i,\quad 0\le j\lt L,\qquad
 \rho=\max_j\mu_j .
```

All promises below concern concentration only. The circuit receives no profile, location, length, side balance, signs or distance means. It is fixed for the old tree and the indicated constants. In the last two rows take any fixed $`2\le b\lt 4`$ and put $`\eta_b=(4-b)/2`$. Each row of the table gives an achievable worst-case joint error at most $`\epsilon_*(\beta)-cL^{-3+\eta}`$ with **zero initialized helpers and $`O(q)`$ calls** for every fixed $`\eta`$ in the stated range.

| Condition | Allowed exponent |
|---|---|
| Every interval of bands has $`\sum_{j\in I}\mu_j\le C(q^b \lvert I\rvert/L)^s`$, with $`1/2\lt s\le1`$ and $`0\le b\lt 2`$ | $`0\lt \eta\lt \min(2-1/s,2-b)/3`$ |
| $`\sum_j\mu_j^2\le C q^b/L`$ | $`0\lt \eta\lt \min(1/2,\eta_b)`$ |
| Each weak marker in band $`j`$ has $`x_i\le C q^b/(L2^j)`$ | $`0\lt \eta\lt \eta_b`$ |

The second row includes $`\rho\le C q^b/L`$ since the masses sum to at most one. In the last row at $`b=2`$, for example, improvement at least $`c_\varepsilon L^{-2-\varepsilon}`$ holds for every fixed $`0\lt \varepsilon\lt 1`$. This includes arbitrary unequal band totals bounded by $`C' q^2/L`$ with the corresponding harmonic density, even on an unknown window of length $`\asymp L/q^2`$. The constants and circuit can depend on $`\varepsilon`$. This does not give an endpoint estimate at $`\varepsilon=0`$. The earlier [translated-profile construction](margin-ramps.md) also treats much shorter windows when it has shape information.

## Grid and path radii

Use the [shifted grids](margin-ramps.md#average-grids-coherently) in each slot of a tuple, with $`S=2^L`$, shifts $`0\le p\lt S`$ and exponent $`j=L-d`$. The cell of $`i`$ is $`\lfloor(i+p)/2^j\rfloor`$ with no wraparound. Each slot now has $`S`$ orthogonal families of cell coordinates, with weights $`1/\sqrt{kS}`$. These are fixed vectors in the tags. Let $`D_{jp}`$ be the sum of squared cell masses outside the cell of $`h`$, and let $`A_{jp},C_{jp}`$ be the radius and center of that path cell. Write $`D_j`$ for the mean over shifts in this note. Then

```math
c\mu_j^2\le D_j\le C\sum_l\mu_l^2\le C\rho .                                        \tag{1}
```

Indeed band $`j`$ lies outside the path cell in at most four cells. For distances at least $`2^j`$ each cell meets at most two bands on its side. The squared far mass of each cell is at most twice the sum of the squares of its band contributions. Summing over cells costs at most $`2\sum_{l\ge j}\mu_l^2`$. At smaller distances the root mean square off-path norm of the contribution of band $`l\lt j`$ is at most $`C\mu_l2^{(l-j)/2}`$ by the probability of any separating boundary. Sum these norms and apply Cauchy–Schwarz with the geometric weights to bound the squared result by $`C'\sum_{l\lt j}\mu_l^2`$. Adding the two parts proves (1).

Under the last condition of the table the stronger estimate

```math
D_j\le C'(q^b/L)^2                                                 \tag{2}
```

holds uniformly. A band $`l`$ contributes to the off-path cell vector a root mean square norm at most $`C(q^b/L)2^{-|l-j|/2}`$. For $`l\ge j`$ use its total mass and its largest mass in a cell, bounded by $`C(q^b/L)2^{j-l}`$. For $`l\lt j`$ use the probability a boundary separates any point in the band from $`h`$. Sum the norms by the triangle inequality in mean square.

Put $`\bar A_0=\sum_i\alpha_i`$ and $`\bar A_d=S^{-1}\sum_p A_{jp}`$ for $`d\ge1`$. Then

```math
\bar A_d=\sum_i(1-|i-h|/2^j)_+\alpha_i .
```

Under the first condition of the table these radii satisfy (2) of the [multiscale proof](margin-regular.md#the-available-vector). Indeed their difference from the hard cutoff $`\sum_{|i-h|\lt 2^j}\alpha_i`$ is at most $`C_\beta\rho`$ by summing $`\sum_{l\lt j}2^{l+1-j}\mu_l`$, and consecutive cutoffs lose only the corresponding band. A difference over $`m\ge1`$ depths is therefore at most $`C'\min(1,(q^b m/L)^s)`$, also at the top endpoint. The same argument at the level of cell coordinates gives

```math
\mathbb E_p|A_{jp}-\bar A_d|^2\le C D_j .
```

For this bound compare to the hard cutoff before taking the variance. The missed near positions lie in at most two adjacent cells, and $`\alpha_i\le C_\beta x_i`$.

To access $`\bar A_d`$ internally use the normalized tags over all shifts for each requested depth. For a candidate $`h`$ project onto its path in each shift and compress the uniform shift vector to one coordinate of that slot. This has norm one and makes the coefficient the shift mean. The bounded parent subtraction, orthogonal dilations and selector apply as in the multiscale proof. After the polynomial, lift the slot back to the uniform vector on these path coordinates by the candidate orthogonal, using the selector again. This yields a prediction with entries $`\sin\bar A_d/\sqrt{kS}`$ on the path. All nonzero modes of the polynomial calculation are still indexed only by dyadic endpoints.

## The residual and coverage

Keep the slot notation $`V_G,D_G`$ of the [two comparisons](margin-regular.md#compare-on-the-same-tuple) with the additional shift averages. Write $`U_j=\mathbb E_p C_{jp}^2`$ and $`U_G`$ for its tuple mean. The entire path contribution of $`1-\cos C_{jp}`$ is controlled as follows. For

```math
B_j=\sum_{|i-h|\ge2^j}\operatorname{sgn}(h-i)\alpha_i
```

we have $`\mathbb E_p|C_{jp}-B_j|^2\le C D_j`$ by the two missed cells. In particular $`B_j^2\le2U_j+C D_j`$. Since all angles are bounded, the root mean square of $`1-\cos C_{jp}`$ is at most $`C(B_j^2+\sqrt{D_j})\le C'(U_j+\sqrt{D_j})`$. Thus the bound

```math
V_G\ge cU_G,\qquad \|v_0-p_G\|\le C(\sqrt{D_G}+\sqrt k\,U_G)           \tag{3}
```

is unchanged. Apply the root mean square bound within each slot first, then $`\mathbb E_G U_j^2\le k U_G^2`$. The other ingredients are the radius variance, the Lipschitz bound for sine and the off-path mass estimate. The sign comparison uses cell order separately in each shift. The local prefix comparison still uses the original order for its sign calculation. Its interval proof only needs consecutive cells and unit feature vectors.

For the first row of the table use the polynomial group size of the multiscale proof and (1). The starting sibling bound still suffices when $`\sum_j\mu_j^2\ge L^{-1+\eta}`$, since

```math
\sum_j\mu_j^2\le 4\sum_d w_d^2 .
```

In fact each band meets at most two aligned cells of length $`2^j`$ on either side. Each such cell is disjoint from the path and belongs to a single sibling. Square the sum of the at most four masses, then sum over bands, using disjointness within each sibling. Otherwise the tuple count works with $`\mu_j`$ in reverse order using (1). This proves the first row.

## Smaller groups under a second moment bound

For the other two rows we have $`\sum_j\mu_j^2\le C' q^b/L`$. Use $`k=\lceil C_1 q^b\rceil`$ with sufficiently large fixed $`C_1`$. The variance of the tuple mean of band masses is at most $`2C' q^b/(k L^2)`$, so at least three quarters of labels have mean at least $`3/(16L)`$ by the same count. No starting sibling estimate is needed for this part. The same constant number of conjugates covers all borrowed inputs.

Here the [three-copy sine calculation](margin-sine.md#three-commuting-clifford-representations) suffices for the $`k`$ shift means. In place of its path vector use $`\bar A_{d_r}/\sqrt k`$ on slot $`r`$, obtained by the compression above. The single-generator tags transform by exterior conjugation. For the triple tags first use the slot compression on the **single** family, then send the slot generators to the products of the three copies by a fixed orthogonal equivalence after adding idle multiplicities, as detailed below. Lift only the output sine vector back to the path. Use Taylor degree $`2m+1`$ with $`m=\lceil(1/2+\zeta)q/\ln q\rceil`$, giving truncation $`L^{-1-2\zeta+o(1)}`$. Choose $`\zeta\gt 0`$ sufficiently small that $`(b-2)(1/2+\zeta)\lt 1-\eta`$. With $`B`$ a fixed divisor the sum of absolute coefficients in the two power sequences satisfies

```math
\sum_{l=0}^m k^l B^{l+1}/(2l+1)!
 \le B(m+1)\max(1,(e^2 kB/(4m^2))^m)=L^{(b-2)(1/2+\zeta)+o(1)}
```

for large $`L`$, by the factorial bound and $`m=o(\sqrt k)`$. The estimate includes any fixed $`C_1`$. Thus for every fixed $`a'\gt (b-2)(1/2+\zeta)`$ the prediction fits divisor $`L^{a'}`$ with error $`O(L^{a'}K+L^{-1-\zeta})`$ before division, by the same telescoping and strict slack as in (4) of the multiscale proof.

For the equivalence take the input Clifford family on $`k`$ slots acting on the full real exterior algebra, tensored with identities as needed. Such a family is the left regular representation of the real Clifford algebra, as seen by acting with ordered products on the empty wedge to identify an orthonormal basis. This identifies matrices only, with no state preparation. For the products $`F_i=E_{1i}E_{2i}E_{3i}`$ use the occupation basis of three copies. Acting by $`F_i`$ toggles all three occupation bits at $`i`$ with a sign. Partition triples of subsets by their second and third symmetric differences with the first. In each class start from its unique triple with first subset empty. Its images under ordered products of the $`F_i`$ form a signed permutation basis of that class. Since the $`F_i`$ anticommute and square to identity, their matrices in this basis are exactly the ordinary slot generators. Thus an orthogonal change of basis gives the desired triple family on all borrowed directions. Extra unused modes can be placed last in each one-particle ordering.

Finally take $`T=L^{-1+\eta}`$ and $`(b-2)(1/2+\zeta)\lt a'\lt 1-\eta`$. By (1)–(2) the respective bounds on $`D_G`$ for the last two rows are

```math
O(q^b/L),\qquad O(q^{2b}/L^2).
```

In each range of the table, $`T\sqrt{kD_G}=o(1/L)`$ and $`TD_G=o(q/L)`$. Consequently (3) and the bad-sign estimate give exactly the [signed margin and joint error](margin-regular.md#joint-error-and-calls) with (1) supplying $`H_G\ge cT/L^2`$ on the good labels. This proves all rows. The simultaneous use of small groups and a large comparison time depends on the mass bounds. Neither (1) nor the variance argument gives the same conclusion for unrestricted profiles.
