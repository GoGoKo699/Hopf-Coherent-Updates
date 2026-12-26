# An unknown distribution of mass across depths

[General bounds](endpoint-margin.md) · [Polynomial implementation](margin-polynomial.md) · [Distance bands](margin-bands.md) · [Translated profiles](margin-ramps.md) · [Finite tests](../verification/verify_endpoint_multiscale.py)

A single circuit uses all depth scales without receiving a mass profile, a window length or the locations of any occupied depths. The sufficient condition bounds how much mass can lie in a short interval. It permits sparse sets of occupied depths. The unrestricted exponent remains open.

## The promise and the gain

Take the [ordinary real live model](threshold.md#the-sharp-infimum) with $`0\lt \beta\le1/8`$ fixed, $`L=\lceil\log_2(n+2)\rceil`$ and $`q=\lceil\ln L\rceil`$. Use the [starting circuit](margin-strata.md#starting-point-and-budgets) before grouped corrections. In its concentration regime let $`w_d`$ be the squared response mass in the sibling of the depth-$`d`$ prefix of the exceptional marker $`h`$, using the proof's padded dominant list. In that regime only, assume for fixed $`1/2\lt s\le1`$, $`0\le b\lt 2`$ and $`C\gt 0`$ that

```math
\sum_{d\in I} w_d \le C (q^b |I|/L)^s
 \quad\text{for every nonempty interval }I\subseteq\{1,\ldots,L\}.     \tag{1}
```

This is a Hölder bound on the cumulative mass. There are no additional assumptions on the distribution below a sibling, signs, side balance or monotonicity.

**Theorem.** For any fixed

```math
0\lt \eta\lt \frac13\min\{2-1/s,\,2-b\}
```

and all sufficiently large $`L`$, the worst-case joint error on the promised class is at most

```math
\boxed{\epsilon_*(\beta)-c_{\beta,C,s,b,\eta} L^{-3+\eta}}
```

with zero initialized helpers and $`O_{\beta,C,s,b,\eta}(q)`$ objective calls. In particular $`s=3/4`$ and $`b=1`$ permit $`\eta=1/5`$. The circuit is fixed for the old tree and the promise parameters. It works on every borrowed input, allowing arbitrarily large finite borrowed spaces and unrestricted known gates.

Two examples illustrate the range.

- For $`s=1`$ the condition is just $`\max_d w_d\le C q^b/L`$. At $`b=3/2`$ this includes arbitrary unequal masses of that size in a moving interval of length $`\asymp L/q^{3/2}`$ or scattered throughout the list. Every $`0\lt \eta\lt 1/6`$ is allowed.
- Partition a fixed middle fraction of the depths into $`\lfloor L^a\rfloor`$ roughly equal bins, $`s\le a\lt 1`$, and put masses bounded by $`C' L^{-a}`$ at one arbitrary position per bin. An interval meets at most $`O(1+|I|L^{a-1})`$ bins, proving (1). For a family where the starting sibling estimate alone gives no fixed improvement in the exponent, use $`\lfloor L/q^{10}\rfloor`$ such bins and masses of order $`q^{10}/L`$. This satisfies (1) for every fixed $`s\lt 1`$ and the sum of squared sibling masses is of order $`q^{10}/L`$.

## The available vector

Use the starting notation $`K,E,Y`$, $`x_i=u_i^2`$, $`\alpha_i`$, path radius $`A_d=\sum_{i:c_d(i)=c_d(h)}\alpha_i`$, and path center $`C_d`$. Here $`c_d(i)`$ is the prefix of marker $`i`$ and $`A_0=\sum_i\alpha_i`$. On the path $`A_{d-1}-A_d`$ is the radius removed at depth $`d`$ and lies between zero and $`C_\beta w_d`$. Set $`P=2^{\lceil\log_2(L+1)\rceil}`$ and hold $`A_d=A_L`$ for $`L\lt d\lt P`$. Put $`J=\log_2 P`$ and for $`1\le l\le J`$, $`0\le j\lt 2^l`$ set

```math
t_{lj}=jP/2^l,\quad t_{00}=0,\quad
b_{lj}=A_{t_{lj}}-A_{t_{l-1,\lfloor j/2\rfloor}}.
```

Thus

```math
A_d=A_0+\sum_{l=1}^J b_{l,\lfloor 2^l d/P\rfloor},\qquad
|b_{lj}|\le C'\min(1,q^{bs}2^{-sl}).                                               \tag{2}
```

The bound follows from (1), since the difference is either zero or a sum over at most $`P/2^l`$ depths.

Define the internal vector $`v`$ to have entries $`v_{00}=A_0`$ and

```math
v_{lj}=\frac{b_{lj}}{(l+1)2^{l/2}}.
```

Its norm is bounded uniformly even without (1). We claim the block $`X(v)/(BN)`$ of the [polynomial lemma](margin-polynomial.md#block-to-be-realized) is available with fixed $`B`$, a fixed number of restricted rotations and $`O(K)`$ error after division.

For marker $`i`$ use the tag vector with entry one for the total and, for each $`l,j`$, entry $`1/((l+1)2^{l/2})`$ at the coordinate for prefix $`c_{\min(t_{lj},L)}(i)`$ in that slot. Its squared norm is at most $`1+\sum_{l\ge1}(l+1)^{-2}`$. Apply $`X/N`$ to each such known vector to obtain matrix tags of bounded norm. The [Hermite weights](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) yield the sum with weights $`\alpha_i`$ up to $`O(K)`$, with a fixed divisor. The estimate is independent of the number of coordinates.

For any candidate address, extract just its prefix in each slot, retaining the total. In these normalized coordinates subtract the parent in each slot with coefficient $`l/(\sqrt2(l+1))`$, using the total as the parent at $`l=1`$. This bounded linear map produces $`v`$ for the correct address. Indeed each parent is copied only twice. Divide by a constant and pad the domain and range with zeros. The contraction is the average of two orthogonals on a doubled space by taking a dilation and reversing the sign on its extra output for the second orthogonal. Apply each orthogonal to the coordinate modes in every copy and fix the star modes. Conjugation by its exterior lift sends $`X(u)`$ to $`X(Ou)`$. Select the two conjugating factors separately using the [marker selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker). All errors are $`O(K)`$ on the divided block. The unused modes require no initialization. Only $`O(L)`$ final coordinates are used by the polynomial, regardless of the larger space used for the tags. These are [compressed columns](endpoint-words.md#internal-sums-as-compressed-columns), so the required placement on fresh data labels is available.

## Predict a group of depths

Choose fixed $`\gamma\gt \eta`$ close enough to $`\eta`$, then $`0\lt s'\lt s`$ with $`bs'\lt 1`$ and $`\zeta\gt 0`$ sufficiently small, that

```math
\gamma+2\eta\lt s,\qquad
 a=\frac{1+\zeta}{2s'}+\frac\gamma2 \lt  1-\eta .                    \tag{3}
```

This is possible since $`3\eta\lt 2-1/s\le s`$ and $`b\lt 2-3\eta`$. In particular we may choose $`s'\gt 1/(2-3\eta)`$. Take $`k=\lceil L^\gamma\rceil`$. On any ordered tuple $`G=(d_1,\ldots,d_k)`$ of depths, including repeats, we seek

```math
p_G=k^{-1/2}\sum_{r=1}^k\sin A_{d_r}\,e_{r,c_{d_r}(h)}.
```

First compute the Clifford operator of the vector on $`k`$ slot coordinates. A final permutation of the modes taking each slot to its path coordinate is implemented by exterior conjugation with the same selector, at fixed cost and divisor.

In each slot expand the sine at zero through degree $`D=\lceil3q/\ln q\rceil`$ using (2). In a degree-$`m`$ term keep exactly the ordered level tuples $`(l_1,\ldots,l_m)`$ satisfying

```math
\sum_{i=1}^m l_i\le H=\lceil(1+\zeta)\log_2 L/s'\rceil ,
```

using level zero for the total. The degree tail is $`L^{-3+o(1)}`$. By (2) the omitted tuples over all degrees contribute at most

```math
2^{-s'H}\exp\left(C'\sum_{l\ge0}2^{s'l}\min(1,q^{bs}2^{-sl})\right)
 \le L^{-1-\zeta}\exp(O(q^{bs'}))=L^{-1-\zeta+o(1)}
```

per slot before normalization, increasing $`C'`$ for level zero. Indeed weight each factor by $`2^{s'l}`$ and sum the absolute Taylor series. Split the geometric sums at $`\lfloor b\log_2 q\rfloor`$ and use $`bs'\lt 1`$. Choose $`\zeta\lt 1`$. The normalized Euclidean error is $`O(\delta)`$ for $`\delta=L^{-1-\zeta/2}`$, which is also the Clifford operator error.

For each tuple use the coordinate of $`v`$ in (2) at the specified depth and level. The coefficient magnitude excluding the Taylor factorial is bounded by

```math
k^{-1/2}\,2^{H/2}\prod_{i=1}^m(l_i+1)
 \le k^{-1/2}\,2^{H/2}(1+H/m)^m .
```

The matrix factor is the slot generator. There are at most $`\binom{H+m}m`$ tuples at degree $`m`$. Both this number and $`(1+H/m)^m`$ are at most $`(e(1+H/D))^D=L^{o(1)}`$ for $`1\le m\le D`$. Summing over degrees and slots gives

```math
A\le\sqrt k\,2^{H/2}L^{o(1)}=L^{a+o(1)}
```

in the polynomial lemma. Fix $`a\lt a'\lt 1-\eta`$. With a common divisor $`R=L^{a'}`$ the implemented prediction $`\widehat P_G/R`$ satisfies

```math
\|\widehat P_G-\Gamma(p_G)\|\le C(RK+\delta),\qquad
 \|\widehat P_G\|\le R .                                           \tag{4}
```

Indeed the factor $`D+1`$ on the substitution error, the final permutation and all fixed divisors fit in the strict exponent slack before padding. The second bound holds globally. The cost is $`O(q/\ln q)`$ restricted rotations. Here and below actual replacements by physical words are charged at the end.

## Compare on the same tuple

Work in concentration. Use the [starting bounds](margin-strata.md#starting-point-and-budgets) at $`\lambda=L^{-4}`$, in particular

```math
Y\ge c\left(\frac qL|\phi_h|^2+\frac{q^2}{L^2}\sum_d w_d^2\right),
 \qquad \sum_d w_d\ge3/4 .
```

Write $`h_d=c_d(h)`$, $`m_{dc}=\sum_{i:c_d(i)=c}x_i`$ and $`D_d=\sum_{c\ne h_d}m_{dc}^2`$. Every off-path cell is contained in a sibling from depth at most $`d`$. Since the total mass is at most one, (1) gives

```math
w_d^2\le D_d\le\max_l w_l\le C q^{bs}L^{-s}.
```

For a tuple $`G`$ let $`\mathbb E_G`$ denote its empirical average with repetitions. Put

```math
\begin{aligned}
 g_i&=k^{-1/2}\sum_r e_{r,c_{d_r}(i)},&
 b_{rc}&=k^{-1/2}\operatorname{sgn}(c-h_{d_r}) m_{d_r c},\\
 v_0&=\sum_i \sin\alpha_i\cos\phi_i\,g_i,&
 v_1&=\sum_i \sin\alpha_i\sin\phi_i\,g_i,\\
 D_G&=\|b\|^2=\mathbb E_G D_d,&
 V_G&=\|v_1\|^2,\qquad U_G=\mathbb E_G C_d^2 .
\end{aligned}
```

The [interval identities](endpoint-prefix.md#a-linear-moment-on-each-interval) give path coordinates $`\sin A_d\cos C_d/\sqrt k`$ and $`\sin A_d\sin C_d/\sqrt k`$. Each off-path coordinate is bounded by $`C m_{dc}/\sqrt k`$. Since $`A_d\ge\alpha_h\ge c_\beta\gt 0`$ and $`A_d,|C_d|\le1.6`$, we have

```math
V_G\ge c U_G,\qquad
 \|v_0-p_G\|\le C\left(\sqrt{D_G}+\sqrt k\,U_G\right).              \tag{5}
```

For the last estimate use $`1-\cos C_d\le C_d^2/2`$ and $`(\mathbb E_G C_d^4)^{1/2}\le\sqrt k\,U_G`$. If $`|\phi_h|\le\alpha_h/2`$ then $`v_1\cdot b\ge cD_G`$, because every off-path interval lies to one side of $`[-\alpha_h/2,\alpha_h/2]`$. Always $`|v_1\cdot b|\le C D_G`$.

Take the [local prefix comparison](margin-digits.md#two-comparisons-in-a-group) at time $`t=1/(M_\beta L)`$ for fixed sufficiently large $`M_\beta`$. It gives signed linear gain at least $`ct V_G-CtK`$ with scaled norm $`O(t(\sqrt{V_G}+\sqrt K))`$. Only the prefix comparison there is used. Repeated depths have separate slot coordinates, so the interval argument and $`\|g_i\|=1`$ apply unchanged.

Use the [cosine comparison](margin-cosine.md#remove-the-real-skew-term) at time $`T=L^{-1+\eta}`$, with column

```math
W=\left[F\big((\Gamma(g_i))_i\big)-F(I)\widehat P_G/\sin\Phi_*\right]\widehat B_G ,
```

where $`\widehat B_G=\Gamma(b)+O(K)`$ uses the side selector in that proof. With ideal restricted rotations the column has norm $`O(\sqrt{D_G}+RK)`$ in concentration and $`O(R)`$ globally. The signed projection of the skew $`W x^\dagger-xW^\dagger`$ for either sign $`\tau=\pm1`$ is

```math
\frac{d_*}{N_0^2}
 \left[2(v_1\cdot b)I+\tau\mathrm i[\Gamma(v_0-p_G),\Gamma(b)]\right]
 +O\left(RK+(\sqrt K+\delta)\sqrt{D_G}\right).
```

Here $`x`$ is the physical root, $`d_*=\sqrt{z_*}\sin\Phi`$ and $`N_0`$ is the critical normalization. As in the [stratified estimate](margin-strata.md#the-cosine-term), replace the right factor first at cost $`O(RK)`$, then use (4) against the exact right factor. The remaining list and anchor errors of order $`\sqrt K`$ multiply $`\sqrt{D_G}`$.

Average a fixed number of known conjugates on the internal register, leaving the tuple label invariant. The commutator is trace zero. The [uniform orthogonal estimate](margin-cosine.md#remove-the-real-skew-term), after tensoring with a sufficiently large identity, reduces its norm to at most any fixed small multiple of $`\|v_0-p_G\|\sqrt{D_G}`$, simultaneously for all tuples and responses. Use (5) and spend a fraction of the positive $`TD_G`$ term. Three further bounds suffice.

- When $`|\phi_h|\gt \alpha_h/2`$, allowing a positive $`cTD_G`$ costs $`O(TD_G)=O(q^{bs}L^{-1+\eta-s})=o(Y)`$ since then $`Y\ge c q/L`$.
- The center loss is $`O(T\sqrt{kD_G}\,U_G)=o(t)V_G`$ by (3).
- The scaled prediction and list errors cost at most an arbitrarily small fixed fraction of $`TD_G`$ plus $`O(K+T\delta^2)`$ by Young's inequality and $`TR=o(1)`$.

Thus before a small common strength the combined signed linear gain on the entire label is bounded below by

```math
c H_G-C K-o(Y)-C T\delta^2,\qquad H_G=V_G/L+TD_G.                 \tag{6}
```

The sum of the scaled column norms is $`O(\sqrt{H_G+K})`$ and is bounded globally by a constant.

## Supply good tuples on every input

Let $`p`$ be the least power of two at least $`L`$. Use all $`p^k`$ labels, mapping each slot $`j\in\{1,\dots,p\}`$ to $`1+((j-1)\bmod L)`$. A uniform label gives independent depths, each with probabilities between $`1/(2L)`$ and $`2/L`$. This is a counting device. No label is initialized or sampled.

If $`\sum w_d^2\ge L^{-1+\eta}`$ the starting gain $`Y`$ already suffices. Otherwise one draw of $`w_d`$ has mean at least $`3/(8L)`$ and second moment at most $`2L^{-2+\eta}`$. The variance of the mean on a uniform tuple is at most $`2L^{-2+\eta}/k=o(L^{-2})`$. By Chebyshev at least three quarters of all labels have $`\mathbb E_G w_d\ge 3/(16L)`$ for large $`L`$. On each of them

```math
H_G\ge TD_G\ge T(\mathbb E_G w_d)^2\ge c T/L^2 .
```

Use a sufficiently large **constant** number $`r`$ of known changes of basis $`U_l`$ on the labels tensored with a redundant factor. For every set of at least three quarters of the labels, the corresponding projection $`\Pi`$ satisfies $`r^{-1}\sum_l U_l^T\Pi U_l\succeq cI`$. Indeed the [Haar bound](margin-zero.md#mixing-the-borrowed-labels) gives deviation at most $`C(r^{-1/2}+r^{-1})`$ from the normalized trace for the average. Increase the redundant dimension to take a union bound over all subsets. Write $`[H]`$ for the diagonal tuple weights tensored with identities. For every borrowed unit vector $`\xi`$ we now have

```math
h_\xi=r^{-1}\sum_l\langle U_l\xi,[H]U_l\xi\rangle,\qquad
 Y+h_\xi\ge c T/L^2.                                              \tag{7}
```

The same bases work in both cases.

## Joint error and calls

Use strength $`u=\kappa/r`$ on each row for a fixed small $`\kappa\gt 0`$. The [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) with middle sine proportional to $`ut`$ or $`uT`$ times the corresponding divisor give displacement $`O(u\sqrt{H_G+K})`$ and remainder $`O(u^2(H_G+K))`$ after the linear terms in each ideal label. This uses $`1-\cos\theta=O(\sin^2\theta)`$ at small angles. The prefix divisor is $`O(L)`$ and the cosine divisor $`O(R)`$, so all middle sines are $`O(u)`$. The global displacement is $`O(u)`$.

All tuple branches have the same sequence of ideal restricted rotations. Only known tags, dilations and routing change with the tuple. Use common failure sectors and common divisors across this direct sum, with $`O_\beta((q+1)(n+1))`$ data labels and a single objective port. The remaining registers are borrowed. In replacing the restricted rotations by physical words, subtract identity from the middle rotation inside each conjugation. The resulting telescope costs $`O(u j)`$ for the prefix and $`O(u q T R j)=o(u j)`$ for the cosine term, where $`j=m_H(1-m_H)\le K`$ in concentration. This estimate holds even with leakage between labels. The total call count including the starting circuit is $`O(q)`$.

For clarity, apply the [joint comparison](margin-strata.md#combine-the-estimates-on-arbitrary-inputs) before taking a worst case. On a unit data vector tensored with $`\xi`$, telescope the ideal rows and use Cauchy–Schwarz to bound displacement in either direction by $`C\kappa\sqrt{h_\xi+K}`$. In matrix elements between two such vectors, keep the first and last differences from identity on opposite vectors with unitaries between. Together with the within-row remainders this costs $`O(\kappa^2(h_\xi+K))`$. The signed linear gain (6) carries the positive factor $`\cos A_*`$. With $`\Xi=K+E+Y+\lambda`$, endpoint action errors cost $`O(\kappa(\sqrt{\Xi(h_\xi+K)}+\Xi))`$ and the complementary square completion costs $`O(\kappa^2(h_\xi+\Xi))`$. Spend a small fraction of $`\kappa h_\xi`$ on the mixed term and then choose $`\kappa`$ sufficiently small. The starting margin and complementary gap leave

```math
c(K+E+Y+h_\xi)-C(\lambda+T\delta^2).
```

Outside concentration fixed slack absorbs the global changes. Both losses are $`o(T/L^2)`$. Applying (7) and the [conversion to joint error](endpoint-rate.md#convert-the-margin-to-error) proves the theorem.

## Scope of the bound

A block of $`\lfloor L/q^{10}\rfloor`$ consecutive depths carrying a fixed fraction of the mass violates (1) for every allowed pair $`s,b`$. Its sum of squared sibling masses can be of order $`q^{10}/L`$, too small for the starting sibling estimate to give a fixed gain in the exponent. In such cases discarding the fine interactions in (2) is unjustified. The [moving-split obstruction](margin-wide.md) rules out simply predicting the same radii to the indicated tolerances on all stratified groups of polynomial size with a polynomial divisor. A [test on the full update](margin-combined.md) also limits two kinds of all-depth correction used together. The unrestricted problem allows other comparisons.
