# Combining symmetric and Clifford comparisons on all depths

[Adaptive Clifford columns](margin-adaptive.md) · [Symmetric exterior columns](margin-exterior.md) · [Finite tests](../verification/verify_endpoint_multiscale.py)

The two mechanisms have different weaknesses. On balanced masses an adaptive Clifford column must cancel two oscillations in the real projection. A symmetric exterior column already cancels the real part. Its problem is an imbalance of the masses on opposite sides. Testing both mechanisms in the **same** circuit requires controlling both costs on the same inputs.

## Statement

Use the [adaptive column model](margin-adaptive.md#a-ceiling-on-the-update-itself), including (3) and (6) there. In the middle product also allow the [exterior rows](margin-exterior.md#extra-columns-and-statement) in any order with the Clifford rows. Use $`m`$ rows of each kind, $`1\le m\le Cq`$, allowing zero columns and padding to a common count by rescaling the weights. Require the size conditions after padding. Write the exterior active columns as

```math
(Z_l^{\rm ext})_i=u_i M_l(g_i^{\rm ext},a_l)/m,\quad
 r_a^2=m^{-1}\sum_l\|a_l\|^2,\qquad
 r^2=r_a^2+r_z^2\le c_*^2/m ,
```

with sufficiently small fixed $`c_*`$. The vectors $`g_i^{\rm ext}`$ use the unshifted grid. Require the [uniform moment and negative spectrum bounds (3)–(4)](margin-exterior.md#a-negative-eigenspace-for-arbitrary-row-weights) for these matrices, including the individual row estimates. Each active column has its own fixed circuit extraction as on the two linked pages. All rows act on one borrowed space. Both matrix families are real in the same orthonormal basis. If a family is absent, drop its representation and moment assumptions. We can allow $`L^{-20}`$ operator error per full active column on the tests.

**Theorem.** For zero initialized helpers and $`O(q)`$ calls this class satisfies

```math
\epsilon_*-\epsilon_{\rm worst}\le \operatorname{poly}(q)/L^3 .
```

The polynomial is large. The conclusion concerns the power of $`L`$. It includes either kind of row alone. It does not cover arbitrary tags, arbitrary correlated conjugations or arbitrary interleavings with other operations.

Use the [three ranges](margin-adaptive.md#the-inputs-and-two-gaps) with $`M=\lfloor q^{1024}\rfloor`$ in place of $`L^\gamma`$. Require the hypotheses on these tests and on the two transfers described below. Write $`\sigma=\sqrt M/L`$, $`Y=\sigma^2/L`$ and retain $`\lesssim_*`$ for bounds up to fixed powers of $`q`$. The large fixed exponents keep the error estimates separate.

## Separate the oscillations at logarithmic window count

We first adapt the [readout lemma](margin-adaptive.md#a-test-allowing-approximate-cancellation) to the particular direction and skew readouts used in its application. On this family the estimates (1)–(2) and $`\|v_0(t)-v_0(0)\|\le C\lambda`$ there continue to hold since the range lengths grow faster than every fixed power of $`q`$. Use

```math
k=\lceil .05 q/\ln q\rceil,\qquad d=k+10,\quad
 t_n=n/(20d),\qquad 0\le n\lt 5d.
```

The conclusion we need from (4) of that lemma, with removed rank fraction $`O(q^{-10})`$, is

```math
\max_{n,l}\|z_l(t_n)\|\le L^{.51}\sqrt M(\eta+L^{-10}).              \tag{1}
```

As in the lemma the vectors in this formula can include the scalar $`w`$ of the readout, bounded above and below by positive constants.

In the [low degree argument](margin-adaptive.md#low-degree-up-to-a-small-exceptional-rank) cut $`F`$ at $`q^{20}/\sqrt M`$ in the inverse remainder of order $`k`$. Each cut discards expected rank fraction $`O(q^{-38})`$ by the second moment there. The particular readouts involve $`O(q)`$ fixed circuit blocks with polynomial coefficients of degree below ten and norms polynomial in $`q`$. Counting nodes, sums, adjoints and remainder positions gives at most $`O(q^5)`$ cuts. Markov gives total rank fraction $`O(q^{-10})`$ with high probability. The weak-sign errors remain negligible since even factors of size $`(Cq)^{O(k)}`$ are polynomial in $`L`$. The retained remainder has norm at most

```math
\operatorname{poly}(q)(Cq^{21}/\sqrt M)^k=L^{-24.55+o(1)} .
```

Thus degree below $`d`$ suffices with operator error $`L^{-20}`$ after discarding these ranks. Allow also the common retained space for the grouped comparisons. Its discarded fraction is $`O(q^{-10})`$ with high probability by the same slot count, since the expected fraction is $`O(q^{11/5}\ln q/M)`$ plus the grid hits. This space works at all nodes because the window is the same. The $`O(q)`$ node sign estimates hold simultaneously by the exponential error bounds, and the bounds on masses and centers hold uniformly by domination.

Ordinary polynomial extrapolation from the first $`d`$ nodes to all $`5d`$ costs at most $`C^d`$ in the maximum norm. Indeed use Newton differences with coefficients $`\binom ni`$ and differences of order $`i\lt d`$ costing at most $`2^i`$. Cut any trace norm errors at $`q^{20}`$ times their bounds. Even removing $`O(q^{-10})`$ rank fraction per node leaves total removed fraction $`O(q^{-9})`$. In the [compression argument](margin-adaptive.md#separate-the-two-oscillations) the operator to normalized Hilbert–Schmidt ratio is at most $`C d\sqrt m`$ since each difference uses $`d+1`$ nodes. This times $`O(q^{-9/2})`$ vanishes. Interpolating thus gives the same polynomials $`P_z,H`$ as there with tolerance at most $`C^d\operatorname{poly}(q)(\eta+L^{-10})`$.

For the remaining separation let $`\omega=\nu(1-x_*)/3`$ and $`\rho_j=\exp(\mathrm i j\omega/(20d))`$, $`-2\le j\le2`$. If

```math
S_n=\sum_{j=-2}^2\rho_j^n p_j(n),\qquad \deg p_j\lt d ,
```

then each $`p_j`$ on these nodes has maximum norm at most $`(Cd)^{5d}\max_n\|S_n\|`$. Indeed apply $`\prod_{j\ne r}(E-\rho_j)^d`$ with forward shift $`E`$ to isolate $`r`$ on the first $`d`$ nodes at cost $`2^{4d}`$. Remove $`\rho_r^n`$ and invert $`\prod_{j\ne r}(\rho_r E-\rho_j)^d`$ on polynomials of degree below $`d`$. The constant factors cost at most $`(Cd)^{4d}`$ since all distinct gaps are at least $`c/d`$. Write $`E=I+\Delta`$. In the remaining inverse the negative binomial expansion stops before total order $`d`$ since $`\Delta^d=0`$. The absolute coefficients at order $`i\lt d`$ are bounded by $`\binom{4d+i-1}i(Cd)^i`$. The differences and evaluation of this polynomial from its first $`d`$ values cost at most $`C^d`$ as above, including extrapolation if a difference crosses the initial nodes. This proves the bound.

Both sines in the lemma have nonzero exponential coefficients of fixed magnitude at their respective frequencies. Use this bound twice in place of the two fixed inversions there. The first bounds the two gap components, the second all perpendicular components, still using the $`O(\lambda)`$ variation to keep just one loss of $`1/\lambda`$. The total extra factor is at most $`(Cd)^{10d}\operatorname{poly}(q)=L^{.5+o(1)}`$. This proves (1).

## Apply the balanced test to the whole product

Assume error at most $`\epsilon_*`$, as a larger error already proves the upper bound. Couple all the nodes with the same weak signs. On the retained space use [the signed gain calculation (7)](margin-adaptive.md#use-both-critical-signs). All product displacements are bounded by $`Cr`$, all quadratic remainders by $`Cr^2`$ up to negligible errors, by summing the column norms first. The bound on the signed imaginary term averaged over critical signs is now $`C\sigma r`$ up to negligible errors. For the exterior part use [its active projection bound](margin-exterior.md#test-the-full-product), since the sine vector is $`O(\sigma)`$ on the unshifted grid. The starting error in the gain is bounded by $`C q^2(Y+\sigma r/L)`$ from the two starting times.

The [marker block projection](margin-adaptive.md#displacement-cannot-disappear-into-the-offset) still gives displacement at least $`c r/\sqrt m`$ on a unit vector of the retained space up to negligible errors. In detail, after the projection onto blocks $`J`$ and subtraction of the weak mean, the leading Clifford terms are scalar plus real skew. The additional terms there, before multiplication by $`\sqrt{p_J}`$, are the real symmetric matrices

```math
m^{-1}\sum_l M_l(g_J^{\rm ext}-\bar g_w^{\rm ext},a_l) .
```

Their traceless parts are orthogonal to both the scalars and the real skews in normalized Hilbert–Schmidt inner product. By the exterior moment bounds their squared traceless norms are at least $`c\|g_J^{\rm ext}-\bar g_w^{\rm ext}\|^2 r_a^2/m`$, subtracting the square of the small normalized trace in the centered estimate. The sum with weights $`p_J`$ is at least $`c' r_a^2/m`$ by the same weak-cell variance calculation. Add the Clifford skew lower bound $`c' r_z^2/m`$. The column norm is $`O(r)`$, so at least $`c B/m`$ directions have singular value at least $`c r/\sqrt m`$. The common retained space misses only $`O(q^{-9})`$ in dimension fraction. As before $`Cr^2`$ is absorbed using the smallness assumption.

Averaging critical signs on this input and using unitarity gives at each node

```math
r^2/m\le C(\sigma r+q^2Y+q^2\sigma r/L),
 \qquad r\le C' q\sigma .                                           \tag{2}
```

In each separate signed gain the exterior linear term is independent of the critical sign and has norm $`O(\sigma r_a)`$, by symmetry and the bilinear formula for that term. Thus the same two signed inequalities still imply the skew test with tolerance at most $`C q^3(\sigma R+Y)`$ for $`R=\max_n r(t_n)`$. Here use (2) for the quadratic remainder, and the readouts use only the Clifford columns. By (1),

```math
\max_n r_z(t_n)\le C q^3 L^{.51}\sqrt M(\sigma R+Y).
```

If $`R\le\sigma/L`$, the balanced sign average already gives gain at most $`O_*(Y)`$ at some sign. Otherwise at a maximizing node $`r_z=o(R)`$ since $`q^3 L^{.51}M/L=o(1)`$. Thus $`r_a\ge R/2`$ there.

## Two opposite transfers

For each node make both transfers in advance in the analysis, using the same window and signs. In each occupied band multiply right and left masses by $`1+\tau b_\ell`$ and $`1-\tau b_\ell`$ respectively, with

```math
\tau=\pm q^{2000}/L,\qquad b_\ell=1,-1,0
```

in the first, second and third ranges respectively. Thus the total in each band is unchanged, the two sides remain balanced overall, and the phase at $`h`$ is exponentially small. The fixed input conditions on (6) and the exterior columns are required also here.

Write $`v_\tau`$ for the sine vector in either grid, with the grid indicated when needed. As in the [shifted grid calculation](margin-ramps.md#average-grids-coherently), the cutoff radius is unchanged and the cutoff imbalance reverses sign between transfers. Its magnitude is at most $`C|\tau|`$ in the window and it vanishes outside. Throughout the gap after the first range its magnitude is at least $`c|\tau|`$. Off-path coordinates and cutoff errors have norm $`O(\sigma)`$ because the masses are dominated by fixed multiples of the balanced ones. Thus, uniformly in nodes,

```math
\|v_\tau+v_{-\tau}\|\le C\sigma,\qquad
 c|\tau|/\sqrt M\le\|v_\tau\|\le C|\tau|/\sqrt M .
```

The lower bound uses the fixed positive lower bound on the sine of the path radius, and $`|\tau|/\sqrt M\gg\sigma`$. For the exterior compression the vector $`\sum_i u_i\operatorname{Im}(y_i)g_i^{\rm ext}`$ is a fixed positive multiple of the unshifted sine vector to exponential accuracy as in the [exterior test](margin-exterior.md#keep-one-input-space-for-the-three-draws).

On the balanced event above, except on a further set of probability $`o(1)`$, the changes of all row weights have norm $`O_*(L^{-2})`$ simultaneously at the nodes. Indeed apply the [odd transfer estimate](margin-exterior.md#a-weight-change-forced-by-the-actual-unitary) to the exterior readout at $`h`$ and to both fixed circuit blocks used for $`A_l,B_l`$ in the [Clifford readout](margin-adaptive.md#extract-the-unknown-direction). In each changed lower block the odd multiplier on band $`\ell`$ costs at most

```math
C|\tau|s^{-1}\min(2^\ell|\xi|,(2^\ell|\xi|)^{-1})
```

at nonzero frequency $`\xi`$, since the per-band masses are $`O(1/s)`$. Summing and taking the resolvent difference gives root mean square normalized Hilbert–Schmidt change $`O_*(|\tau|/s)=O_*(L^{-2})`$. Markov with a fixed additional power of $`q`$ covers all nodes and rows. For the exterior weights use the individual matrix lower bound. For the Clifford weights first use $`A_l-B_l`$ and $`\|d_g(\tau)-d_g(0)\|\le C|\tau|`$ by total variation. The latter change multiplies the baseline $`\|z_l\|\le\sqrt m R=O_*(L^{-1})`$ by (2). Left multiplication by $`\Gamma(d_g(\tau))`$ scales every singular value by $`\|d_g(\tau)\|\asymp1`$. This proves the weight bound without differentiating the arbitrary offsets. The high probability estimates intersect the balanced events, so fix one draw meeting them all.

At the maximizing node average the two critical signs **separately for each transfer**. This drops the Clifford skew and the offset in the linear term. Use the baseline weights in both remaining linear terms at cost $`O_*(L^{-3})`$, since both sine vectors have norm $`O_*(L^{-1})`$. The starting gain errors are $`O_*(Y)`$, using the same unmarked slots and the new sine bound. The quadratic remainders cost $`O(R^2)+O_*(Y)`$. The scalar in the Clifford term is a fixed positive coefficient times $`v_\tau\cdot\bar z`$. In the exterior term it is a fixed positive coefficient times $`(1-2p)v_\tau^{\rm ext}\cdot\bar a`$, where $`p`$ is the exterior occupancy fraction. Coefficients may use their limiting values up to exponentially small errors, since total mass and exceptional mass are fixed and the weak masses are exponentially small. The sum of these scalars for one of the two transfers is at most $`C\sigma R`$ by the opposite-transfer estimate. On that transfer choose a retained unit vector in the negative eigenspace of the centered exterior term, of dimension at least a fixed fraction of $`B`$. The average gain is bounded above by

```math
C\sigma R-c\frac{|\tau|R}{\sqrt{M m}}+C R^2+O_*(Y).
```

The negative term pays for the first and third terms by (2) and $`q^{2000}/(M q^{3/2})\to\infty`$. Some critical sign therefore has gain at most $`O_*(Y)`$. Conversion of real overlap to joint error proves the theorem since $`Y=M/L^3`$ and $`M`$ is a fixed power of $`q`$.
