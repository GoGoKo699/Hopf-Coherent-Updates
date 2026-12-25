# An unknown mass split in the cosine prediction

[Cosine comparison](margin-cosine.md) · [Compressed columns](endpoint-words.md#internal-sums-as-compressed-columns) · [General bounds](endpoint-margin.md)

The profile in the cosine comparison can depend on an unknown scalar. On some examples producing the predicted vector to the required accuracy costs order $`(\ln L)/\ln\ln L`$ calls. The lower bound here concerns this intermediate operation only. A circuit for the original update can choose a different operation.

## Compute one scalar inside the circuit

Use the [comparison hypotheses](margin-cosine.md#a-sufficient-condition) with $`R=1`$ on the zero tree with unit response supported on the high markers. Thus $`m_H=1`$ and the [restricted rotations](endpoint-words.md#restrict-the-response-to-a-set-of-markers) are exact. Allow

```math
P_d(h)=u_d(h)+t\,v_d(h)
```

with arbitrary known bounded coefficients $`u_d(h),v_d(h)`$. Here $`t`$ is a bounded scalar admitting a fixed-cost internal factor $`T`$ with

```math
\|T\|\le1,\qquad \|T-(t/B)I\|\le C K
```

for some fixed divisor $`B\ge 1`$ chosen so $`|t|\le B`$. This requires a unitary with active block $`T`$, with the unused output routed to separate data labels as in the [column construction](endpoint-words.md#internal-sums-as-compressed-columns). The implementation must be movable to any copy of its $`O(n+1)`$ data labels and act as the identity on the other labels. No value of $`t`$ is supplied.

For example $`t`$ can be a known affine function of the mass in the prefix of $`h`$ at one prescribed depth. At this depth, multiply the internal sum of prefix Clifford tags by the [selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) for the candidate prefix tag in both orders and take half their sum. The anticommutator gives the desired scalar times identity up to $`O(K)`$. All the labels and any constants in this computation have fixed divisors.

**Claim.** The same $`cD`$ improvement holds, with $`O_\beta(q)`$ calls and zero initialized helpers. The additional cosine comparison takes $`O((\ln L)/\ln\ln L)`$ calls, with constants depending on the fixed bounds. The promise (1) on the cosine page is tested at the actual $`t`$. Thus the amount of mass on opposite sides of a gap can vary by a constant even for very small $`D`$.

## Evaluate the polynomial using one sequence of powers

On the path the prediction before division by $`\sqrt L`$ is

```math
\sin(u_d+tv_d)+(A_d-u_d-tv_d)\cos(u_d+tv_d).
```

Holding the actual $`A_d`$ fixed while expanding the prediction, its Taylor coefficients at $`t=0`$ have form $`a_{jd}+b_{jd}A_d`$, with $`|a_{jd}|+|b_{jd}|\le C H^j/j!`$ uniformly for fixed $`C,H`$. This follows by differentiating, absorbing the extra factor $`j+1`$ by increasing $`H`$. Write $`\Gamma(p(t))=\sum_{j\ge0} t^j Q_j`$ with these coefficients on the path divided by $`\sqrt L`$, then applied to the Clifford generators. Since the Clifford map preserves the Euclidean norm on real vectors, truncating at $`m=\lceil 8\ln L/\ln\ln L\rceil`$ costs $`O(L^{-3})`$. Indeed $`j!\ge (j/e)^j`$ and the tail ratio is eventually below $`1/2`$.

For $`c_j=C'(BH)^j/j!`$ with a large enough fixed $`C'`$, realize a contraction $`U_j`$ approximating $`B^j Q_j/c_j`$ to $`O(K)`$ by the [linear prediction construction](margin-cosine.md#remove-the-real-skew-term). The normalized coefficients are uniformly bounded. Each $`U_j`$ costs a fixed number of calls regardless of $`j`$, since the candidate data for that coefficient are known and only the term linear in $`A_d`$ uses a mass sum.

We need the active block

```math
\frac{1}{S_m}\sum_{j=0}^m c_j U_j T^j,\qquad S_m=\sum_{j=0}^m c_j .
```

Both $`S_m`$ and $`\sum_j j c_j`$ are bounded by fixed constants. Telescoping powers of contractions shows that after restoring the divisor the error is $`O(K+L^{-3})`$.

Split off the $`j`$th output from a continuing data label immediately before the next application of $`T`$. With $`s_j=\sum_{i=j}^m c_i`$, use amplitudes $`\sqrt{c_j/s_j}`$ to the new label and $`\sqrt{s_{j+1}/s_j}`$ to continue. At $`m`$ take all the remaining amplitude. Inductively the new label carries $`\sqrt{c_j/S_m}\,T^j`$ on the specified input column. Apply $`U_j`$ on its own label and combine the successful outputs by a known row with entries $`\sqrt{c_j/S_m}`$. Every operation uses fresh failure labels disjoint from future active labels. This implements the displayed block in $`m`$ applications of $`T`$ and $`m+1`$ individual coefficient computations. There is no simultaneous call on different sectors. All labels fit in the data space since $`O((m+1)(n+1))`$ suffice. This is an isometry column used in conjugations, with no promise on the actual data input.

The error $`O(K+L^{-3})`$ multiplies the right Clifford factor of norm $`O(\sqrt D+K)`$ in the comparison. The $`L^{-3}`$ term is negligible relative to $`\sqrt D`$ because $`D\ge c_0J`$. The constant number of conjugations for $`R=1`$ and the same signed estimates therefore prove the claim.

## Cost of recovering the real component

Here is a matching order for a specific approximation task. A circuit must provide a fixed input-output block approximating $`\Gamma(v_0)/B_0`$ in operator norm to $`O(\sqrt D)`$ on every response below, where $`B_0\ge1`$ is a fixed sufficiently large constant and $`v_0`$ is the [real phase vector](margin-cosine.md#predict-the-real-component). The block is taken by fixed isometries independent of the objective and can include an identity on additional borrowed space. This is stronger than asking for a particular signed gain.

Take $`n=2^L-2`$, $`k=\lfloor q/(100\ln q)\rfloor`$ and $`h`$ with alternating bits starting with $`01`$. Use two windows each of $`2r`$ consecutive depths, starting at $`\lfloor L/3\rfloor`$ and $`\lfloor 3L/5\rfloor`$, with $`r=\lfloor L/(64 kq)\rfloor`$. Give the two windows total masses $`(1-x_*)(1-t)/2`$ and $`(1-x_*)(1+t)/2`$ respectively, $`-1/2\le t\le1/2`$. Within each window split equally among its siblings, and within each sibling use uniform leaf masses. Give $`h`$ mass $`x_*`$. Choose arbitrary signs on the square roots and use the [swapping reflection](live-law.md#centers-and-scales).

Each window is balanced. Up to exponentially small errors $`A_d`$ is affine in $`t`$ at every depth by weak linearization, with bounded known coefficients. The total remaining mass in the gap gives $`t`$ by the prefix calculation above. The centers are $`O(1/r)`$ and negligible in the gap. Uniform subdivision gives $`D\asymp1/(rL)\asymp kJ`$, and $`K`$ is exponentially small. Thus (1) holds for $`R=1`$. By (2) on the cosine page and the polynomial construction the desired block is available to the specified accuracy. The divisor can be fixed independently of $`m`$ by a final known attenuation.

For the lower bound take the unit vector $`e`$ uniform on the path coordinates of the gap, zero elsewhere. With $`s`$ the number of gap depths, $`\kappa=\beta^2/(4z)`$ and $`\alpha`$ as on the cosine page,

```math
e\cdot v_0=\sqrt{s/L}\,\sin(\theta+\omega t)+O(e^{-cL}),\qquad
\omega=\kappa(1-x_*)/2,\quad\theta=\alpha(x_*)+\omega .
```

Indeed the nearer window in marker distance supplies all the remaining weak mass. Here $`s/L`$ is bounded below, $`\omega\gt 0`$ and $`\sin\theta`$ is bounded away from zero for the fixed $`\beta`$.

Take the real normalized trace after multiplying the proposed block by $`\Gamma(e)`$, and average over the signs of the square roots. The Clifford trace recovers $`e\cdot v_0/B_0`$. Each query entry is a polynomial of degree at most two in the signed response coordinates, since the objective is $`I-|x-v\rangle\langle x-v|`$. Controlled calls and inverses obey the same bound. A circuit with $`Q`$ calls gives degree at most $`2Q`$. Only even powers of each coordinate survive sign averaging, leaving a polynomial in $`t`$ of degree at most $`Q`$ because every squared coordinate is affine. Thus a polynomial of degree at most $`Q`$ approximates $`\sin(\theta+\omega t)`$ on this interval to $`O(\sqrt{kq}/L)`$.

Let $`j`$ be the smallest positive even integer greater than $`Q`$. Take the $`j`$th forward difference at $`-1/2`$ with spacing $`1/j`$. It vanishes on the polynomial. On the sine its absolute value is $`|\sin\theta|\,(2\sin(\omega/(2j)))^j`$, by taking the imaginary part of the exponential difference. The sum of the absolute coefficients is $`2^j`$. Thus the uniform error is at least $`c(c'/j)^j`$, forcing $`Q=\Omega((\ln L)/\ln\ln L)`$. This matches the upper order for the specified block. The lower bound does not apply to circuits that improve the threshold by other means.
