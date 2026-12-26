# A polynomial of many internal coordinates in linear call count

[Application to unknown profiles](margin-regular.md) · [Clifford powers](margin-sine.md) · [Finite tests](../verification/verify_endpoint_multiscale.py)

The task is to evaluate a known matrix-valued polynomial of a vector of internal mass sums. The number of monomials can be much larger than the number of calls. A direct product of $`d`$ fermionic creation operators has rank fraction $`2^{-d}`$. Summing over different sets of $`d`$ factors with known signs gives a constant fraction of useful singular values. This lets us reuse the full borrowed register without preparing a vacuum.

## Block to be realized

Put $`q=\lceil\ln L\rceil`$ and let $`D=O(q/\ln q)`$. Let $`v`$ be a real vector of at most $`L^{O(1)}`$ coordinates, of bounded norm. Use finite real exterior spaces with creation and annihilation $`a^\dagger,a`$, as in the [prefix comparison](endpoint-prefix.md#a-symmetric-operator-on-arbitrary-borrowed-inputs), this time using **all** degrees. For $`N=O((D+1)^2)`$ take $`N`$ disjoint copies of the coordinate list, each with a further mode $`*`$, in one exterior space. All modes obey the canonical anticommutation relations across copies as well. Write

```math
X(v)=\sum_{\nu=1}^{N}a^\dagger_{\nu *}a_\nu(v).
```

The norm is at most $`N\|v\|`$. Suppose a unitary has a selected block $`X(v)/(B N)`$, for fixed $`B\ge1`$, with a fixed number of calls. We require that in the ideal restricted-rotation calculation this unitary can be placed on fresh sectors of $`O(n+1)`$ data labels and fixes all earlier sectors outside its chosen labels. We allow block error $`O(K)`$ after division, with both the intended and actual blocks contractions. We verify this hypothesis for the [application](margin-regular.md#the-available-vector). All other spaces used for the calculation below are borrowed factors or spare data labels in the [compressed-column model](endpoint-words.md#internal-sums-as-compressed-columns).

Consider a polynomial

```math
P(v)=\sum_{j=0}^D \frac1{j!}\sum_{I\in\mathcal I_j}
      c_I\, H_I\,\prod_{l=1}^j v_{I_l},
\qquad A=\max\left(1,\sum_{j,I}|c_I|\right),
```

where $`I`$ ranges over finite lists of coordinate indices, allowing repeats and multiplicities. The $`H_I`$ are known real contractions on a common factor separate from the exterior modes. There is a selected block on the full borrowed space equal to $`P(v)/R`$ tensored with identity on the auxiliary modes, to error $`O((D+1)K)`$ **after division**, where

```math
1\le R\le A\,L^{o(1)} .
```

It costs $`O(D+1)`$ calls. This is a block identity and assumes no initialization on any borrowed factor. In particular the estimate allows $`A`$ to include the cost of adding matrices on distinct output coordinates. It makes no claim about the gate or classical compilation cost.

## A common output for all degrees

The case $`D=0`$ needs only a known dilation. Suppose $`D\ge1`$ and take $`N=8(D+1)^2`$. For each $`0\le j\le D`$, list $`I`$ of length $`j`$ and size-$`D`$ subset $`T=\{\nu_1\lt \cdots\lt \nu_D\}`$ of the copies, define

```math
S_T=\prod_{l=1}^D a^\dagger_{\nu_l *},\qquad
Y_{T,I}=\prod_{l=1}^j\Gamma_{\nu_l}(e_{I_l})\prod_{l=j+1}^D a^\dagger_{\nu_l *},\qquad
\Gamma_\nu(u)=a_\nu(u)+a_\nu^\dagger(u),
```

in increasing order. Put $`\mathcal D(Y)=[X(v),Y]`$. The relations give

```math
\mathcal D(\Gamma_\nu(e_i))=v_i a^\dagger_{\nu *},
\qquad \mathcal D(a^\dagger_{\nu *})=0,\qquad
\mathcal D^j Y_{T,I}=j!\, S_T\prod_{l=1}^j v_{I_l}.                  \tag{1}
```

Indeed $`X`$ is even, and ordinary commutation differentiates a product one factor at a time. The only surviving terms hit each of the first $`j`$ factors exactly once. The last $`D-j`$ creation operators commute with $`X`$.

Let $`J=\binom ND`$. There are signs $`\epsilon_T`$ such that

```math
S=\sum_T\epsilon_T S_T,\quad Y_I=\sum_T\epsilon_T Y_{T,I},\qquad
\|Y_I\|\le C\sqrt{J}\operatorname{poly}(q)
```

for every coordinate list, and $`S`$ has singular values at least $`\frac12\sqrt{J\,2^{-D}}`$ on at least a fixed positive fraction of the whole space.

### Many singular values of the output

Write $`\tau`$ for normalized trace and try independent fair signs. Orthogonality of different occupation changes gives $`\tau(S^\dagger S)=J2^{-D}`$ for every choice. In the fourth moment $`\mathbb E\tau((S^\dagger S)^2)`$ only paired indices survive. Two pairings give sums of traces of products of two initial projections or two final projections. These traces are $`2^{-|T\cup U|}`$ since the selected modes must be empty or filled, respectively. The remaining pairing is bounded by the same sum by $`|\tau(V^2)|\le\tau(V^\dagger V)`$ for $`V=S_T^\dagger S_U`$. The all-equal terms are nonnegative. For uniform independent subsets $`T,U`$,

```math
\mathbb E 2^{|T\cap U|}
=\sum_{j=0}^D \binom Dj\frac{(D)_j}{(N)_j}
\le (1+D/N)^D\le e^{D^2/N},
```

where $`(D)_j`$ is a falling factorial. Thus with probability at least $`3/4`$ the fourth moment on the register is at most $`12 e^{D^2/N}(J2^{-D})^2`$. Cauchy–Schwarz on singular values above half the indicated root mean square gives the required fixed fraction.

### Control the input for all lists

For fixed $`I`$ at most $`ND`$ distinct modes are used by its $`Y_{T,I}`$. By reordering the one-particle basis, the operator norm can be computed in dimension at most $`2^{ND}`$, with identity on the remaining modes. Each $`Y_{T,I}`$ is a contraction. For positive integer $`m`$, expansion into paired words gives

```math
\mathbb E\,\tau((Y_I^\dagger Y_I)^m)\le (2m-1)!!\, J^m\le(2mJ)^m .
```

Indeed a word contributing to the sign average must have every index appearing evenly often. Count all pairings and choices of indices, overcounting repetitions, and bound each normalized trace in absolute value by one. The probability that $`\|Y_I\|\gt 4\sqrt{mJ}`$ is at most $`2^{ND}8^{-m}`$. Take $`m`$ a sufficiently large multiple of $`ND+D\ln(2+\dim v)+1`$. This is polynomial in $`q`$ and the union over all $`(D+1)(1+\dim v)^D`$ possible lists costs less than $`1/4`$. Fix signs meeting both tests.

## Two sequences of powers

Suppress identity factors and put $`Z=X/(BN)`$. For $`0\le r,s\le D`$ form one known matrix of blocks

```math
M_{rs}=\frac{(-1)^s (BN)^{r+s}}{(r+s)!\,r!\,s!}
\sum_{I\in\mathcal I_{r+s}}c_I H_I\otimes Y_I
```

if $`r+s\le D`$, and zero otherwise. Expanding the commutator in (1) gives

```math
\sum_{r,s} Z^r M_{rs} Z^s=P(v)\otimes S .
```

The factors $`1/(r!\,s!)`$ account for the binomial coefficient and the $`j!`$ in (1). The other factorial is the Taylor divisor. By summing block norms,

```math
\|M\|\le 4\sqrt{mJ}\, A\sum_{j=0}^D\frac{(2BN)^j}{(j!)^2}
\le 4\sqrt{mJ}\, A e^{2\sqrt{2BN}}=:U .
```

The last estimate keeps the diagonal terms in a product of exponential series.

Use the [two power sequences](margin-sine.md#two-sequences-of-powers-suffice). Starting on a data label, split amplitude $`1/\sqrt{D+1-s}`$ of the continuing success component onto label $`s`$ just after power $`s`$, starting with power zero. Apply the block for $`Z`$ to the remaining component before the next split. The resulting column has selected entries $`Z^s/\sqrt{D+1}`$. On the left take the adjoint of the same construction with $`Z^\dagger`$ to give $`Z^r/\sqrt{D+1}`$ in the row. Between them dilate the known contraction $`M/U`$. Each stage uses fresh failure labels disjoint from later operations and the extra inputs to the final row are unused by the incoming column. This implements the sum divided by $`(D+1)U`$. Each power changes by at most $`O(DK)`$ under the assumed block errors. The normalized stack changes by this same order in norm, by summing the squared errors with weight $`1/(D+1)`$. This treats the middle matrix as a contraction.

## Recover every borrowed direction

Partition the auxiliary exterior space into a constant number of subspaces, each of dimension at most the number of good singular values of $`S`$. For each subspace use a known isometry into the good right singular space, zero on the other inputs. After the selected block, map the matching left vectors back, attenuating by the ratio of $`\frac12\sqrt{J2^{-D}}`$ to each singular value. These are known contractions. Add the resulting blocks with a fixed divisor by the [compressed-column rule](endpoint-words.md#internal-sums-as-compressed-columns). Thus the common $`S`$ is removed on every direction, with divisor at most

```math
C(D+1)\sqrt m\,2^{D/2} A e^{2\sqrt{2BN}}=A\,L^{o(1)}
```

since $`\sqrt N=O(D+1)=o(q)`$. There are $`O(D+1)`$ calls and $`O((D+1)(n+1))`$ data labels in the fixed-cost input model. No occupancy or singular subspace is assumed or measured.
