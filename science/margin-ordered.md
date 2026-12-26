# Ordered comparisons between two markers

[Improvement bounds](endpoint-margin.md) · [Matrix masks](margin-masks.md) · [Finite tests](../verification/verify_endpoint_coherent.py)

One way to access all depths at once is to compare the two marker indices directly. A pair of marker columns with a common internal space of dimension $`rB`$ gives blocks $`K_{ij}=A_i B_j`$, where $`B`$ is the whole borrowed dimension. Each extra product adds its internal dimension to this width. A fixed matrix between the two columns can be absorbed into either factor. We test a sufficient condition that gives both signs of improvement **on each pair separately**. It requires polynomial width in $`L`$, even with polynomial losses in strength and arbitrary noncommuting matrix tags.

## The pair test

Let $`n=2^L-2`$ and fix $`b,c\ge0`$. Suppose the $`B`$ by $`B`$ complex matrices $`K_{ij}`$ have a factorization as above with $`\|A_i\|,\|B_j\|\le T=L^b`$. Write $`\operatorname{Re}K=(K+K^\dagger)/2`$ and $`\operatorname{Im}K=(K-K^\dagger)/(2\mathrm i)`$. Require, for every distinct pair and both signs,

```math
\operatorname{sgn}(i-j)\operatorname{Re}K_{ij}
           \ \pm\ \kappa\operatorname{Im}K_{ij}\succeq gI,
\qquad g=L^{-c},\qquad L^{-1/8}\le\kappa\le1.                 \tag{1}
```

Larger $`\kappa`$ can be reduced to one by convexity. For a skew on the markers with opposite blocks $`K_{ji}=-K_{ij}^\dagger`$, the two signed compressions of the pair at phases of separation $`\theta\in(0,\pi)`$ have the form (1) after dividing by the positive weight and $`\sin\theta`$, with $`\kappa=|\cot\theta|`$. Indeed for $`i\gt j`$ the block combination in the signed test is $`s\mathrm i(e^{-\mathrm i s\theta}K_{ij}-e^{\mathrm i s\theta}K_{ij}^\dagger)`$. Thus the requirement includes testing each pair at one fixed separation with nonzero sine and cosine. Global skew symmetry is unnecessary for the theorem.

**Theorem.** For $`M=1+\lceil4(c+2b)\rceil`$,

```math
r\ \gtrsim_{b,c}\ \frac{L^{1/[8(2^M-1)]}}{(\ln L)^2}.
```

If $`\kappa`$ is bounded below by a fixed positive constant, the 8 in the exponent can be replaced by 4, with a constant allowed to depend on that lower bound. This includes Hermitian blocks. No restriction is placed on $`B`$.

## Split the columns by binary choices

Use the first $`2^k`$ odd column indices, $`k=L-2`$. A uniform random leaf in this list determines a path down the balanced binary partition. Before bit $`s`$, choose the even row index between the two halves of the current node. Write $`A_s`$ for this row factor and $`D_s`$ for half the difference of the means of the column factors on the left and right halves, in that order. In particular $`\|D_s\|\le T`$. The Hermitian matrices

```math
Y_s=\operatorname{Re}(A_s D_s)
```

are between $`gI`$ and $`T^2 I`$ by (1). For this proof let $`\tau(X)=\operatorname{Tr}(X)/B`$, $`|X|_1=\tau\sqrt{X^\dagger X}`$.

Partition $`[g,T^2]`$ by the half-open bins $`[\lambda,\lambda L^{1/4})`$ with $`\lambda=gL^{j/4}`$ for $`0\le j\lt M`$, processed from the top down. For one bin write $`P_s`$ for its spectral projection in $`Y_s`$ and $`R_s`$ for the projection onto this and all lower bins. Put

```math
\rho=k^{-1}\sum_s\mathbb E\tau(P_s),\qquad
u=k^{-1}\sum_s\mathbb E\tau(I-R_s),\qquad
X_{st}=P_s A_s D_t/\lambda,\qquad
F(X)=\tau\log(I+X^\dagger X).
```

On $`\operatorname{ran} P_s`$ the real part of the quadratic form of $`X_{ss}`$ is at least the squared norm. Thus at least $`\operatorname{rank}P_s`$ singular values are at least one, and $`H=\sum_s\mathbb E F(X_{ss})\ge k\rho\ln2`$. For earlier rows $`s\lt t`$ we have

```math
F(X_{st})\le C\ln L\,\tau(I-R_s)+
                    |R_s A_s D_t R_s|_1/\lambda.                     \tag{2}
```

Indeed split $`XX^\dagger`$ using $`R_s`$ and $`I-R_s`$ between the factors. Apply [log determinant subadditivity](margin-masks.md#randomly-retain-levels), bounding the second term by its rank times a logarithm since $`\|X\|\le T^2/g`$. On the first term use $`\ln(1+x^2)\le x`$ for $`x\ge0`$ and $`P_s\le R_s`$.

## Bound the changes after the split

Fix the history just before $`s`$. From the first branch onward let $`\sigma=+1`$ on the left and $`-1`$ on the right. In each subsequent node let $`D`$ denote its mean column factor. On $`\operatorname{ran}R_s`$ the two processes

```math
Z^\pm=R_s\left(\sigma\operatorname{Re}(A_sD)
                        \pm\kappa\operatorname{Im}(A_sD)\right)R_s
```

are positive matrix martingales between $`gI`$ and $`2T^2 I`$. Their initial expected traces sum to $`2\tau(R_sY_s)\le 2\lambda L^{1/4}`$. All traces still use denominator $`B`$. An empty compression contributes zero.

For either process let $`Z\pm H'`$ be the two children of $`Z`$ and $`\Psi(Z)=\tau(Z\log Z)`$. In an eigenbasis with positive eigenvalues $`z_i`$,

```math
\mathrm d^2\Psi_Z[H',H']
=\frac1B\sum_{i,j}|H'_{ij}|^2
         \frac{\ln z_i-\ln z_j}{z_i-z_j}
\ge\frac1B\sum_{i,j}\frac{2|H'_{ij}|^2}{z_i+z_j}
\ge\frac{|H'|_1^2}{\tau Z}.
```

Use the continuous value on the diagonal. The derivative follows by differentiating the integral of $`(1+t)^{-1}I-(Z+tI)^{-1}`$ over $`t\ge0`$ for the logarithm. The first inequality is Jensen's inequality for the reciprocal along the segment between the eigenvalues. The last is Cauchy–Schwarz against $`\operatorname{sgn}H'`$ with weights $`(z_i+z_j)/2`$. On each segment to a child the trace is at most twice the parent trace. Taylor integration gives conditional entropy increase at least $`|H'|_1^2/(4\tau Z)`$. Telescope from immediately after the split to the leaves. Since $`|\Psi(Z)|\le C\ln L\,\tau Z`$ and the trace is a martingale, Cauchy–Schwarz yields

```math
\sum_{t\gt s}\mathbb E|\Delta_t Z^\pm|_1
 \le C\lambda L^{1/4}\sqrt{L\ln L}.
```

Here $`\Delta_t`$ is the change on revealing bit $`t`$. Adding and subtracting the two increments recovers the real and imaginary parts of $`R_s A_sD_t R_s`$ up to signs and the factor $`\kappa`$. Consequently (2) gives

```math
W=\sum_{s\lt t}\mathbb E F(X_{st})
\le C k^2\left(u\ln L+\kappa^{-1} L^{-1/4}\sqrt{\ln L}\right).        \tag{3}
```

## Count all bins

Retain each row independently with probability $`p`$. Use the [determinant increment](margin-masks.md#randomly-retain-levels) with starting matrix $`I_{rB}`$, rows $`T P_s A_s/\lambda`$ and test contractions $`D_t/T`$. Here the hit is on the same path so no bit flip is needed. Conditional on the path, each retained diagonal contributes its $`F`$ less the sum of earlier retained cross terms. The total added trace is at most $`kB T^4/\lambda^2`$. Averaging over paths and retained indices gives

```math
pH\le D_0+p^2 W,\qquad
D_0=r\ln(1+kT^4/(r\lambda^2))\le Cr\ln L .
```

For $`H\ge2D_0`$ take $`p=2D_0/H`$, and otherwise use the upper bound $`2D_0`$ directly. Set $`\xi=1/8`$ in general and $`\xi=1/4`$ for fixed lower bound on $`\kappa`$. We may assume $`1\le r\le L`$ by the full rank of a single block and since the asserted conclusion is weaker than $`r\gt L`$. Thus (3) gives

```math
\rho^2\le C\left[r(\ln L)^2(u+L^{-\xi})+(r\ln L/L)^2\right]
        \le C' r(\ln L)^2(u+L^{-\xi}).
```

Starting at $`u=0`$, each bin replaces $`u`$ by $`u+\rho`$. The estimate also bounds $`(u+\rho+L^{-\xi})^2`$ by a constant times $`r(\ln L)^2(u+L^{-\xi})`$. Iterating $`M`$ times and using total mass one gives

```math
1\le C_M (r(\ln L)^2)^{1-2^{-M}} L^{-\xi 2^{-M}}.
```

This proves the claim.

## Where the argument stops

Use the [prefix vectors](endpoint-prefix.md#a-linear-moment-on-each-interval) $`g_i`$ and the signed sibling swap $`J`$ sending a left coordinate to the right and a right coordinate to minus the left. With Hermitian Clifford generators put

```math
C_{ij}=\Gamma(g_i)\Gamma(Jg_j),\qquad
K_{ij}=(C_{ij}-C_{ji}^\dagger)/2.
```

Then $`K_{ji}=-K_{ij}^\dagger`$, $`r\le2`$, and $`\operatorname{Re}K_{ij}=\operatorname{sgn}(i-j)I/L`$ by the first differing bit. Thus controlling only the Hermitian part evades the theorem. A correction using cancellation of imaginary parts **after** summing with the physical phase weights need not pass (1). The theorem also does not charge a general circuit one call per matrix factor. It excludes the indicated low-width comparison even with free internal gates.
