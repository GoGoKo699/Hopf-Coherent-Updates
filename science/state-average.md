# Averaging rotations on borrowed work

[State threshold](state.md) · [Mixing borrowed labels](margin-zero.md#mixing-the-borrowed-labels) · [Column operations](order.md)

A Clifford product supplies a scalar inner product plus a real skew matrix on the borrowed register. The skew part drops out of a real overlap at first order. We show how to keep this cancellation in a product, even though the factors need not commute.

## Product estimate

Use $`N`$ data slots and $`r`$ successive rows, with later rows on the left. Put $`b_i\ge0`$, $`\sum_{i=1}^N b_i^2\le 2`$. A row has generator $`A_s\otimes I+E_s`$, $`1\le s\le r`$, real skew on the whole space. The data matrix $`A_s`$ is real skew and every borrowed block $`(E_s)_{ij}`$ is itself real skew. Suppose

```math
|(A_s)_{ij}|\le M b_i b_j,\qquad
 \|(E_s)_{ij}\|\le \sigma b_i b_j,\qquad 0\le\sigma\le M.
```

Constants below depend only on $`M`$. We may tensor the borrowed matrices with an arbitrarily large idle identity. There are fixed real orthogonals $`U_s`$ on the resulting register for which

```math
\begin{aligned}
 V&=\overleftarrow{\prod_{s=1}^r}\exp\big((A_s\otimes I+U_s^T E_s U_s)/r\big),\\
 V_0&=\overleftarrow{\prod_{s=1}^r}\exp(A_s/r),\\
 V&=V_0\otimes I+Z+R,\qquad
 \|Z\|\le C\sigma/\sqrt r,\qquad \|R\|\le C\sigma^2/r .
 \end{aligned}
```

Here $`U_s`$ acts identically at every data slot and each $`Z_{ij}`$ is real skew. The same choices work simultaneously for **all** admissible arrays on the original finite dimensions. In particular they precede the unknown response. On real unit data vectors $`x,y`$, with borrowed identities implicit,

```math
\left\|\operatorname{Re}\big(y^T(V-V_0\otimes I)x\big)\right\|
 \le C\sigma^2/r,\qquad \operatorname{Re}F=(F+F^\dagger)/2 .
```

This controls every complex borrowed input, including a purification. A further per-row operator error $`e_s`$ between unitaries costs at most $`\sum_s e_s`$ in both estimates.

## Two partial sums

Write $`B\ge2`$ for the enlarged borrowed dimension. First take arbitrary arrays of real skew blocks $`F_{s,ij}`$ of norm at most one on the original register. Draw the $`U_s`$ independently from Haar measure and write $`D_{s,ij}=U_s^T F_{s,ij}U_s`$ after adjoining the idle factor. For any fixed array we claim that outside probability $`C r N^3 e^{-cB}`$,

```math
\begin{aligned}
 \max_{k,i,j}\left\|\sum_{s\le k}D_{s,ij}\right\|&\le C\sqrt r,\\
 \max_{k,i,j,l}\left\|\sum_{s\le k}D_{s,il}\sum_{t\lt s}D_{t,lj}\right\|&\le Cr .
 \end{aligned} \tag{1}
```

The second line keeps the strict ordering of the two row indices.

For a real skew contraction $`F`$, fixed real unit vector $`v`$ and arbitrary real $`w`$,

```math
\mathbb E \exp(t v^T U^T F U w)
 \le \exp\big(t^2\|w\|^2/(2(B-1))\big).
```

Indeed the component of $`w`$ parallel to $`v`$ drops out. Given $`Uv`$, its perpendicular component is rotated uniformly on the sphere of the appropriate radius in dimension $`B-1`$. A unit sphere coordinate in dimension $`d`$ has odd moments zero and even moments $`(2m-1)!!/[d(d+2)\cdots(d+2m-2)]`$, by writing a standard Gaussian as length times direction. Summing the series proves the bound. This is the skew case of the [borrowed mixing argument](margin-zero.md#mixing-the-borrowed-labels) with no cutoff in the moment parameter.

For the first sum, multiply these estimates over rows with unit $`w`$. The two-sided tail at $`a\sqrt r`$ is at most $`2e^{-(B-1)a^2/2}`$. Use $`1/4`$-nets of size at most $`9^B`$ on the two real unit spheres and double the supremum on the nets. Taking $`a`$ large gives the first bound, with a union over the displayed indices.

For the second sum, at row $`s`$ take $`w=(\sum_{t\lt s}D_{t,lj})w_0`$ for a fixed unit $`w_0`$. Replace it by zero if the preceding partial sum has norm above $`C\sqrt r`$ from the first line. This choice is determined by preceding rows. Conditional on them the same moment bound holds with $`\|w\|^2\le C^2r`$. Iterating conditional expectations gives a two-sided tail at $`a r`$ bounded by $`2e^{-(B-1)a^2/(2C^2)}`$. Take $`a`$ sufficiently large, apply the same nets and union bound, then use the first event to remove the truncation. This proves (1).

Fix $`N,r`$ and use a finite $`1/r`$-net in the maximum block norm on the original arrays before tensoring. Increase $`B`$ by a power of two until the union bound succeeds. Extending from the net adds at most one in the first line and at most $`r`$ in the second, by subtracting the two factors in turn. The real matrix norms are unchanged on complex inputs. Thus (1) is simultaneous without any stochastic step in the circuit.

## Remove the scalar motion

Let $`S_s`$ be the partial product of the first $`s`$ scalar rotations, with $`S_0=I`$. In coordinates moving by $`S_s`$ the $`s`$th row is

```math
(S_s^T\otimes I)\exp\big((A_s\otimes I+U_s^TE_s U_s)/r\big)(S_{s-1}\otimes I)
 =I+H_s/r+O(\sigma^2/r^2)
```

with

```math
H_s=U_s^T\left[\int_0^1
  (e^{t A_s/r} S_{s-1})^T E_s (e^{t A_s/r} S_{s-1})\,dt\right]U_s .
```

This follows by differentiating the exponential in the perturbation. The second derivative is bounded by $`\|E_s\|^2/r^2\le4\sigma^2/r^2`$ by the ordered integral with unitary factors. The bracket has skew blocks of norm at most $`C\sigma b_i b_j`$. Indeed the entrywise absolute values of the scalar products up to any intermediate time are bounded by $`\exp(Mbb^T)`$ by multiplying the exponential series with nonnegative entries. This envelope sends $`b`$ to at most $`e^{2M}b`$.

Apply (1) after dividing the bracket blocks by $`C\sigma b_i b_j`$, using zero for a vanishing divisor. Products gain the factor $`\sum_l b_l^2\le2`$ by summing the intermediate slot. Bounding operator norm by the norm of the matrix of block norms gives, uniformly in $`k`$,

```math
B_k=r^{-1}\sum_{s\le k}H_s=O(\sigma/\sqrt r),\qquad
 C_k=r^{-1}\sum_{s\le k}H_s B_{s-1}=O(\sigma^2/r).
```

Replace the moving rows by $`I+H_s/r`$. Their partial products have norm at most $`e^{2M}`$, so the total replacement costs $`O(\sigma^2/r)`$. For the new partial product $`P_k`$ subtract $`I+B_k`$. The exact recurrence is

```math
P_k-I-B_k=C_k+r^{-1}\sum_{s\le k} H_s(P_{s-1}-I-B_{s-1}).
```

Iterating the norm inequality costs at most another factor $`e^{2M}`$. Returning to the original coordinates gives the claimed decomposition with $`Z=(V_0\otimes I)B_r`$. Multiplication by a real scalar data matrix preserves the skewness of every block.

## Two Clifford examples

Write $`\Gamma(v)=\sum_j v_j\Gamma_j`$ for real symmetric anticommuting involutions, with $`\Gamma_j=X_j\prod_{k\lt j} Z_k`$ on borrowed qubits. For real vectors $`v,w`$,

```math
\Gamma(v)\Gamma(w)=(v\cdot w)I+F,\qquad
 F^T=-F,\qquad \|F\|\le\|v\|\|w\|.
```

The first two assertions follow from the anticommutator, and the last follows by taking the skew part and using $`\Gamma(v)^2=\|v\|^2I`$.

Use an anchor and markers with real weights $`u_i`$, $`x_i=u_i^2`$, $`\sum_i x_i\le1`$. In a skew rotation between the anchor and a marker column, take $`b_{\rm anchor}=1`$ and $`b_i=|u_i|`$. The block

```math
u_i\Gamma(v_i)\sum_j x_j\Gamma(w_j)
```

for real unit vectors $`v_i,w_j`$ has the desired scalar weight $`u_i\sum_j x_j(v_i\cdot w_j)`$ plus a skew remainder of norm at most $`|u_i|`$. Choosing the same orthonormal basis on both sides gives the weight $`u_i x_i`$. Choosing $`v_i=f_i`$, $`w_j=g_j`$ from the [binary prefix vectors](endpoint-prefix.md#a-linear-moment-on-each-interval) gives

```math
\frac{u_i}{L}\sum_j \operatorname{sgn}(j-i)x_j .
```

The reverse block of the generator is the negative transpose, including on borrowed work. One may add bounded scalar columns or take fixed bounded linear combinations. Scaling the whole row by $`t`$, $`|t|\le1`$, gives norm cost $`O(|t|/\sqrt r)`$ and real-overlap cost $`O(t^2/r)`$ relative to the scalar rotation. This estimate concerns the product of rotations. A circuit realizing their small steps must also account for the row errors.
