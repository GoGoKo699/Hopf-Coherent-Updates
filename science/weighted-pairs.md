# Measuring the order within and between groups

[Helper tradeoff](weighted-space.md) · [Proxy estimate](weighted-proxy.md) · [Implementation](weighted-batches.md) · [Finite checks](../verification/verify_weighted_pairs.py)

The task is to read the vector $`b+D`$ of [equation (2)](weighted-proxy.md#weight-the-proxy). We need the ordered terms in measurement means only. Instead of constructing a unitary that compares every pair at full resolution, we correlate two columns of signed sums in the final measurement.

## One comparison at a time

Use the notation of the proxy estimate. In the side entries of $`b`$ substitute a common randomized procedure for $`\beta v_i`$. The [scalar construction](weighted-batches.md#batched-group-weights) supplies values $`s_i`$ of modulus at most one with $`|\mathbb E s_i-\beta v_i|`$ arbitrarily small at fixed $`\beta`$, up to the clipping tail specified there. Denote the resulting vector by $`b'`$ and condition on this choice for now. We have $`\|b'\|\le1`$ since its entries are distinct coordinates of $`z`$ with contractive multipliers. Heavy entries are unchanged.

Number positions from zero separately in each heavy chain. For a positive integer $`d`$ write $`i=d j_i+l_i`$ with $`0\le l_i\lt d`$. Choose one of two experiments with probability $`1/2`$ each, common to all coordinates. Each assigns source markers to buckets $`h`$ within their own chain, with at most $`d`$ markers in any bucket. The key is constant on each bucket, denoted by $`k(h)`$.

| Experiment | Key $`k_i`$ | Buckets | Additional signs $`\tau_i`$ |
|---|---|---|---|
| Between groups | $`j_i`$ | One per group | All one |
| Within groups | $`l_i`$ | Pack each residue class in order, $`d`$ per packet except possibly the last | One independent uniform sign per group $`j_i`$, including the chain in the group label |

The second experiment will average away all comparisons between different groups. In either experiment, if there are $`m`$ heavy markers and $`c`$ chains, the bucket count is at most $`m/d+c d`$. Full buckets use $`d`$ markers each. There is at most one partial bucket per chain in the first experiment and at most one per chain and residue in the second.

Take independent uniform signs $`\sigma_j`$ on heavy markers, independent of the other choices. Form

```math
V_h=\sum_{j\in h}\sigma_j v_j,\quad
 X_h=\sum_{j\in h}\sigma_j\tau_j v_j,\quad
 Y_h=\sum_{j\in h}\sigma_j\tau_j z_j .
```

Append a dummy entry $`\sqrt{1-\|v_{\mathcal H}\|^2}`$ to $`V`$ and zero to $`X,Y`$. Thus $`\mathbb E\|V\|^2=1`$. The **same** compression signs occur in all three columns. Using independent signs for the separate columns would lose the required correlations.

For a bucket $`h`$ and recipient $`i`$ on the same heavy chain $`G`$, set

```math
C_{hi}=\beta^2\pi_G A_i\tau_i
 \left(
 v_i Y_h \operatorname{sgn}(k_i-k(h))
 -z_i X_h\,\mathbf1_{k_i\gt k(h)}
 \right).
```

Set all other entries of $`C`$ to zero, including the dummy row. On all rows and retained coordinates form the signal $`T_{hi}=V_h b'_i+C_{hi}`$.

Within a fixed experiment, averaging $`\sigma`$ in $`V_h C_{hi}`$ leaves just matched source indices. Averaging $`\tau`$ retains all pairs in the first experiment and precisely the same-group pairs in the second. For two distinct positions exactly one of these experiments contributes, with the correct order. Including the coin therefore gives

```math
\mathbb E[T^T V]=b'+D.
```

The factor $`1/2`$ in (2) is paid by the coin. No chain profile is furnished to the circuit.

## Bound the normalization loss

For **each** experiment,

```math
\mathbb E\langle V(b')^T,C\rangle_F\le0,\qquad
 \mathbb E\|C\|_F^2\le 2\beta^4 .
```

Indeed the matched skew term in the first expression cancels in pairs because $`A_i^2`$ is constant on a chain and $`b_i'=A_i z_i`$ there. The attenuation term is nonpositive. For the second expression average $`\sigma`$ first. Where $`k_i\gt k_j`$ the squared coefficient after dropping contractive factors is $`\beta^4(v_i z_j-z_i v_j)^2`$. Its sum is at most $`\beta^4`$ by the Gram determinant identity for $`v,z`$ since at most one orientation of each pair occurs. Where $`k_i\lt k_j`$ the sum is bounded by $`\beta^4\sum_{i,j}v_i^2 z_j^2\le\beta^4`$. Equal keys give zero. This argument includes all different-group collisions in the second experiment, even though they vanish in the mean.

Let $`F=(V,T)`$ list the reference and signal entries on separate labels. Set $`D_0=2+2\beta^4`$. Then $`\mathbb E\|F\|^2\le D_0`$ in either experiment. A single draw may exceed this budget. At fixed experiment and $`b'`$ concatenate $`R`$ independent copies on distinct row labels, each scaled by $`1/\sqrt R`$. Use fresh $`\sigma,\tau`$ per copy and keep the notation $`F,V,T`$ for the concatenation. This leaves the expected vector unchanged and gives

```math
\mathbb E(\|F\|^2-D_0)_+\le C_0/\sqrt R .
```

For a single copy $`\|C\|_F\le\beta^2(\|X\|+\|Y\|)`$, and each of $`V,X,Y`$ has bounded fourth norm moment. Conditional on $`\tau`$, expanding the signs gives $`\mathbb E|\sum_j\sigma_j a_j|^4\le3(\sum_j a_j^2)^2`$. Apply Cauchy–Schwarz to products of squared bucket sums and add using total squared mass at most one. Thus the variance of the average squared norm is $`O(1/R)`$ uniformly in depth, proving the bound.

## A single terminal measurement

Prepare $`F/\sqrt{\max(D_0,\|F\|^2)}`$ on the active labels and fill any remaining amplitude on one spare label. The [circuit proof](weighted-batches.md#put-the-columns-together) handles this nonlinear operation. Pad both experiments with zero rows to a common layout, with all retained coordinates in every row. The terminal measurement is then independent of all classical choices. In each row use the [sign POVM](weighted-repeat.md#one-normalized-column-and-one-measurement) on its reference and signal labels. Report the product of the reference sign and each coordinate sign in the observed row. Report zero for every omitted coordinate. Any outcome outside the active labels returns the zero vector, including the spare label and any synthesis leakage. All coordinates lie in $`[-1,1]`$. Unconditionally on the measured row and signs the mean for the prepared state is

```math
\frac{2T^T V}{\max(D_0,\|F\|^2)}.
```

Replacing the denominator by $`D_0`$ changes the averaged vector by at most $`C_0/(D_0\sqrt R)`$ since $`2\|T^T V\|\le\|F\|^2`$. The remaining factor $`2/D_0`$ produces bias at most $`\beta^4`$ relative to $`\mathbb E[T^TV]`$, since its norm is at most $`D_0/2`$. These estimates survive averaging the coin and side choices.

State synthesis needs only fixed precision. For two normalized joint vectors differing by $`\eta`$, the difference of their reduced densities has trace norm at most $`2\eta`$. Discard the row register after projecting onto the active space. The measured pair means are twice the real parts of entries in one row of this reduced density, so their joint change is at most $`4\eta`$ in Euclidean norm. Equivalently, the map from the active amplitudes to $`2T^TV`$ on the unit ball is Lipschitz with constant at most four. Radial projection onto that ball is nonexpansive. In particular mean-square approximation of the unnormalized columns suffices without a dimension factor. Only the unconditional coordinate means are prescribed.
