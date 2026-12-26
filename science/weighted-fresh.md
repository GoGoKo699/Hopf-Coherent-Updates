# An arbitrary next reflection forces polynomially many calls

[Weighted gradients](weighted.md) · [Model](model.md) · [Measured outputs](next-measurement.md)

Two coordinates suffice for a stronger obstruction than the [repeated-objective test](next-profile.md). One coordinate carries almost a full unit of signal. In a branch with zero old probability the other coordinate needs the product of two signs. For a small circuit these two readouts draw on disjoint parts of the squared output norm.

## The bound

Fix $`0\lt \beta\le1/8`$ and put $`s=\sin\beta`$. The old signed tree is known. An unknown real reflection $`O`$ determines the ordinary update $`U=W'_O`$. The circuit also has access to an arbitrary next real reflection $`Q`$. Write $`x`$ for the data root and $`a'_i`$ for the updated signed amplitude arriving at the split with marker $`i`$. The target is the next half-gradient

```math
g_i=a'_i\langle i|U^T Q Ux\rangle .
```

Both devices can be called in any fixed interleaving. Let $`q`$ be the total call cap, $`A=2^a`$ the initialized side dimension beyond $`x`$, and $`B`$ any finite borrowed dimension. Use the [shared circuit and bounded readout convention](next-measurement.md#what-is-being-requested). One pre-measurement state supplies the expectations of fixed Hermitian contractions $`Z_i`$. Even incompatible observables are allowed. The circuit must meet the Euclidean bias tolerance $`\epsilon`$ on every pair of devices and every borrowed input.

**Theorem.** For every fixed

```math
\epsilon\lt \frac{\sqrt{1+s^2}-1}{\sqrt2}
```

the worst case over known old trees, already on the all-zero tree, satisfies $`q^3A=\Omega_{\beta,\epsilon}(n)`$. In particular at $`\epsilon=\beta^2/8`$ with zero initialized helpers the worst-case cost is $`\Omega_\beta(n^{1/3})`$. This excludes order $`\log^2 n`$ calls. The bound allows arbitrary known gates, independent classical mixtures of circuits and readouts, and loss of all work at the end. The proof uses two different reflections and does not give this conclusion under the promise $`Q=O`$.

## Open a formerly empty subtree

Use the all-zero old tree. Number split depths from one through $`n`$, with the root split at one. Let $`m=\lfloor n/3\rfloor\ge1`$. Choose $`k,h,\ell`$ independently and uniformly from $`[1,m]`$, $`[m+1,2m]`$, $`[2m+1,3m]`$, respectively, using integer depths. Denote the leftmost path markers at depths $`k,h`$ by $`e_k,e_h`$. Write $`e_j`$ for the marker at depth $`\ell`$ on the path that goes right at $`h`$ and left at all other earlier splits. The respective data labels are

```math
2^{n-k},\quad 2^{n-h},\quad 2^{n-h}+2^{n-\ell}.
```

In particular, given $`k,h`$, there are still $`m`$ equally likely orthogonal choices for $`e_j`$.

Choose three independent uniform signs $`\tau,\omega,\lambda`$. Use the old objective

```math
O=I-(x-\omega e_h)(x-\omega e_h)^T .
```

It swaps $`x`$ with $`\omega e_h`$. Only split $`h`$ changes, to angle $`-\beta\omega`$. Thus

```math
y=Ux=\cos\beta\,x-\omega s e_h,\qquad
 a'_k=1,\qquad a'_j=-\omega s .
```

Write $`c=1/\sqrt{1+s^2}`$, $`b=sc`$ and choose

```math
r=c\tau e_k-b\lambda e_j,\qquad Q=I-(y-r)(y-r)^T .
```

The vectors $`y,r`$ are orthonormal and $`U`$ fixes $`r`$. Hence $`U^TQy=r`$, and

```math
g_k=c\tau,\qquad g_j=bs\,\omega\lambda,\qquad
 \tau g_k+\omega\lambda g_j=\sqrt{1+s^2}.
```

Every other entry vanishes. These paired choices of $`O,Q`$ are legitimate because the guarantee is uniform over all pairs.

## Separate the port directions across time

Fix the circuit, including any independent classical choices. Take a maximally mixed borrowed input. Represent its output by a matrix mapping the $`B`$ input columns to the full joint space. Write

```math
\|F\|_B^2=B^{-1}\operatorname{Tr}(F^\dagger F),\qquad
 \operatorname{tr}_B=B^{-1}\operatorname{Tr}.
```

Use this same normalization for matrices of other widths. Let $`J`$ be the isometry including the initial data and side inputs. In the interaction picture, factor all known gates to the output and absorb that product into the observables. At slot $`t`$, let $`E_{t,i}`$ insert all $`AB`$ side coordinates at port label $`i`$, and then apply the inverse of the known prefix with the oracle slots replaced by identities. For fixed $`t`$ these isometries have mutually orthogonal ranges over all port labels. They depend on the circuit alone.

Each call in these coordinates is

```math
C_t=I-2N_t\Pi_tN_t^\dagger,\qquad
 N_t=u_x E_{t,x}+\tau u_k E_{t,k}+\omega u_h E_{t,h}+\lambda u_j E_{t,j}.
```

Here $`\Pi_t`$ is the enabling projector on the side space. The real coefficient vector $`(u_x,u_k,u_h,u_j)`$ is $`(1,0,-1,0)/\sqrt2`$ for $`O`$ and $`(\cos\beta,-c,-s,b)/\sqrt2`$ for $`Q`$. Each has norm one. This includes inverse and controlled calls.

For each choice of locations construct four mutually orthogonal spaces, independent of the signs.

1. Take $`\mathcal X`$ to span the ranges of $`J`$ and all $`E_{t,x}`$. Leave those root insertions unchanged.
2. In order $`k,h,j`$, let $`P_{\rm prev}`$ project onto the spaces already constructed. Replace $`E_{t,i}`$ for **all** times by $`\widehat E_{t,i}=(I-P_{\rm prev})E_{t,i}`$, then take the span of their ranges as the next space $`\mathcal K,\mathcal H,\mathcal J`$, respectively.

At each stage the previous space has dimension at most $`B+3qAB`$. Conditional on the preceding locations, the new label is uniform on $`m`$ choices, and the previous space is already fixed. Summing orthogonal range projections for these choices gives

```math
\mathbb E\|E_{t,i}-\widehat E_{t,i}\|_B^2
 \le \frac{1+3qA}{m}.
```

This step accounts for the potentially large borrowed register through the normalization by $`B`$.

Form $`\widehat N_t,\widehat C_t`$ by these replacements. Since the four modified ranges are orthogonal and every insertion is contractive, $`\|\widehat N_t\|_{\rm op}\le1`$. Thus $`0\preceq\widehat N_t\Pi_t\widehat N_t^\dagger\preceq I`$ and $`\widehat C_t`$ is a contraction. These are comparison matrices used in the proof. There is no implementation assumption. By the sum-of-squares bound on the coefficients and the triangle inequality on the two changed factors,

```math
\begin{aligned}
 \mathbb E\|N_t-\widehat N_t\|_B^2&\le 3(1+3qA)/m,\\
 \|C_t-\widehat C_t\|_B&\le4\|N_t-\widehat N_t\|_B .
 \end{aligned}
```

Write $`F=C_q\cdots C_1J`$ and $`\widehat F=\widehat C_q\cdots\widehat C_1J`$. Telescope, using the operator norm of the neighboring factors, and sum in root mean square to obtain

```math
\left(\mathbb E\|F-\widehat F\|_B^2\right)^{1/2}
 \le4q\sqrt{3(1+3qA)/m}.
```

## The two readouts use disjoint pairs

Let $`S`$ act by $`\tau,\omega,\lambda`$ on $`\mathcal K,\mathcal H,\mathcal J`$, respectively, and by identity on their orthogonal complement. Every modified call is $`S`$ times its all-positive version times $`S`$. Since $`SJ=J`$ and $`S^2=I`$, the intermediate signs cancel. Conditional on locations,

```math
\widehat F=F_0+\tau F_k+\omega F_h+\lambda F_j,\qquad
 \|F_0\|_B^2+\|F_k\|_B^2+\|F_h\|_B^2+\|F_j\|_B^2\le1.
```

Here the four terms are the projections of the all-positive output onto the four sign sectors. Sign averaging now gives

```math
\begin{aligned}
 &\mathbb E_{\rm signs}\left[
 \tau\operatorname{tr}_B(\widehat F^\dagger Z_k\widehat F)
 +\omega\lambda\operatorname{tr}_B(\widehat F^\dagger Z_j\widehat F)
 \right]\\
 &\quad=2\operatorname{Re}\operatorname{tr}_B
 \left(F_0^\dagger Z_k F_k+F_h^\dagger Z_j F_j\right)\le1.
 \end{aligned}
```

The inequality follows by Cauchy–Schwarz and $`2uv\le u^2+v^2`$ on the two disjoint pairs. Each expectation changes by at most $`2\|F-\widehat F\|_B`$ when restoring the true circuit, since both output maps have normalized norm at most one. Average over the locations and any independent classical choices. The bias guarantee forces the true correlation sum to be at least $`\sqrt{1+s^2}-\sqrt2\epsilon`$ because the two test coefficients have Euclidean norm $`\sqrt2`$. Hence

```math
\sqrt{1+s^2}-1-\sqrt2\epsilon
 \le16q\sqrt{3(1+3qA)/m}.
```

Denote the left side by $`\Delta`$. If $`\Delta\gt 0`$, then $`q\ge1`$ and $`1+3qA\le4qA`$. Squaring gives the explicit bound

```math
q^3 A\ge\frac{\Delta^2\lfloor n/3\rfloor}{3072}.
```

At $`\epsilon=\beta^2/8`$ the gap $`\Delta`$ exceeds $`.30\beta^2`$, using $`\sin\beta\ge.99\beta`$ and $`1+\sqrt{1+s^2}\le2.01`$.
