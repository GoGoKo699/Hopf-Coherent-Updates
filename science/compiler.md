# Applying one gradient step without reading the angles

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

Assume the [real tree and controlled objective](model.md). The useful observation is that a change at an ancestor alters the input to later splits. The circuit must propagate those changes while keeping all marker columns correct.

**Theorem.** For any fixed $`0\lt \beta\le1/8`$ and real $`O`$, the worst-case controlled-objective query count as $`\epsilon\to0`$ is

```math
\Theta\!\left(\frac{\log(1/\epsilon)}{\log\log(1/\epsilon)}\right),
```

uniformly in $`n`$. The upper bound uses the same order of old-tree traversals. The proof gives a coherent algorithm with bounded normalization even when many levels change.

**Why the step is meaningful.** Along a real unit vector $`u`$, the state velocity is $`\sum_j a_j u_j e_j`$ and has norm at most one. The acceleration is

```math
-\sum_j a_j u_j^2s_j+2\sum_k u_k e_k
\sum_{j\prec k}a_j u_j\langle s_k,e_j\rangle ,
```

where $`j\prec k`$ denotes strict ancestry. Differentiate the rotations once or twice in tree order to get these terms. The first has norm at most one. Bessel's inequality bounds the second squared norm by $`4\sum_k u_k^2\sum_{j\prec k}u_j^2\le 2`$. Thus $`|F''|\le4+2\sqrt{2}`$ and the ideal decrease is at least $`\eta[1-(2+\sqrt{2})\eta]\|\nabla F\|^2`$. The implemented state can lose up to $`2\epsilon`$ of that decrease. There is no promised gain near stationarity.

## A formula for all changed rotations

Use $`D_y=\operatorname{diag}(y)`$, $`B=D_y S^\dagger`$ and $`R_{jk}=\mathbf{1}_{d_k\lt d_j} y_jy_k\langle s_j,s_k\rangle`$, with $`d_j`$ the depth. Define

```math
L=[B^\dagger\ \ E],\quad
G=\begin{bmatrix} BW\\P\end{bmatrix},\quad
T=\begin{bmatrix}R&BE\\0&0\end{bmatrix}.
```

For an interpolation variable $`t`$, use diagonal matrices with entries
$`f_j=\sin(-t\beta y_j)/y_j`$, $`h_j=(\cos(t\beta y_j)-1)/y_j^2`$, with the continuous values at zero. Put

```math
H=\begin{bmatrix}h&-f\\f&hD_y^2\end{bmatrix}.
\qquad
\boxed{W(\theta-t\beta y)=W+LH(I-TH)^{-1}G.}
```

For input $`x`$, the pair about to enter node $`j`$ is its new incoming amplitude $`b_j`$ and the untouched marker $`(Px)_j`$. Express the difference of the new and old local rotations in the old, propagated pair $`(s_j,e_j)`$. Its coefficients are $`(\cos\Delta_j-1)b_j-\sin\Delta_j(Px)_j`$ and $`\sin\Delta_j b_j+(\cos\Delta_j-1)(Px)_j`$, where $`\Delta_j=-t\beta y_j`$. These are exactly the local contribution of $`LH`$ acting on $`(y_j b_j,(Px)_j)`$. Earlier changes contribute to a later incoming amplitude by overlap with $`s_j`$. The $`s_k`$ term needs the depth test. The $`e_k`$ term already vanishes unless $`k`$ is a strict ancestor, by orthogonality and disjoint support. Hence the stacked pairs obey $`z=Gx+THz`$. The feedback is strictly ordered by depth, so the inverse is a finite sum. In particular, this identity remains regular when an entry of $`y`$ vanishes. The two limiting values are $`-t\beta`$ and $`-t^2\beta^2/2`$.

One way to verify the formula is to telescope the product of layers using the changed prefix and the old suffix. In the old frame $`\langle s_j|Wx\rangle`$ is the incoming amplitude before any change. Each earlier local difference is already propagated to the output by the old suffix. Projecting that difference onto $`s_j`$ reads its contribution at the entrance to $`j`$. This yields the first block row of $`T`$ without ever normalizing a subtree by its incoming amplitude.

## Implementing the formula without reading the entries

A block encoding uses the indicated matrix as a projected part of a unitary. Products use fresh work registers. No success measurement is required.

- $`P`$ and $`E`$ are known contractions. For $`B`$, prepare the column $`y`$ on a new index, undo the indicated subtree on the input and project onto its starting anchor. The output index has amplitude $`y_j\langle s_j|x\rangle`$.
- For $`R`$, retain the input label $`k`$, prepare the output label $`j`$ with amplitude $`y_j`$, test the depth order and form the overlap by preparing $`s_k`$ and undoing $`s_j`$. Project the input label against $`y`$. This directly encodes the depth mask at unit scale, even when the unweighted subtree columns are far from orthogonal.
- A diagonal entry $`y_j`$ is a projected amplitude, obtained by matching the prepared label to $`j`$. Each order-$`k`$ term of $`H`$ uses at most $`k`$ such factors. The sum of its two scalar coefficient magnitudes is $`2\beta^k/k!`$.

The linear combination of unitaries for $`L,G,T`$ has weights at most $`2,2,2`$. At $`t=1`$ the total weight of all products is bounded by

```math
1+\frac{4h_*}{1-2h_*}, \qquad h_*=2(e^\beta-1).
```

This is less than $`3.3`$ at $`\beta=1/8`$. Truncate by **total Taylor degree**, taking all products of that degree. Degree $`D`$ uses $`O(D)`$ objective calls on the longest branch because each $`H`$ contributes at least one degree. Selection can be prepared recursively. With $`h_k=2\beta^k/k!`$, the remaining weight for the middle expression at budget $`d`$ is $`Z_d=\sum_{k=1}^d h_k(1+2Z_{d-k})`$, $`Z_0=0`$. Select $`k`$, the indicated block, and termination or another factor with these known weights. Shorter branches can be padded with idle controlled calls. This avoids explicitly enumerating all products.

## Precision and its converse

For complex $`t`$ the squared norm of a pair $`(b,x_j)`$ after its rotation is bounded by $`c(|b|^2+|x_j|^2)+2s|b||x_j|`$, where $`u=|\operatorname{Im}(t)\beta y_j|`$, $`c=\cosh(2u)`$ and $`s=\sinh(2u)`$. The cross term is at most $`(s^2/c)|b|^2+c|x_j|^2`$. Use the bound

```math
c+s^2/c=\cosh(2u)(1+\tanh^2(2u))\le e^{6u^2}.
```

Charge each fresh marker twice in the initial squared-norm budget and consume it once. This gives

```math
\|W(\theta-t\beta y)\|\le\sqrt{2} e^{3\beta^2|\operatorname{Im}t|^2},\qquad
\|[t^k]W(\theta-t\beta y)\|\le\sqrt{2}(6e\beta^2/k)^{k/2}.
```

The second estimate is Cauchy's bound on the circle of radius $`\sqrt{k/(6\beta^2)}`$. A degree $`D=O(\log(1/\epsilon)/\log\log(1/\epsilon))`$ makes the summed tail $`O(\epsilon^2)`$ with arbitrarily small prefactor. Pad the normalization to $`\alpha=\csc(\pi/14)`$ by adding cancelling terms. Three oblivious amplification iterations map each singular value $`s`$ of the normalized block to $`\sin(7\arcsin s)`$, which equals one at $`1/\alpha`$. The resulting top block differs from the desired unitary by $`O(\epsilon^2)`$, so leakage is $`O(\epsilon)`$ by unitarity. This is a clean implementation on all inputs.

For clarity, let $`A`$ denote the prepared linear combination, $`\Pi`$ its projection onto clean work, and $`S_0=I-2\Pi`$. Use $`(-A S_0 A^\dagger S_0)^3 A`$. On singular subspaces of the projected block this gives the stated odd polynomial, whose operator Lipschitz constant is bounded by telescoping the fixed products of the block and its adjoint. For unitary target $`V`$, $`\|UJ-JV\|^2\le2\|J^\dagger UJ-V\|`$.

**Converse.** Take one split at zero and $`O_x=R(x)\operatorname{diag}(1,-1)`$. The updated state's Pauli $`X`$ mean is $`-\sin(2\beta\sin x)`$. A $`q`$-query output mean is a trigonometric polynomial of degree at most $`2q`$. Its missing odd Fourier coefficient at $`k=2q+1`$ has target magnitude $`J_k(2\beta)\sim\beta^k/k!`$. Uniform error must dominate this coefficient up to a constant. Stirling's bound gives the claimed lower order. Embedding at the root with inactive other directions gives the same obstruction for every depth.

## What is stored?

In the real setting every dependence on the objective can be routed through a unitary preparing the single column $`W^\dagger OW|0\rangle`$ and its inverse. All uses of that column are projections, so we can choose any unitary completion with the right phase. This freedom allows [offline programming](programs.md). The [complex-objective variant](complex.md) shows why reality matters.

The finite [matrix checks](../verification/verify_hopf_update.py) compute the transfer identity and its series directly. They do not synthesize the coherent selection circuit.
