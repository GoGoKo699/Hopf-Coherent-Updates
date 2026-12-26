# A common readout when the loss is reused

[Weighted gradients](weighted.md) · [Circuit implementation](weighted-circuit.md) · [Checks](../verification/verify_weighted.py)

Let $`W`$ be the old real frame, $`U`$ the updated one, $`x`$ the root, and $`O`$ the reflection used **both times**. Use marker kets $`m_i`$, old and new signed incoming amplitudes $`a_i,a_i'`$ and the vectors

```math
v=W^TOWx,\qquad r=U^TOUx,\qquad
 \delta_i=\beta a_i v_i,\qquad g_i=a_i' r_i .
```

Subscripts of $`v,r`$ denote marker entries. Each split angle changes by $`-\delta_i`$. The [angle derivative estimate](records.md#from-angle-error-to-joint-error) gives $`\|U-W\|\le\beta`$. Thus

```math
\|r-v\|_2\le2\beta . \tag{1}
```

This is where the repeated objective enters. The state carrying $`r`$ can also provide most of the information about $`v`$ needed to weight a previously unoccupied subtree.

We construct one coordinatewise bounded vector readout with Euclidean bias at most $`5\beta^4`$. Below, $`\xi\gt 0`$ is an arbitrarily small fixed approximation parameter at fixed $`0\lt \beta\le1/8`$. An $`O(\xi)`$ bound is uniform in depth and in the objective. We take $`\xi`$ sufficiently small compared with $`\beta^4`$. Circuit synthesis accuracy can be chosen separately after the geometric cutoffs.

## Separate the paths using only the old tree

Keep the ancestor-closed set $`\mathcal H=\{i:|a_i|\ge \xi\}`$, with $`0\lt \xi\lt 1/4`$. At most $`1/\xi^2`$ such splits occur per depth. Split these nodes into chains according to the integer label $`\lfloor a_i^2/w\rfloor`$ for a fixed $`0\lt w\lt \xi^4/4`$, joining adjacent retained nodes with the same label. Child labels sum to at most the parent label. A positive label can therefore continue along at most one child, and a retained child outside the chain has smaller label. The [positive-label count](initialization.md#group-markers-with-similar-incoming-vectors) gives at most $`2/w`$ chains. Every child of an interior chain node other than its continuation is outside $`\mathcal H`$, since its incoming probability is at most $`w`$.

At an interior node $`j`$, let $`f_j`$ be the old branch factor on the continuation, either cosine or sine. Its sign is known. For marker $`i`$ on a chain starting at $`G`$ put

```math
A_i=a_G'\prod_{j\lt i}\operatorname{sgn}(f_j),\quad
 P_i=\prod_{j\lt i}\cos\delta_j,\quad p_i=\sum_{j\lt i}\delta_j^2 .
```

Prefixes here and below are **within that chain**. Only the one scalar $`a_G'`$ in $`A_i`$ is unknown. Uniformly,

```math
a_i'=A_i P_i+O(\xi).
```

Indeed $`\sum_{j\lt i}(1-f_j^2)\le w/\xi^2`$ by telescoping the old incoming probabilities. The new continuation factor differs from $`\operatorname{sgn}(f_j)\cos\delta_j`$ by at most $`1-f_j^2+\sqrt{1-f_j^2}\,|\delta_j|`$. Telescope the products of contractions and use $`\sum\delta_j^2\le\beta^2`$. This gives a bound $`w/\xi^2+\beta\sqrt w/\xi`$ without summing errors over chains.

For an immediate child of $`\mathcal H`$ lying outside it, with root split $`d`$, let $`c_{dk}`$ be the old relative amplitude arriving at a descendant split $`k`$ starting with amplitude one at $`d`$, including $`c_{dd}=1`$. This definition works even for $`a_d=0`$. All old incoming magnitudes in this subtree are below $`\xi`$. The shifts there have Euclidean norm at most $`\beta\xi`$, so each updated relative amplitude differs from $`c_{dk}`$ by at most $`\beta\xi`$ by the same prefix derivative estimate. Retain only $`|c_{dk}|\ge\xi`$. Discarded coordinates have $`|a_k'|\le(1+\beta)\xi`$ and jointly cost at most $`(1+\beta)\xi`$ in gradient norm since $`\sum r_k^2\le1`$. There are $`O_\xi(n^2)`$ retained labels in all, since $`O_\xi(n)`$ such subtrees each contribute $`O_\xi(n)`$ markers.

There are two types of retained descendants.

- **Terminal children** $`\mathcal T`$. If $`d`$ is a child of a chain's last node, use $`a_k'=a_d' c_{dk}+O(\xi)`$. This costs at most two further scalars per chain.
- **Side branches** $`\mathcal S`$. If $`d`$ leaves the chain at an interior split $`i`$, let $`l_i`$ be the old leaving branch factor and $`l_i'`$ its derivative with respect to the old angle, with the branch choice fixed. Put $`t_{ik}=-l_i' c_{dk}`$, a known number of modulus at most one. The updated leaving factor is $`l_i\cos\delta_i-l_i'\sin\delta_i`$. Since $`|l_i|\le\sqrt w/\xi`$,

```math
a_k'=t_{ik}\,A_i P_i\sin\delta_i+O(\xi).
```

Write $`i=i(k)`$ for this unique split. This formula includes the sign of each old branch. Explicitly, the side error in the incoming amplitude is at most

```math
\beta\xi+\sqrt w/\xi+
 |\sin\delta_i|\big(w/\xi^2+\beta\sqrt w/\xi\big)
 \le (1+\beta)\xi .
```

The three terms cover the relative subtree error, the old leaving amplitude and the continuation error. This bound also dominates the errors on heavy, terminal and discarded labels. Multiplication by $`r_k`$ therefore bounds the Euclidean error of the whole geometric approximation by $`(1+\beta)\xi`$ since $`\|r\|_2=1`$.

## Two nearby vectors

Use a unit proxy response $`r^0`$ with $`\|r^0-r\|_2\le .8\beta^2`$ available at bounded call cost. The [implementation](weighted-circuit.md#two-response-columns) makes this precise and treats the real limit of the proxy. In the present estimates take the real response of the frozen exponential. On the retained labels form the columns

```math
\begin{aligned}
 h_i&=A_i(r_i-p_i r_i^0/2) &&(i\in\mathcal H),\\
 h_k&=a_d' c_{dk} r_k &&(k\in\mathcal T),\\
 b_i&=A_i v_i(1-p_i/2-\delta_i^2/6) &&(i\in\mathcal H).
 \end{aligned}
```

Let $`h^*`$ use $`A_i P_i r_i`$ on $`\mathcal H`$ and the same terminal entries. Let $`b_i^*=A_i v_i P_i\operatorname{sinc}(\delta_i)`$, using $`\operatorname{sinc}(0)=1`$. Then

```math
\|h-h^*\|_2\le .525\beta^4,\qquad
 \|b-b^*\|_2\le\beta^4/8 .
```

To see this, $`P_i`$ is the expectation of the cosine of a sum of independent random signs times the earlier shifts. For $`P_i\operatorname{sinc}(\delta_i)`$ include one independent uniform variable on $`[-1,1]`$ times $`\delta_i`$. The variances are $`p_i`$ and $`p_i+\delta_i^2/3`$ respectively. Each fourth moment is at most three times the squared variance by expansion, so replacing the expectation by one minus half the variance costs at most $`\beta^4/8`$. The proxy substitution adds at most $`(\beta^2/2)(.8\beta^2)`$ for $`h`$. In particular these are vector bounds, since the scalar errors multiply entries of unit vectors.

Crucially, on $`\mathcal H`$ alone,

```math
\|b-h_{\mathcal H}\|_2
 \le 2\beta+\beta^2/6+.4\beta^4\le2.03\beta .
```

Indeed the difference after factoring out $`A_i`$ is $`(1-p_i/2)(v_i-r_i)-\delta_i^2 v_i/6+(p_i/2)(r_i^0-r_i)`$. Apply (1).

## One normalized column and one measurement

Put $`\alpha=\beta/(1-\beta)`$, $`D=2+7\beta^4`$. On distinct data labels take the real column

```math
F=(1_{\rm ref},\ (h_i)_{i\in\mathcal H\cup\mathcal T},\
                (r_k)_{k\in\mathcal S},\
                (\alpha(b_i-h_i))_{i\in\mathcal H}).
```

Denote the last labels by $`\widehat i`$. Since $`\|(h^*,r_{\mathcal S})\|_2\le1`$ by disjoint support in $`r`$ and all incoming factors being contractions,

```math
\|F\|_2^2\le1+(1+.525\beta^4)^2+\alpha^2(2.03\beta)^2
 \le2+6.5\beta^4\lt D.
```

Prepare $`F/\sqrt D`$ with the remaining amplitude on a separate unused label. The [circuit proof](weighted-circuit.md) implements this column jointly with borrowed return at any fixed accuracy.

On the active labels use the terminal POVM with effects $`2^{-M}|s\rangle\langle s|`$, where $`M`$ is the number of active labels and $`s`$ runs through all sign vectors, with unnormalized entries $`\pm1`$. Their sum is the active projection. The complementary outcome reports all zeros. For two different active labels $`u,z`$, orthogonality of products of signs gives

```math
\mathbb E[s_u s_z]=2 F_u F_z/D
```

when the product is set to zero on the complementary outcome. It also suffices to use a polynomial number of outcomes. Assign distinct binary strings to the labels with distinct XORs for all unordered pairs. At each insertion only $`O(M^3)`$ strings are forbidden by old strings and old pair XORs added to old strings, so $`O(\log M)`$ bits suffice. Take signs to be the Walsh characters of those strings at a uniform index, weighting effects by the reciprocal number of indices. The pair identities and resolution of the projection still hold.

Report all retained coordinates at once by

```math
Y_i=s_{\rm ref}s_i\quad(i\in\mathcal H\cup\mathcal T),\qquad
 Y_k=\beta a_i t_{ik}s_k(s_i+s_{\widehat i}/\alpha)
 \quad(k\in\mathcal S,\ i=i(k)).
```

Set every omitted coordinate to zero. Each value is bounded by one since $`\beta(1+1/\alpha)=1`$. The resulting mean vector is $`2/D`$ times the column with entries $`h_i`$ and $`\beta a_i t_{ik} b_i r_k`$. The identity $`\beta a_i b_i^*=A_iP_i\sin\delta_i`$ handles the side branches. Replacing $`b^*`$ by $`b`$ costs at most $`\beta^5/8`$ in norm, since $`\sum_k r_k^2\le1`$ even when many $`k`$ share one $`i`$. Thus the bias is at most

```math
(1+\beta)\xi+.525\beta^4+\beta^5/8+3.5\beta^4\le (1+\beta)\xi+4.1\beta^4 ,
```

where the scaling loss uses $`\|g\|_2\le1`$.

Finally a joint state vector error $`\eta`$ changes the reduced data density by $`\|\Delta\rho\|_1\le2\eta`$, also for purifications. Each pair expectation changes by twice the real part of one off-diagonal entry of $`\Delta\rho`$. The unordered pairs are distinct across coordinates, and each coordinate has sum of absolute coefficients at most one. Consequently the change of the **whole mean vector** is at most $`2\|\Delta\rho\|_F\le4\eta`$, uniformly in the number of outputs. For example, $`\xi\le\beta^4/4`$ and $`\eta\le\beta^4/8`$ give the claimed $`5\beta^4`$. This is at most $`5\beta^2/64`$ throughout the stated range.
