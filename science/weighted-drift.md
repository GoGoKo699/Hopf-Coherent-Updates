# How far can the next objective move?

[Hidden weights](weighted.md) · [Common readout](weighted-drift-readout.md) · [Hard pair](weighted-drift-pair.md) · [Related work](../references/README.md#when-the-next-objective-changes) · [Checks](../verification/verify_weighted_drift.py)

**At half-gradient bias $`\beta^3`$, a drift allowance $`C\sqrt\beta`$ has a sharp dividing constant.** For each fixed $`C\ge0`$ and all sufficiently small fixed $`\beta`$, the worst-case call order with no initialized helpers is

```math
\begin{cases}
\Theta(\log^2(n+2)) & C\le 2^{3/4},\\
\Theta(n^{1/3}) & C\gt 2^{3/4}.
\end{cases}
```

The equality case belongs to the first row. We take $`n`$ large at each fixed choice of parameters. The exact boundary at a fixed nonzero step remains open.

## Promise and bias

Use the [signed hidden-weight problem](weighted.md#statement) with $`0\lt\beta\le1/8`$. The first reflection $`O`$ determines the updated frame $`U`$ and hidden incoming amplitudes $`a'_i`$. The next reflection $`Q`$ obeys a known upper bound $`\|Q-O\|_{\rm op}\le\delta`$, $`0\le\delta\le2`$. For $`x=|0^n\rangle`$ the target and error are

```math
r=U^T Q Ux,\qquad g_i=a'_i\langle m_i,r\rangle,\qquad
|Y_i|\le1,\qquad E_n=\sup\|\mathbb E Y-g\|_2 .
```

The supremum is over known old trees, admissible device pairs and arbitrary borrowed inputs. One terminal outcome supplies all coordinates. The expectation includes independent circuit randomness. Count calls to both devices, including controls and inverses, on the worst draw. Only $`x`$ is supplied pure. No intermediate measurement or reset is allowed. A [high-probability estimate](weighted.md#learning-a-classical-vector) is a separate task.

Define

```math
c=(1-\delta^2/2)_+,\qquad d=\sqrt{1-c^2},\qquad
J(t)=\sqrt{2-2\sqrt{1-t^2}}\quad(0\le t\le1).
```

For $`\delta\le\sqrt2`$, $`d=\delta\sqrt{1-\delta^2/4}`$ and $`\delta=J(d)`$. For larger radii $`d=1`$. Indeed $`y=U^T O Ux`$ and $`r`$ are unit vectors with $`\|y-r\|\le\delta`$, giving $`\|y-cr\|\le d`$. The hard pair attains distance $`J(d)`$ already on $`Ux`$. Consequently **all results also hold under just $`\|(O-Q)Ux\|\le\delta`$**.

## Bias below the cube-root call scale

Put

```math
s_0=\beta d(1-13\beta^2/6),\qquad
D_0=d\sqrt{1+4\beta^2}+5\beta^2,\qquad
\alpha=\frac{\beta D_0}{1-6\beta^2}.
```

**Theorem.** Fix $`\beta,\delta`$ and let $`n`$ grow.

* Every circuit family with $`q=o(n^{1/3})`$ calls satisfies $`\liminf E_n\ge E_-=(\sqrt{1+s_0^2}-1)/\sqrt2`$. The [rank-two pair](weighted-drift-pair.md) forces a main coordinate and a newly occupied branch to use disjoint parts of one output state.
* For each fixed $`\eta\gt0`$, a family with $`O_{\beta,\delta,\eta}(\log^2(n+2))`$ calls achieves $`\limsup E_n\le E_+ + \eta`$, where $`E_+=\alpha^2/(2\sqrt2)+.256\beta^4`$. The [correlated measurement](weighted-drift-readout.md) divides the error between the main and side coordinates.

Take the infimum of $`\limsup E_n`$ over families in either call class. Both infima lie in $`[E_-,E_+]`$. Expanding the endpoints gives the same leading bias, uniformly in $`\delta`$,

```math
\frac{\beta^2 d^2}{2\sqrt2}+O(\beta^4).
```

The remainder is additive. For $`d=O(\beta)`$ the estimate need not determine the first nonzero term.

## Finite step bounds

Fix $`\beta^3\le\epsilon\le\beta^2/8`$. Set $`w=\sqrt\epsilon/\beta`$ and $`\kappa=2^{3/4}`$. Inverting $`E_+=\epsilon`$ and $`E_-=\epsilon`$ gives, respectively,

```math
B=\frac{\sqrt{2\sqrt2(\epsilon-.256\beta^4)}}{\beta},\qquad
d_-=\frac{(1-6\beta^2)B-5\beta^2}{\sqrt{1+4\beta^2}},\qquad
d_+=\frac{w\sqrt{2\sqrt2+2\epsilon}}{1-13\beta^2/6}.
```

| Allowed drift | Worst-case calls | Test |
|---|---|---|
| $`\delta\lt J(d_-)`$ | $`\Theta(\log^2(n+2))`$ | $`E_+\lt\epsilon`$ leaves room for fixed synthesis error |
| $`J(d_-)\le\delta\le J(d_+)`$ | Open | These bounds allow intermediate orders |
| $`\delta\gt J(d_+)`$ | $`\Theta(n^{1/3})`$ | $`E_-\gt\epsilon`$ gives a positive [two-coordinate gap](weighted-drift-pair.md#test-two-coordinates) |

In the first row the promise includes $`Q=O`$. The [repeated-loss signal](next-profile.md) has $`M_g\gt.14\beta^2\gt\epsilon`$, so the [bounded-mean lower bound](next-measurement.md) applies.

In the last row the [grouped upper bound](weighted-groups.md#multiply-once-and-read-out) extends to $`\beta^3`$ at fixed $`\beta`$. First increase its mass polynomial degree so the error $`\beta/\sqrt{2eJ_{\rm mass}}`$ is arbitrarily small. For the amplification error choose a large tail cutoff, then a small amplification constant, then take $`n`$ sufficiently large. This reduces both $`.01\beta^2`$ allowances without changing the order. The remaining terms satisfy

```math
\beta^3/2+.525\beta^4+2\beta^2 e^{-1/(2\beta^2)}
\le(.5+.525/8+16e^{-32})\beta^3\lt.566\beta^3.
```

Choose the geometric and joint synthesis errors inside the remaining budget. The constants can depend on the parameters and the strict margin in the table.

For example, the two radius bounds at $`\epsilon=\beta^3`$ are as follows. Values are rounded.

| $`\beta`$ | $`J(d_-)`$ | $`J(d_+)`$ |
|---|---:|---:|
| $`1/8`$ | 0.45009141 | 0.65137880 |
| $`1/32`$ | 0.29205940 | 0.30137671 |
| $`1/64`$ | 0.20932321 | 0.21152195 |
| $`1/128`$ | 0.14853472 | 0.14908536 |

## The limiting constant and equality

In the whole bias range, $`\sqrt\beta\le w\le1/\sqrt8`$. Since $`\beta^4/\epsilon\le\beta`$ and $`\beta^2/w\le\beta^{3/2}`$, the formula for $`d_-/w`$ gives a lower bound exceeding $`1.24`$ by evaluating these estimates at $`1/8`$. Likewise $`d_+/w\lt1.742`$ using $`\epsilon\le1/512`$. In particular both inverse arguments are in $`(0,1)`$. Uniformly as $`\beta`$ decreases,

```math
d_-=\kappa w(1-O(\beta)),\qquad
d_+=\kappa w(1+O(\beta^2)).
```

The leading curve for the **operator distance** is $`J(\kappa w)`$. For $`\epsilon=\beta^3`$, $`w=\sqrt\beta`$ and $`J(t)/t\to1`$ at zero, which proves both strict cases in the opening statement.

To decide equality, suppose $`\beta\le1/256`$ and take $`\delta=\kappa w`$. Then

```math
\frac{d}{\kappa w}=\sqrt{1-\kappa^2 w^2/4}\le 1-\frac{\sqrt2}{4}\beta .
```

Using $`\sqrt{1-.256\beta}\ge1-.1281\beta`$ on this interval and $`(1+4\beta^2)^{-1/2}\ge1-2\beta^2`$ gives

```math
\frac{d_-}{\kappa w}\ge 1-\beta\big(.1281+(5/\kappa)\sqrt\beta+8\beta\big)
\ge1-.3452\beta .
```

Since $`.3452\lt\sqrt2/4`$, this gives $`d\lt d_-`$. Thus the straight line $`\delta=\kappa w`$ is on the logarithm-squared side for these steps. The order at $`\delta=J(\kappa w)`$ remains open, as does the simultaneous limit of shrinking step and growing depth.
