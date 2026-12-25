# Finite interpolation without initialized helpers

[Calls at equality](endpoint-rate.md) · [One common anchor](endpoint-chain.md) · [Finite checks](../verification/verify_endpoint_chain.py)

The [ordinary live model](threshold.md#the-sharp-infimum) allows arbitrary known unitaries and calibrated controlled reflections. The following construction matches a prescribed rotation exactly to first order at special parameter values. It also realizes products of weighted sums on a borrowed register without preparing that register. A word is a finite product of available unitaries and their inverses.

A fixed implementation error could use up the entire margin on a nearly extremal chain. We first show how a finite word can have error proportional to the distance from special parameter values, even if that distance tends to zero with depth. All implementation estimates use joint operator norm.

## A finite interpolation lemma

Consider finitely many smooth unitary paths $`W_j(t)`$ through identity, also smooth in auxiliary parameters in a compact set. Use a fixed matrix size and a $`C^k`$ norm in these parameters, for sufficiently large fixed $`k`$. Keep the following interpolation data.

1. At finitely many parameter points keep Taylor coefficients through prescribed finite orders, including values.
2. In one application an endpoint $`s=0`$ has an additional parameter $`\xi`$ on a circle. All words have value identity there for every $`\xi`$. Keep the first $`s`$ derivative, a trigonometric polynomial in $`\xi`$ of bounded degree for each elementary path. These derivatives add under multiplication, so the dimension stays bounded.

Call the data map $`j`$. Products and inverses pass to the data. For the first type multiply truncated Taylor series, for the second add the derivatives. Use the convergent matrix logarithm near identity on the truncated series, and the identity map on the additive factor.

**Lemma.** For a real Lie polynomial $`X`$ in the velocities $`W_j'(0)`$, finite products of paths and inverses approximate $`\exp X`$ arbitrarily closely in $`C^k`$ with *exactly* the prescribed data of $`\exp X`$. This extends to finite products of such exponentials. No quantitative word length is asserted.

**Proof.** In the finite-dimensional data space let $`\mathcal L`$ be the span of velocities at identity of smooth word curves through identity, including products with constant factors. Conjugating curves by constant words shows invariance under the adjoint action of words. Differentiating this invariance gives closure under brackets, since the span is finite dimensional. In particular $`\mathcal L`$ contains the infinitesimal data of $`X`$.

We give details of local correction to avoid any closed-subgroup assumption. Choose word curves with velocities a basis of $`\mathcal L`$. Use curves through the actual identity by multiplying each family by its inverse at time zero. Every smooth word curve has right logarithmic derivative in $`\mathcal L`$ by translation. Near zero the differential equation for its logarithm preserves $`\mathcal L`$. Indeed the right-translated derivative of exponential at $`Z`$ is $`\int_0^1 e^{t\,\mathrm{ad}\,Z}\,dt`$, by differentiating the power series. For small $`Z\in\mathcal L`$ this map and its inverse preserve $`\mathcal L`$. Local uniqueness gives the assertion along small arcs from identity. Thus the product of the chosen curves in independent small times has logarithm in $`\mathcal L`$ with invertible derivative onto $`\mathcal L`$. Its local inverse supplies correction words tending to identity in $`C^k`$.

For a nested bracket of degree $`p`$, group commutators give a small word with logarithm $`t^p X_p+O(t^{p+1})`$ in $`C^k`$. This follows by multiplying series, starting with the original paths. Scale, invert as needed, and compose to obtain $`F_h`$ with logarithm $`hX+o(h)`$. Its data logarithm lies in $`\mathcal L`$ by the local argument. Consequently $`F_{1/N}^N\to\exp X`$ in $`C^k`$ and its data are the exponential of an element of $`\mathcal L`$ tending to the infinitesimal data of $`X`$. Multiplying by the inverse target leaves a small data error whose logarithm belongs to $`\mathcal L`$ as well. To see this, join the two nearby exponents by a segment in $`\mathcal L`$ and apply the same differential equation after translation. More explicitly, if $`Z_N\to Z`$ are the two exponents, the curve $`\exp(Z+s(Z_N-Z))\exp(-Z)`$ stays in a single log chart for $`0\le s\le1`$ when $`N`$ is large. Its right logarithmic derivative lies in $`\mathcal L`$ by the integral formula, even if $`Z`$ itself is outside that chart. Apply the local inverse to the inverse error and multiply the approximating word on the left. The correcting word tends to identity in $`C^k`$.

## Restrict the response to a set of markers

In old coordinates write $`H=W^T O W`$, $`v=Hx`$, and let $`P`$ be the projector on a known chain of $`n`$ or fewer markers, perpendicular to the root $`x`$. Put $`s=\|Pv\|`$, $`b=Pv/s`$ for $`s\gt 0`$. Here $`x`$ is the root and $`W`$ is the old frame. The ideal operation we need is a rotation on $`x,b`$ sending

```math
x\longmapsto \sqrt{1-s^2/4}\,x+Pv/2.
```

It fixes the complement. For any fixed $`\eta\gt 0`$ it is available with error $`\eta s^2(1-s^2)`$ in a number of calls independent of depth. The same holds after relocating the root and marker labels by known changes of basis.

Here is the construction. In either sector $`\zeta=\pm1`$ of a borrowed Pauli $`Z`$, phases about $`r_\pm=(x\pm\mathrm i\zeta v)/\sqrt2`$ are exact. Conjugate a known root phase by $`e^{\pm \mathrm i\pi H\otimes Z/4}`$. The latter uses two calls by the [borrowed control identity](initialization.md#four-conjugates-per-group). With $`R_\pm=r_\pm r_\pm^\dagger`$ and $`D=I-2P`$, use only the paths

```math
e^{\mathrm i t R_\pm}D e^{-\mathrm i t R_\pm}D .
```

Their two velocities differ by $`-2\zeta(Pv\, x^T-xv^TP)`$. Conjugation by a phase $`\zeta`$ on the markers removes the sector sign. All words act on just three directions $`x,b,c`$, where $`v=s b+\sqrt{1-s^2}(\cos\xi\,x+\sin\xi\,c)`$ and $`c`$ lies outside the root and markers. Include null coordinates by continuity. The elementary paths are identity at $`s=0`$ and their first derivatives there have bounded trigonometric degree. This follows from $`e^{\mathrm i tR}=I+(e^{\mathrm i t}-1)R`$. Near $`s=1`$ use the two Cartesian coordinates of the component off the markers, so that $`s=\sqrt{1-\|w\|^2}`$. Take the interpolation lemma on both sectors at once, including value and first derivatives at $`w=0`$.

The Lie algebra contains the desired real skew $`s(bx^T-xb^T)`$ and, by known conjugations, the other off-diagonal Pauli direction on the same two coordinates. Their bracket gives the diagonal direction times $`s^2`$. Further brackets give every odd power of $`s`$ multiplying the first direction. Approximate $`\arcsin(s/2)`$ by odd polynomials in $`C^2`$, matching slope at zero and value at one. This follows by truncating the convergent series and correcting with $`s,s^3`$. The interpolation lemma now gives arbitrary $`C^2`$ accuracy with these exact data. Taylor's bound at each endpoint and uniform approximation in between give the stated weighted error. Use $`C^2`$ in these charts, taking a finite cover. The three-coordinate model only analyzes the words. The actual conjugations use the known projector $`P`$ and the root, never the unknown $`b,c`$. If a coordinate is missing, restrict from the model with a zero coefficient. The action on every complementary direction is exactly identity.

## Internal sums as compressed columns

Let $`u_i=\sqrt{p}\,v_i`$ on the selected markers for a known $`0\lt p\le1`$, $`x_i=u_i^2`$, $`m=\sum x_i`$. Here $`v_i`$ denotes a coordinate of $`v`$, written $`\rho_i`$ in the [tree argument](endpoint-rate.md#geometric-bins). For high bins $`p\ge1/2`$. For the finitely many other retained groups $`p`$ is bounded below by a fixed positive constant. The preceding error can thus be made at most $`\eta m(1-m)`$, since $`s^2=m/p`$ and $`1-s^2\le1-m`$. We first describe the ideal rotation and charge substitutions at the end.

One input data label $`r`$ carries the entire borrowed register. A column expression is a finite sum of products. It ends on a prescribed label with a known operator, or on markers with blocks $`u_i U_i`$. On its right it can have any fixed sequence of internal factors $`\sum_j x_j T_j`$. The $`U_i,T_j`$ are known real contractions. Known scalar coefficients and contractions can depend on the tree. For bounded coefficients and fixed length we can make the desired column, divided by a known constant, the compression of an isometry $`J=W|r\rangle`$ onto prescribed output labels. We can also keep a specified extra anchor $`a`$ fixed throughout.

Indeed the ideal rotation supplies the column of $`u_i/2`$ after known attenuation by $`\sqrt p`$. Marker-controlled tags give the endpoint, and reversal of the untagged column after a tagged one gives an internal sum divided by four. Before reversal route the residual root output to a fresh failure label and use an empty row of the selected column at the root input to the inverse. An orthogonal dilation of a known contraction needs only a second data sector. All unused outputs go into disjoint labels, untouched by later operations on a successful path. For addition split amplitude according to square roots of normalized absolute coefficients, apply the terms in separate sectors, then undo the split on output copies with the coefficient signs. The number of query rotations adds over branches. No multiplexed query is assumed free.

All these sectors are subspaces of the original $`2^n`$ data dimensions. Each ideal query rotation is identity off its chosen root and marker copy, even on populated failure sectors. A prescribed input label here defines one column of a unitary, never an assumption about the actual input. The **only** uses of a prepared column below are by conjugation or by an explicit full-space product. The ideal unitary may act on arbitrary inputs. The operator error from replacing the rotations is estimated on the full space.

## From a column to a unitary

For a column $`C`$ into active labels, let $`K_a(C)=C\langle a|-|a\rangle C^\dagger`$ with $`a`$ disjoint from those labels. We can realize exponentials of this skew with error $`\eta\|C\|^2`$, and also the Cayley transform of a star with a sharper interpolated error. Here and below $`\eta`$ is an arbitrary **fixed** accuracy parameter.

To prove this, use the isometry $`J`$ just prepared with active part $`C/\alpha`$, increasing normalization so $`\|C/\alpha\|\le1/2`$. The exponential of $`K_a(J)`$ is exactly available in the ideal model by conjugating the known rotation between $`a,r`$ by $`W`$, which fixes $`a`$. Conjugate also by the sign on the inactive part of $`J`$, fixing $`a`$. Averaging the two generators yields $`K_a(C/\alpha)`$. By singular value decomposition of $`C/\alpha`$ this pair of paths acts in blocks of dimension at most three. For a singular value $`s`$ the prepared column has coefficients $`s,\sqrt{1-s^2}`$ in orthogonal active and inactive directions. Orthogonality of different inactive columns follows from $`J^\dagger J=I`$. Null singular values are included by continuity. Apply the interpolation lemma at zero with value and first derivative to exponentiate any fixed multiple of the average. The error bound follows by Taylor's theorem. For the Cayley transform of $`\pm K_a(C)`$ use the angle $`\pm2\arctan(\alpha s)`$ and interpolate also at any fixed positive interior $`s_*`$ with value and derivative. Odd polynomials with these conditions approximate in $`C^2`$. Approximate the smooth quotient by $`s`$ as a function of $`s^2`$ by integrating polynomial approximations to its second derivative and imposing the finite Hermite conditions. Odd powers use the same two Pauli directions as before. The resulting error is bounded by

```math
\eta\,\|C\|^2\|C^\dagger C-\alpha^2s_*^2 I\|^2 .
```

Use the two local quadratic Taylor bounds and compactness away from the interpolation points. Constants for the choice of $`\alpha,s_*`$ are absorbed into the requested fixed accuracy.

For columns $`B,Z`$ into the same active subspace we also need the exponential of $`B Z^\dagger-Z B^\dagger`$ with error $`\eta\|B\|^2`$ when $`Z`$ is bounded, counting a separate block on an unused anchor as part of the ideal unitary. It is essential to retain two powers of the small column. With an extra anchor $`a`$, the commutator $`[K_a(Z),K_a(B)]`$ has this active block and a spectator block $`B^\dagger Z-Z^\dagger B`$ on $`a`$. The next construction handles both blocks.

Each $`K_a(Z)`$ is a linear combination of two isometric-column generators as above. For either such generator $`F`$, conjugation $`e^{tF}K_a(B)e^{-tF}`$ has frequencies $`0,\pm1,\pm2`$, since the eigenvalues of $`F`$ belong to $`\{0,\mathrm i,-\mathrm i\}`$. Its derivative at zero is a fixed real combination of the five samples at multiples of $`2\pi/5`$, by discrete Fourier inversion. Thus the bracket is a sum of conjugated generators of norm $`O(\|B\|)`$. A first-order product formula with a sufficiently large fixed repetition count and the previous column exponentials costs at most $`\eta\|B\|^2`$ in joint error. Known coefficients are allowed in selecting the fixed count.

**Separate spectator block.** This block acts on unused labels, but the error test includes inputs on those labels. To reduce its norm, distribute the time equally among $`M`$ separate anchors, repeating the construction at time $`1/M`$. The ideal active blocks multiply to the requested exponential. The $`M`$ ideal spectator rotations form a direct sum, with distance from identity at most $`2\|B\|\|Z\|/M`$. Choose $`M`$ fixed and then the individual precisions. If the requested skew has a small known or encoded factor $`\sigma`$ and bounded columns, placing the entire factor in $`B`$ makes both the diluted spectator and implementation error at most $`\eta|\sigma|`$ for bounded $`\sigma`$. In the one use where $`\|B\|`$ can be of order $`\sqrt K`$ we will retain a separate ideal spectator.

**Space accounting.** Every designated label carries the full borrowed space. Only the selected column has zero component on a fresh label when it is first used. On the full input space routing is by unitary changes of basis, with no assumption of empty labels. For a chain of length at most $`n`$, a fixed expression needs $`O(n+1)`$ data labels. All the constructions below have room for these copies at sufficiently large depth.

Known changes of basis allow arbitrary designated subspaces. The oracle still acts on the entire port.
