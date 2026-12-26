# A scale-independent term in the even tests

[Odd and even tests](margin-leverage.md) · [Stratified construction](margin-strata.md) · [Critical plane](live-law.md#the-real-test-and-its-profile)

An upper bound that uses all even rows can be sensitive to a term common to every scale. We exhibit this effect on circuits which achieve the threshold uniformly. The common term cancels when taking differences of even rows.

## Statement

Use the notation and profiles of the [odd test](margin-leverage.md), with fixed $`0\lt \theta\lt 1`$. For a circuit let $`\mathcal W=[W^\dagger E_d(h)]_{d\in\mathcal D}`$, a horizontal stack of $`P_0\asymp L/\ln L`$ blocks. The stack uses the unmodified even kernels $`k_d`$, including the scales where the response is zero. Use the normalized trace norm $`|X|_1=\operatorname{Tr}\sqrt{XX^\dagger}/B`$ for these matrices.

There exist circuits with zero initialization, $`O_\beta(\ln L)`$ calls and uniform joint error at most $`\epsilon_*-c_\beta(\ln L)^{21/5}\ln\ln L/L^3`$ on the zero tree such that, for every $`R(h,S)`$ with $`\mathbb E\operatorname{rank} R=o(B)`$,

```math
\mathbb E|\mathcal W-R|_1\ge c_\beta L^{-3/2}\sqrt{P_0}
\asymp_\beta (L\sqrt{\ln L})^{-1}.
```

In particular uniform accuracy alone cannot imply an upper bound $`L^{-3/2+\theta/2-\delta}`$ on this **uncentered** quantity for any fixed $`\delta\gt 0`$.

## A perturbation with vanishing leading signed gain

Let $`C_v`$ be the [stratified circuit](margin-strata.md) on the zero tree. In its concentration regime the dominant list is the full marker restriction of the response, as the entire old path has incoming probability one. In this section write $`K_{\rm err}`$ for that proof's concentration cost $`K`$, to avoid confusion with the even kernel. Use the real [marker column with constant tags](endpoint-prefix.md#the-exceptional-marker-without-an-index-oracle) $`D(v)=F(I)`$, with a separate Clifford bank. Its marker blocks are

```math
D_i(v)=v_i\big[a_0 I+\Delta\,\Gamma_i H_v(\Gamma) H_v(I)\big],
\quad H_v(T)=x_*^{-2}\sum_i v_i^4 T_i,\quad
a_0=\frac{\beta}{2\sqrt{z_*}},\quad
\Delta=\frac{\tan(\beta\sqrt{x_*}/2)}{\sqrt{z_* x_*}}-a_0 .
```

All sums are over the markers. The column has bounded norm globally and $`y^\dagger D=\sin\Phi\,I+O(\sqrt{K_{\rm err}})`$ in concentration, with $`y,\Phi`$ the phase vector and total phase of the [common-anchor calculation](endpoint-rate.md#common-anchor-estimates). Thus for $`G=D x^\dagger-xD^\dagger`$ and both critical inputs $`p_s`$,

```math
\|p_s^\dagger Gp_s\|\le C_\beta\sqrt{K_{\rm err}} .
```

Indeed the root coefficient of $`p_s`$ is real.

For $`\eta=L^{-3/2}`$ prepend one of the two [four-rotation words](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) $`R_v^\pm`$ with first-order terms $`\pm\eta G`$. The resulting circuits are $`C_v^\pm=C_v R_v^\pm`$. With a fixed column divisor $`a`$ take the rotation sine $`\mp a\eta/4`$, so the projected column is $`D/a`$ and the four linear terms add with the required sign. This gives a uniform ideal remainder $`O(\eta^2)`$ and a physical substitution cost $`O(\eta m_H(1-m_H))`$, where $`m_H`$ is the total squared mass on the markers. The latter follows by subtracting the identity from the conjugated middle rotation. The words take only a constant number of calls.

For clarity, let $`\Xi`$ be the sum of $`K_{\rm err},E,Y,\lambda`$ and the three averaged gain quadratic forms on a unit borrowed input $`\xi`$ in the [combined estimate](margin-strata.md#combine-the-estimates-on-arbitrary-inputs). The action of $`C_v`$ on $`p_s\xi`$ differs from $`b_s\xi`$ by $`O(\sqrt\Xi)`$ and the target there differs from $`e^{\mathrm i s A_*}b_s\xi`$ by the same order. These estimates follow by adding the displacement bounds in that proof to the starting action estimates. By unitarity we may therefore replace $`C_v^\dagger U p_s\xi`$ by $`e^{\mathrm i s A_*}p_s\xi`$ when testing the new linear term, at cost $`O(\eta\sqrt\Xi)`$. Its remaining compression is $`O(\eta\sqrt{K_{\rm err}})`$ as shown above. The extra displacement on the complement is $`O(\eta)`$, so square completion against a reserved fixed fraction of the complementary gap costs $`O(\eta^2)`$. Equivalently one can include the perturbation in the original square completion using the sum of the old displacement and $`O(\eta)`$. Spend a small fraction of the positive margin on the mixed terms and $`O(\eta^2)`$ on their remainders. The substitution cost is $`O(\eta K_{\rm err})`$ in concentration. Since $`\eta^2=o((\ln L)^{21/5}\ln\ln L/L^3)`$, both circuits retain the asserted order after conversion to joint error. Outside concentration their $`O(\eta)`$ changes fit in the fixed slack.

## Reading an unoccupied marker

For the selected profiles, all markers $`i`$ in the support of $`k_d(i-h)`$ have $`v_i=0`$. Indeed the occupied bands have radii from $`3\cdot2^j/4`$ to $`5\cdot2^j/4`$, while the even test at $`d`$ has radii from $`2^d/8`$ to $`2^d/4`$, and the chosen scales are widely separated. This also holds one step beyond the largest scale, as needed for the last difference. Define $`v(t)=v\cos t+|i\rangle\sin t`$. When differentiating, hold the outside vector $`F=f+\rho x`$ fixed at its original value. Write $`I_i`$ for the embedding onto marker $`i`$ and a dot for the derivative at zero in this direction.

For **any** of the circuits considered here, differentiate the stacked identity $`C_v=V-V\Pi^\dagger T^{-1}\Pi`$. At $`v`$ we have $`\dot\Pi I_i=-B_i`$ by the definition of the diagonal marker blocks. Hence

```math
F^\dagger\dot C_v I_i
= F^\dagger V\Pi^\dagger T^{-1} B_i
   - F^\dagger V(\dot\Pi^\dagger T^{-1}+\Pi^\dagger\dot T^{-1})\Pi I_i .
```

Here $`\dot T^{-1}`$ denotes the derivative of the inverse. The factors before $`\Pi I_i`$ in the second term have norm polynomial in the call count by $`\|\Pi\|,\|\dot\Pi\|\le\sqrt{2Q}`$, $`\|T^{-1}\|\le2Q`$ and the inverse derivative formula. The strictly lower operation costs at most a further polynomial by summing blocks. Meanwhile $`\sum_i|\Pi I_i|_2^2\le2Q`$ since each query row has squared normalized norm at most two. Thus by Cauchy–Schwarz the second term averaged with weights $`k_d(i-h)`$ is exponentially small in normalized Hilbert–Schmidt norm, using $`\max k_d=O(2^{-d})`$. This holds uniformly in $`h,S`$ and the signs. Averaging over signs as well gives

```math
W^\dagger E_d(h)=\mathbb E_\sigma\sum_i k_d(i-h) F^\dagger\dot C_v I_i
+O_2(e^{-cL}) .                                                   \tag{1}
```

In particular no positive test mass at those markers has been assumed.

## Difference of the two stacks

For these responses and their variations $`v(t)`$, the marker mass is exactly one, so the restricted rotations are exact. Moreover the derivative of the remainder in $`R_v^\pm=I\pm\eta G+O(\eta^2)`$ is $`O(\eta^2)`$ in operator norm. The word along this curve is a trigonometric polynomial of bounded degree since each objective entry has degree at most two in $`t`$ and the word uses a fixed number of queries. The displayed leading terms are also of bounded degree. Each Fourier coefficient of the remainder is bounded by its uniform norm, proving the derivative estimate. The derivative of $`C_v`$ has norm $`O(Q)`$ by the product rule.

As $`G I_i=0`$ at an unoccupied marker, differentiation gives

```math
F^\dagger(\dot C_v^+-\dot C_v^-)I_i
=-2\eta F^\dagger C_v x\,\big[a_0 I+
       \Delta H_v(I)^\dagger H_v(\Gamma)^\dagger\Gamma_i\big]
+O(Q\eta^2).
```

The weighted Clifford sum over $`i`$ has norm $`\sqrt{\sum_i k_d(i-h)^2}=O(2^{-d/2})`$. Also

```math
F^\dagger C_v x=-\rho I+o(1)
```

uniformly on these profiles. Indeed in the critical plane, $`(b_++b_-)/\sqrt2=F`$ and $`(p_++p_-)/\sqrt2=f-\rho x`$ by the [common-anchor formulas](endpoint-rate.md#common-anchor-estimates) and the [real test identities](live-law.md#the-real-test-and-its-profile), up to exponentially small changes if the phase root is replaced by $`z_*`$. For the latter replacement the weak derivative of each cell angle with respect to the root is $`O_\beta(v_i^2)`$, summable over the markers. The action errors of the stratified circuit on these inputs are $`o(1)`$ uniformly. On this path $`E=0`$, $`K_{\rm err}`$ is exponentially small, $`Y=o(1)`$, and the group weights are uniformly $`o(1)`$ by their displayed time bounds, including $`T_0R_{\rm code}^2=o(1)`$ for the digits. Apply the adjoint to the first plane identity and use the second. The scalar $`\rho`$ is bounded below at fixed $`\beta`$.

By (1) we conclude that for every $`d`$,

```math
(W^+)^\dagger E_d^+-(W^-)^\dagger E_d^-
=2\eta a_0\rho I+o_2(\eta),
```

uniformly in $`h,S`$. Let $`J`$ be the isometry from the borrowed register into $`P_0`$ copies with block entries $`I/\sqrt{P_0}`$. For every $`h,S`$, $`(\mathcal W^+-\mathcal W^-)J`$ therefore has normalized trace norm at least $`c\eta\sqrt{P_0}`$, with error $`o(\eta\sqrt{P_0})`$ about the stated scalar matrix. Removing any matrix of rank at most $`B/2`$ from this compressed difference still leaves normalized trace norm at least $`c'\eta\sqrt{P_0}`$, by restricting to the kernel of the removed matrix.

For each sign take the distance in normalized trace norm from $`\mathcal W^\pm`$ to matrices of rank at most $`\lfloor B/4\rfloor`$. Their sum is at least $`c'\eta\sqrt{P_0}`$ by the triangle inequality and compression by $`J`$. At least one sign thus has this distance at least $`c'\eta\sqrt{P_0}/2`$ on at least half the draws of $`h,S`$. Fix that sign for this depth before drawing the response. For any $`R`$ of expected rank $`o(B)`$, the event $`\operatorname{rank} R\gt B/4`$ has probability $`o(1)`$, proving the claim.

This example concerns the uncentered stack. Subtracting two even tests removes the leading common term in the difference just computed. The example supplies no lower bound on the resulting centered stack.
