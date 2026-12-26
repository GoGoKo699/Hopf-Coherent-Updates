# Can a different measurement bypass the frame cost?

[Next QBP step](next-qbp.md) · [Repeated objective](next-profile.md) · [Terminal implementation](next-readout.md)

Yes or no depends on the requested information. Here a simulator must reproduce **one draw from the joint Hadamard law**, including the branch bit. We allow any final POVM. We also give a separate bound for simulators required to match a vector of expectation values, even with incompatible observables.

## What is being requested?

For a real response $`r=U^T Q U x`$ and $`N=2^n`$ put $`\chi_i(z)=(-1)^{m_i\cdot z}`$ for marker label $`m_i`$ and $`\chi_x=1`$. The [interference record](records.md) has outcomes

```math
p_r(b,z)=\frac{(1+(-1)^b R(z))^2}{4N},
 \qquad R(z)=r_x+\sum_i r_i\chi_i(z).
```

Thus $`\mathbb E[(-1)^b\chi_i(z)]=r_i`$, including $`i=x`$. Multiplying the marker parities by the updated signed incoming amplitudes gives the half-gradient if those amplitudes are supplied. Their classical values are not free in the hidden-update model.

Use the [repeated objective and notation](next-profile.md) with $`L=\lceil\log_2(n+2)\rceil`$. A circuit starts from $`x`$ with $`A=2^a`$ initialized side dimension and arbitrary finite borrowed dimension $`B`$. Calls are interleaved with known unitaries. It can end with an arbitrary fixed POVM on everything. There is no intermediate measurement, reset or fresh workspace. The lower bound even allows loss of all work at the end. The guarantee must hold for each reflection and every initial borrowed input. For necessity take the maximally mixed borrowed input. Independent classical random choices of a circuit or final measurement can be averaged in the bounds.

**Theorem.** For any fixed total variation tolerance below $`M_r/\sqrt{2\pi}`$, simulating the law requires $`q A=\Omega_\beta(L^2)`$, where the constant also depends on the tolerance. In particular this holds at $`\beta^2/10`$. With zero initialized helpers the [matching terminal circuit](next-readout.md) gives $`\Theta_{\beta,\epsilon}(L^2)`$ calls for any such fixed positive tolerance.

Suppose instead that the circuit must have means of fixed Hermitian contractions $`Z_i`$ approximating all next marker responses in Euclidean norm to fixed error below $`M_r`$, or the half-gradient vector to fixed error below $`M_g`$. The same necessary condition $`q A=\Omega_{\beta,\epsilon}(L^2)`$ holds. The observables may be different for different coordinates, but the **pre-measurement circuit is shared**. Bounded postprocessing of one outcome is a special case. This is a bias requirement, with no limit on the variance of the whole vector beyond the individual bounds. Accuracy of one chosen coordinate with a circuit tailored to it is a different task.

At half-gradient bias $`\beta^2/8`$ see [hidden updated weights](weighted.md) for a matching repeated-objective circuit and the stronger order for arbitrary next objectives.

## An affine approximation in the hidden signs

It suffices to work with $`qA\le L^2`$ and $`q\ge1`$. Zero calls give no correlation with the signed tests below. Use the map norm $`\|D\|_B^2=\operatorname{Tr}(D^\dagger D)/B`$, including on rectangular matrices. Let $`D_v`$ map the borrowed space to the final joint state, with every other input fixed. For a fixed center $`k`$, write $`\mu_i=\mu_{|i-k|}`$ on the bands and zero elsewhere, and $`E_i`$ for insertion at port label $`i`$ with all $`AB`$ side coordinates. A call at step $`t`$ has the form

```math
I+(E_v-E_x)\Pi_t(E_x-E_v)^\dagger,\qquad
 E_v=\sum_i\sigma_i\mu_i E_i ,
```

where $`\Pi_t`$ is the known enabling projector. Use the appropriate port coordinates at each call. We claim the approximation

```math
\widehat D=D_k+\sum_i\sigma_i\mu_i H_{ik},\qquad
 H_{ik}=\sum_{t=1}^q V_t E_i G_{tk},
```

where $`V_t`$ is the known suffix with subsequent calls replaced by identity, $`G_{tk}`$ is an $`AB`$ by $`B`$ map independent of the signs, and

```math
\max_k(\mathbb E_\sigma\|D_v-\widehat D\|_B^2)^{1/2}
 \le C q^2\sqrt{A\Delta},\qquad \|G_{tk}\|_B\le3 .
```

The error decays faster than any power of $`1/L`$.

Here is a variance proof that keeps the constants independent of the borrowed dimension. Put $`T_v=E_v-E_x`$, and for the true input map $`F_t(v)`$ just before slot $`t`$ put $`G_t(v)=-\Pi_t T_v^\dagger F_t(v)`$. In particular $`\|G_t(v)\|_{\rm op}\le\sqrt2`$. Use $`G_{tk}=\mathbb E_\sigma G_t(v)`$ and $`D_k=\mathbb E_\sigma D_v`$.

For $`w=v`$ with sign $`i`$ flipped, set $`\Lambda_i=2\sigma_i\mu_i E_i`$. The exact difference of the two calls evaluated on $`F_t(w)`$ is

```math
\Lambda_i G_t(w)-T_v\Pi_t\Lambda_i^\dagger F_t(w).
```

In the difference of two prefixes use these insertions with the true suffix for $`v`$ and the true prefix for $`w`$. For a matrix function of independent signs, the variance in the normalized squared norm is at most one quarter the sum of expected squared flip differences. Expand in sign monomials to see this, since a monomial of degree $`j`$ is counted $`j`$ times.

We first get $`\operatorname{Var}_\sigma G_t\le C q^2 A\Delta`$. In the direct change of $`T_v^\dagger`$ and in the second part of each earlier insertion use

```math
\sum_i\mathbb E_\sigma\|E_i^\dagger F_s(w)\|_B^2\le1
```

by flip invariance separately for each $`i`$. For the first part of an earlier insertion let $`V(v)`$ propagate from that slot to $`t`$. It is common to all flips for a given $`v`$. Use

```math
\sum_i\|T_v^\dagger V(v)E_i\|_B^2\le2A
```

by summing the column projections and $`\operatorname{Tr}(T_v^\dagger T_v)=2AB`$. The right multipliers $`G_s(w)`$ have bounded operator norm. Thus each insertion costs $`O(\sqrt{A\Delta})`$ in the square root of the sum over flips. Sum these bounds and apply the variance inequality.

Now apply the same variance inequality to $`D_v-\sum_i v_i H_{ik}`$. In each insertion replace $`G_t(w)`$ by $`G_{tk}`$. The sum of expected squared errors over flips per insertion is at most $`4\sum_i\mu_i^2\operatorname{Var}G_t`$ by flip invariance. Replace the true suffix $`V_t(v)`$ on $`E_i`$ by $`V_t`$. The cost squared is $`O(\Delta q^2 A)`$ because

```math
\sum_i\|(V_t(v)-V_t)E_i\|_B^2
 \le \|V_t(v)-V_t\|_B^2\le4 q^2 A .
```

Each call differs from identity in rank at most $`AB`$ and operator norm at most two. The second parts of the insertions cost $`O(\sqrt\Delta)`$ each as above. What remains after the replacements is exactly the flip difference of the proposed linear term. This proves the claim by summing the square-root costs over calls. In particular

```math
\|D_k\|_{\rm op}\le1,\qquad \|H_{ik}\|_{\rm op}\le\sqrt2 q,\qquad
 \sum_i\mu_i^2\|H_{ik}\|_B^2\le1+o(1).
```

The last estimate uses orthogonality of the signs and the unit norm of the true state map.

## A common bound for arbitrary readouts

For any fixed Hermitian contractions $`Z_i`$ the linear statistic of the affine model satisfies

```math
\left|\mathbb E_{k,\sigma}\sum_i P_i
 \operatorname{tr}_B(\widehat D^\dagger Z_i\widehat D)\right|
 \le C\sqrt{qA}/L+o(1),\qquad
 \operatorname{tr}_B=\operatorname{Tr}/B .
```

Indeed expanding leaves twice the average over centers of

```math
\sum_i b_{ik}\mu_i\operatorname{Re}
 \operatorname{tr}_B(D_k^\dagger Z_i H_{ik}).
```

Use the full rectangular block matrix $`R_{ik}=Z_i H_{ik}`$ before restricting to any active bands. Its rank is at most $`qAB`$ by the factorization through each $`G_{tk}`$. Its blocks have norm at most $`\sqrt2 q`$ and its average squared energy weighted by $`\mu_i^2`$ is bounded. The [sliding window bound](live-law.md#slide-a-window-over-rows-and-columns) applies with the same odd kernel $`K_{ik}=h_{|i-k|}/(i-k)`$ restricted to the weak band. Within any window the pairing operator with blocks $`K_{ik}D_k`$ factors as $`K`$ tensored with the joint output identity times a block diagonal contraction. Its norm is therefore bounded. All other estimates use only the rank, block norms and weighted energy just proved. This gives the stated bound even though the output blocks have many more rows than columns.

For means, the same estimate holds for $`D_v`$. To justify using the approximation with a sum of many observables, multiplication by $`\sum_i \sigma_i b_{ik} Z_i`$ on sign polynomials of degree at most $`d`$ has root mean square operator bound $`2\sqrt{d+1}`$. Split into the parts raising and lowering the degree. On degree $`j`$ the raising part costs at most $`\sqrt{j+1}`$ by Cauchy–Schwarz on the $`j+1`$ possible predecessors and $`\sum_i b_{ik}^2=1`$. The lowering part is its adjacent adjoint. The exact state has degree at most $`2q`$ by the call formula. Cauchy–Schwarz on the two differences of quadratic forms now costs $`O(\sqrt{q+1}\,q^2\sqrt{A\Delta})=o(1)`$. An error below $`M_r`$ or $`M_g`$ in the respective vector forces a strictly positive correlation with $`P`$, proving the expectation claim.

## A bounded test for the full probability law

The raw sum of parities need not be bounded on every outcome. Instead fix a smooth odd function $`\Phi`$ with $`|\Phi|\le1`$ and bounded derivatives through order four. For each hard instance use the test

```math
T(b,z)=(-1)^b\Phi\left(\sum_i P_i\chi_i(z)\right).
```

This is a test of the distributions. The circuit is not told the hidden signs. For the affine approximation the outcome probabilities have degree at most two in the signs. The constant and quadratic terms vanish against the odd test on sign averaging. For a given $`z`$ the linear coefficients are

```math
\mathbb E_\sigma \sigma_i\Phi\left(\sum_j \sigma_j b_{jk}\chi_j(z)\right)
 =\chi_i(z)\,b_{ik}\big(c_\Phi+o(1)\big),\qquad
 c_\Phi=\mathbb E\Phi'(G),\quad G\sim\mathcal N(0,1),
```

uniformly in $`i,k,z`$. To prove this, absorb the characters into the signs. Condition on the other terms and take a symmetric difference quotient at step $`b_{ik}`$. The error from replacing this quotient by the derivative is $`O(b_{ik}^2)`$. Replace the other signs one at a time by independent standard Gaussians. Taylor expansion of $`\Phi'`$ through second order costs $`O(\sum_j|b_{jk}|^3)=o(1)`$ because the two distributions match in their first two moments. The remaining Gaussian variance is $`1-b_{ik}^2`$. A zero coefficient can simply be omitted.

For the simulator take $`Z_i`$ to be the sum of its POVM effects weighted by $`(-1)^b\chi_i(z)`$. These are Hermitian contractions. The preceding formula and the common bound show that its expected test value is at most $`C_\Phi\sqrt{qA}/L+o(1)`$ in absolute value. The uniform coefficient error costs $`o(1)`$ by $`\sum b_{ik}^2=1`$ and the weighted energy of $`H_{ik}`$. Here the scalar error factor after removing $`\chi_i(z)`$ is independent of $`z`$. Replacing the affine model by the true circuit costs $`o(1)`$ directly, since the test is bounded.

For the ideal law the signed difference of the two branch probabilities is $`R(z)/N`$. Its root term is independent of the signs, and the nonzero marker entries $`r_i`$ are each $`\sigma_i`$ times a deterministic coefficient. The same linear calculation gives expected test value $`c_\Phi M_r+o(1)`$. Thus

```math
2\,\mathrm{TV}_{\rm worst}\ \ge\
 c_\Phi M_r-C_\Phi\sqrt{qA}/L-o(1).
```

By Gaussian integration by parts $`c_\Phi=\mathbb E[G\Phi(G)]`$. Taking $`\Phi(t)=\tanh(Kt)`$ with a sufficiently large **fixed** $`K`$ makes this arbitrarily close to $`\sqrt{2/\pi}`$. This proves the claimed lower bound at every fixed positive separation from $`M_r/\sqrt{2\pi}`$. No assumption that the simulator actually prepares a canonical record was used.
