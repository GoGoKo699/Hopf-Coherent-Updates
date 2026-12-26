# One sample with no initialized readout bit

[Next QBP step](next-qbp.md) · [Probability lower bound](next-measurement.md) · [Borrowed controls](initialization.md#four-conjugates-per-group)

A terminal POVM can have more outcomes than the dimension of its input. Here we use that convention explicitly. There is no physical output flag in the circuit. If an initialized readout bit is available, simply prepare the [ordinary record](next-profile.md#consequences-for-coherent-circuits) and measure. The construction below closes the accounting for zero initialized bits, even for an arbitrary borrowed input.

## Reserve a reference direction

Let $`N=2^n`$, let $`U`$ be the true updated frame and set $`M=U^T Q U`$, $`r=Mx`$ for the next real reflection $`Q`$. Use $`N-1`$ borrowed qubits for real symmetric anticommuting involutions $`\Gamma_i=X_i\prod_{j\lt i}Z_j`$ and one further borrowed control $`b`$. Kets in map formulas carry the identity on all borrowed work. Write $`X`$ for the inclusion at $`x`$ and use a second isometry

```math
J=\frac1{\sqrt{N-1}}\sum_{i\ne x}|i\rangle\otimes\Gamma_i .
```

Here $`J`$ acts as identity on $`b`$. It satisfies $`J^\dagger X=0`$ and

```math
\|J^\dagger |r\rangle\|=\frac{\sqrt{1-r_x^2}}{\sqrt{N-1}} .
```

The identity follows by squaring the real Clifford sum. Thus a known change of basis can send $`X`$ to $`J`$, and projecting $`|r\rangle`$ perpendicular to $`J`$ costs at most $`1/\sqrt{N-1}`$ in joint norm. No borrowed input is fixed.

Let $`C=(I-JJ^\dagger)|r\rangle`$ and $`K=CJ^\dagger-JC^\dagger`$. We want $`e^{\pi K/4}J`$. Since $`C^\dagger C`$ is a scalar times identity, this is $`J\cos(\pi s/4)+(C/s)\sin(\pi s/4)`$ with $`s^2=1-(1-r_x^2)/(N-1)`$, interpreted continuously. Its distance from $`(J+C)/\sqrt2`$ is $`O(1/(N-1))`$ at large $`N`$.

Use the known isometry defining the final POVM

```math
D=|0\rangle XJ^\dagger+|1\rangle(I-JJ^\dagger).
```

Here $`|0\rangle,|1\rangle`$ label the two summands of the measurement dilation. We have $`D^\dagger D=I`$ and

```math
\left\|D e^{\pi K/4}J-\frac{|0\rangle X+|1\rangle |r\rangle}{\sqrt2}\right\|=O(N^{-1/2}).
```

Pull the Hadamard measurement on the branch and data back through $`D`$. This specifies fixed effects on the original Hilbert space. It also gives an instrument with joint return of the borrowed input to the stated accuracy by retaining the corresponding borrowed outputs. Total variation is at most the vector error by the pure-state trace distance bound, also with a reference.

## Simulate the rotation

We give the construction with ideal $`M`$ first. An exponential of $`\mathrm i M\otimes Z_b`$ uses two controlled calls to $`M`$ by the [borrowed control identity](initialization.md#four-conjugates-per-group). Controlled $`M`$ uses $`U`$, a single controlled $`Q`$, then $`U^\dagger`$. We only need fixed real linear combinations of known conjugates of this generator. A product formula implements their exponentials to any fixed accuracy with a bounded number of terms since all norms and coefficients below are bounded.

Put $`P_X=XX^\dagger`$, $`P_J=JJ^\dagger`$ and $`P=I-P_X-P_J`$. All commute with $`Z_b`$.

- **Nonroot part.** From $`H=M\otimes Z_b`$ isolate $`P H P_X+P_X H P`$ by the [four sign conjugations](initialization.md#four-conjugates-per-group) for the two orthogonal projectors. This Hermitian off-diagonal has column $`P|r\rangle Z_b`$ at $`X`$. Swap $`X`$ and $`J`$ by the known isometry identification, fixing $`P`$. A phase $`\mathrm i Z_b`$ on the $`J`$ input sector, by conjugation, turns $`\mathrm i`$ times this Hermitian into $`P|r\rangle J^\dagger-J\langle r|P`$.
- **Root part.** Average $`H`$ with its conjugate by $`I-2P_X`$. This removes the blocks across the root cut. Subtract the conjugate of the average by a Pauli flip on $`b`$ restricted to $`X`$ and divide by two. The result is $`r_x X Z_b X^\dagger`$. Subtract its copy on $`J`$. The remaining Hermitian is $`r_x(X Z_b X^\dagger-J Z_b J^\dagger)`$. On the two identified sectors the known matrix multiplying $`r_x`$ has eigenvalues $`+1,-1`$ of equal multiplicity. A known conjugation takes it to $`-\mathrm i(XJ^\dagger-JX^\dagger)`$ there. Multiplication by $`\mathrm i`$ gives exactly the missing skew.

The sum is $`K`$. This argument charges the entire rotation, including the component depending on the unknown objective value $`r_x`$.

Finally replace $`U,U^\dagger`$ by the [zero-initialization frame circuit](live-law.md#the-call-law) and its inverse at a sufficiently small fixed error. The replacement costs the sum of the operator errors over all occurrences. Its workspace may be a separate arbitrary borrowed register. For any fixed positive tolerance take the product-formula and frame errors small, then $`n`$ large so that the reference projection fits the remaining tolerance. The circuit uses $`O_{\beta,\epsilon}(L^2)`$ old calls and $`O_\epsilon(1)`$ next calls. When the device is unchanged both are charged to it.

This is a query upper bound with large finite borrowed work. The POVM is terminal and cannot supply initialized space to the queries. A physically readable coherent record on a separate output wire is a different resource convention.
