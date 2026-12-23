# Thirty milestones for coherent Hopf updates

[Worked examples](README.md) · [Research notes](../science/README.md) ·
[Prior work](../references/README.md)

The first eight milestones collect existing tools. They cover just the
parts of the [lecture notes](README.md#where-the-lecture-notes-enter)
and the Hopf construction that recur in the proofs. The remaining 22
reconstruct this project's proposed arguments. This division describes
their role here and makes no claim of priority.

The compiler takes seven milestones because the algebra, the cost of
implementing it and the accuracy on arbitrary inputs require separate
checks. Four more compare programs after access ends. Seven cover
lookup and printing, where the time of a request and its precision
change the cost. The last four ask what changes when training continues
or the objective has complex entries.

Dependencies give a shorter route to any particular claim. For instance,
the one-use comparison ends at 18. It needs the compiler upper bound,
but the sharp lower bound on compiler precision is independent of it.

## Prerequisites

### 1. Separate an amplitude from a recorded number

**Starting point.** A two-component vector and the Born rule.
[One rotation](README.md#one-rotation-by-hand) · de Wolf §4.4

Compare $`O_x|0\rangle`$ and $`O_{-x}|0\rangle`$ in the computational
basis. They give the same probabilities and opposite values of the
gradient at zero. This is the output distinction in the Fourier
transform example, now applied to one signed derivative.

### 2. Find the marker for each split

**Depends on 1.** [Frame conventions](../science/model.md)

Label the three right anchors of the four-leaf tree and compute the
columns of $`W`$ starting there. Check that each derivative is its marker
column times the incoming amplitude. Orthogonality of the columns
explains why the inverse frame can separate the responses.

### 3. Recover the ordinary gradient

**Depends on 2.** [Gradient and oracle](../science/model.md#the-update)

Differentiate $`F=\langle\psi|O|\psi\rangle`$ to obtain
$`y_j=a_j\mathrm{Re}\,\langle e_j|O|\psi\rangle`$ for half the
gradient. Check that $`\sum_{j\text{ at depth }d}a_j^2=1`$.
This identity later controls how much information a sample can carry.
Count the objective call separately from the two frame traversals.

### 4. Specify what a later user receives

**Depends on 1.** [Averaging](README.md#why-averaging-matters-at-high-precision)
· de Wolf §15.1

For a random classical program $`m`$ with probabilities $`p_m`$, write
the executed channel as $`\sum_m p_m\Phi_m`$. Distinguish an error bound
on this map from a probability bound on the error of $`\Phi_m`$.
A reference system makes the first test sensitive to lost entanglement.

### 5. Multiply two projected blocks

**Depends on 2.** [Block construction](../science/compiler.md)
· de Wolf §§9.3–9.4

Take two unitaries whose zero-work blocks are $`A`$ and $`B`$.
Applying them in that order with fresh work registers gives block
$`BA`$. With shared work, amplitude can leave the selected block and
return. The distinction matters when many factors use the same data.

### 6. Amplify a selected subspace

**Depends on 5.** [Known-address construction](../science/lookup.md)
· de Wolf §7.3

For good amplitude $`\sin\alpha`$, derive
$`\sin((2m+1)\alpha)`$ after $`m`$ reflection pairs. Identify the
preparation and its inverse in the reflections. The angle calculation
will recur for each singular value of an encoded matrix.

### 7. Count frequencies introduced by a query

**Depends on 1.** [Precision converse](../science/compiler.md)
· de Wolf §11.2

Expand the entries of $`O_x`$ in $`e^{ix}`$ and $`e^{-ix}`$.
After $`q`$ queries an amplitude has frequencies of magnitude at most
$`q`$, and an observable mean at most $`2q`$. This adapts the degree
argument for Boolean queries to an unknown rotation parameter.

### 8. Track distinguishability across one sign flip

**Depends on 4.**
[Overlap argument](../science/lookup.md#progress-under-one-reflection)
· de Wolf §11.3

Compare purified algorithm states on sign strings differing at position
$`j`$. Their overlap starts at one and is preserved by every operation
independent of the signs. Derive the drop needed for a decoder with error
below one half. Summing such drops will charge information to queries.

## Project arguments

### 9. Bound the decrease in the objective

**Depends on 3.** [Descent estimate](../science/compiler.md)

Differentiate along a unit direction and separate twice differentiating
one rotation from differentiating two nested rotations. Recover
$`|F''|\le 4+2\sqrt{2}`$ and compare the ideal decrease with the possible
$`2\epsilon`$ loss from state error. Near stationarity the guarantee
can vanish.

### 10. Express a simultaneous change of all rotations

**Depends on 3.**
[Frame identity](../science/compiler.md#a-formula-for-all-changed-rotations)

For arbitrary input $`x`$, track the incoming amplitude and the untouched
marker at each split. Subtract the old rotation from the new one in the
old propagated basis. Only earlier depths can affect a later input, so
the feedback equation $`z=Gx+THz`$ has a finite expansion.

### 11. Implement the weighted overlaps

**Depends on 5 and 10.** [Projected factors](../science/compiler.md)

Build a projected column for $`y`$ from the marker response and the
known prefix. Use it twice to encode
$`y_j y_k\langle s_j|s_k\rangle`$ with the test that $`k`$ precedes
$`j`$ in depth. Here $`s_j`$ is the state of subtree $`j`$.
This avoids assuming that all subtree states are mutually orthogonal.

### 12. Count calls by total Taylor degree

**Depends on 11.** [Series construction](../science/compiler.md)

Group terms by the sum of the degrees of all their local changes.
Every change costs at least one degree, so a branch of degree $`D`$
uses $`O(D)`$ calls. Sum the absolute weights using
$`2(e^\beta-1)`$ per local block to check that the normalization stays
bounded independently of tree depth for $`0\lt \beta\le1/8`$.

### 13. Control the omitted tail uniformly in depth

**Depends on 10 and 12.** [Analytic estimate](../science/compiler.md)

Extend $`W(\theta-t\beta y)`$ to complex $`t`$. Account for each fresh
input marker once and bound the norm on a circle. Applying Cauchy's
coefficient estimate gives a tail of order $`\epsilon^2`$ at degree
$`O(\log(1/\epsilon)/\log\log(1/\epsilon))`$. The square will pay
for leakage from the work registers.

### 14. Return clean work for every input

**Depends on 6 and 13.** [Amplification](../science/compiler.md)

Pad the normalization to two. One amplification round sends the ideal
normalized singular value $`1/2`$ to one. Show by unitarity that a block
within $`\delta`$ of the target unitary gives clean output error at most
$`\sqrt{2\delta}`$. For explicit constants, [track leakage](../science/gates.md#two-live-call-budgets)
through the cubic using the polar factor.

### 15. Match the precision lower bound

**Depends on 7 and 14.**
[One-qubit obstruction](../science/compiler.md#precision-and-its-converse)

For a split initially at zero, compute the new Pauli $`X`$ mean
$`-\sin(2\beta\sin x)`$. The first unavailable odd frequency is
$`2q+1`$. Its coefficient has factorial decay, which forces the same
query order as in 13 for fixed positive $`\beta`$. A single root split
therefore witnesses the difficulty at every depth.

### 16. Store the unknown column for one future use

**Depends on 4 and 14.** [Quantum program](../science/programs.md)

Write $`r=W^\dagger OW|0\rangle`$ and introduce a flag state orthogonal
to the data. Verify that reflection about the orthogonal complement of
$`(|\perp\rangle-|r\rangle)/\sqrt{2}`$ swaps the flag and $`r`$.
Approximate controlled reflections with fresh copies by partial swaps.
Splitting the error across $`q`$ calls costs $`O(q^2/\epsilon)`$
copies, constant in depth at fixed accuracy.

### 17. Save a classical string for the same execution

**Depends on 3, 4 and 5.**
[Sine clocks](../science/programs.md#a-randomized-classical-program)

For a clock with $`m`$ frequencies, derive the first circular moment
$`\cos(\pi/(m+1))`$ of the angle error. Independent errors at different
depths give an averaged channel error of order at most $`n/m^2`$ before
simulation error. Choosing $`m`$ of order $`\sqrt{n/\epsilon}`$ gives
a linear-in-depth query bound at fixed precision.

### 18. Recover signs from the averaged-channel guarantee

**Depends on 8, 16 and 17.** [One-use separation](../science/programs.md)

Put $`n`$ hidden signs on one path with initially zero angles. The ideal
root output is pure. High overlap of the average with this state bounds
the mean error of the conditional outputs. Reading their root-to-marker
coherences from a classical program recovers a constant advantage on the
signs. Scale the sign amplitudes by $`10\sqrt{\epsilon}/\beta`$.
The overlap argument matches the $`\Theta_\beta(n/\sqrt{\epsilon})`$
classical cost for $`0\lt\epsilon\le\beta^2/10^4`$, even for one use.

### 19. Keep one learned frame for several uses

**Depends on 18.** [Repeated use](../science/reuse.md)

Specify a test circuit with $`k`$ forward calls and a single error budget
for the entire interaction, including adaptive choices. Track the error
in returning the quantum copies and the correlations from using the
same classical angles in each call. Reconstruct the
$`\Theta(k^2)`$ quantum and $`\Theta(nk)`$ classical query bounds for
$`1\le k\le\sqrt{n}`$ at fixed small error and fixed step size.
Setting $`k=1`$ recovers the comparison in 18. For $`k\gt\sqrt n`$, sum the squared phase coefficients in [joint preparation](../science/joint.md). Why does a bank of order $`k^2`$ copies cost only order $`k\sqrt n`$ calls? For variable error compare [the two program constructions](../science/precision.md) with [reversible decoding](../science/precision-lower.md).
For the retained qubits, follow the [program compression argument](../science/storage.md).

### 20. Solve the last layer exactly

**Depends on 3.**
[Sign example](../science/lookup.md#one-step-to-the-ground-state)

At $`K`$ equally weighted parents the derivative is $`2s_j/K`$ and
the diagonal metric is $`1/K`$. A natural gradient step of size
$`\pi/8`$ puts each angle at zero or $`\pi/2`$. Verify that one
controlled reflection and an erasure of the flag prepare the target.
The special reflection already contains this optimum.

### 21. Announce the address before or after the cutoff

**Depends on 6, 8 and 20.** [Delayed requests](../science/lookup.md)

With $`m`$ wanted addresses left, the success probability is $`m/K`$.
Sum amplification costs and match the overlap bound for $`r`$ known
possibilities, obtaining $`\Theta(\sqrt{Kr})`$. A single arbitrary late
address requires preparing for all $`K`$ possibilities, even with quantum
memory.

### 22. Set a deadline for each batch

**Depends on 21.**
[Successive batches](../science/lookup.md#batches-revealed-on-arrival)

For $`B_0`$ successive batches of $`r`$ addresses with access retained,
compare storing every sign with serving each batch on arrival.
Average the progress already available on a fresh random batch to match
$`\Theta(\min\{K,B_0\sqrt{Kr}\})`$. The deadline prevents postponing
all queries until the full schedule is known.

### 23. Estimate several weighted overlaps together

**Depends on 4 and 5.** [Weighted readout](../science/lookup.md#weights)

For weights $`w_j\gt 0`$, set $`D(S)^2=\sum_{j\in S}w_j^2`$.
Translate a product of localized wave packets in the Fourier basis.
Check the cutoff and position measurement give joint accuracy
$`\epsilon`$ in $`O(D(S)/\epsilon)`$ calls for a nonempty set $`S`$
when $`\epsilon\le\min_{j\in S}w_j`$. This upper bound also applies
to the entries needed for printing a circuit.

### 24. Decide which coordinates to store in advance

**Depends on 22 and 23.**
[Weighted schedules](../science/lookup.md#weights)

For allowed request sets $`R`$, minimize
$`D(C)+B_0\max_R D(R\setminus C)`$ over the stored set $`C`$.
Recover the matching lower bound after division by $`\epsilon`$ under
$`\epsilon\sqrt{\sum_jw_j^{-2}}\le1/4`$ by choosing requests with
little progress on the uncovered part. The success guarantee is per
round for each fixed schedule.

### 25. Turn coordinate errors into a frame error

**Depends on 2 and 10.** [Path bound](../science/programs.md)

Let $`P_*(d)`$ be the largest Euclidean norm of the angle errors on
any root-to-leaf path. Bound each subtree overlap by the mass on its
leaves and integrate the frame derivative to show
$`\|W(\theta+d)-W(\theta)\|\le2P_*(d)`$. A leaf is charged only for
its own ancestors.

### 26. Print a circuit accurate in its own right

**Depends on 18, 23 and 25.** [High precision](../science/programs.md)

Drop incoming amplitudes below $`\epsilon/(4\beta\sqrt{n})`$ in magnitude.
Use 23 on the rest and 25 to control every input. Match the cost with
a weakened sign signal to obtain $`\Theta(\beta n/\epsilon)`$ for
$`0\lt \epsilon\le\beta/50`$. The printed description must itself meet
the error bound with probability at least $`2/3`$. Averaging the channel
before testing it would change this requirement.

### 27. Detect instability in one training trajectory

**Depends on 3.** [Unstable split](../science/trajectories.md)

For $`O_x`$ set $`u_t=\theta_t-x/2`$ and derive
$`u_{t+1}=u_t+\beta\sin(2u_t)`$. Start two objectives at separation
of order $`(1+2\beta)^{-T_0}`$ so the prescribed final states have
constant separation. Replacing queries one at a time gives an
exponential lower bound in the number $`T_0`$ of training steps.

### 28. Compile successive steps without new angle tables

**Depends on 12 and 14.** [Recursive construction](../science/trajectories.md)

Preserve a requested interval of depths coherently and use the full
old gradient even for a masked update. Allocate a looser approximation
to higher-degree terms. Bound the sum of degrees along any recursive
branch to get an exponential upper bound at fixed accuracy, uniform in
depth. Matching the exponential base in general remains separate.

### 29. Extract a real update from a complex reflection

**Depends on 3, 6 and 14.** [Complex upper bound](../science/complex.md)

Superpose the depths to prepare the incoming weights divided by
$`\sqrt{n}`$. Average a diagonal block with its adjoint to take real
parts. Amplify the resulting column and correct the nonlinear change
in its norm with a convergent series. This costs $`O(\sqrt{n})`$ queries
at fixed precision without access to the conjugated device.

### 30. Identify where conjugate access changes the cost

**Depends on 7 and 29.** [Complex lower bound](../science/complex.md)

Give the markers on a path independent phases. Bound the norm that one
query can transfer into Fourier modes with a negative exponent by
$`\sqrt{2/n}`$. The required clean output has constant mass there for
fixed $`\beta`$, forcing $`\Omega_\beta(\sqrt{n})`$ calls at sufficiently
small fixed error. Entrywise conjugate access restores the real-column
construction. An adjoint call alone leaves a Hermitian reflection
unchanged.

For a [detached program](../science/precision-lower.md#complex-objectives), compare the root and marker components with the same private work registers attached. Count how many coordinates of a nonnegative Fourier mode can have positive exponents after $`q`$ calls. This gives the missing obstruction even with discarded work.
