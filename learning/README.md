# From a gradient to a circuit

A gradient tells us how to change a model. Must we read the numbers before
the next circuit can use them? In a real Hopf tree, one ordinary gradient
step can be applied while its entries are still quantum amplitudes.
What it costs to save that step depends on what has to survive.

[Thirty milestones](milestones.md) · [Research notes](../science/README.md) ·
[Sources and prior work](../references/README.md)

## One rotation by hand

Start with a qubit in $`|0\rangle`$. A rotation $`R(\theta)`$ gives the
state $`|\psi\rangle=\cos\theta|0\rangle+\sin\theta|1\rangle`$.
The objective is the mean of a measurement with outcomes $`+1`$ and
$`-1`$. Suppose its device implements the reflection

```math
O_x=\begin{pmatrix}
\cos x & \sin x\\
\sin x & -\cos x
\end{pmatrix}.
```

The device hides $`x`$. Its matrix is Hermitian and applying it twice
gives the identity. Multiplication gives the objective and its slope,

```math
F(\theta)=\langle\psi|O_x|\psi\rangle=\cos(2\theta-x),
\qquad
F'(\theta)=-2\sin(2\theta-x).
```

At $`\theta=0`$, half the slope is $`y=\sin x`$. One call on the
starting state gives $`O_x|0\rangle=\cos x|0\rangle+\sin x|1\rangle`$.
The needed number is already the amplitude of $`|1\rangle`$.
Measuring in this basis gives a bit with probability $`\sin^2 x`$ of
being one. The values $`x`$ and $`-x`$ lead to opposite steps but
identical probabilities.

Write $`\beta=2\eta`$ for twice the learning rate. For $`x=\pi/6`$
and $`\beta=1/8`$, the new angle is $`-\beta y=-1/16`$ radians.
The objective drops from $`\cos(\pi/6)`$ to $`\cos(\pi/6+1/8)`$.
The compiler's job is to apply $`R(-\beta y)`$ for unknown $`x`$.
A single call exposes the amplitude. Turning it into this rotation at
high accuracy takes more work.

## Why the whole tree matters

With four leaves, first rotate the pair $`(0,2)`$ by $`\theta`$.
Then rotate $`(0,1)`$ by $`u`$ and $`(2,3)`$ by $`v`$.
The resulting unitary is the **frame** $`W`$. Its first column is the
model state $`|\psi\rangle`$,

```math
W|0\rangle =
\begin{pmatrix}
\cos\theta\cos u\\
\cos\theta\sin u\\
\sin\theta\cos v\\
\sin\theta\sin v
\end{pmatrix}.
```

At $`\theta=0`$, the first column is independent of $`v`$.
Yet $`W|3\rangle=-\sin v|2\rangle+\cos v|3\rangle`$ still depends on
it. The frame specifies what happens to **every** input. This example
explains why a test on the first column alone can miss a faulty circuit.

Differentiate the first column with respect to $`u`$. The result is
$`\cos\theta\,W|1\rangle`$. At any split $`j`$, the same rule gives
$`\partial_j\psi=a_j e_j`$. Here $`a_j`$ is the signed incoming
amplitude and $`e_j`$ is the frame column starting at the right child's
first leaf, called the marker. Thus

```math
y_j=\tfrac{1}{2}\partial_j F
   =a_j\mathrm{Re}\,\langle e_j|O|\psi\rangle,
\qquad
\theta'_j=\theta_j-\beta y_j.
```

The known inverse frame makes the overlap a marker amplitude of
$`W^\dagger OW|0\rangle`$. A circuit for the part of the tree above
$`j`$ supplies $`a_j`$. A zero incoming amplitude gives zero update
without any division. The [model](../science/model.md) gives the
general construction and the earlier Hopf gradient identity.

## How an amplitude becomes an operation

Return to the one-qubit example. Flipping the output bit after $`O_x`$
moves $`y=\sin x`$ to the top left entry of the resulting unitary.
Use two copies of the circuit on separate qubits initialized to zero.
The amplitude of their joint zero outcome is now $`y^2`$. Neither qubit
has to be measured. More generally, a **block encoding** makes a matrix
act in the part of a larger circuit where the work registers begin and
end at zero.

Products of these blocks give powers of the unknown number. Weighted
sums of powers approximate the sine and cosine in the new rotation,
starting with

```math
R(-\beta y)=
\begin{pmatrix}
1-\beta^2 y^2/2 & \beta y\\
-\beta y & 1-\beta^2 y^2/2
\end{pmatrix}
+O((\beta y)^3).
```

Two issues remain in a tree. Changing a parent affects what enters
its children, so those changes must be propagated in order. And an
accurate matrix in one block can still leave unwanted amplitude in
other blocks. The [compiler](../science/compiler.md) handles the first
issue with a finite expansion over depths and the second with a sequence
of reflections that amplifies the desired block.

## Three ways to use the answer

- **Prepare a state.** The requested output is $`W(\theta')|0\rangle`$.
  A [last-layer example](../science/lookup.md) separates this task from
  answering a question about an angle. It uses a metric-adjusted step.
- **Apply the frame with the objective available.** The
  [compiler](../science/compiler.md) acts on arbitrary inputs. Its work
  registers should return close to zero, coherently, for every input.
- **Save a program for a later input.** The objective disappears before
  the input arrives. The [program comparison](../science/programs.md)
  allows the saved information to be used up in one execution.

The third experiment gives a particularly direct comparison. Both
programs may use a quantum processor. Both have to supply **one use of
the same updated channel** on any later input, including one entangled
with a reference system. Only the form of the saved information changes.
In the classical case the string is the only information about the
objective that reaches the processor. The tester cannot see either
program.

For each fixed objective, average over randomness in preparation and
execution. The diamond norm measures the largest trace-norm discrepancy
between this channel and the ideal one, allowing the reference.
The average is taken **before** the norm. There is no average over
objectives or later inputs.

With $`n\ge 2`$ levels there are $`2^n-1`$ angles. For a real controlled
reflection, fixed $`0\lt \beta\le 1/8`$ and sufficiently small fixed
$`\epsilon`$ depending on $`\beta`$, the proposed worst-case costs are

| Memory after the cutoff | Objective calls before the cutoff |
| --- | ---: |
| Quantum state that may be consumed | $`\Theta_{\beta,\epsilon}(1)`$ |
| Classical string, even for one use | $`\Theta_{\beta,\epsilon}(n)`$ |

Why can one use suffice to force the second cost? On a hard family, the
target's first column carries $`n`$ signs. The ideal output on the root
input is pure. An average close to it can put little weight far from that
state. With a classical string in hand, one can analyze its conditional
output without further objective calls and recover many signs. A quantum
program can instead spend its stored states implementing the operation.
The lower bound never asks the user of either program to print a sign.

These counts charge calls to the unknown objective, including controlled
and inverse calls. Traversing the old tree, storing the program, preparing
known controls and synthesizing gates have separate costs. Even the
constant-call construction stores a number of qubits growing with depth.

In the [hidden-sign example](../science/device.md#three-different-outputs),
each nonzero derivative has magnitude $`2/\sqrt n`$. For any fixed
coordinate tolerance a list of zeros eventually passes. That list would
leave the score unchanged. The actual step at $`\beta=1/8`$ lowers it
by at least $`0.225`$. The [record comparison](../science/records.md)
starts both builders just before the same QBP measurement and asks
what it costs to preserve this collective effect on every input.

## When many people use the saved update

Imagine requesting one run for every level of the tree. That means $`k=n`$ uses of the **same** updated frame. The classical cost grows as $`n^2`$. Buying quantum copies one at a time also gives an upper bound of order $`n^2`$.

The builder can do better. In the [joint preparation](../science/joint.md), each copy contributes signs to the phase that the objective must supply. Independent signs add in mean square. Doubling the number of copies doubles the mean squared length of the coefficient vector, so its typical length grows only by a factor $`\sqrt2`$. The builder limits the length and pays for the small omitted part in trace error. This brings the cost for these $`n`$ runs down to order $`n^{3/2}`$.

For memory, imagine listing the markers in a product of identical copies. Exchanging two copies changes nothing. A [symmetric encoding](../science/storage.md) keeps the counts in superposition. Reading the counts out loud would destroy the coherence the processor needs.

## Why averaging matters at high precision

Suppose the target is the identity and a classical program rotates by
$`d`$ or $`-d`$ with equal probabilities. Each printed rotation has
operator error $`2|\sin(d/2)|`$, approximately $`|d|`$ for small angles.
For an input density matrix $`\rho`$, write $`J=R(\pi/2)`$. In the
averaged channel the terms linear in $`\sin d`$ cancel.

```math
\tfrac{1}{2}\sum_{s=\pm1}R(sd)\rho R(sd)^\dagger
=\cos^2(d)\rho+\sin^2(d)J\rho J^\dagger .
```

The channel error is at most $`2\sin^2 d`$, quadratic in the angle.
The same calculation works with a reference untouched by the rotations.
Thus two programs that each miss the target by a little can yield a much
more accurate average.

The [classical program bounds](../science/programs.md#result) reflect
this difference. With fixed $`\beta`$ and
$`0\lt\epsilon\le\beta^2/10^4`$, the one-use averaged channel costs
$`\Theta_\beta(n/\sqrt{\epsilon})`$ calls. Requiring the printed
description itself to have operator error at most $`\epsilon`$ with
probability at least $`2/3`$ costs $`\Theta(\beta n/\epsilon)`$ calls
throughout $`0\lt\epsilon\le\beta/50`$.

## Where the lecture notes enter

The common starting point is Ronald de Wolf,
[*Quantum Computing: Lecture Notes*](https://arxiv.org/abs/1907.09415v6),
version 6, 27 August 2026. The page numbers below are the printed pages
in the [book](https://arxiv.org/pdf/1907.09415v6).
The [HTML edition](https://arxiv.org/html/1907.09415v6) uses the same
sections. Each passage introduces a tool. The linked project notes supply
the extra argument for the Hopf setting.

- [§4.4, p. 31](https://arxiv.org/pdf/1907.09415v6#page=43).
  A Fourier transform can leave its answer in
  amplitudes. The [output choices](../science/model.md) turn that
  observation into a question about which operation is promised.
  The one-step compiler does not require a Fourier transform.
- [§7.3, p. 56](https://arxiv.org/pdf/1907.09415v6#page=68).
  Two reflections rotate a state toward a selected
  subspace. For [address lookup](../science/lookup.md) that subspace
  consists of the addresses still missing from the answer.
- [§9.3, p. 74](https://arxiv.org/pdf/1907.09415v6#page=86) and
  [§9.4, p. 76](https://arxiv.org/pdf/1907.09415v6#page=88).
  A linear combination of unitaries
  can place a matrix in one block of a larger unitary. The
  [compiler](../science/compiler.md) uses products of such blocks to
  construct rotations from amplitudes, with no intermediate measurement.
- [§11.2, p. 90](https://arxiv.org/pdf/1907.09415v6#page=102) and
  [§11.3, p. 92](https://arxiv.org/pdf/1907.09415v6#page=104).
  The polynomial method limits how fast degree can grow. On a rotation
  oracle this limits the frequencies a short circuit can produce.
  The adversary method tracks
  how fast nearby inputs become distinguishable. These give different
  lower bounds for [precision](../science/compiler.md) and
  [stored information](../science/programs.md).
- [§15.1, p. 127](https://arxiv.org/pdf/1907.09415v6#page=139).
  Density matrices describe random preparations and
  general measurements. They let the [program proof](../science/programs.md)
  distinguish the average output from the output conditioned on one
  saved string. Comparing channels also requires the reference system.

## Changing the experiment

[Repeated use](../science/reuse.md) fixes one learned frame and calls it
several times, possibly choosing the next input from earlier outputs.
[A training trajectory](../science/trajectories.md) recomputes the
gradient after each step. Even one unstable qubit can make a prescribed
trajectory costly. A [complex objective](../science/complex.md) changes
another assumption. Its adjoint need not give access to its entrywise
conjugate.

Now take [two ordinary steps with the same complex device](../science/hierarchy.md).
The first can reveal a direction set by the device. The second can
require applying its conjugate to a direction that depends on it.
At sufficiently small fixed error the worst-case call order for the
root alone rises from $`\sqrt n`$ to $`n^{2/3}`$, even with unrestricted
initialized work.

Try holding the input fixed. In the [phase test](../science/feedback.md),
every response tells you the address and none reveals the signs. Make
one ordinary update and query again. The new state puts amplitude on
the address, so the next response carries the signs. For the [original
score](../science/score.md), keeping the initial interference record
already suffices to compete with two small steps.

Now give the learner a [limited range of model settings](../science/local.md)
and ask it to choose its own probes. Take the balanced example with four
addresses and 176 calls after initialization. Attaining the best score
forces the ordinary update on the first fresh call. The test identifies
which angles the learner needs. It cannot tell how the learner found them.

The [milestones](milestones.md) separate the prerequisites from the
project's proposed arguments. Each ends with a result that can be checked
against a derivation.
