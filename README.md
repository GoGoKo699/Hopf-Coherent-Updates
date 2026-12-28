# Hopf Coherent Updates

**What can a quantum model do after one gradient step if nobody has the new angle table?**

A hidden objective determines an [ordinary gradient step](science/model.md#the-update) on a known real Hopf tree. With the device connected, preparing the new state can be much cheaper than reading the next gradient. For [one future input](science/programs.md) after disconnection at fixed small error, a quantum program costs a constant number of calls. A classical file costs order $`n`$ calls even if it can control a quantum processor.

Unless stated otherwise, assume a signed tree of depth $`n\ge2`$, a fixed step $`0\lt\beta=2\eta\le1/8`$ and calibrated controlled access to real reflections. Reversing the objective sign reverses the step. We count worst-case calls to all devices, including controls and inverses.

## What if only the updated state is needed?

Preparing the first column suffices for the state. The next Hopf QBP response also uses the inverse frame, which depends on the other columns.

Here $`L=\lceil\log_2(n+2)\rceil`$. The device stays connected. The circuit has the prescribed input, arbitrary borrowed work and **zero initialized helpers**, with no intermediate measurement or reset.

| Requested output | Error test | Optimal calls |
|---|---|---|
| [Updated state](science/state.md) | Joint vector error $`\beta^2/4`$ | $`\Theta_\beta(1)`$ |
| [Complete updated frame](science/live-law.md) | Joint operator error $`\beta^2/4`$ | $`\Theta_\beta(L^2)`$ |
| [Next coherent response](science/next-qbp.md) | Joint vector error $`\beta^2/4`$ | $`\Theta_\beta(L^2)`$ |
| [One QBP sample](science/next-measurement.md) | Total variation $`\beta^2/10`$ | $`\Theta_\beta(L^2)`$ |
| [Half-gradient, same loss](science/weighted.md#statement) | Euclidean bias $`\beta^2/8`$ | $`\Theta_\beta(L^2)`$ |
| [Half-gradient, arbitrary next loss](science/weighted-space.md) | Euclidean bias $`\beta^2/8`$ | $`\Theta_\beta(n^{1/3})`$ |

In the last two rows, one terminal outcome supplies all bounded coordinate readouts. The **bias** measures the error in their mean vector, averaged over circuit randomness and measurement. A [classical estimate](science/weighted.md#learning-a-classical-vector) within Euclidean error $`\beta^2/8`$ with probability at least $`2/3`$ costs $`\Theta_\beta(n)`$ total calls for either loss choice, using fresh inputs across runs.

### Why do hidden weights change the cost?

Each marker response is multiplied by the updated signed amplitude entering its split. A previously empty branch can acquire a sign from the first loss. An arbitrary next loss can hide a second sign in the response. The [lower bound](science/weighted-fresh.md) tests their product.

[How far can the objective move?](science/weighted-drift.md) At half-gradient bias $`\beta^3`$ with zero initialized helpers, allow $`\|Q-O\|_{\rm op}\le C\sqrt\beta`$. For each fixed $`C\ge0`$ and sufficiently small fixed $`\beta`$, the worst-case cost is $`\Theta(L^2)`$ if $`C\le2^{3/4}`$ and $`\Theta(n^{1/3})`$ if $`C\gt2^{3/4}`$. The [exact transition at a fixed step](science/weighted-drift.md#finite-step-bounds) remains open.

With $`a`$ initialized helpers beyond the input, put $`A=2^a`$. For an arbitrary next loss, the [optimal call count](science/weighted-space.md) for the weighted means is $`\Theta_\beta(\max\{1,(n/A)^{1/3}\})`$. The [matching circuit](science/weighted-batches.md) measures many comparisons together.

<a id="what-if-the-device-stays-connected"></a>

## When can a bounded number of calls implement the whole frame?

The [live compiler](science/compiler.md) uses the data register as its query port. Joint operator error includes literal phase and work return. The [infimum error](science/threshold.md) with bounded calls and no initialized helpers is $`\epsilon_*(\beta)`$, about $`0.00496573`$ at $`\beta=1/8`$.

| Fixed tolerance for the full frame | Worst-case call order with $`A=2^a`$ |
|---|---|
| [Above threshold](science/threshold.md) | Bounded even at $`A=1`$ |
| [Exactly at threshold](science/endpoint-tradeoff.md) | $`\max\{1,(\ln L)/A\}`$ |
| [Strictly below threshold](science/live-law.md), positive | $`\max\{1,\min\{L,n/A\},L^2/A\}`$ |

At equality, a sufficiently large fixed call cap requires [about $`\log_2\log_2\log_2 n`$ initialized helpers](science/endpoint-helpers.md). How far the same call order can reach below threshold [remains open for small helper budgets](science/endpoint-margin.md). The [state alone](science/state.md) has a smaller threshold.

## What if the same complex objective sets every step?

When a complex reflection supplies only direct and adjoint calls, each [ordinary update](science/hierarchy.md) can raise the worst-case cost even for the final state alone. For fixed $`s`$ steps and sufficiently small fixed error, the state and the complete frame both cost **$`\Theta(n^{s/(s+1)})`$** calls. The first three orders are $`\sqrt n`$, $`n^{2/3}`$ and $`n^{3/4}`$. Initialized work is unrestricted here.

[One hidden Haar unitary](science/hierarchy-haar.md) gives a hard distribution for all prefixes of a fixed schedule. The [matching algorithm](science/hierarchy-upper.md) works on any signed tree. A separate controlled conjugate port restores bounded cost at fixed step count and accuracy.

## What does quantum memory buy?

After disconnection the user supplies $`k`$ possibly adaptive inputs to the **same updated frame** and may keep a reference. The quantum program can be consumed. Fix [joint trace error](science/model.md#when-is-a-program-successful) $`0\lt\epsilon\le\beta^2/10^4`$ over the entire interaction, averaged over private randomness before taking the unhalved trace norm.

| Builder access, real objective | Quantum program | Classical file |
|---|---:|---:|
| [Programmable controlled calls](science/reuse.md) | $`\Theta(\min\{k^2,k\sqrt n\})`$ | $`\Theta(nk)`$ |
| [Independent Hopf QBP records](science/records.md) | $`\Theta(k^2)`$ | $`\Theta(nk^2)`$ |

One call can produce an interference record. Programmable access also lets the builder [choose its probes](science/joint.md). See [variable precision](science/precision.md) and [complex reflections](science/complex.md) for other regimes.

## What does the builder pay?

For [one use](science/programs.md), a [measurement-free builder](science/initialization.md) with bounded calls needs $`n+\Theta(\log n)`$ initialized qubits including the query port. The [saved program](science/storage.md) occupies $`\Theta(\log(n+1))`$ qubits. The [processor](science/gates.md) corrects a short list of markers and runs the old frame once. The device cost is separate. A [sealed sign device](science/device.md) gives an example where the saving survives gate accounting.

## Does a good score require a gradient step?

A score tests one submitted state. The answer depends on whether the learner gets [one reflection](science/score.md), [two labeled losses](science/feedback.md) or [fresh local probes](science/local.md). [Training again](science/trajectories.md) changes the frame after each step. Reuse of a fixed update gives no convergence guarantee.

## Explore

[One rotation](learning/README.md) · [30 milestones](learning/milestones.md) · [Scientific guide](science/README.md) · [Sources](references/README.md) · [BibTeX](references/references.bib) · [LLM reading guide](llms.txt)

The [Hopf ansatz](https://github.com/GoGoKo699/Hopf-ansatz) supplies the coordinates. [Hopf QBP](https://github.com/GoGoKo699/Hopf-QBP) supplies shared gradient records. For a known target, [state preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation) fixes one column and [frame compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation) fixes them all. Here the objective determines the target.

## Reproduce the checks

[Run the finite checks](verification/README.md) with Python 3.11 or later. The asymptotic bounds rely on the proofs.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
