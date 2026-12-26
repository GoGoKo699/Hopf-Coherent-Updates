# Hopf Coherent Updates

**What can a quantum model do after one gradient step if nobody has the new angle table?**

A known real [Hopf tree](science/model.md) on $`n`$ qubits has $`2^n-1`$ angles. An objective device determines their [ordinary gradient update](science/model.md#the-update). We count calls to that device. The cost depends on what the user needs next and whether the device stays connected.

- **Run the updated model later.** For [one future input](science/programs.md), building a quantum program takes a constant number of calls. Building a classical file takes order $`n`$ calls.
- **Keep training while connected.** With zero initialized helpers, [preparing the new state](science/state.md) can take a constant number of calls while the [next coherent response](science/next-qbp.md) takes order $`\log^2 n`$ at the same tolerance.
- **Read the next gradient.** When the updated weights are hidden, the [choice of the next loss](science/weighted.md) can raise the call order from $`\log^2 n`$ to $`n^{1/3}`$.

These are worst-case orders over signed trees and objectives at the fixed accuracies below. Assume $`n\ge2`$, fixed $`0\lt\beta=2\eta\le1/8`$ for learning rate $`\eta`$, and phase-calibrated controlled access to real reflections. The relative phase matters because reversing the objective sign reverses the step.

## What if only the updated state is needed?

The state is the first column of the new frame. The next Hopf QBP response uses the frame **and its inverse**. The inverse can act differently on other columns even when the prepared state is identical.

The live costs below count all objective calls, including controls and inverses. The state and frame rows use only the first device. The circuits have the specified input, arbitrary borrowed workspace and **zero initialized helpers**, with no intermediate measurement or reset. Write $`L=\lceil\log_2(n+2)\rceil`$.

| Requested output | Error test | Optimal calls |
|---|---|---|
| [Updated state](science/state.md) | Joint vector error $`\beta^2/4`$ | $`\Theta_\beta(1)`$ |
| [Complete updated frame](science/live-law.md) | Joint operator error $`\beta^2/4`$ | $`\Theta_\beta(L^2)`$ |
| [Next coherent response](science/next-qbp.md) | Joint vector error $`\beta^2/4`$ | $`\Theta_\beta(L^2)`$ |
| [One QBP sample](science/next-measurement.md) | Total variation $`\beta^2/10`$ | $`\Theta_\beta(L^2)`$ |
| [Half-gradient, same loss](science/weighted.md#statement) | Euclidean bias $`\beta^2/8`$ | $`\Theta_\beta(L^2)`$ |
| [Half-gradient, arbitrary next loss](science/weighted-space.md) | Euclidean bias $`\beta^2/8`$ | $`\Theta_\beta(n^{1/3})`$ |

### Why do hidden weights change the cost?

The next half-gradient multiplies each response coordinate by the updated signed amplitude entering that split. A branch with zero old amplitude can acquire a sign from the first objective. A different objective can hide a second sign in the response. The [lower bound](science/weighted-fresh.md) tests their product. The [matching circuit](science/weighted-batches.md) groups possible locations and measures the needed comparisons together.

With $`a`$ initialized helpers beyond the supplied input, put $`A=2^a`$. For an arbitrary next objective, [the optimal call count](science/weighted-space.md) is

```math
q=\Theta_\beta\!\left(\max\{1,(n/A)^{1/3}\}\right).
```

The comparison with the coherent response reverses as workspace grows. At $`A=\Theta(n/L)`$ the weighted means cost order $`L^{1/3}`$ calls and the [coherent response](science/next-profile.md#consequences-for-coherent-circuits) costs order $`L`$, both at numerical tolerance $`\beta^2/8`$ under their respective tests.

Both gradient rows give bounded coordinate readouts from **one common terminal outcome**. The bias concerns the vector of means averaged over circuit randomness and measurement. For a [classical estimate](science/weighted.md#learning-a-classical-vector) with Euclidean error $`\beta^2/8`$ and success probability at least $`2/3`$, both the repeated and arbitrary next loss require $`\Theta_\beta(n)`$ **total calls**. Two independent batches suffice. Each run gets a fresh input and zero initialized helpers. This allows unrestricted classical postprocessing.

## What if the device stays connected?

To implement the full frame on arbitrary inputs, the [live circuit](science/compiler.md) reuses the data register as its query port. At $`\beta=1/8`$ the [sharp threshold](science/threshold.md) for bounded calls with zero initialization is $`\epsilon_*\approx0.00496573`$. Joint operator error includes literal phase and return of all work.

| Fixed tolerance for the full frame | Worst-case call order with $`A=2^a`$ |
|---|---|
| [Above threshold](science/threshold.md) | Bounded even at $`A=1`$ |
| [Exactly at threshold](science/endpoint-tradeoff.md) | $`\max\{1,(\ln L)/A\}`$ |
| [Strictly below threshold](science/live-law.md), positive | $`\max\{1,\min\{L,n/A\},L^2/A\}`$ |

At equality, zero initialized helpers cost [order $`\log\log n`$ calls](science/endpoint-rate.md). A sufficiently large fixed call cap requires [about $`\log_2\log_2\log_2 n`$ initialized helpers](science/endpoint-helpers.md). How far those same call orders can go below threshold is [still open for small helper budgets](science/endpoint-margin.md). The [state alone](science/state.md) has its own smaller threshold and costs order $`\log n`$ calls there with zero initialized helpers.

## What does quantum memory buy?

After disconnection the user supplies $`k`$ inputs to the **same updated frame**. They may keep a reference and choose later inputs using earlier outputs. The quantum program can be consumed. Both builders may use quantum processors. Only the classical builder has to save the result as a file.

| Builder access, real objective | Quantum program | Classical file |
|---|---:|---:|
| [Programmable controlled calls](science/reuse.md) | $`\Theta(\min\{k^2,k\sqrt n\})`$ | $`\Theta(nk)`$ |
| [Independent Hopf QBP records](science/records.md) | $`\Theta(k^2)`$ | $`\Theta(nk^2)`$ |

The [detached error test](science/model.md#when-is-a-program-successful) averages private randomness before taking the unhalved trace norm over the entire interaction. Fix $`0\lt\epsilon\le\beta^2/10^4`$. One call can produce an interference record. Programmable access also lets the builder [choose its own probes](science/joint.md). The second row supplies independent records only. See [variable precision](science/precision.md) and [complex reflections](science/complex.md) for the other regimes.

## What does the builder pay?

For one use, a [measurement-free builder](science/initialization.md) with bounded calls needs $`n+\Theta(\log n)`$ initialized qubits including the query port. The [saved program](science/storage.md) occupies $`\Theta(\log(n+1))`$ qubits. The [processor](science/gates.md) corrects a short list of markers and runs the old frame once. The device cost is separate. A [sealed sign device](science/device.md) gives an example where the saving survives gate accounting.

## Does a good score require a gradient step?

A score tests one submitted state. The answer depends on whether the learner gets [one reflection](science/score.md), [two labeled losses](science/feedback.md) or [fresh local probes](science/local.md). [Training again](science/trajectories.md) changes the frame after each step. Reuse of a fixed update gives no convergence guarantee.

## Explore

- **Start with one qubit.** [Work through a rotation](learning/README.md) and the [30 milestones](learning/milestones.md).
- **Inspect the results.** [Scientific guide](science/README.md), [assumptions](science/model.md), [one-step construction](science/compiler.md), [late requests](science/lookup.md) and [complex objectives](science/complex.md).
- **Trace the origins.** [Sources and related work](references/README.md), [BibTeX](references/references.bib) and [LLM reading guide](llms.txt).

The [Hopf ansatz](https://github.com/GoGoKo699/Hopf-ansatz) supplies the coordinates. [Hopf QBP](https://github.com/GoGoKo699/Hopf-QBP) supplies shared gradient records. For a known target, [state preparation](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation) fixes one column and [frame compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation) fixes them all. Here the objective determines the target.

## Reproduce the checks

From the repository root with Python 3.11 or later, run

```bash
python -m pip install -r verification/requirements.txt
python verification/run_all.py
```

The [verification notes](verification/README.md) explain the finite checks and their limits. The asymptotic claims rely on the proofs.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
