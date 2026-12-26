# Hopf Coherent Updates

**Can a quantum model use a gradient step after the device that scored it has been disconnected?**

Yes. For [one future run](science/programs.md), a quantum program takes **a constant number of objective calls** to build. A classical file takes **order $`n`$ calls**. Both can run on a quantum computer. These are worst-case costs for a real reflection at a fixed small step and sufficiently small fixed error.

The [model](science/model.md) is a known real Hopf tree on $`n`$ qubits with $`2^n-1`$ angles. The builder has temporary access to a phase-calibrated controlled reflection whose expectation is the objective. One ordinary gradient step determines a new **frame**, the operation on every input. The user supplies the input only after disconnection. Preparing the updated state on the all-zero input would answer just one case.

## What does quantum memory buy?

Hold the updated frame fixed for $`k`$ future runs. The user may keep a reference and choose later inputs from earlier outputs. The program may be consumed. Count what the builder needs **before disconnection**, for the same fixed step and error.

| Builder access, real objective | Quantum program | Classical file |
|---|---:|---:|
| [Programmable controlled calls](science/reuse.md) | $`\Theta(\min\{k^2,k\sqrt n\})`$ | $`\Theta(nk)`$ |
| [Independent Hopf QBP records](science/records.md) | $`\Theta(k^2)`$ | $`\Theta(nk^2)`$ |

These [detached bounds](science/model.md#when-is-a-program-successful) assume $`n\ge2`$ and fix $`0\lt\beta=2\eta\le1/8`$ for learning rate $`\eta`$, with $`0\lt\epsilon\le\beta^2/10^4`$. Average private randomness **before** taking the unhalved trace norm. The error covers the entire interaction.

One controlled call with the old frame and its inverse can prepare one interference record. Programmable access also lets the builder choose other inputs and [prepare weighted program states together](science/joint.md). In the second row both builders receive independent copies only. The classical builder may measure them all jointly and keep an unlimited file.

For $`k=n`$ runs, programmable access costs order $`n^{3/2}`$ calls with quantum memory and $`n^2`$ with a file. Independent records cost order $`n^2`$ and $`n^3`$ copies respectively. For $`k\ge\sqrt n`$, the ratio of classical to quantum costs is of order $`\sqrt n`$ with programmable access and of order $`n`$ with independent copies.

These are worst-case orders over trees and objectives. For [equal splits](science/records.md#a-classical-file-from-independent-measurements), a classical file already needs only a bounded number of copies at fixed $`k`$ and error.

For [variable precision](science/precision.md) replace $`k`$ in both rows by $`K=k/\sqrt\epsilon`$, with constants depending on $`\beta`$. For [complex reflections](science/complex.md) without conjugate access, the quantum call count becomes $`\Theta_\beta(K\sqrt n)`$ and the classical call order stays the same. With arbitrary complex responses the copy advantage disappears.

## What does the builder pay?

- **Access.** The relative phase of the controlled reflection matters. Flipping its sign reverses the step and leaves the uncontrolled channel unchanged.
- **Memory.** For one use a [measurement-free builder](science/initialization.md) with bounded calls needs $`n+\Theta(\log n)`$ initialized qubits in the worst case, including the query port. The saved quantum program needs $`\Theta(\log(n+1))`$ qubits. A classical file needs $`\Theta(n)`$ bits and order $`n`$ calls to build. The [quantum storage cost](science/storage.md) reaches order $`n`$ at $`\sqrt n`$ uses and order $`2^n`$ at $`2^n`$ uses.
- **Gates.** For [one future run](science/gates.md), the processor corrects a short list of markers and applies the old frame **once**. Across construction and execution, work outside a constant number of old-frame traversals and objective calls takes $`O(n)`$ T gates and $`O(n^2/\log_2(n+2))`$ total gates. Including the frames, both counts and native T-depth match [Hopf Frame Compilation](science/gates.md#real-traversals-without-initialized-helpers). Charge the device separately.

Does saving calls save gates? On [one sealed device](science/device.md) with an identity old frame, each controlled call costs $`\Theta(n)`$ gates. A specialized implementation costs $`\Theta(n)`$ total logical gates with quantum memory versus $`\Theta(n^2)`$ with a file. An expensive old frame can change that comparison.

## What if the device stays connected?

For a real reflection, a [live circuit](science/compiler.md) can reuse the input register as its query port. Let $`a`$ count initialized helpers beyond the input. With arbitrary borrowed work, no resets and joint operator error $`\epsilon`$, the [worst-case number of calls](science/grouped.md) is

```math
q_a=\Theta\!\left(\max\{1,(\beta/\epsilon)^2/2^a\}\right).
```

This holds for $`\beta^2\le\epsilon\le\beta/4`$ and sufficiently large $`n`$ depending on the step and tolerance. For $`a\ge3`$, each additional helper doubles the batch capacity until a single batch suffices. At $`\beta=1/8`$ and error $`1/64`$, even [zero initialized helpers](science/initialization.md#live-call-budgets) suffice at a higher call budget. The circuit still borrows workspace.

**How far can zero initialization go?** The [sharp error threshold](science/threshold.md) for bounded calls is $`\epsilon_*(\beta)=\beta^2/\pi-\beta^4/\pi^3+O(\beta^6)`$, about **0.004965727624** at $`\beta=1/8`$. Above it, no helper needs initialization. Below it, the cost depends on both depth and initialized space.

**For every fixed positive tolerance strictly below the threshold**, the [optimal call count](science/live-law.md) with zero initialized helpers is **order $`\log^2 n`$**. Write $`L=\log_2(n+2)`$ and $`A=2^a`$. The [matching circuits](science/live-construction.md) need only $`\log_2 L+O_{\beta,\epsilon}(1)`$ borrowed qubits.

| Initialized side dimension | Worst-case calls |
|---|---|
| $`1\le A\le L`$ | $`\Theta_{\beta,\epsilon}(L^2/A)`$ |
| $`L\le A\le n/L`$ | $`\Theta_{\beta,\epsilon}(L)`$ |
| $`n/L\le A\le n`$ | $`\Theta_{\beta,\epsilon}(n/A)`$ |
| $`A\ge n`$ | $`\Theta_{\beta,\epsilon}(1)`$ |

**At the threshold itself**, the [optimal call count](science/endpoint-tradeoff.md) on general signed trees is uniform over every helper budget $`a\ge0`$. With $`L=\lceil\log_2(n+2)\rceil`$ sufficiently large,

```math
q_a(n)=\Theta_\beta\!\left(\max\left\{1,\frac{\ln L}{2^a}\right\}\right).
```

The [lower bound](science/endpoint.md) uses changing incoming directions. The circuit keeps one chain and reuses a register for batches of comparisons and anchor rotations. The [all-zero old tree](science/endpoint-chain.md#the-all-zero-tree) alone admits bounded calls without initialization.

| Resource held fixed | Optimal cost of the other resource |
|---|---|
| Zero initialized helpers | [$`\Theta_\beta(\log\log n)`$ calls](science/endpoint-rate.md) |
| Any sufficiently large fixed call cap $`q`$ | [$`\log_2\log_2\log_2 n+O_{\beta,q}(1)`$ initialized helpers](science/endpoint-helpers.md) |

**How far below the threshold can those calls go?** With [zero initialized helpers](science/margin-digits.md), grouping scattered depths gives a guaranteed improvement of at least $`c_\beta(\ln L)^4/(L^3\ln\ln L)`$. The upper bound is $`O_\beta((\ln L)/L^2)`$. Separate circuits reach or exceed this latter rate under [spread](science/margin-zero.md#which-levels-carry-the-mass), [interval](science/margin-blocks.md) or [address](science/margin-predict.md) conditions. The unrestricted optimum remains open.

The [bounds for all helper budgets](science/endpoint-margin.md) give a sharp improvement of order $`\min\{1,1/L+2^a/n\}`$ for $`2^a\ge L`$. These results allow a sufficiently large fixed multiplier in the call budget, arbitrary known gates and finite borrowed space.

For [small slack $`\nu\gt0`$ above threshold](science/endpoint-tradeoff.md#positive-slack), replace $`\ln L`$ in the numerator by $`\min\{\ln L,\ln(1/\nu)\}`$ at depth $`n`$, or by $`\ln(1/\nu)`$ for a cap working at every depth.

## What if only the updated state is needed?

At error $`\beta^2/4`$ with zero initialized helpers, [preparing the first column](science/state.md) takes **boundedly many calls**. The full updated frame takes **order $`\log^2 n`$**. The state threshold is $`\beta^3/(4\sqrt3)+O(\beta^5)`$, about **0.000280810835** at $`\beta=1/8`$. At this smaller threshold the state itself takes **order $`\log n`$** calls, even for the all-zero old tree. A first-column guarantee leaves the action of the inverse on other inputs unspecified.

**Can that cheaper state run the next Hopf QBP step?** Even for the same objective twice, producing the [next coherent response](science/next-qbp.md) at error $`\beta^2/4`$ takes order $`\log^2 n`$ calls with zero initialized helpers. At total variation error $`\beta^2/10`$, so does [sampling the usual joint measurement](science/next-measurement.md), even with a different final measurement. The [weighted gradients](science/next-information.md) can agree on every next probe while the frames differ.

**What if the updated weights are hidden?** For the [next half-gradient](science/weighted.md) with bounded coordinate readouts and Euclidean bias $`\beta^2/8`$, zero initialized helpers suffice at the same $`\Theta_\beta(\log^2(n+2))`$ call order when the loss is reused. For an arbitrary next loss the sharp order rises to $`\Theta_\beta(n^{1/3})`$. Both constructions report every coordinate from a common terminal outcome. With $`a`$ initialized helpers the [full arbitrary-loss tradeoff](science/weighted-space.md) is $`\Theta_\beta(\max\{1,(n/2^a)^{1/3}\})`$.

## Does a good score require a gradient step?

A score tests one submitted state. The answer depends on which probes the device accepts.

- For [one real reflection](science/score.md), a single retained interference record matches or beats two small steps in expected score.
- With [two labeled losses](science/feedback.md), a step can reveal information absent from every initial response. An unrestricted two-call strategy also wins perfectly.
- With [fresh local probes](science/local.md), a movement budget and nonincreasing loss can force the exact step at the balanced tree's optimum before perfect success. On the vacuum path, eleven parallel probes after initialization clear 94%. At 94.2%, [coherent control](science/local.md#what-does-coherent-control-buy) takes eleven probes and classically chosen fresh batches take twelve. At that score in eleven probes, a [randomly inspected setting](science/local.md#how-often-must-the-learner-approach-the-step) lies within half a step length of the gradient update with probability above 75%. The test cannot tell how the learner computed the angles.

[Training again](science/trajectories.md) recomputes the gradient. Even one unstable qubit can make a prescribed sequence exponentially costly. The reuse bounds alone imply no training speedup or convergence guarantee.

## Explore

- **Start with one qubit.** [Work through a rotation](learning/README.md) and the [30 milestones](learning/milestones.md).
- **Inspect the results.** [Scientific guide](science/README.md), [assumptions](science/model.md), [one-step construction](science/compiler.md), [late requests](science/lookup.md) and [complex objectives](science/complex.md).
- **Trace the origins.** [Sources and related work](references/README.md), [BibTeX](references/references.bib) and [LLM reading guide](llms.txt).

The [Hopf ansatz](https://github.com/GoGoKo699/Hopf-ansatz) supplies the tree coordinates. [Hopf QBP](https://github.com/GoGoKo699/Hopf-QBP) produces shared records for a classical gradient. [Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation) implements a frame given prescribed angles. Here the objective determines the new angles and the builder must provide the resulting operation for future inputs.

## Reproduce the checks

From the repository root with Python 3.11 or later, run

```bash
python -m pip install -r verification/requirements.txt
python verification/run_all.py
```

The [verification notes](verification/README.md) explain the finite checks and their limits. The asymptotic claims rely on the proofs.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
