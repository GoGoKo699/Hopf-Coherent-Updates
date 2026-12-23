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

One controlled call with the old frame and its inverse can prepare one interference record. Programmable access also lets the builder choose other inputs and [prepare weighted program states together](science/joint.md). In the second row both builders receive independent copies only. The classical builder may measure them all jointly and keep an unlimited file.

For $`k=n`$ runs, programmable access costs order $`n^{3/2}`$ calls with quantum memory and $`n^2`$ with a file. Independent records cost order $`n^2`$ and $`n^3`$ copies respectively. For $`k\ge\sqrt n`$, the ratio of classical to quantum costs is of order $`\sqrt n`$ with programmable access and of order $`n`$ with independent copies.

These are worst-case orders over trees and objectives. For [equal splits](science/records.md#a-classical-file-from-independent-measurements), a classical file already needs only a bounded number of copies at fixed $`k`$ and error.

## What does it cost?

- **Access.** The relative phase of the controlled reflection matters. Flipping its sign reverses the step and leaves the uncontrolled channel unchanged. If the device stays connected, the [live compiler](science/compiler.md) uses a constant number of calls and old-tree traversals at fixed accuracy. At $`\beta=1/8`$ and live operator error $`1/64`$, [zero initialized helpers suffice](science/initialization.md#no-initialized-helpers-at-error-164) with borrowed workspace. [Six calls require at least two](science/initialization.md#six-calls-and-one-clean-helper) in the worst case.
- **Memory.** One use takes $`\Theta(\log(n+1))`$ saved qubits or $`\Theta(n)`$ classical bits. The [quantum storage cost](science/storage.md) reaches order $`n`$ at $`\sqrt n`$ uses and order $`2^n`$ at $`2^n`$ uses. This excludes temporary work and the known old model.
- **Gates.** For [one future run](science/gates.md), the processor corrects a short list of markers and applies the old frame **once**. Across construction and execution, the work outside a constant number of frame traversals and objective calls takes $`O(n)`$ T gates and $`O(n^2/\log_2(n+2))`$ total gates. Including arbitrary prescribed frames, the counts and native T-depth match [Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation). Charge the device separately.
- **Initialization.** With $`a`$ initialized helpers, the [live call cost](science/grouped.md) is $`\Theta(\max\{1,(\beta/\epsilon)^2/2^a\})`$ for $`\beta^2\le\epsilon\le\beta/4`$ and sufficiently large trees. At the smaller error below, a [measurement-free builder](science/initialization.md) with constant calls needs $`n+\Theta(\log n)`$ initialized qubits in the worst case, including its query port. Only $`\Theta(\log n)`$ program qubits need to survive.

Does saving calls save gates? On [one sealed device](science/device.md) with an identity old frame, each controlled call costs $`\Theta(n)`$ gates. A specialized implementation costs $`\Theta(n)`$ total logical gates with quantum memory versus $`\Theta(n^2)`$ with a file. An expensive old frame can change that comparison.

The table assumes $`n\ge2`$ and fixes $`0\lt\beta=2\eta\le1/8`$ for learning rate $`\eta`$, with $`0\lt\epsilon\le\beta^2/10^4`$. Average private randomness **before** taking the unhalved trace norm. The error covers the entire interaction. For [variable precision](science/precision.md) replace $`k`$ in both rows by $`K=k/\sqrt\epsilon`$, with constants depending on $`\beta`$. For [complex reflections](science/complex.md) without conjugate access, the quantum call count becomes $`\Theta_\beta(K\sqrt n)`$ and the classical call order stays the same. With arbitrary complex responses the copy advantage disappears.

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
