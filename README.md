# Hopf Coherent Updates

**Can a quantum model use a gradient step after the device that scored it has been disconnected?**

A builder has temporary access to the objective. Later, someone else brings an input and asks the model to run. The builder can leave a quantum register or a classical file. In both cases a quantum computer may run the model. Only the information that survives disconnection changes.

For a real objective, fix a small step and sufficiently small error. In the worst case **one future run costs a constant number of objective calls with a quantum program and order $`n`$ with a classical file**. Here $`n`$ is the number of qubits and the depth of the real Hopf tree. There are $`2^n-1`$ angles.

## What does quantum memory buy?

A phase-calibrated controlled reflection lets the builder prepare the [Hopf QBP interference state](science/records.md). Consider two builders given only independent copies. One may keep a quantum program. The other can measure all copies jointly and save an unlimited classical file. For a real response, keeping coherence saves a factor of $`n`$ in worst-case copies at the same joint accuracy, even for repeated use. For arbitrary complex responses this copy advantage disappears. Programmable access also lets the builder choose inputs and reuse the device coherently during preparation.

Can fewer calls also mean fewer gates? On [one sealed device](science/device.md), a controlled call costs $`\Theta(n)`$ gates and the old frame is the identity. At fixed accuracy for one future input, the entire construction costs $`\Theta(n)`$ logical gates with a quantum program and $`\Theta(n^2)`$ with a classical file. The device hides its settings. An exportable objective or an expensive old frame changes the comparison.

## How long does the advantage last?

Give the builder programmable access. Take one ordinary gradient step. Keep the updated model fixed and ask for $`k`$ later runs. The next input may depend on earlier outputs. Both programs face the same joint error test, including inputs entangled with a reference.

| Later uses | Quantum program | Classical program |
|---|---:|---:|
| One | $`\Theta(1)`$ | $`\Theta(n)`$ |
| $`1\le k\le\sqrt n`$ | $`\Theta(k^2)`$ | $`\Theta(nk)`$ |
| $`k\gt\sqrt n`$ | $`\Theta(k\sqrt n)`$ | $`\Theta(nk)`$ |

These are worst-case **calls to the controlled objective before disconnection** at fixed small step and sufficiently small fixed error. At $`k=n`$, for example, the builder needs order $`n^{3/2}`$ calls with quantum memory and order $`n^2`$ with a classical file. The ratio stays of order $`\sqrt n`$ for every $`k\ge\sqrt n`$. The builder chooses the program size for the requested number of uses. The processor may consume the program.

The quantum builder can [prepare many copies together](science/joint.md) using a single phase that depends on the objective. The processor uses the copies to change rotations throughout the tree. A classical file may describe an arbitrary quantum algorithm, but the file can be inspected repeatedly. On a hard family this reveals many independent signs, forcing more objective calls.

[One use](science/programs.md) · [All reuse counts](science/reuse.md) · [Storage proof](science/storage.md)

## What changes with memory, precision or complex entries?

- **Memory.** The smallest quantum program takes $`\Theta(\log(n+1))`$ qubits for one use compared with $`\Theta(n)`$ bits for a classical file. Quantum storage is $`\Theta(n)`$ around $`\sqrt n`$ uses and $`\Theta(2^n)`$ at $`2^n`$ uses. The [full storage law](science/storage.md) holds at fixed error and is attainable together with the query bounds.
- **Precision.** For joint trace error $`\epsilon`$, put $`K=k/\sqrt{\epsilon}`$. At fixed $`0\lt\beta\le1/8`$ and $`0\lt\epsilon\le\beta^2/10^4`$, the real costs are $`\Theta_\beta(\min\{K^2,K\sqrt n\})`$ quantum and $`\Theta_\beta(nK)`$ classical. See the [construction](science/precision.md) and [lower bounds](science/precision-lower.md).
- **Complex objectives.** With the tree still real, an arbitrary complex Hermitian reflection without access to its entrywise conjugate costs $`\Theta_\beta(K\sqrt n)`$ quantum calls. The classical order stays the same. [Why conjugation matters](science/complex.md).

## Run again or learn again?

Running a saved update twice is different from taking a second gradient step. On one qubit, a sequence of prescribed steps can magnify tiny changes in the objective exponentially. [The trajectory proof](science/trajectories.md) explains why this can be expensive even with the objective still available. It leaves open what happens under useful stability promises.

Can a learner do just as well by keeping the first response? For the [score of one real reflection](science/score.md), one calibrated interference record can match or beat two ordinary small steps. On a family with logarithmically many steps, sequential queries can reach a fixed score in order $`\sqrt n`$ calls while initial records require order $`n`$.

In a [phase test with two labeled losses](science/feedback.md), the first gradient step changes what a fresh query can reveal. Even unlimited initial responses cap worst-case success at about 85.36%. The 16-step state wins with probability at least 94.765%. Four adaptive calls prepare that state with ideal known rotations. A different two-call strategy wins perfectly, so the saving comes from choosing the next probe using earlier information.

Can the score force the update itself? In a [local version of the phase test](science/local.md), each call uses a fresh model state within a fixed angle budget and cannot increase the training loss. On a vacuum path, eleven calls after initialization using one ordinary step exceed 94.24%. Ten cannot reach 94%. On a balanced tree, if the optimal win probability is below one, every optimal learner must use the exact ordinary step on its first call after initialization. A circuit may compute those angles by any method.

## Explore

- **Start with one qubit.** [Work through a rotation](learning/README.md) and the [30 milestones](learning/milestones.md).
- **Inspect the results.** [Scientific guide](science/README.md), [assumptions](science/model.md), [one-step construction](science/compiler.md), [late requests](science/lookup.md) and [complex objectives](science/complex.md).
- **Trace the origins.** [Sources and related work](references/README.md), [BibTeX](references/references.bib) and [LLM reading guide](llms.txt).

The [Hopf ansatz](https://github.com/GoGoKo699/Hopf-ansatz) supplies the tree coordinates. [Hopf QBP](https://github.com/GoGoKo699/Hopf-QBP) produces shared records for a classical gradient. [Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation) implements a frame given prescribed angles. Here the objective determines the new angles and the builder must provide the resulting operation for future inputs.

## Reproduce the checks

From the repository root with Python 3.11 or newer, run

```bash
python -m pip install -r verification/requirements.txt
python verification/verify_hopf_update.py
python verification/verify_programs.py
python verification/verify_reuse.py
python verification/verify_joint.py
python verification/verify_operator_program.py
python verification/verify_precision.py
python verification/verify_decoding.py
python verification/verify_records.py
python verification/verify_device.py
python verification/verify_signs.py
python verification/verify_feedback.py
python verification/verify_parallel.py
python verification/verify_score.py
python verification/verify_local_tree.py
python verification/verify_local_access.py
python verification/check_navigation.py
```

[Verification notes](verification/README.md) explain the expected outputs. The tests cover finite matrices, channels, clocks and example trajectories. The asymptotic claims rely on the proofs.

## Scope

The main table assumes a known real signed tree of depth $`n\ge2`$ and black-box controlled access to a real reflection. It guarantees a specified update on the entire frame. The query count excludes the cost of traversing the old tree, preparing control tables, synthesizing gates and executing the saved program. No fast QRAM, hardware performance, general convergence or end-to-end training advantage is assumed.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
