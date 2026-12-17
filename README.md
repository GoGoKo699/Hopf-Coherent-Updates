# Hopf Coherent Updates

**Can a quantum model use a gradient step after the device that scored it has been disconnected?**

A builder has temporary access to the objective. Later, someone else brings an input and asks the model to run. The builder can leave a quantum register or a classical file. In both cases a quantum computer may run the model. Only the information that survives disconnection changes.

For a real Hopf tree, **one future run costs a constant number of objective calls with a quantum program and order $`n`$ with a classical one**. Here $`n`$ is the number of qubits, also the tree depth. There are $`2^n-1`$ angles. The result allows the quantum program to be consumed.

## What happens on the second run?

Take one ordinary gradient step. Keep that updated model fixed and ask for $`k`$ later uses. The inputs may depend on earlier outputs. Both programs face the same joint accuracy test, including inputs entangled with a reference.

| Later uses | Quantum program | Classical program |
|---|---:|---:|
| One | $`\Theta(1)`$ | $`\Theta(n)`$ |
| $`1\le k\le\sqrt{n}`$ | $`\Theta(k^2)`$ | $`\Theta(nk)`$ |
| $`k\gt \sqrt{n}`$ | Between $`\Omega(k\sqrt{n})`$ and $`O(\min\{k^2,nk\})`$ | $`\Theta(nk)`$ |

These are worst-case **calls to the controlled objective before disconnection**, at fixed small step and sufficiently small fixed error. The processor may spend additional gates and workspace. The classical file may describe an arbitrary quantum algorithm. The proof even allows hidden classical randomness and arbitrary processing between uses.

For one future use, the smallest program needs **$`\Theta(\log(n+1))`$ qubits** at fixed accuracy. This counts all information saved about the objective. The known old circuit and workspace for running the program are separate.

The quantum program stores a coherent response to the objective. A circuit uses it to change the rotations throughout the tree. If the response must instead fit in an ordinary file, the file can be inspected repeatedly. On a hard family this would reveal many independent signs. Preparing such a file takes more calls.

[Read the one-use comparison](science/programs.md) · [Follow the repeated-use proof](science/reuse.md) · [Check the memory cost](science/storage.md)

## Run again or learn again?

Running a saved update twice is different from taking a second gradient step. On one qubit, a sequence of prescribed steps can magnify tiny changes in the objective exponentially. [The trajectory proof](science/trajectories.md) explains why this can be expensive even with the objective still available. It leaves open what happens under useful stability promises.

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
python verification/check_navigation.py
```

[Verification notes](verification/README.md) explain the expected outputs. The tests cover finite matrices, channels, clocks and example trajectories. The asymptotic claims rely on the proofs.

## Scope

The main comparison assumes a known real signed tree and black-box controlled access to a real reflection. It guarantees a specified update on the entire frame. The query count excludes the cost of traversing the old tree, preparing control tables, synthesizing gates and executing the saved program. No fast QRAM, hardware performance, general convergence or end-to-end training advantage is assumed.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
