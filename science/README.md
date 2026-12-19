# Scientific guide

[Project](../README.md) · [Sources](../references/README.md)

An optimization step changes $`2^n-1`$ angles. The objective device that determines those changes may be available only while the model is being built. We ask how many calls the builder needs to provide the **updated operation**, including its action on a later input it has never seen.

## Read the proofs

| Question | Argument | What it uses |
|---|---|---|
| Which operation and error are prescribed? | [Model and two-qubit example](model.md) | Real signed splits, full frame, controlled reflection |
| How can one update every split without a numerical gradient? | [One-step compiler](compiler.md) | Ordered local corrections, Taylor degree, oblivious amplification |
| Does one later execution force a classical readout? | [Quantum and classical programs](programs.md) | Reflection from copies, sine clocks, sign recovery |
| What changes with the number of future inputs? | [Repeated use](reuse.md) | Symmetric projectors, forward-only address selection, correlated clock errors |
| How can the advantage persist at large reuse counts? | [Joint preparation](joint.md) | Sign sums, one coherent phase and a projection |
| How many qubits survive? | [Program storage](storage.md) | Weighted occupations, random access and Fourier readout |
| What if the joint error decreases? | [Precision upper bounds](precision.md) | Ordered operator products and collective lowering operators |
| Can hidden work reduce that cost? | [Precision lower bounds](precision-lower.md) | Reversible decoding and marker coherences |
| What if the user requests settings? | [Address and precision costs](lookup.md) | Weighted overlap bound, packets and advance storage |
| What if the objective has complex entries? | [Conjugate access](complex.md) | Coherent extraction and Fourier support |
| What if the model changes after each call? | [Training trajectories](trajectories.md) | Nested updates and an unstable one-qubit orbit |

The [lookup proof](lookup.md#progress-under-one-reflection) gives the shared distinguishability lemma for all sign-based lower bounds. The [weighted packet construction](lookup.md#weights) is needed for the stronger guarantee on individual classical descriptions. The main averaged comparison uses the simpler sine clocks.

## Keep the experiments separate

- **Training time** counts how often the update rule is recomputed. The result about exponential cost concerns faithful reproduction of a prescribed sequence near an unstable point.
- **Reuse** counts how many times a fixed updated frame is applied. A late tester can choose inputs based on earlier outputs. The two program models share the same joint error test.
- **Lookup** returns numerical settings. Knowing the unitary to a fixed tolerance may tell very little about tiny individual rotations. The exact ground-state example is a metric-adjusted step.
- **Accuracy** can be an error of an averaged channel or an error of a particular stored description. A symmetric distribution of rotation errors can cancel at first order only in the average.

## Boundaries and open problems

The main separation holds in a query model. It says nothing by itself about training speed, gate counts, convergence, energy savings or a physical QRAM implementation. A small update need not give a large improvement. For a known objective gate list the complex-access obstruction can disappear. The [query laws](reuse.md) allow the error to vary. The [storage laws](storage.md) fix the error. The optimal joint dependence of memory on accuracy and reuse, the gate cost of joint preparation and the complexity of long stable trajectories remain open here.

The proofs are research results offered for review. See [related work](../references/README.md) for inherited ingredients and [finite checks](../verification/README.md) for tested identities and limits.
