# Scientific guide

[Project](../README.md) · [Sources](../references/README.md)

An optimization step changes $`2^n-1`$ angles. The objective device that determines those changes may be available only while the model is being built. We ask how many calls the builder needs to provide the **updated operation**, including its action on a later input it has never seen.

## Read the proofs

| Question | Argument | What it uses |
|---|---|---|
| Which operation and error are prescribed? | [Model and two-qubit example](model.md) | Real signed splits, full frame, controlled reflection |
| How can one update every split without a numerical gradient? | [One-step compiler](compiler.md) | Ordered local corrections, Taylor degree, oblivious amplification |
| Does one later execution force a classical readout? | [Quantum and classical programs](programs.md) | Reflection from copies, sine clocks, sign recovery |
| What if both builders start just before the QBP measurement? | [Independent records](records.md) | Frame curvature, binary discrimination and negative Fourier frequencies |
| Can the saving survive gate accounting? | [A sealed sign device](device.md) | Linear-cost reflection, compact processor and a finite root comparison |
| Does keeping the response suffice for a good score? | [One reflection](score.md) | A coherent branch rotation, fixed steps and a growing trajectory |
| Can an update expose previously hidden signs? | [Gradient feedback](feedback.md) | Two labeled losses, parallel probes and a classical file |
| Can the score force the gradient step? | [Local model probes](local.md) | A bound for coherent adaptive queries, a sharp decoder and two tree geometries |
| What if the late answer is one bit? | [Delayed validation](validation.md) | Pair interference and the Fourier coefficients of a conditional file |
| What changes with the number of future inputs? | [Repeated use](reuse.md) | Symmetric projectors, forward-only address selection, correlated clock errors |
| How can the advantage persist at large reuse counts? | [Joint preparation](joint.md) | Sign sums, one coherent phase and a projection |
| How many qubits survive? | [Program storage](storage.md) | Weighted occupations, random access and Fourier readout |
| What if the joint error decreases? | [Precision upper bounds](precision.md) | Ordered operator products and collective lowering operators |
| Can hidden work reduce that cost? | [Precision lower bounds](precision-lower.md) | Reversible decoding and marker coherences |
| What if the user requests settings? | [Address and precision costs](lookup.md) | Weighted overlap bound, packets and advance storage |
| What if the objective has complex entries? | [Conjugate access](complex.md) | Coherent extraction and Fourier support |
| What if the model changes after each call? | [Training trajectories](trajectories.md) | Nested updates and an unstable one-qubit orbit |

The [lookup proof](lookup.md#progress-under-one-reflection) supplies the shared overlap lemma for programmable queries. The copy and sealed-device arguments above use direct discrimination and sign polynomials. The [weighted packet construction](lookup.md#weights) is needed for the stronger guarantee on individual classical descriptions. The main averaged comparison uses the simpler sine clocks.

## Keep the experiments separate

- **Training time** counts how often the update rule is recomputed. The result about exponential cost concerns faithful reproduction of a prescribed sequence near an unstable point.
- **Score** tests one submitted state. The verifier retains one independent call after submission. The phase test averages two labeled reflection losses. Its local variant accepts fresh states at permitted settings and preserves the setting labels.
- **Reuse** counts how many times a fixed updated frame is applied. A late tester can choose inputs based on earlier outputs. The two program models share the same joint error test.
- **Lookup** returns numerical settings. Knowing the unitary to a fixed tolerance may tell very little about tiny individual rotations. The exact ground-state example is a metric-adjusted step.
- **Accuracy** can be an error of an averaged channel or an error of a particular stored description. A symmetric distribution of rotation errors can cancel at first order only in the average.

## Boundaries and open problems

The general query separation alone gives no gate bound. The [gate separation](device.md) uses a specified device and an identity starting frame. Neither result implies faster training, convergence, energy savings or a physical QRAM implementation. A small update need not give a large improvement. For a known objective gate list the complex-access obstruction can disappear. The [query laws](reuse.md) allow the error to vary. The [storage laws](storage.md) fix the error. The optimal joint dependence of memory on accuracy and reuse, the gate cost of joint preparation and the complexity of long stable trajectories remain open here.

The proofs are research results offered for review. See [related work](../references/README.md) for inherited ingredients and [finite checks](../verification/README.md) for tested identities and limits.
