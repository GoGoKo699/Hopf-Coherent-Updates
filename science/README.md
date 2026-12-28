# Scientific guide

[Project](../README.md) · [Sources](../references/README.md)

A hidden objective sets the changes to $`2^n-1`$ angles of a known real Hopf tree. Which output must the circuit supply? A state fixes one column. A frame fixes the others too, including those used by the next decoder. If access ends before the user supplies an input, the builder must store a program.

[Live frame](#one-update-on-the-full-frame) · [State and next gradient](#state-and-next-gradient) · [Repeated updates](#repeated-updates) · [Initialization threshold](#initialization-threshold) · [Detached programs](#reuse-precision-and-storage) · [Other tasks](#what-changes-when-the-task-changes)

## One update on the full frame

The live compiler can still call the device. For a real reflection and fixed step its sharp query order is $`\Theta_\beta(\log(1/\epsilon)/\log\log(1/\epsilon))`$ as the clean operator error vanishes. It uses the same order of old-tree traversals. A detached builder must finish all calls before any user input arrives.

| Question | Argument | What it uses |
|---|---|---|
| Which operation and error are prescribed? | [Model and two-qubit example](model.md) | Real signed splits, full frame, controlled reflection |
| How can one update every split without a numerical gradient? | [One-step compiler](compiler.md) | Ordered local corrections, Taylor degree, oblivious amplification |
| Does one later execution force a classical readout? | [Quantum and classical programs](programs.md) | Reflection from copies, sine clocks, sign recovery |
| What if both builders start just before the QBP measurement? | [Independent records](records.md) | Frame curvature, binary discrimination and negative Fourier frequencies |
| What does the update add to the old frame? | [Gate count and T-depth](gates.md) | Short addresses, one query port and a single final traversal after disconnection |
| How does disconnection change initialization? | [Initialization bounds](initialization.md#smaller-errors-and-disconnection) | Live helpers versus the builder’s query port |
| Can the saving survive gate accounting? | [A sealed sign device](device.md) | Linear-cost reflection, compact processor and a finite root comparison |

## State and next gradient

The [update rule](model.md#the-update) uses the old signed incoming amplitudes. The next half-gradient uses the **updated** ones. The [measurement convention](next-measurement.md#what-is-being-requested) distinguishes one sample from the bias of bounded coordinate readouts.

| Question | Argument | What it uses |
|---|---|---|
| How much cheaper is just the updated state? | [First column versus frame](state.md) | A [balanced output test](state-lower.md) and [ordered correction](state-tree.md) give the cubic threshold and the optimal zero-helper rates |
| Does the next QBP step need the frame? | [Coherent response, samples and gradients](next-qbp.md) | [Repeated losses](next-profile.md), [arbitrary readout](next-measurement.md), and [two-sided thresholds](next-threshold.md) |
| What if the updated weights are hidden? | [Optimal half-gradient calls](weighted.md) | [Reusing a loss](weighted-repeat.md) versus [two sign tests](weighted-fresh.md) and [grouped amplification](weighted-groups.md) |
| How far can the next objective move? | [Drift and the leading bias](weighted-drift.md) | [Correlated measurement](weighted-drift-readout.md) and [two reflections at a prescribed distance](weighted-drift-pair.md) |
| What does initialization save for an arbitrary next loss? | [Optimal weighted call law](weighted-space.md) | [Order correction](weighted-proxy.md), [measured comparisons](weighted-pairs.md) and [batched circuit](weighted-batches.md) |
| What if a classical vector must be accurate with probability $`2/3`$? | [Classical estimate](weighted.md#learning-a-classical-vector) | Two independent batches and sign recovery on a repeated loss |

## Repeated updates

For a [fixed number $`s`$ of ordinary updates](hierarchy.md), unrestricted initialized space and sufficiently small fixed error, the worst-case state and frame costs are both $`\Theta(n^{s/(s+1)})`$ without conjugate access to the complex reflection. One repeated device suffices for the lower bound.

| Question | Argument | What it uses |
|---|---|---|
| Can the same device witness every prefix? | [Two calls per reflection](hierarchy-haar.md) | Two paths with opposite orientations and a root coherence that survives discards |
| How can arbitrary starting angles be handled? | [Matching construction](hierarchy-upper.md) | Active subtrees, projected contractions, learned cuts and [fixed uses after disconnection](hierarchy-upper.md#fixed-uses-after-disconnection) |
| Can the exponent be proved independently of the Haar result? | [Gaussian lower bound](hierarchy-gaussian.md) | A single reflection with independent Gaussian blocks and joint progress on path intervals |

## Initialization threshold

For the full frame let $`L=\lceil\log_2(n+2)\rceil`$. The threshold $`\epsilon_*=\beta^2/\pi-\beta^4/\pi^3+O(\beta^6)`$ is an infimum. General signed trees require growing resources at equality. The [first-column threshold](state.md) instead starts at $`\beta^3/(4\sqrt3)`$.

| Question | Argument | What it uses |
|---|---|---|
| How many live calls does an initialized qubit save? | [Calls versus initialized helpers](grouped.md) | Batch labels, a borrowed control and [explicit call budgets](initialization.md#live-call-budgets) |
| How accurately can bounded calls work without initialization? | [Sharp live threshold](threshold.md) | One central marker, a [chain estimate](chain.md) and [borrowed comparisons](order.md) |
| How many calls are optimal below the threshold? | [Four ranges of initialized space](live-law.md) | An odd kernel and a rank bound match [short addresses and batched comparisons](live-construction.md) |
| Can bounded calls reach the threshold with bounded initialization? | [No, every fixed pair of budgets leaves a gap](endpoint.md) | [Testing two inputs](endpoint.md#a-family-of-closely-spaced-directions) forces $`q2^a=\Omega_\beta(\log\log n)`$ at equality |
| What is the full tradeoff at equality? | [Calls for every helper budget](endpoint-tradeoff.md) | $`\Theta_\beta(\max\{1,(\log\log n)/2^a\})`$ via one chain, comparisons across batches and symmetric rotations |
| How far below equality can the same call order go? | [Improvement bounds](endpoint-margin.md) | Sharp for $`2^a\ge L=\lceil\log_2(n+2)\rceil`$. At zero initialization the achievable margin is $`\Omega_\beta((\ln L)^4/(L^3\ln\ln L))`$ and the upper bound is $`O_\beta((\ln L)/L^2)`$. |
| How much initialization is optimal at equality? | [$`\log_2\log_2\log_2 n+O_{\beta,q}(1)`$ helper qubits](endpoint-helpers.md) for each sufficiently large fixed cap $`q`$ | One reusable register, a weighted rotation and a fixed-rank comparison. The [multiscale construction](endpoint-upper.md) gives a separate upper bound. |
| Does the all-zero tree attain the threshold? | [Bounded calls with no initialization](endpoint-chain.md) | [Exact interpolation](endpoint-words.md) protects both critical directions |
| How many calls are optimal at equality with zero initialization? | [General signed trees](endpoint-rate.md) | $`\Theta_\beta(\log\log n)`$ via a [prefix comparison](endpoint-prefix.md). [Grouping scattered depths](margin-digits.md) gives the stronger margin above. |
| How does the call cap depend on slack above threshold? | [Varying depth and slack](endpoint-tradeoff.md#positive-slack) | $`\Theta_\beta(\max\{1,\ln(1/\nu)/2^a\})`$ calls uniformly in depth, including the [zero-helper case](endpoint-rate.md#uniform-slack-above-the-threshold) |
| Can a small borrowed register achieve $`\beta^2/4`$? | [Borrowed circuit](borrowed-scaling.md) | $`O_\beta(\log^2 n)`$ calls and $`\log_2\log_2(n+1)+O_\beta(1)`$ borrowed qubits |

## Reuse, precision and storage

For $`k`$ forward uses set $`K=k/\sqrt\epsilon`$ with [joint trace error](model.md#when-is-a-program-successful) $`0\lt\epsilon\le\beta^2/10^4`$, fixed $`0\lt\beta\le1/8`$ and $`n\ge2`$. The following worst-case costs hold up to factors depending only on $`\beta`$. The tree stays real.

| Access before disconnection | Quantum program | Classical file |
|---|---:|---:|
| Programmable, real reflection | $`\min\{K^2,K\sqrt n\}`$ | $`nK`$ |
| Programmable, complex reflection without conjugate | $`K\sqrt n`$ | $`nK`$ |
| Independent copies, real response | $`K^2`$ | $`nK^2`$ |
| Independent copies, arbitrary complex response | $`nK^2`$ | $`nK^2`$ |

A separate calibrated conjugate oracle restores the real programmable order. The adjoint alone need not supply it. The storage theorem fixes the error. The query orders in the table allow it to vary.

| Question | Argument | What it uses |
|---|---|---|
| What changes with the number of future inputs? | [Repeated use](reuse.md) | Symmetric projectors, forward-only address selection, correlated clock errors |
| How can the advantage persist at large reuse counts? | [Joint preparation](joint.md) | Sign sums, one coherent phase and a projection |
| How many qubits survive? | [Program storage](storage.md) | Weighted occupations, random access and Fourier readout |
| What if the joint error decreases? | [Precision upper bounds](precision.md) | Ordered operator products and collective lowering operators |
| Can hidden work reduce that cost? | [Precision lower bounds](precision-lower.md) | Reversible decoding and marker coherences |
| What if the objective has complex entries? | [Conjugate access](complex.md) | Coherent extraction and Fourier support |

The [lookup proof](lookup.md#progress-under-one-reflection) supplies the shared overlap lemma for programmable queries. The copy and sealed-device arguments above use direct discrimination and sign polynomials. The [weighted packet construction](lookup.md#weights) supports the stronger guarantee on individual classical descriptions. The main comparison averages hidden outcomes before taking the norm. A symmetric rotation error can cancel to first order in this average.

## What changes when the task changes?

Requesting a setting, predicting one bit, matching a score and reproducing a training trajectory have different success tests. For the score experiments the verifier retains one independent call after submission.

| Question | Argument | What it uses |
|---|---|---|
| What if the user requests settings? | [Address and precision costs](lookup.md) | Weighted overlap bound, packets and advance storage |
| What if the late answer is one bit? | [Delayed validation](validation.md) | Pair interference and the Fourier coefficients of a conditional file |
| Does keeping the response suffice for a good score? | [One reflection](score.md) | A coherent branch rotation, fixed steps and a growing trajectory |
| Can an update expose previously hidden signs? | [Gradient feedback](feedback.md) | Two labeled losses, parallel probes and a classical file |
| Can the score force the gradient step? | [Local model probes](local.md) | A bound for coherent adaptive queries, a sharp decoder and two tree geometries |
| What if the model changes after each call? | [Training trajectories](trajectories.md) | Nested updates and an unstable one-qubit orbit |

The local experiment allows a coherent choice of whether to probe. Its [classical feedback comparison](local.md#what-does-coherent-control-buy) still permits a quantum memory for the outputs. This restriction concerns control of the **next input**. The detached file restriction concerns what survives **after the last call**.

## Boundaries and open problems

How much can general signed trees [improve on the frame threshold](endpoint-margin.md) with $`2^a=o(L)`$? How does the [hidden-weight tradeoff](weighted-space.md) change when the allowed bias tends to zero with depth? For fixed $`\beta`$, which call orders occur between the [two drift bounds](weighted-drift.md#finite-step-bounds)?

The [general gate upper bound](gates.md) prices one use with oracle costs separate. The [gate separation](device.md) includes a specified device and uses an identity starting frame. Neither result implies faster training, convergence, energy savings or a physical QRAM implementation. A small update need not give a large improvement. For a known objective gate list the complex-access obstruction can disappear. The optimal joint dependence of memory on accuracy and reuse, the gate cost of joint preparation and the complexity of long stable trajectories remain open here.

The proofs are research results offered for review. See [related work](../references/README.md) for inherited ingredients and [finite checks](../verification/README.md) for tested identities and limits.
