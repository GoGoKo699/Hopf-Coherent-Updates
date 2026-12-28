# Sources and related work

[Project overview](../README.md) · [Research notes](../science/README.md) · [BibTeX](references.bib)

## From a gradient to an operation

[Lin and Li](https://arxiv.org/abs/2607.14231) introduce the Hopf ansatz
and its diagonal metric. [Lin and Chen](https://arxiv.org/abs/2610.14177) give the addressed Hopf
frame, the shared parity measurement and the coordinate gradient in
Eqs. (18)–(20) and (47). The [model](../science/model.md) keeps the
sign of the amplitude entering each split. The question here is how to
apply the **entire frame after one specified gradient step**, including
its action on inputs orthogonal to the root.

Coherent optimization has several precedents.
[Verdon, Pye and Broughton](https://arxiv.org/abs/1806.09729) develop
Baqprop and [Rebentrost et al.](https://arxiv.org/abs/1612.01789) study
gradient and Newton steps for constrained polynomial optimization.
[Acedo et al.](https://arxiv.org/abs/2609.03640) evolve a parameter
register under a loss Hamiltonian. [Wesołowski, Eisert and Pira](https://arxiv.org/abs/2612.15679)
bound learning in that model using the integrated strength of the loss.

## Repeated updates and conjugation

[Tang, Wright and Zhandry](https://arxiv.org/abs/2510.07622v2) establish an advantage for conjugate queries in a black-box problem. [Quantum Conjugation Hierarchy, Theorem A](https://github.com/GoGoKo699/Quantum-Conjugation-Hierarchy/blob/fd66326e0a3b76413b2add3d08003919caff8281/science/README.md#1-up-to-the-dimension) supplies the one-output Haar fidelity bound for a word in $`U`$ and $`\bar U`$ when all calls use the same $`U`$ or its adjoint. Its alternating-word exponent is an input to the [Haar proof](../science/hierarchy-haar.md#one-draw-for-all-prefixes).

For background on real representations of complex vectors, see [McKague, Mosca and Gisin](https://arxiv.org/abs/0810.1923). The [two-query reduction](../science/hierarchy-haar.md#two-calls-per-reflection) uses complementary projections in one Hermitian reflection. Taking the real part in the ordinary gradient selects the orientation at each step. A pair of paths makes the same distribution work for every prefix of a fixed schedule.

The [independent Gaussian proof](../science/hierarchy-gaussian.md) derives the fixed-horizon exponent without the word theorem. The [matching algorithm](../science/hierarchy-upper.md) works on general signed trees, where compressing a reflection gives a contraction. It uses the [all-column identity](../science/compiler.md#a-formula-for-all-changed-rotations), a qubitized walk and, for [fixed detached uses](../science/hierarchy-upper.md#fixed-uses-after-disconnection), a cyclic permutation of the data and program copies. See the simulation and reflection references below.

## When the next objective changes

The [drift theorem](../science/weighted-drift.md) concerns two fixed reflections
available throughout one circuit. It quantifies how close they must be to retain
the call order for [reusing the same loss](../science/weighted-repeat.md).
[Hu, Chakraborty and Chen](https://arxiv.org/abs/2612.36392) study dynamic regret
when an arm's reward mean can change during a sequence of queries.

[Kaniewski, Lee and de Wolf](https://arxiv.org/abs/1411.7280) characterize exact
nonnegative scalar expectations on Boolean inputs. Here the same terminal
outcome supplies signed, bounded coordinates with a Euclidean bias tolerance.
[Bhateja, Esmaili and Mantri](https://arxiv.org/abs/2610.06721) obtain a cube-root
query order for collision sampling in the number of outcomes and also study
coherent Hadamard products. The [hidden-weight bound](../science/weighted-fresh.md)
uses tree depth $`n`$ with $`2^n`$ leaves. It tests a product of two hidden signs
and a separate coordinate on one common state.

## What can be saved for later?

[Bisio et al.](https://arxiv.org/abs/0903.0543) study storage and retrieval
of an unknown unitary. [Yang, Renner and Chiribella](https://arxiv.org/abs/2007.10363)
study the size of a universal program.
[Yoshida, Miyazaki and Murao](https://arxiv.org/abs/2507.10784) show a
quantum advantage when the operation to retrieve is the queried isometry
itself. [Hashimoto, Yoshida and Murao](https://arxiv.org/abs/2611.02441)
use randomized classical programs to cancel first-order channel errors
and study program size for smooth families of unitaries.

Here the device supplies a reflection. The operation to retrieve is a
different unitary, the frame determined by a gradient step. We count
calls to the reflection before access ends as the tree depth and the
number of later uses vary. The classical comparison allows randomized
programs, including first-order cancellation.

The [independent-copy experiment](../science/records.md) gives both builders
the state used in the Hopf QBP interference measurement. The [one-bit
test](../science/validation.md) borrows its matching and parity question
from [Kerenidis and Raz](https://arxiv.org/abs/quant-ph/0607173).
Their lower bound counts classical communication. Our bound counts
calls to a hidden reflection, even with unlimited classical storage.

The [reuse experiment](../science/reuse.md) tests one fixed update in
$`k`$ adaptive uses. A classical program is a hidden random string.
For each objective and each tester, average the final state over that
string and the processor's randomness before measuring error. A quantum
program may be consumed during the interaction. Both face one joint
test, which can retain a reference and choose later inputs from earlier
outputs. See [Gutoski](https://arxiv.org/abs/1008.4636) on distinguishing
interactive strategies. Certifying a particular printed circuit with
high probability is a [separate guarantee](../science/programs.md).

Three results clarify what copies of a state can supply.

- [Ji, Liu and Song, Theorem 5](https://arxiv.org/abs/1711.00385) replace
  a reflection query by a reflection about the symmetric subspace of
  the data and a shared bank of $`m`$ copies. For $`q`$ queries the final
  trace distance (half the trace norm) is at most $`2q/\sqrt{m+1}`$.
- [Schoute et al., Theorem 2.8](https://arxiv.org/abs/2411.03648v2)
  optimize the reflection channel within the class of processors that
  apply a unitary linear combination of permutations and discard the program.
- [Tang, Wright and Zhandry, Lemma 2.9](https://arxiv.org/abs/2510.07622v2)
  give a single reflection channel with diamond distance $`\delta`$ using
  $`O(1/\delta)`$ copies. This follows from density matrix exponentiation by
  [Lloyd, Mohseni and Rebentrost](https://arxiv.org/abs/1307.0401) and
  its sample analysis by [Kimmel et al.](https://arxiv.org/abs/1608.00281).
  The same paper by Tang and colleagues also explains why access to an
  adjoint can differ from access to an entrywise conjugate.

## Which parts of the reuse proofs come from earlier work?

The [joint preparation](../science/joint.md) uses the Hermitian block
simulation of [Low and Chuang, Theorem 1](https://arxiv.org/abs/1610.06546).
It applies one phase to all replica signs before extracting the copies.
The [variable-accuracy construction](../science/precision.md) changes the
initial sign distribution and uses an operator on the program directly.
The ordered product estimates are needed because the same state participates
in many operations.

The [decoder](../science/precision-lower.md) uses the unitary-target case
of continuity of Stinespring dilations, proved directly in the text.
See [Kretschmann, Schlingemann and Werner](https://arxiv.org/abs/quant-ph/0605009)
for the general theorem. Here the decoder can reverse a known processing
circuit acting on the saved state. It has no access to the builder's device.

For the [storage converse](../science/storage.md), see
[Nayak](https://arxiv.org/abs/quant-ph/9904093) on quantum random access
codes. We use the entropy argument for independent symbols with different
alphabet sizes. The balanced subtrees and bottom-pair Fourier readout
specify how these symbols are embedded in a single updated frame.

## Tools used in the proofs

| Question | Background |
| --- | --- |
| What does the old frame cost? | [Hopf Frame Compilation, Theorems 2 and 3](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/manuscript/PUBLICATION_SCOPE.md) supplies prescribed frames and exact word lookup. Its [fixed-precision corollary](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/JOINT_RETURN_FRAMES.md) covers arbitrary borrowed inputs with joint return error. The [update construction](../science/gates.md) pays separately for the objective and correction. |
| How can a builder reuse the port? | [Grover](https://arxiv.org/abs/quant-ph/0503205) gives fixed-point search with selective phases. The [detached construction](../science/gates.md#disconnecting-the-objective) reverses an amplified preparation of the rejected part. |
| What does fixed-set gate synthesis cost? | [Dawson and Nielsen](https://arxiv.org/abs/quant-ph/0505030) give the Solovay–Kitaev algorithm. The [sealed device](../science/device.md) uses only the polylogarithmic dependence on inverse tolerance. |
| How can amplitudes control an operation? | [Gilyén et al.](https://arxiv.org/abs/1806.01838) on block encodings and singular value transformation, [Berry et al.](https://arxiv.org/abs/1412.4687) on Taylor series and oblivious amplification, [Rattew and Rebentrost](https://arxiv.org/abs/2309.09839) on nonlinear amplitude transformations. |
| How can a clock estimate a phase? | [Bužek, Derka and Massar, Eq. (10)](https://arxiv.org/abs/quant-ph/9808042) give the asymptotic sine profile. [Berry and Wiseman, Eq. (10)](https://arxiv.org/abs/quant-ph/0009117) give the exact finite sine amplitudes. [Low and Chuang](https://arxiv.org/abs/1610.06546) provide qubitization for the weighted clock evolution. |
| Why randomize a search length? | [Boyer et al., Lemma 2](https://arxiv.org/abs/quant-ph/9605034) give the mean success for a uniform number of iterations. The [single-reflection comparison](../science/score.md#matching-any-step-count-with-programmable-access) uses three trials per stage to compete with an ordinary trajectory. |
| How can we recover entries? | [Brassard et al.](https://arxiv.org/abs/quant-ph/0005055) on amplitude amplification, [Arunachalam et al.](https://arxiv.org/abs/2002.07688) on quantum coupon collection, [Huggins et al.](https://arxiv.org/abs/2111.09283) on estimating many expectations and [van Apeldoorn et al.](https://arxiv.org/abs/2207.08800) on tomography with preparation unitaries. |
| What limits the query count? | [Bennett et al.](https://arxiv.org/abs/quant-ph/9701001) on hybrid arguments, [Beals et al.](https://arxiv.org/abs/quant-ph/9802049) on the polynomial method and [Ambainis](https://arxiv.org/abs/quant-ph/0002066) on adversary bounds. [Liu et al.](https://arxiv.org/abs/2011.03185) give a related instability obstruction for nonlinear dynamics. |

For a tutorial, see [de Wolf's lecture notes, version 6](https://arxiv.org/abs/1907.09415v6)
and the [reading guide](../learning/README.md). For circuit costs, see
[Low, Kliuchnikov and Schaeffer](https://arxiv.org/abs/1812.00954) on the
tradeoff between gates and workspace for data lookup. The [one-use bound](../science/gates.md) covers general old frames with the device charged separately. The [sealed example](../science/device.md) counts logical gates inside a specified device as well.
