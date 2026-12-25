# Reproducing the finite checks

[Project](../README.md) · [Proof guide](../science/README.md)

Use Python 3.11 or later with NumPy and SciPy. The largest precision example uses several hundred megabytes. Run these commands from the repository root. Use a normal Python interpreter with assertions enabled. Setting OPENBLAS_NUM_THREADS=1 can speed up the many small matrix products.

```bash
python -m pip install -r verification/requirements.txt
python verification/run_all.py
```

The [runner](run_all.py) discovers the `verify_*.py` scripts and finishes with the navigation check. It rejects disabled assertions and stops on the first failure. To repeat a single check, run its linked script directly. Last-place differences between numerical libraries are expected.

## What to look for

| File | Witness | Representative result |
|---|---|---|
| [Tree and trajectories](verify_hopf_update.py) | Central differences of the scalar objective versus the marker formula | 570 derivatives for real and complex reflections, including zero incoming amplitudes. Maximum discrepancy below 1e-8. |
| [Tree and trajectories](verify_hopf_update.py) | Direct rotations versus the transfer identity on 288 frames of depth 1 to 6 | Largest Frobenius residual below 2e-15. For the supported step 1/8 the largest degree-eight spectral error is below 3e-14. |
| [Tree and trajectories](verify_hopf_update.py) | Exact sign experiments, an unstable scalar orbit, negative Fourier coefficients and a path estimate | 276 sign tables and 128 path checks. At step 128, an objective angle near 2e-13 separates the states by about 0.247 in trace distance. |
| [Gate budgets](verify_gates.py) | Reversible addresses, conditional phases, port recovery and swap simulation | 6,139 small trees and 80 deeper trees. 512 operator-norm phase comparisons. Three compact preparations with six copy banks. |
| [Gate budgets](verify_gates.py) | Grouped generators, ordered Taylor coefficients and clean amplification | 108 frames and 60 series through degree eight. Rational error budgets pass for the 6, 18 and 71,540 call constructions. Both borrowed control sectors are checked. |
| [Live batches](verify_batches.py) | Isometric encoding, shared controlled call, fourth-order cancellation and coherent decoding | Eleven batches with at least two per tree. Worst all-column error below 0.0009. |
| [Grouped calls](verify_grouped.py) | Integer thresholds, signed updates, helper leakage and exact margins | Caps of 616 and 360 calls. All 608 small-circuit cases and 180 length-96 chain tests pass. |
| [Initialization](verify_initialization.py) | Dyadic sign probes, two-output decoder and common support | 6,080 probes on 20 circuits, 48 ordered signals through 65,536 markers and 48 decoded pairs. The sample support has rank 26 against a bound of 26. |
| [Threshold](verify_threshold.py) | Integer intervals for the stationary equation and a plane obstruction | At step 1/8 the critical error lies between 0.00496572762383670189 and 0.00496572762383670190. A vector fixed by every mean-plane rotation moves more than 0.00496573721 on a 512-marker chain. |
| [Nonattainment](verify_endpoint.py) | Known path rotations, borrowed input projection, mixed errors and weighted dyadic averages | 1,024 signed tests with zero or one initialized helper and 127 intervals with two profiles. |
| [Threshold scaling](verify_scaling.py) | Gram spectra, ordered commutators, taper and refinement, exposed markers and clean return | Five Gram spectra, 320 signed chains, two successive refinements, weighted prefix erasure and 1,005 singular-value tests. |
| [Chain correction](verify_chain.py) | Literal rotations, relative angles, phase estimates and saturation identities | 48 signed midpoint probes, 2,400 diffuse cases and 22 full comparisons through 750 markers. Includes positive excess when every weight is cut off. |
| [Borrowed comparisons](verify_order.py) | Pauli products and joint commutators, including both endpoint orders | 183 order pairs, 16,378 pairs of equality terms, six joint star tests and 20 tests of the auxiliary copy through degree seven. |
| [Live calls](verify_live_calls.py) | Signed marker rotations, direct controlled circuits and exact error bounds | 212 full-frame targets, nine circuits and a root sign test. With one helper, six calls fail for n ≥ 19,005 at β = 1/8 and error 1/64. |
| [Program examples](verify_programs.py) | Controlled reflection on a maximally entangled probe, with every fresh copy traced out | At 1,024 copies the reference-state trace distance is about 0.00838. Deliberately changing the active branch phase gives distance one. |
| [Program examples](verify_programs.py) | Scalar packet with 12,801 frequencies and 1,600 bins | Minimum clock success above 0.99999 over seven signals. Reversing the phase for a positive test signal drives success below 1e-9. |
| [Reuse](verify_reuse.py) | Selecting a late address with forward rotations only | 458 sign and address choices. Minimum success above 0.99999. Removing the intervening mask drops 456 cases below 0.8. |
| [Reuse](verify_reuse.py) | Sine clocks, repeated sweeps, symmetric banks and compressed columns | First circular moment correct to 1e-12. Using an undersized grid gives an error of 0.5. Eight symmetric bank sizes and 54 compression cases. |
| [Reuse](verify_reuse.py) | The same clock error across two or six calls with retained memory | 208 tests of both mean operator error and joint trace norm. Two aligned rotations give outcome probabilities 11/24 with one shared draw and 95/288 with independent draws. |
| [Joint preparation](verify_joint.py) | All 4,096 sign sectors of a two-level signed tree, a nontrivial phase cutoff, single-excitation projection and occupation encoding | Product-state residual below 1e-12. The cutoff excludes 96 sectors. The eight-copy encoder keeps 145 of 165 occupations. |
| [Operator program](verify_operator_program.py) | A noncommuting column, explicit amplified unitary and three uses of the same direct program | The clean block matches the polynomial within 2e-12. Reversing the Gram matrix order gives an error above 1e-5. Resetting the program changes the result. |
| [Precision](verify_precision.py) | Filtered sign states in a symmetric basis with two active markers, including norm, mean, adjoint and tail checks | Six sizes from 4 through 32, with up to 1,024 replica qubits per marker represented by their occupation counts. |
| [Decoding](verify_decoding.py) | Address selection, complex sweeps, Fourier readout, marker identity with hidden work, and cancellation of the balanced top | 160 signs and addresses, 625 phase settings, 257 grid angles, 12 subtree choices. The largest subtree error is below 0.00003. |
| [QBP records](verify_records.py) | Derivatives, shared-file feedback and forbidden Fourier modes | 48 derivative and parity cases, 24 exact two-use mixtures, 40 repeated sweeps and one to four copies on a phase grid. |
| [Sealed device](verify_device.py) | Full-frame routing, one-call score, three-call root and the amplified processor | 76 full matrices on four or eight qubits, compact checks through 32 qubits and 36 unitary dilations on entangled probes. Reversing the quadratic product breaks the same-copy test. |
| [Sign queries](verify_signs.py) | Exact dimension count and conditional matching laws | The eleven-call bound falls below the required success at 32 qubits. All 105 matchings and 256 sign strings at eight qubits pass the prediction check. |
| [Gradient feedback](verify_feedback.py) | Exact rational lower bounds, full gradients, amplification and filters including failures | Bounds 0.86839 and 0.94765 at steps 8 and 16. All ten settings for one and two addresses pass. |
| [Parallel probes and files](verify_parallel.py) | Entangled enables, rank-one query difference, posterior sign coefficients and rational bounds | 2,120 batch settings. At 4,096 addresses and 94% success the lower bounds are 44 parallel calls, 337 adaptive file calls and 1,818 file bits. |
| [Single reflection](verify_score.py) | Coherent branch rotation, randomized search, prescribed state, amplification and sign recovery | 360 full-tree score comparisons. Uniform search lengths tested on a grid of 10,001 angles. Nine path sizes through 16,384 markers give final minus probability above 0.05. |
| [Local trees](verify_local_tree.py) | Reverse derivatives, sign recovery, coherent routing and alternatives to the ordinary step | 4,583 probes over both geometries, including 3,096 nonincreasing moves. Full responses for all 30 choices of tree, size and Walsh row. |
| [Local access](verify_local_access.py) | Rational score bounds, decoder inequalities and adaptive queries | At eleven path probes, classical feedback stays below 0.9419 and a coherent 5+6 split exceeds 0.9421. Checks cover 1,001 decoder inputs and 201 coherent protocols. |
| [Navigation](check_navigation.py) | Repository-local links, heading destinations, milestone sequence and math delimiters | A clean report with 30 ordered milestones. |

## Interpretation

The [full-frame identity](../science/compiler.md) is exact for arbitrary step sizes. The efficient series construction is proved for small steps. The large degree-eight errors at step size 9 are an intentional stress case outside that range.

The [gate checks](../science/gates.md) use a small mask table to make phase errors visible. They verify the dependence on bias. The analytical proof selects the bias for the desired tolerance. The [initialization checks](../science/initialization.md) include a purified borrowed input and explicitly compare real and identity-oracle prefixes.

The [grouped circuits](../science/grouped.md) are compared with the updated frame on all input columns, keeping leakage between stages. The [frame checks in Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/tests/test_joint_return_frames.py) cover clock cancellation, arbitrary helper inputs, selected digits and phase wraparound. They run in that repository. The native synthesis costs and the arbitrarily large trees in the call law are justified analytically.

The [threshold calculation](../science/threshold.md) brackets the maximizing half-angle using two rational endpoints. Taylor bounds for sine, cosine and arctangent, Machin’s formula for π and integer square roots give outward intervals. The [chain checks](../science/chain.md) compare complete finite products with the proposed approximation. In the diffuse tests each interval contributes a coordinate along its response, integrating the complex phase exactly before the floating-point comparison. These test the pair estimates only. The [borrowed comparisons](../science/order.md) are checked on generators, including their unwanted blocks. These tests do not implement an end-to-end product formula at a prescribed slack.

The [nonattainment check](../science/endpoint.md) chooses the second input by removing the root rows of the identity-query prefixes and the returned output. It compares the signed error averages with direct old and updated path products, retaining leakage. It checks the scalar margin with rational arithmetic and the dyadic covariance decomposition on both weight profiles. The asymptotic gap and growth in the budgets follow from the proof.

The [scaling checks](verify_scaling.py) compare the full incoming directions with their Gram matrix and test the [borrowed commutator](../science/borrowed-scaling.md) and ordered product expansion. They also exercise the [chain approximation](../science/chain-margin.md), transport of overlapping anchors, and erasure of a comparison prefix against the chosen ancestor. The [bounded-call argument](../science/endpoint-upper.md) proves the uniform estimates, polynomial approximation and circuit costs. These checks exercise individual identities and small examples. They do not construct a full circuit at the asymptotic resource bounds.

The [live call bound](../science/initialization.md#six-calls-and-one-clean-helper) uses the joint operator error on arbitrary borrowed inputs. The script compares direct circuit outputs with the signed trace formula, including repeated query subspaces. It certifies sufficient widths by rational bounds on the sine and square roots. For one initialized helper these widths are 19,005 and 54,005 for six and seven calls with arbitrary enables, 70,005 for eight bare or single-wire controlled calls, and 500,005 for fifteen single-wire controlled calls. These are analytical exclusions. The script simulates only small circuits.

The [one-use program](../science/programs.md) checks include a single reference input and finite clock measurements with supplied diagonal phases. The tests compare trace distance (half the trace norm) for particular states. The analytical comparison uses unhalved trace norm on the worst tester. The [reuse tests](../science/reuse.md) include repeated errors with the same clock value, which tests the effect of keeping one hidden record across calls.

The [joint preparation](../science/joint.md) and [precision](../science/precision.md) checks evaluate the specified phases directly. The latter reports quantities multiplied by the program parameter to expose the sizes of the finite errors. Near unit column norm the cutoff can cause a substantial bias at small sizes. The assertions test finite inequalities. The [lower-bound checks](../science/precision-lower.md) test the ideal rotations and Fourier identities. The proof that a decoder can act on a general mixed program is analytical.

The [copy tests](../science/records.md) average over files before taking the trace norm. The [device tests](../science/device.md) trace out the saved register and block flags using a matrix dilation. The [one-bit tests](../science/validation.md) also check the Fourier estimate for one particular measurement file per size. The general bounds on all processors and files are analytical.

The [phase test](../science/feedback.md) uses full trees at three and six qubits. The parallel checks use the invariant subspace and test one file outcome at each address. The [single-reflection checks](../science/score.md) use path coordinates at large sizes and compare the signed trajectory with coefficients computed independently using all positive signs.

The [local examples](../science/local.md) count calls after one initialization. The tree checks include a better tangential move on the vacuum path, the opposite step excluded by the loss condition and the unrestricted one-call shortcut. The access checks use exact fractions for the rounded bounds and finite matrices for the adaptive identities, batch overlaps and coherent enable. The inspection bound concerns a single randomly selected call. The [single-reflection search](../science/score.md#matching-any-step-count-with-programmable-access) averages all trial lengths and charges the fallback on total failure.

None of these tests computes a general diamond norm, synthesizes the entire compiler at the gate level, measures hardware speed, proves asymptotic growth or certifies novelty.
