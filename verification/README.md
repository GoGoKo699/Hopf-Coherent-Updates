# Reproducing the finite checks

[Project](../README.md) · [Proof guide](../science/README.md)

Use Python 3.11 or later with NumPy. Run these commands from the repository root. Use a normal Python interpreter with assertions enabled. Setting OPENBLAS_NUM_THREADS=1 can speed up the many small matrix products.

```bash
python -m pip install -r verification/requirements.txt
python verification/verify_hopf_update.py
python verification/verify_programs.py
python verification/verify_reuse.py
python verification/check_navigation.py
```

Each script exits unsuccessfully on a failed check. Last-place differences between numerical libraries are expected.

## What to look for

| File | Witness | Representative result |
|---|---|---|
| [Tree and trajectories](verify_hopf_update.py) | Central differences of the scalar objective versus the marker formula | 570 derivatives for real and complex reflections, including zero incoming amplitudes. Maximum discrepancy below 1e-8. |
| [Tree and trajectories](verify_hopf_update.py) | Direct rotations versus the transfer identity on 288 frames of depth 1 to 6 | Largest Frobenius residual below 2e-15. For the supported step 1/8 the largest degree-eight spectral error is below 3e-14. |
| [Tree and trajectories](verify_hopf_update.py) | Exact sign experiments, an unstable scalar orbit, negative Fourier coefficients and a path estimate | 276 sign tables and 128 path checks. At step 128, an objective angle near 2e-13 separates the states by about 0.247 in trace distance. |
| [Program examples](verify_programs.py) | Controlled reflection on a maximally entangled probe, with every fresh copy traced out | At 1,024 copies the reference-state trace distance is about 0.00838. Deliberately changing the active branch phase gives distance one. |
| [Program examples](verify_programs.py) | Scalar packet with 12,801 frequencies and 1,600 bins | Minimum clock success above 0.99999 over seven signals. Reversing the phase for a positive test signal drives success below 1e-9. |
| [Reuse](verify_reuse.py) | Selecting a late address with forward rotations only | 458 sign and address choices. Minimum success above 0.99999. Removing the intervening mask drops 456 cases below 0.8. |
| [Reuse](verify_reuse.py) | Sine clocks, repeated sweeps, symmetric banks and compressed columns | First circular moment correct to 1e-12. Using an undersized grid gives an error of 0.5. Eight symmetric bank sizes and 54 compression cases. |
| [Reuse](verify_reuse.py) | The same clock error across two or six calls with retained memory | 208 tests of both mean operator error and joint trace norm. Two aligned rotations give outcome probabilities 11/24 with one shared draw and 95/288 with independent draws. |
| [Navigation](check_navigation.py) | Repository-local links, heading destinations, milestone sequence and math delimiters | A clean report with 30 ordered milestones. |

## Interpretation

The [full-frame identity](../science/compiler.md) is exact for arbitrary step sizes. The efficient series construction is proved for small steps. The large degree-eight errors at step size 9 are an intentional stress case outside that range.

The [one-use program](../science/programs.md) checks include a single reference input and finite clock measurements with supplied diagonal phases. The tests compare trace distance (half the trace norm) for particular states. The analytical comparison uses unhalved trace norm on the worst tester. The [reuse tests](../science/reuse.md) include repeated errors with the same clock value, which tests the effect of keeping one hidden record across calls.

None of these tests computes a general diamond norm, synthesizes the entire compiler at the gate level, measures hardware speed, proves asymptotic growth or certifies novelty.
