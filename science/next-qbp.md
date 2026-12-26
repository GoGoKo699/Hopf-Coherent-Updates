# How much of the frame does the next Hopf QBP step need?

[Project](../README.md) · [State versus frame](state.md) · [Scientific guide](README.md) · [Finite checks](../verification/verify_next_qbp.py)

A forward pass can be much cheaper than the next backpropagation pass. Even with the **same objective twice**, at error $`\beta^2/4`$ the new state takes boundedly many calls while its next coherent QBP response takes **order $`\log^2 n`$** calls with zero initialized helpers. Requiring just a sample from the usual joint measurement also costs order $`\log^2 n`$ at sufficiently small fixed total variation error. These statements allow a completely different implementation of the decoder.

There is a second distinction. The coherent response tests the entire frame when the next objective is allowed to vary. The vector of weighted gradients can be identical for two different frames, even after two legal updates of the same old tree.

## Outputs and resource accounting

Start from the [ordinary real signed model](model.md#the-update), with $`0\lt \beta\le1/8`$ fixed, known old frame $`W`$, hidden real reflection $`O`$ and root $`x=|0^n\rangle`$. Write $`U=W'_O`$ for the frame after one ordinary step. For the next reflection $`Q`$, which may equal $`O`$, the prescribed outputs are

```math
\begin{aligned}
 y&=Ux &&\text{updated state},\\
 r&=U^T Q y &&\text{next response},\\
 \Omega_r&=(|0\rangle x+|1\rangle r)/\sqrt2 &&\text{interference record},\\
 g_j&=a_j' r_{m_j} &&\text{next half-gradient}.
 \end{aligned}
```

Here $`a_j'`$ is the updated signed incoming amplitude and $`m_j`$ the marker. Measurement of all record wires in the Hadamard basis yields the prescribed law $`p_r(b,z)`$. This is one step of the [original QBP measurement](records.md) on the updated model.

The circuit gets the input $`x`$, arbitrary known gates, calibrated objective calls and arbitrary finite borrowed work. It is fixed before either reflection is specified. Count total calls, including controls and inverses. There are no intermediate measurements, resets or fresh supplies of purity. For coherent outputs use the [joint state test](state.md#state-theorem) with literal phase and return of all work, allowing an arbitrary reference. A physically separate output flag starts in zero and is counted explicitly. For the sampling task allow an arbitrary fixed terminal POVM. The results concern objective queries. The updated angle table is not supplied. Known gate synthesis is outside the objective-call count.

## Optimal call orders

Put $`L=\lceil\log_2(n+2)\rceil`$. The following examples use **no initialized helpers beyond the specified input and output wires**. The last four rows also hold at every smaller fixed positive tolerance, with constants depending on it.

| Required output | Accuracy criterion | Worst-case calls |
|---|---|---|
| [Updated state](state.md#a-short-proof-of-the-separation) | Joint error $`\beta^2/4`$ | $`\Theta_\beta(1)`$ |
| [Interference record](next-threshold.md#the-reference-branch-changes-the-benchmark) with one supplied flag | Joint error $`\beta^2/4`$ | $`\Theta_\beta(1)`$ |
| [Next response](next-profile.md) | Joint error $`\beta^2/4`$ | $`\Theta_\beta(L^2)`$ |
| [Interference record](next-profile.md) with one supplied flag | Joint error $`\beta^2/(4\sqrt2)`$ | $`\Theta_\beta(L^2)`$ |
| [One measurement outcome](next-measurement.md) with no supplied flag | Total variation $`\beta^2/10`$ | $`\Theta_\beta(L^2)`$ |
| [Complete updated frame](live-law.md) | Joint operator error $`\beta^2/4`$ | $`\Theta_\beta(L^2)`$ |

**Why are there two record rows?** Only half the probability is in the response arm of a balanced record. An error on that arm is divided by $`\sqrt2`$ in the joint vector. The record tolerance $`\beta^2/(4\sqrt2)`$ compares like with like. At the looser numerical tolerance $`\beta^2/4`$ even the record can be produced with bounded calls. The distinction already holds when the next loss is the same.

For the response and record at the stricter tolerances in the last four rows, with $`A=2^a`$ initialized side dimension including the flag when present, the full matching order is

```math
\Theta_{\beta,\epsilon}\!\left(
 \max\{1,\min\{L,n/A\},L^2/A\}
 \right).
```

See the [signed-swap calculation](next-profile.md#consequences-for-coherent-circuits) for the wider tolerance range. The coherent upper bounds need one next call, and the [terminal POVM construction](next-readout.md) uses a bounded number of next calls and can use very large borrowed space. The lower bounds already hold on the zero-angle old tree with $`Q=O`$. Thus they apply both when training continues on the same loss and when a circuit must handle arbitrary next losses.

For the actual **half-gradient vector**, Euclidean bias at most $`\beta^2/8`$ with bounded coordinate readouts from one shared circuit requires $`qA=\Omega_\beta(L^2)`$, even if the observables are incompatible. See the [mean and distribution tests](next-measurement.md). This does not price repeated sampling to a given confidence. A sample of $`p_r`$ supplies parities for $`r`$. If the updated weights are unknown, multiplying by $`a_j'`$ is an additional task. With [hidden updated weights](weighted.md) and zero initialized helpers, the sharp order at this bias is $`\Theta_\beta(L^2)`$ for the same objective twice and $`\Theta_\beta(n^{1/3})`$ for an arbitrary next reflection. Both constructions supply all bounded readouts from one outcome. The [arbitrary-loss helper tradeoff](weighted-space.md) shows that the relative costs of these means and the coherent response can reverse as initialized space grows.

## Which information is necessary?

For two updates $`U,V`$ of the same tree, let $`\alpha`$ be the largest absolute eigenangle of $`VU^T`$ and $`\delta`$ the angle between the two updated states. The [exact identity](next-information.md#every-column-appears-in-the-coherent-response) is

```math
\sup_{Q=Q^T=Q^{-1}}\|U^T Q Ux-V^T Q Vx\|_2
 =2\sin((\alpha+\delta)/2).
```

Even restricting $`Q`$ to reflections suffices. The weighted gradient function identifies the state and its Jacobian stably for $`n\ge2`$. A [three-qubit example](next-information.md#a-legal-three-qubit-separation) has identical state and Jacobian but different frames and distinguishable responses. Consequently information about all weighted gradients and the ability to reproduce the coherent record are different requirements.

## How close are the bounded-call thresholds?

Now require uniform success for an **arbitrary next reflection**. Calls to the two devices may be interleaved. For fixed total call caps independent of $`n`$ and no extra initialization, the [two-sided bounds](next-threshold.md) give the following numerical evaluations at $`\beta=1/8`$.

| Infimum of joint error | Lower bound, approximately | Upper bound, approximately |
|---|---:|---:|
| Next response | 0.00524653737242 | 0.00524653754415 |
| Interference record with its flag | 0.00370985577134 | 0.00370985589278 |

The analytic bounds agree through order $`\beta^6`$. The response threshold starts with $`\beta^2/\pi+\beta^3/(4\sqrt3)`$. The first term comes from decoding the frame and the second from preparing the state. The [lower bound](next-threshold.md#lower-bound) also forces $`q A=\Omega(L^2)`$ below its displayed threshold for any bounded number of next calls. The exact finite-step thresholds, their equality costs and the corresponding sharp thresholds for a single repeated loss remain open. The narrow intervals in the table use adversarial pairs of devices and do not transfer directly to $`Q=O`$.
