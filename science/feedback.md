# When does a gradient step reveal new information?

[Science guide](README.md) · [Single reflection score](score.md) · [Trajectory checks](../verification/verify_feedback.py) · [Resource checks](../verification/verify_parallel.py)

A first ordinary step can move the probe to a part of the device that **no number of initial responses** reveals. Here the initial responses identify an address. Only a later response carries the signs needed for a good decision. The gradient provides one way to choose that later probe. A different adaptive strategy can win perfectly. The [local probe experiment](local.md) asks what happens when only fresh model states within a movement budget can enter the device.

## The phase test

Use the [real Hopf tree](model.md) with $`n=3m`$ qubits, $`m\ge1`$, and all angles initially zero. Write $`x`$ for the vacuum. Divide the single-excitation kets in root-to-leaf order into three banks $`a_i,u_i,b_i`$ of size $`m`$. The device hides one address $`j`$ and signs $`s_i\in\{-1,1\}`$. Put

```math
\begin{aligned}
p_j&=(a_j+b_j)/\sqrt2,\qquad q_j=(a_j-b_j)/\sqrt2,\\
v_s&=\frac1{\sqrt m}\sum_i s_i u_i,\qquad d_s=(x+v_s)/\sqrt2 .
\end{aligned}
```

One real reflection $`O`$ swaps $`x\leftrightarrow p_j`$ and $`v_s\leftrightarrow q_j`$ and fixes their orthogonal complement. Let $`Z`$ be the product of Pauli Z gates on the address wires.

The builder has phase-calibrated controlled access to $`O`$. Count every call, control or inverse in full. After disconnection only the saved program reaches a quantum processor, with no correlated side information. The processor submits **one state** $`\rho`$, possibly mixed. Only then does the verifier flip a fair coin.

- Apply identity and win on the minus outcome of $`O`$.
- Apply $`Z`$ and win on the plus outcome of $`O`$.

The common verifier call is separate. No answer returns to the processor. Count every trial and require the stated win probability for every hidden setting. With $`X(f,g)=fg^\dagger+gf^\dagger`$,

```math
H=\frac{O-ZOZ}{2}=X(a_j,d_s),\qquad
P(\rho)=\frac{1-\operatorname{Tr}(H\rho)}2 .
```

Indeed only couplings between opposite phase sectors survive. The projector onto the four swapped directions commutes with $`Z`$, and $`Oa_j=d_s`$. Training minimizes precisely $`\langle H\rangle`$, the average of the two labeled losses $`O`$ and $`-ZOZ`$. This changes the [single-reflection loss](score.md) and keeps one unknown device. Delivering a whole frame on arbitrary inputs is a separate [program task](programs.md).

| Information available to the builder | What the processor can achieve |
|---|---|
| Unlimited initial responses, even with a phase reference | Optimal worst-case win $`P_0=(1+1/\sqrt2)/2`$, about 85.36% |
| Responses only at the start and after one ordinary step | Above 94% with at most 401 responses or 812 independent interference records |
| Four programmable calls | The exact 16-step state with ideal known rotations, winning at least 94.765% |
| Two programmable calls | A different state winning with certainty |

**Initial ceiling.** The responses $`Ox=p_j`$ and $`-ZOZx=q_j`$ contain no signs. Even if $`j`$ is supplied, averaging over independent fair signs leaves $`\mathbb E_s H=X(a_j,x)/\sqrt2`$, with minimum eigenvalue $`-1/\sqrt2`$ on the entire space. This bounds the worst case by $`P_0`$ for every joint processing of initial copies. Measuring $`Ox`$ in the basis identifies $`j`$, and $`(x-a_j)/\sqrt2`$ attains the bound for every $`s`$. Copies do not supply a preparation inverse or another choice of input.

## What the gradient changes

Update every angle simultaneously by $`-\nabla\langle H\rangle/16`$, so $`\beta=1/8`$. Only the splits pairing the vacuum with $`a_j`$ and the $`u_i`$ move. On their span together with $`x`$, the loss operator stays in that span. Every unused fresh marker is fixed by the active rotations, hence orthogonal to $`H\psi`$. The [marker derivative](model.md#the-old-model) proves the assertion by induction.

Write the moving angles as $`-\alpha`$ and $`s_i\phi_i`$ respectively. Define

```math
\begin{aligned}
P_i&=\prod_{\ell\lt i}\cos\phi_\ell,\quad C=\prod_\ell\cos\phi_\ell,\\
r_s&=Cx+\sum_i s_iP_i\sin\phi_i\,u_i,\quad
G=\langle d_+,r_+\rangle,\\
\psi&=-\sin\alpha\,a_j+\cos\alpha\,r_s .
\end{aligned}
```

Here the subscript $`+`$ means all signs positive. Since $`\langle H\rangle=-\sin(2\alpha)G`$, the exact update is

```math
\alpha^+=\alpha+\tfrac18 G\cos(2\alpha),\qquad
\phi^+=\phi+\tfrac1{16}\sin(2\alpha)\nabla G .
```

The first step gives $`\alpha_1=1/(8\sqrt2)`$ and $`\phi=0`$. The next response is

```math
O\psi_1=\cos\alpha_1\,p_j-\sin\alpha_1\,d_s .
```

All the missing signs have appeared. The first update itself depends only on the address. In this trajectory the gain comes from **calling the device again on the changed state**.

### A uniform bound after sixteen steps

The derivative columns of $`r_+`$ are orthogonal tangent vectors of lengths $`|P_i|`$. The [curvature bound](records.md#from-angle-error-to-joint-error) gives $`\|\nabla^2G\|\le1+1/\sqrt2\lt2`$. With $`\delta=\sin(2\alpha)/16`$, Taylor's inequality yields

```math
G^+\ge G+\delta(1-\delta)\|\nabla G\|^2 .
```

Thus $`0\le\alpha\le\pi/4`$ and $`1/\sqrt2\le G\le1`$ are invariant, using $`\cos(2\alpha)\le2(\pi/4-\alpha)`$. Tangent projection gives $`\|\nabla G\|^2\le1-G^2\le1/2`$. Hence $`\|\phi_t\|\le t/(16\sqrt2)`$ and $`P_i^2\ge1-\|\phi_t\|^2\ge1-t^2/512`$. Through step 16 the columns span the tangent space in the vacuum and data subspace. Projecting again gives

```math
\|\nabla G\|^2\ge(1-t^2/512)(1-G^2).
```

Start lower bounds at $`A=0`$, $`B=0.70710`$. At each $`t=0,\ldots,15`$ bound the next pair from below with

```math
\begin{aligned}
A^+&=A+B\cos(2A)/8,\\
B^+&=B+\tfrac{15}{256}\sin(2A)(1-t^2/512)(1-B^2).
\end{aligned}
```

Both exact maps increase weakly in both inputs throughout $`[0,\pi/4]\times[0,1]`$, including the rounded starting value. Their own-coordinate derivatives are at least $`3/4`$ and $`1-30/256`$, and the cross derivatives are nonnegative. After this comparison replace sine and cosine by their first four nonzero Taylor terms, lower bounds on $`[0,\pi/2]`$ by the alternating tails. Round both new values down to multiples of $`10^{-5}`$. The [rational calculation](../verification/verify_feedback.py) gives $`A_{16}=0.75411`$, $`B_{16}=0.89716`$. Applying the same sine bound to $`(1+B\sin(2A))/2`$ gives at least **0.86839 at step 8 and 0.94765 at step 16**.

## Preparing the learned state

The coefficients in $`\psi_{16}=c_0x+c_a a_j+\sum_i s_i c_i u_i`$ can be computed in advance with all signs positive. For angles in $`[0,\pi/2]`$,

```math
\partial_iG=P_i\cos\phi_i/\sqrt{2m}-R_i\sin\phi_i,\qquad 0\le R_i\le1 .
```

Here $`R_i`$ is the vacuum and later-marker contribution at $`\phi_i=0`$. Thus $`-\phi_i\le\partial_iG\le1/\sqrt{2m}`$. Induction yields $`0\le\phi_i(t)\le t/(16\sqrt{2m})`$ through step 16, so $`|c_i|\le1/\sqrt{2m}`$.

**Programmable calls.** Learn $`j`$ from one call on $`x`$. A controlled call on $`a_j`$ prepares $`(a_j+d_s)/\sqrt2`$ after erasing the branch by testing for $`a_j`$. On a new flag use signed success amplitudes

```math
x\mapsto c_0,\qquad a_j\mapsto c_a/\sqrt2,\qquad
u_i\mapsto\sqrt m\,c_i .
```

The input amplitudes on those labels are $`1/2,1/\sqrt2,s_i/(2\sqrt m)`$. Thus success gives the unnormalized vector $`\psi_{16}/2`$. One [amplification iteration](../references/README.md#tools-used-in-the-proofs) raises the amplitude from $`\sin(\pi/6)`$ to one. Preparation, inverse and preparation again cost three calls after the address read. These four calls compile the final state using the symmetry of this family. They do not perform sixteen online gradient evaluations. Alternatively change the branch phase and omit the filter. Then $`(a_j-d_s)/\sqrt2`$ wins perfectly in **two calls total**.

**Only actual iterates.** After the address read, request fresh responses only at $`\psi_1`$. With $`\alpha=\alpha_1`$, use the known success block

```math
Kp_j=\tan\alpha\,(c_0x+c_a a_j),\qquad
Ku_i=-\sqrt{2m}\,c_i u_i
```

and zero elsewhere, including on $`x`$. The specified directions have orthogonal images of norm at most one, so a unitary with this success block exists. Substitution gives $`KO\psi_1=\sin\alpha\,\psi_{16}`$. Each success supplies the exact state. After 400 misses submit the initial optimum. Since $`\sin^2\alpha\gt0.0077`$, the chance of total failure is below $`1/20`$.

For [independent QBP records](records.md), measure the branch and use the known current frame to undo its inverse on the response half. Allow 12 initial records for the address and 800 fresh records at the first iterate. Each fresh record succeeds with probability $`\sin^2\alpha/2`$, again leaving less than $`1/20`$ failure. Even counting zero wins if address recovery fails, the weaker of the two guarantees is

```math
(1-2^{-12})[0.95(0.94765)+0.05P_0]\gt0.94 .
```

This is an unconditional score guarantee. The exact state in these restricted protocols is conditional on success.

## What reaching 94% costs

At $`m=4096`$ the bounds below require at least **44 parallel calls** with unrestricted quantum memory, or **337 adaptive calls and 1,818 bits** with only a classical file. These are necessary budgets, rounded up in the [finite check](../verification/verify_parallel.py). All lower bounds use uniform independent signs, since a worst-case guarantee implies the same mean guarantee.

### A single parallel batch

The address is also uniform and hidden until the batch has been sent. Allow an arbitrary entangled input, controls and reference for $`q`$ calls in tensor product, followed by unrestricted joint processing. Replace the training device by $`O_j^0`$, which swaps only $`x,p_j`$. The relative query is a reflection about the orthogonal complement of $`w=(q_j-v_s)/\sqrt2`$. With a control its minus projector is the enabled projection tensored with $`ww^\dagger`$. Since the $`q_j`$ are orthonormal and orthogonal to the data,

```math
\mathbb E_{j,s}ww^\dagger
=\frac{\sum_i(q_iq_i^\dagger+u_i u_i^\dagger)}{2m}
\le \frac{I}{2m}.
```

The relative batch flips precisely the sectors with an odd number of hits. Their total weight is at most the sum of the marginal hit probabilities. Consequently the average real overlap of the two purified outputs is at least $`1-q/m`$.

Use the **true verifier on both outputs**. The reference strategy knows nothing about the signs. Write $`P,Q`$ for the two mean win probabilities, with $`P\ge p_*=0.94`$ and $`Q\le P_0`$. Split the inner product with the win and loss effects and apply Cauchy–Schwarz to each, including the uniform average. This gives

```math
\begin{aligned}
1-q/m &\le \sqrt{PQ}+\sqrt{(1-P)(1-Q)}\\
&\le \sqrt{p_*P_0}+\sqrt{(1-p_*)(1-P_0)} .
\end{aligned}
```

The last expression maximizes the overlap by bringing the two probabilities as close as allowed. This proves a linear lower bound. Even one call is a parallel batch, so two adaptive calls are optimal for this threshold for $`m\ge95`$. Conversely, query $`x`$ and prepare a minus-phase controlled pair for each $`a_i`$ in parallel, leaving the branches intact. After the address read select the right pair and erase its control. These $`m+1`$ calls win perfectly. If the address were supplied before the batch, one call would suffice.

### Adaptive calls with a classical file

Now give away $`j`$. For a file $`f`$ define $`\mu_i(f)=\mathbb E[s_i\mid f]`$ and $`t_f=\|\mu(f)\|^2/m`$. In the conditional mean of $`H`$, replace $`v_s`$ by its posterior mean. The two nonzero eigenvalues are $`\pm\sqrt{(1+t_f)/2}`$. This bounds every conditional submission, even a mixed state prepared by an arbitrary quantum processor. Jensen's inequality gives

```math
p_*\le\frac{1+\sqrt{(1+\mathbb E t_f)/2}}2,\qquad
\mathbb E t_f\ge\tau=2(2p_*-1)^2-1=0.5488 .
```

Use the [sign expansion](device.md#what-a-classical-file-must-remember) of a purified adaptive builder making at most $`q`$ calls. Each query has degree at most two in the signs. Project onto a file of positive probability and divide by the square root of its **marginal** probability over signs. The resulting vector polynomial satisfies

```math
\begin{aligned}
F_f(s)&=\sum_{|T|\le2q}x_T\prod_{i\in T}s_i,\qquad
\sum_T\|x_T\|^2=1,\\
\|F_f(s)\|^2&=\Pr(f\mid s)/\Pr(f).
\end{aligned}
```

Put $`r_i=\sum_{T\ni i}\|x_T\|^2`$. Then $`\sum_i r_i\le2q`$. Orthogonality of the sign monomials gives

```math
\mu_i=2\operatorname{Re}\sum_{i\notin T}\langle x_T,x_{T\cup\{i\}}\rangle,
\qquad \mu_i^2\le4r_i(1-r_i).
```

Hence $`r_i\ge(1-\sqrt{1-\mu_i^2})/2`$. This lower bound is increasing and convex in $`\mu_i^2`$. Averaging over coordinates and files yields

```math
q\ge\frac m4(1-\sqrt{1-\tau}).
```

For an $`\ell`$-bit register with at most $`2^\ell`$ files, independence gives $`\ell\ge I(s;f)\ge\sum_i I(s_i;f)`$. With binary entropy in bits, the function

```math
g(t)=1-h_2((1+\sqrt t)/2)
=\frac1{\ln 2}\sum_{k\ge1}\frac{t^k}{2k(2k-1)}
```

is increasing and convex by expansion of the logarithms and continuity at one. Each summand in the information bound is $`\mathbb E_f g(\mu_i^2)`$, hence $`\ell\ge m g(\tau)`$ irrespective of query count.

**Matching orders.** Learn $`j`$. Interfere $`Oa_j=d_s`$ with the known $`d_+`$ on a balanced flag. Measure the flag in the Hadamard basis and read the label. Half the time this gives a uniform index and its exact sign. Otherwise it gives the vacuum. After $`4m`$ trials guess unseen signs fairly and save the address and estimated signs. Submitting $`(a_j-d_{\hat s})/\sqrt2`$ wins with mean at least $`1-e^{-2}/4\gt0.96`$, since each unseen coordinate contributes zero mean sign correlation and has miss probability at most $`e^{-2}`$.

### Quantum storage and logical gates

For a quantum register of dimension $`D`$ let $`\rho_s=\Phi(\omega_s)`$ be the channel output at fixed $`j`$. The vacuum coherence contributes at most $`P_0-1/2`$ to the win above chance. Positivity bounds the magnitude of the remaining coherence by $`\sqrt{\langle v_s|\rho_s|v_s\rangle}`$. Since $`\omega_s\le I_D`$,

```math
p_*-P_0\le\sqrt{\tfrac12\mathbb E_s\langle v_s|\rho_s|v_s\rangle}
\le\sqrt{\frac{\operatorname{Tr}\Phi(I_D)}{2m}}=\sqrt{\frac{D}{2m}} .
```

Thus logarithmically many qubits must survive. Storing the final state in $`\lceil\log_2(3m+1)\rceil`$ qubits suffices. Classical data sent alongside a quantum register must also be counted in its total dimension.

Take $`m`$ a power of two, arbitrary connectivity, clean work, classical feedforward and one- and two-qubit Clifford+T gates. Charge every sealed call in full. Use [balanced splitters](device.md#a-controlled-reflection-with-hidden-signs) and signs to map $`u_1`$ to $`v_s`$, and a separate splitter to map $`a_j,b_j`$ to $`p_j,q_j`$. Conjugate the controlled basis swaps $`x\leftrightarrow a_j`$ and $`u_1\leftrightarrow b_j`$ by this preparation. A CNOT reduces the second swap to a single controlled bit flip with the other bits specified. Undo the CNOT afterward. Clean AND work gives linear cost, and $`Oa_j`$ requires touching all data wires.

The two-call strategy uses exact splitters and Boolean logic. The four-call preparation also fits linear size at fixed error. Control each flag rotation on its occupied wire, with a separate vacuum test. For each half rotation synthesize $`U`$ and use $`UXU^\dagger X`$ with only the flips controlled. Disabled gates cancel exactly. On the supported labels at most one rotation is enabled, so errors take a maximum. Half-rotation operator error $`\epsilon`$ costs at most $`2\epsilon`$ per pass, hence at most $`12\epsilon`$ in output trace norm over three passes. Trace error $`0.01`$ costs at most $`0.005`$ in win probability. [Index routing](device.md#counting-the-other-gates) uses linear size with index zero reserved for the vacuum and a padded binary tree for the wire labels.

The file strategy spends linear size per draw and for the final state. Thus reaching 94% costs $`\Theta(m)`$ logical gates with quantum memory and $`\Theta(m^2)`$ with a classical file, including device calls. These counts assume precompiled known controls. They exclude memory lifetime and give no T-depth or elapsed-time guarantee.
