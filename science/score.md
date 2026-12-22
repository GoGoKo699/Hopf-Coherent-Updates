# Can a retained response match the score?

[Science guide](README.md) · [Two labeled losses](feedback.md) · [Prescribed trajectories](trajectories.md) · [Checks](../verification/verify_score.py)

Keep the [original objective](model.md#the-update) $`F=\langle\psi|O|\psi\rangle`$ for one real reflection. After disconnection submit any state for one independent test by the verifier. All trials count. Write

```math
\Pi=(I-O)/2,\qquad p=\|\Pi\psi\|^2=(1-F)/2 .
```

Larger minus probability means lower expected score. **One initial interference record matches or beats two ordinary small steps.** More generally a number of records independent of tree depth suffices for any fixed number of steps. When the step count grows, a family below needs order $`n`$ initial copies but only order $`\sqrt n`$ sequential calls to reach a fixed score.

These comparisons concern one expected score. They do not deliver the prescribed frame on later inputs. If an update uses only supplied copies and known operations, a holder of those copies can always run that computation later. A separation needs some additional resource such as access to fresh probes.

## Fixed step count

Apply the known old frame to the data register of a [phase-calibrated QBP record](records.md). The result is $`(|0\rangle\psi+|1\rangle O\psi)/\sqrt2`$. Measure the branch in the plus/minus basis, retaining the data. The minus outcome has probability $`p`$ and leaves a normalized state in the minus eigenspace. Try $`M`$ independent copies. Keep the first such state or, if none succeeds, prepare the known old state. The final failure probability is exactly $`(1-p)^{M+1}`$. One copy decreases the expected score by $`(1-F^2)/2`$.

**Universal bound on ordinary descent.** Write $`0\lt\beta\le1/8`$ and $`L=1+2\beta`$. The ordinary step is $`\theta^+=\theta+\beta\nabla p`$. The [state derivative](records.md#from-angle-error-to-joint-error) has norm at most one and takes values in the tangent space. The projection of $`\Pi\psi`$ onto that space has norm $`\sqrt{p(1-p)}`$. Hence

```math
\|\nabla p\|\le2\sqrt{p(1-p)} .
```

Along the straight parameter segment the spherical length is at most $`2\beta\sqrt{p(1-p)}`$. The spherical distance to the unit sphere in the plus eigenspace is $`\arcsin\sqrt p`$, so its change is at most this length. Scalar reflections are immediate. By concavity of sine on $`[0,\pi/2]`$,

```math
\sqrt{p^+}\le\sqrt p\,[1+2\beta(1-p)] .
```

Squaring, with $`\delta=L^2-1\le9/16`$, gives $`p^+\le p+\delta p(1-p)`$. Since $`(1-p)^\delta\le1-\delta p`$,

```math
1-p^+\ge(1-p)^{L^2},\qquad
1-p_T\ge(1-p_0)^{L^{2T}} .
```

Thus $`M=\lceil L^{2T}\rceil-1`$ initial records suffice to match or improve the expected score of $`T`$ ordinary steps on **every** starting tree. In particular one copy suffices for one step.

### One coherent record versus two steps

Set $`r=1-p`$ and suppose $`0\lt p\lt1`$. Write $`\Pi\psi=p\psi+\sqrt{pr}\,v`$ with $`v`$ a unit vector perpendicular to $`\psi`$. The record after applying the old frame equals

```math
r|+\rangle\psi+p|-\rangle\psi-\sqrt{2pr}\,|1\rangle v .
```

Conditioned on data perpendicular to the **known** $`\psi`$, apply Z then Hadamard to the branch. This maps $`|1\rangle`$ to $`-|-\rangle`$ there. Discard the branch. Since $`\Pi v=\sqrt{pr}\,\psi+r v`$, the success probability is

```math
p'=pr^2+p(p+\sqrt2\,r)^2 .
```

Put $`c=9/16`$, $`h(p)=p+cpr`$. The preceding bound and monotonicity of $`h`$ imply $`p_2\le h(h(p))`$. Direct subtraction gives

```math
\frac{p'-h(h(p))}{pr}
=(2-2c-c^2)r+(2\sqrt2-2-2c+c^2)p+c^3pr\gt0 .
```

Both linear coefficients are positive. At $`p=0,1`$ the old state is stationary and the record ties it. The strategy requires retaining the quantum data. A classical branch outcome alone does not implement it.

## A growing number of steps

Take $`n\ge2`$ and all angles initially zero. Let $`x`$ be the vacuum and $`u_i`$ the $`n`$ single-excitation markers in tree order. Choose $`\beta=1/8`$, $`L=5/4`$ and

```math
\begin{aligned}
T&=\lceil\log_L\sqrt n\rceil,\qquad a=L^{-T}/4,\\
v_s&=\frac1{\sqrt n}\sum_i s_i u_i,\qquad
w_s=\sin a\,x+\cos a\,v_s,\qquad O_s=I-2w_sw_s^\dagger .
\end{aligned}
```

Only the signs $`s_i\in\{-1,1\}`$ are hidden. The same minus probability starts at $`\sin^2 a=\Theta(1/n)`$ and exceeds **0.05 after the ordinary steps**. The following worst-case query costs are for reaching at least **0.04** on every sign string. They are asymptotic, since for small sizes even a sign-independent mixed state may suffice.

| Builder access and saved information | Calls or copies |
|---|---:|
| Sequential coherent calls, quantum program | $`\Theta(\sqrt n)`$ |
| One parallel batch, quantum program | $`\Theta(n)`$ |
| Initial phase-referenced records only, quantum program | $`\Theta(n)`$ |
| Adaptive calls, classical file and quantum processor | $`\Theta(n)`$ |

The sequential construction can prepare the exact final state with ideal known rotations. Its intermediate probes can leave the trajectory. Direct reflection amplification also solves the score task, so this example isolates the value of sequential queries. For probes confined to the initial and first updated models see the [phase test](feedback.md).

### The ordinary trajectory

Only the vacuum path moves. The state and response stay in the span of $`x,u_i`$, and the other fresh markers stay orthogonal to that span. Remove the signs by writing the active angles as $`s_i\theta_i`$. The state has vacuum amplitude $`\prod_i\cos\theta_i`$ and marker amplitudes $`s_i\sin\theta_i\prod_{\ell\lt i}\cos\theta_\ell`$. Thus $`z=\langle w_s,\psi\rangle`$ as a function of $`\theta`$ is independent of the signs. Since $`p=z^2`$,

```math
\theta^+=\theta+\tfrac14 z\nabla z .
```

Put $`d_t=aL^t`$. The derivative bound gives $`\|\nabla z\|\le1`$ and $`|z|\le a+\|\theta\|`$. Induction gives $`\|\theta_t\|\le d_t-a`$ and $`|z_t|\le d_t\le1/4`$ through step $`T`$. All squared prefix products are at least $`1-d_t^2`$. The orthogonal tangent columns therefore span the tangent space in this subspace. Using [frame curvature](records.md#from-angle-error-to-joint-error),

```math
\|\nabla z\|^2\ge(1-d_t^2)(1-z_t^2)\ge(1-d_t^2)^2,
\qquad \|\nabla^2 z\|\le2 .
```

Start at $`z_0=\sin a\gt0`$. Taylor's inequality gives

```math
\begin{aligned}
z_{t+1}&\ge z_t+\tfrac14 z_t(1-z_t/4)\|\nabla z_t\|^2\\
&\ge Lz_t(1-0.05d_t-0.4d_t^2).
\end{aligned}
```

This preserves positivity. Summing over $`t\lt T`$ gives $`\sum d_t=1-4a`$ and $`\sum d_t^2=(1-16a^2)/9`$. Bound the product below by one minus the sum of its losses and use $`\sin a/a\ge1-a^2/6`$. Then

```math
z_T\ge\tfrac14\left(1-\tfrac{a^2}6-0.05(1-4a)-\tfrac{0.4}9(1-16a^2)\right)
\ge\tfrac{163}{720}.
```

In particular $`p_T\ge(163/720)^2\gt0.05`$. As in the [coefficient bound](feedback.md#preparing-the-learned-state), $`-\theta_i\le\partial_i z\le1/\sqrt n`$ for angles in $`[0,\pi/2]`$. Induction and the geometric sum give $`0\le\theta_i(t)\le(d_t-a)/\sqrt n`$. Thus $`\psi_T=c_0x+\sum_i s_i c_i u_i`$ with known $`0\le c_i\le1/(4\sqrt n)`$ computed on the all-positive trajectory.

### Sequential preparation

Write $`D=2xx^\dagger-I`$ and choose $`k`$ nearest to $`\pi/(4a)`$. In the plane of $`x,v_s`$,

```math
(DO_s)^kx=\cos(2ka)x+\lambda v_s,\qquad
\lambda=\sin(2ka)\ge\cos a .
```

Superpose a reference branch $`x`$ and this prepared branch equally. For success multiply the reference by $`c_0/\sqrt2`$, reject the vacuum in the prepared branch and multiply its markers by $`\sqrt n\,c_i/(\sqrt2\lambda)`$. These are contractions. Erase the successful branch label by checking marker occupancy. The success vector is $`\psi_T/2`$. One amplification iteration uses $`3k=O(\sqrt n)`$ calibrated calls in total. This assumes ideal known operations. An output trace-norm error of $`0.02`$ still clears $`0.04`$. Repeated oracle errors must be budgeted across all $`3k`$ calls.

### Query lower bounds

Average over independent fair signs. Then $`\mathbb E_s w_sw_s^\dagger\le I/n`$ since $`\sin^2 a\le1/(16n)`$. Replace all training calls by identity, keeping the true verifier. The resulting sign-independent output has root-mean-square success amplitude at most $`1/\sqrt n`$. Purify all processing, including any discarded work.

In one parallel batch, the device differs from identity only if some enabled register hits $`w_s`$. The sum of the $`q`$ marginal hit probabilities has mean at most $`q/n`$, even on entangled probes. The mean squared vector change is at most $`4q/n`$. For sequential calls telescope using an identity prefix and the actual suffix. The input at each replacement is independent of the signs, so each vector difference has root-mean-square norm at most $`2/\sqrt n`$. Project onto the verifier's minus outcome and apply the triangle inequality to obtain

```math
\mathbb E_s p_{\rm parallel}\le(1+2\sqrt q)^2/n,\qquad
\mathbb E_s p_{\rm sequential}\le(1+2q)^2/n .
```

This proves both lower bounds. Independent initial records are a special parallel batch. The fixed-step comparison above uses $`\lceil L^{2T}\rceil-1=O(n)`$ such records, proving both linear upper bounds.

### Adaptive calls with only a file

The [detached program rules](model.md#when-is-a-program-successful) exclude correlated side information. Refine the file by sampling a pure-state decomposition of its conditional output. This costs no queries. Let $`B_i`$ act diagonally on that refined file with entries equal to its submitted state's $`i`$th marker amplitude. Then both $`\sum_i B_i^\dagger B_i`$ and $`\sum_i B_i B_i^\dagger`$ are at most identity.

The [purified builder](device.md#what-a-classical-file-must-remember) has sign expansion $`\Phi_s=\sum_{|S|\le d}x_S\prod_{i\in S}s_i`$ with $`d=2q`$ and $`\sum_S\|x_S\|^2=1`$. Expand $`\sum_i s_i B_i\Phi_s`$. Each index either raises or lowers the degree by one. For output set $`U`$ the two coefficients are

```math
\sum_{i\in U} B_i x_{U\setminus\{i\}},\qquad
\sum_{i\notin U} B_i x_{U\cup\{i\}} .
```

The raising part has total squared norm at most $`d+1`$ by Cauchy–Schwarz over at most $`d+1`$ predecessors, followed by the first contraction. For the lowering part the second contraction bounds each squared norm by the sum of the corresponding squared input norms. Each input appears at most $`d`$ times. Parseval, the triangle inequality and a unit bound on the vacuum amplitude give

```math
\sqrt{\mathbb E_s p}\le\sin a+\frac{\sqrt{d+1}+\sqrt d}{\sqrt n}.
```

Hence an adaptive builder still needs $`\Omega(n)`$ calls if only a file crosses the cutoff.

**Matching strategy.** Learn $`b=\lceil n/8\rceil`$ signs. With $`\ell`$ signs learned, let $`h`$ be their normalized signed superposition, using $`h=x`$ when $`\ell=0`$. The angle $`\alpha=\arcsin\langle h,w_s\rangle`$ is known. It equals $`a`$ initially and $`\arcsin(\cos a\sqrt{\ell/n})`$ thereafter. Choose $`k_\ell`$ nearest to $`\pi/(4\alpha)`$. Interfere

```math
[(2hh^\dagger-I)O_s]^{k_\ell} h
```

with the known version retaining learned signs and setting unseen signs to plus. In the plane of $`h,w_s`$ the same rotation formula as above gives amplitude

```math
\frac{s_i\cos a\,\sin(2k_\ell\alpha)}{\sqrt n\cos\alpha}
```

on each unseen marker. Since $`\sin(2k_\ell\alpha)\ge\cos\alpha`$, a balanced branch measurement in the Hadamard basis and a label read reveal a new sign exactly with probability at least $`(1-\ell/n)\cos^2a\ge217/256`$ before completion.

Repeat at each stage. The expected cost is at most $`(256/217)\sum_{\ell\lt b} k_\ell`$. Cap the total at three times the sum. This is $`O(n)`$ since $`k_0=O(\sqrt n)`$ and $`k_\ell=O(\sqrt{n/\ell})`$ thereafter. Markov's inequality gives completion probability above one half. Save the learned indices and signs and submit their normalized signed superposition on completion. Even assigning zero wins on failure, the mean is at least $`\cos^2 a/16\ge31/512\gt0.04`$.

## Matching any step count with programmable access

Allow arbitrary inputs and calibrated controlled calls. Set $`\beta=1/8`$ and $`L=5/4`$. A single procedure, given the old state preparation and $`T`$ but no initial records or minus probability, matches or beats the **expected score** of $`T`$ ordinary steps on every real reflection and starting tree. Its worst-case call count over all sizes is $`\Theta(L^T)`$. This is a uniform comparison, and particular families may be easier.

Write $`p=p_0=\sin^2\theta`$, $`0\le\theta\le\pi/2`$ and $`z_t=\min(1,L^{2t}p)`$. The [one-step estimate](#fixed-step-count) gives $`p_t\le z_t`$ and

```math
1-p_T\ge (1-p)\prod_{t=0}^{T-1}(1-9z_t/16).
```

At each stage $`t=0,\ldots,T-1`$ try three independent searches from the known old state $`x`$. Put $`K=\lceil L^t\rceil`$ and choose $`k`$ uniformly in $`0,\ldots,K-1`$ for each trial. Apply $`[(2xx^\dagger-I)O]^k`$ to $`x`$, then measure the reflection using a controlled call. Keep the first minus state and stop. Submit $`x`$ if every trial in every stage fails.

In the plane of the normalized plus and minus projections of $`x`$ the product rotates by $`2\theta`$. The [random iteration count](../references/README.md#tools-used-in-the-proofs) gives mean trial success

```math
\frac1K\sum_{k=0}^{K-1}\sin^2((2k+1)\theta)
=\frac12-\frac{\sin(4K\theta)}{4K\sin(2\theta)} .
```

The endpoints are immediate from the sum. Put $`\phi=\min(\theta,\pi/2-\theta)`$. If $`K\phi\ge\pi/4`$, the mean is at least $`1/4`$ by $`\sin(2\theta)\ge4\phi/\pi`$. Otherwise for $`\theta\ge\pi/4`$ the numerator of the subtracted term is nonpositive. For $`\theta\lt\pi/4`$ in this remaining case all rotation angles are below $`\pi/2`$. The sine chord bound and the mean $`(4K^2-1)/3\ge K^2`$ of $`(2k+1)^2`$ give trial success at least $`4K^2p/\pi^2`$.

Thus trial success is at least $`z_t/4`$. Triple failure is at most $`(1-z_t/4)^3\le1-9z_t/16`$ on $`[0,1]`$. Including the fallback, the final failure probability is at most the product bound above, hence at most $`1-p_T`$. Each trial costs at most $`K`$ calls including its measurement. The worst-case total is at most $`3\sum_{t\lt T}\lceil L^t\rceil\le12(L^T-1)+3T`$.

For the matching lower bound choose $`n=\lfloor L^{2T}\rfloor`$ in the [growing family](#a-growing-number-of-steps). For sufficiently large $`T`$, $`L^{2(T-1)}\lt n\le L^{2T}`$, so this instance takes exactly $`T`$ steps and reaches minus probability above $`0.05`$. The [sequential lower bound](#query-lower-bounds) forces $`\Omega(\sqrt n)=\Omega(L^T)`$ charged calls to compete.

The same choice of $`n`$ forces $`\Omega(L^{2T})`$ calls for one parallel batch, including the special case of independent initial records. Conversely $`\lceil L^{2T}\rceil-1`$ initial records suffice by the [fixed-step bound](#fixed-step-count). Thus the worst-case cost of matching the expected score over all sizes is $`\Theta(L^{2T})`$ for either of these two resources, versus $`\Theta(L^T)`$ sequential calls. This result does not cover the [local phase test](local.md), which changes both the loss and the permitted inputs.
