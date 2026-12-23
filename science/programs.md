# One use after the objective is disconnected

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

The processor receives its input after the builder has lost the objective. The same averaged-channel test applies to both program types. A classical string may control an arbitrary quantum processor. The user sees only the resulting channel.

## Result

In the [real model](model.md) with fixed $`0\lt \beta\le1/8`$, $`n\ge2`$ and sufficiently small fixed $`\epsilon`$, the objective calls needed for one use are

| Information passed from builder to processor | Worst-case calls |
|---|---:|
| Quantum register, possibly consumed | $`\Theta_{\beta,\epsilon}(1)`$ |
| Random classical record, possibly consumed | $`\Theta_{\beta,\epsilon}(n)`$ |

This compares the same channel on arbitrary inputs with the same diamond error. There is also a stricter task in which most individual descriptions have to be accurate. The two classical precision laws differ. For fixed $`\beta`$ and $`0\lt \epsilon\le\beta^2/10^4`$ the averaged-channel law is $`\Theta_\beta(n/\sqrt\epsilon)`$. For $`0\lt \epsilon\le\beta/50`$ a good description with probability $`2/3`$ costs $`\Theta(\beta n/\epsilon)`$.

For a real reflection the sharp quantum order with variable error is $`\Theta_\beta(\min\{1/\epsilon,\sqrt{n/\epsilon}\})`$ in the same small-error range. This is the one-use case of [the full reuse theorem](reuse.md). The simpler copy construction below establishes the fixed-error claim.

## A quantum record for one run

The only unknown input needed by the [live compiler](compiler.md) is a column preparation for $`r=W^\dagger OW|0\rangle`$ and its inverse. Its completion can be chosen freely since all products use projected blocks. Use a fresh basis state $`|\perp\rangle`$ and store independent copies of

```math
|\xi\rangle=(|\perp\rangle-|r\rangle)/\sqrt{2}.
```

Each costs one controlled objective call using a branch flag and the known frame. The reflection $`I-2|\xi\rangle\langle\xi|`$ swaps $`\perp`$ and $`r`$. This serves as the column preparation and is its own inverse. For outer controls, replace $`\xi`$ by $`|1\rangle|\xi\rangle`$ in the reflection. A known relabeling fixes the input convention.

A reflection channel to diamond error $`\delta`$ uses $`O(1/\delta)`$ copies by [Tang, Wright and Zhandry, Lemma 2.9](https://people.eecs.berkeley.edu/~jswright/papers/conjugate.pdf). For example, trace out a fresh program copy after a partial swap of angle $`\pi/m`$. The retained channel has first-order generator $`-i[|\xi\rangle\langle\xi|,\cdot]`$ with dimension-independent diamond remainder $`O(m^{-2})`$. Telescoping $`m`$ repetitions gives error $`O(1/m)`$. Apply the same construction to the controlled projector so relative phases are correct.

For $`q`$ uses of the column primitive, split the error budget over the calls. This uses $`O(q^2/\epsilon)`$ program copies, each on $`O(n)`$ qubits. At fixed $`\epsilon,\beta`$ this simple construction uses a constant number of calls but stores the full response on order $`n`$ qubits. The [compact processor](gates.md#disconnecting-the-objective) encodes weighted markers and runs the old frame once after disconnection. It keeps the constant call count and reaches the optimal $`\Theta(\log(n+1))`$ qubits. The [storage bound](storage.md#one-use) counts only what survives.

Take the identity and a swap of the root and its first marker. They rotate the first split by zero and $`-\beta`$, respectively. Their root-column outputs are separated in trace norm by $`2\sin\beta`$, ruling out zero calls. This construction supplies no persistent quantum memory with unlimited reuse.

With $`q=O(\log(1/\epsilon)/\log\log(1/\epsilon))`$ the projected-column construction gives the stated copy upper bound for small error. Use the live circuit at a constant fraction of the channel tolerance, since an isometry error of $`\delta`$ changes a channel by at most $`2\delta`$ in diamond norm. A different, coherent bank of program states supports [multiple uses](reuse.md).

## A randomized classical program

A clock per angle records the increment $`\phi_j=\beta a_jv_j`$ modulo $`2\pi`$. Prepare independent clock registers on frequencies $`l=0,\ldots,m-1`$ with the sine amplitudes

```math
c_l=\sqrt{\frac{2}{m+1}}\sin\frac{\pi(l+1)}{m+1}.
```

On a joint frequency label prepare the known vector $`\sum_j l_j a_j e_j/(m\sqrt{n})`$, padded with an orthogonal flag to unit norm. The bound follows from $`\sum_j a_j^2=n`$. Overlap against $`O\psi`$ with a zero flag gives a real diagonal block. [Hamiltonian simulation](../references/README.md) for time $`\beta m\sqrt{n}`$ therefore supplies the phase $`\exp(-i\sum_j l_j\phi_j)`$ using $`O(\beta m\sqrt{n}+\log(1/\epsilon))`$ objective calls at channel error $`\epsilon/2`$. Use a constant adjustment to the simulation tolerance for the block-to-channel conversion.

In the ideal circuit each clock is now independent. Measure by the positive-sign Fourier transform on a grid of $`M\ge m+1`$ points and store the resulting angles $`\hat\phi_j`$. For error $`e=\phi_j-\hat\phi_j`$, the distribution is the squared modulus of the phase sum divided by $`M`$. Orthogonality removes every frequency difference except the adjacent one from its first circular moment. There is no alias at $`M\ge m+1`$. The sine recurrence gives

```math
\mathbb{E} e^{ie}=\sum_{l=0}^{m-2}c_lc_{l+1}
=\cos\frac{\pi}{m+1}=:\gamma .
```

Run the old tree with each angle reduced by its estimate. At one depth, the error $`V`$ is a direct sum of rotations $`R(e)`$ and identities. Write $`\Delta=V-I`$ and $`q_0=1-\gamma`$. Then

```math
\|\mathbb{E}\Delta\|\le q_0,\qquad
\|\mathbb{E}\Delta^\dagger\Delta\|,
\|\mathbb{E}\Delta\Delta^\dagger\|\le2q_0.
```

Expanding the averaged channel gives two linear terms with total diamond norm at most $`2q_0`$ and a completely positive quadratic term of norm at most $`2q_0`$ (its adjoint on the identity). Independence across depths allows telescoping, for a total of $`4nq_0`$. Take $`m`$ a sufficiently large multiple of $`\sqrt{n/\epsilon}`$. This proves the averaged upper bound. The record can contain exponentially many clocks and angles in $`n`$. This argument controls the count of objective calls only.

## Lower bound even when the classical record is hidden

Set every old angle to zero. The frame is identity, with $`n`$ markers along the all-left path having incoming weight one. All other incoming weights vanish. Fix an inactive marker $`d`$ and set

```math
\begin{aligned}
v_s&=\frac{\lambda}{\sqrt n}\sum_{j=1}^n s_j|j\rangle+
\sqrt{1-\lambda^2}|d\rangle,\\
w_s&=(|0\rangle-v_s)/\sqrt{2},\\
O_s&=I-2|w_s\rangle\langle w_s|.
\end{aligned}
```

Here $`|j\rangle`$ denotes the corresponding marker and $`s_j\in\{-1,1\}`$. The update rotates the root against each marker by $`-s_j t`$ where $`t=\beta\lambda/\sqrt{n}`$. The root output $`|\psi_s'\rangle`$ has amplitude $`\cos^n t`$ at zero and $`-s_j\sin t\cos^{j-1}t`$ at marker $`j`$. Each real root-to-marker density-matrix entry has sign $`-s_j`$ and magnitude at least $`0.97\beta\lambda/\sqrt{n}`$ by the elementary sine and cosine bounds.

Given an ordinary string $`z`$, let $`\rho_z`$ be the processor's output on the root input, averaging all remaining randomness. This density matrix can be evaluated to arbitrary accuracy at no objective charge. Crucially, the processor has no other information about $`s`$. With $`\sigma_s=|\psi_s'\rangle\langle\psi_s'|`$, the averaged-channel promise gives

```math
\begin{aligned}
\mathbb{E}_z(1-\mathrm{Tr}\,\rho_z\sigma_s)&\le\epsilon,\\
\mathbb{E}_z\|\rho_z-\sigma_s\|_1^2&\le4\epsilon .
\end{aligned}
```

The second inequality uses pure-state trace distance. The squared Euclidean error in one column is bounded by the squared trace norm. Reading signs therefore gives mean bit error at most $`4\epsilon/(0.97\beta\lambda)^2`$. Setting $`\lambda=10\sqrt\epsilon/\beta`$ makes this error fraction at most $`4/(9.7)^2\lt 1/2`$. Flipping one sign changes $`w_s`$ by $`\sqrt{2/n}\lambda`$ in one orthogonal direction. The [overlap bound](lookup.md#progress-under-one-reflection) then forces $`\Omega(n/\lambda)`$ calls, proving the averaged lower bound. The decoding proof would fail for an unknown quantum program, since the builder cannot simply read its classical description.

## A description that is itself reliable

First consider a simple alternative using measurement records. Measure
$`(|0\rangle|0^n\rangle+|1\rangle W^\dagger OW|0^n\rangle)/\sqrt{2}`$ in the joint Hadamard basis. For ancilla bit $`b`$, system bits $`z`$ and marker $`m_j`$, return $`a_j(-1)^{b+z\cdot m_j}`$. Subtracting the two ancilla probabilities isolates the linear interference term. Walsh orthogonality then picks out $`y_j`$. This is the [Hopf QBP record](https://arxiv.org/abs/2610.14177) scaled for the present half-gradient convention.

For each global Hopf parity record the entry estimating $`y_j`$ is $`a_j`$ times a measured sign. Its squared vector norm is $`n`$. From $`M`$ independent records the mean-square Euclidean error is at most $`n/M`$. The [frame derivative bound](records.md#from-angle-error-to-joint-error) controls operator error by Euclidean angle error. The [copy comparison](records.md) also gives the sharp averaged cost when only independent interference states are supplied. With $`M=O(1+\beta^2n/\epsilon^2)`$, Markov's inequality gives a good frame with probability at least $`2/3`$. The recorded bit strings and the old model already form a classical program. The program may decode an individual angle on demand or explicitly synthesize the whole table. Computing those parities and applying the rotations are additional work.

For the sharp lower bound repeat the all-left example with $`\lambda=10\epsilon/\beta`$. On a good description the root output density matrix has trace-norm error at most $`2\epsilon`$. Its signs have error fraction at most $`4/(9.7)^2`$. Even counting every failure as wrong leaves mean bit error below $`1/2`$. The same progress bound gives $`\Omega(\beta n/\epsilon)`$ calls.

## Converting angle accuracy to frame accuracy

The parity-sample upper bound suffices at fixed accuracy. Allowing more coherent processing yields **$`\Theta(\beta n/\epsilon)`$** queries for the reusable classical description at high precision. It uses a feature of the tree that an unweighted Euclidean bound misses.

For any real increment $`d`$, define $`P_*(d)`$ as the largest Euclidean norm of the increments encountered on a root-to-leaf path. Then

```math
\|W(\theta+d)-W(\theta)\|\le 2P_*(d).
```

Indeed the derivative along the segment, multiplied on the right by the current frame adjoint, is $`\sum_j d_j(e_js_j^\dagger-s_je_j^\dagger)`$ using the current columns. It has norm at most $`2\|D_d S^\dagger\|`$ since the $`e_j`$ are orthonormal. For any unit vector $`x`$, bound each $`|\langle s_j,x\rangle|^2`$ by the squared mass of $`x`$ on that subtree. Summing with weights $`d_j^2`$ charges a leaf only along its path. Integrate the derivative bound.

Set $`\delta=\epsilon/(4\beta\sqrt{n})`$. Omit coordinates with $`|a_j|\le\delta`$, setting their estimated $`y_j`$ to zero. On all others apply the one-set **upper construction** of [the weighted readout proof](lookup.md#weights) with $`w_j=|a_j|`$, tolerance $`\delta`$, and the known sign of $`a_j`$ restored afterward. The small-error condition involving the sum of inverse weights was used only for the converse there. The wave packet construction itself needs only $`\delta\le\min_j w_j`$ on the retained set. Since $`\sum_j a_j^2=n`$, its cost is $`O(\sqrt{n}/\delta)=O(\beta n/\epsilon)`$. With high constant probability the path norm of the step error is at most $`\beta\sqrt{n}\delta`$, leaving a factor of two for rounding and implementation. At most $`n/\delta^2`$ coordinates survive the cutoff. The cost of locating them, preparing known clock controls and running the old circuit is additional. A scan of the supplied tree always suffices. For $`n=1`$ the same lower order follows by distinguishing two one-qubit reflections whose angles differ by order $`\epsilon/\beta`$.

The call counts for classical descriptions do not charge for printing, storing or running their code. An old tree supplied as an explicit gate list may itself require work proportional to the number of nodes. See [repeated use](reuse.md) for the change when the processor must serve a sequence of inputs.
