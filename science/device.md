# When do fewer objective calls save gates?

[Science guide](README.md) · [Program model](model.md) · [QBP records](records.md) · [Checks](../verification/verify_device.py)

A query saving matters if the saved calls cost more than the extra processing and storage. Consider a **sealed device** with hidden settings. Both builders may issue arbitrary controlled queries before disconnection. Neither can read the settings, call individual internal gates or keep the device. Count every invocation in full, including inverse calls. Both processors may use a quantum computer.

For the family below, one use of the **full updated frame** has the following worst-case costs at fixed $`0\lt\beta\le1/8`$ and fixed diamond error $`0\lt\epsilon\le\beta^2/10^4`$.

| Resource | Quantum program | Classical file |
|---|---:|---:|
| Controlled calls | $`\Theta(1)`$ | $`\Theta(n)`$ |
| Saved program | $`\Theta(\log(n+1))`$ qubits | $`\Theta(n)`$ bits |
| Logical gates including the device and processor | $`\Theta(n)`$ | $`\Theta(n^2)`$ |

Count one- and two-qubit Clifford+T gates with arbitrary connectivity and clean scratch. The online classical bit operations fit within the same orders. [Storage](storage.md#one-use) excludes the known old model and temporary work. The gate count excludes the physical cost of maintaining the register during the wait.

## A controlled reflection with hidden signs

Take $`n=2^p\ge4`$ physical qubits and all old angles zero, so $`W=I`$. Write $`|0\rangle`$ for the vacuum and $`|j\rangle`$ for a single excitation on qubit $`j`$, in tree order. For hidden $`s_j,\sigma\in\{-1,1\}`$ define

```math
v_s=\frac1{\sqrt n}\sum_{j=1}^n s_j|j\rangle,\qquad
O_{s,\sigma}=\sigma\left[I-(|0\rangle-v_s)(\langle0|-v_s^\dagger)\right].
```

This exchanges the vacuum and $`v_s`$ up to the sign $`\sigma`$. To implement it, first design a preparation fixing the vacuum and mapping $`|1\rangle`$ to $`v_s`$. Use a binary tree of $`n-1`$ balanced splitters and local Z gates. Each splitter applies a Hadamard on the two one-excitation labels and fixes the other two labels. A CNOT maps that pair onto the control-one sector of a controlled Hadamard. Undo the CNOT afterward. Conjugating a controlled Z on the target by $`R_y(\pi/4)`$ in the half-angle convention realizes the controlled Hadamard exactly. The T rotations have cancelling global phases.

Conjugate the swap of the vacuum and $`|1\rangle`$ by this preparation. Only the swap needs the external control. It is a flip of qubit one conditional on all other bits being zero and the enable bit being one. Clean AND work gives linear gate count, and a Z on the enable bit supplies negative $`\sigma`$. The vacuum response has excitation probability on every wire, so even preparing that response requires touching all $`n`$ wires. Each invocation costs $`\Theta(n)`$ gates.

## Three different outputs

Write $`t=\beta/\sqrt n`$, $`c=\cos t`$, $`a=\sin t`$ and $`d_j=\sigma s_j`$. The $`n`$ nonzero derivatives are $`2d_j/\sqrt n`$. An all-zero list eventually meets any fixed per-coordinate tolerance. Nevertheless the ordinary step rotates the vacuum against each marker by $`-d_j t`$ in order, giving

```math
\begin{aligned}
\psi'&=c^n|0\rangle-a\sum_j d_j c^{j-1}|j\rangle,\\
A&=c^n,\qquad B=\frac{a}{\sqrt n}\sum_j c^{j-1},\\
F_{\rm old}&=0,\qquad F_{\rm new}=\sigma[1-(A+\sigma B)^2]\le-1.8\beta .
\end{aligned}
```

Indeed $`1-\beta^2/2\le A\le1`$ and $`\beta(1-\beta^2)\le B\le\beta`$ by the sine and cosine bounds. Thus $`A+B\ge1+\beta-\beta^2/2-\beta^3`$ and $`0\le A-B\le1-\beta+\beta^3`$, which prove the claim for both signs. Trace-norm error $`\epsilon`$ can cost at most $`\epsilon`$ in score.

1. **Submit any state with low score.** One controlled call and a branch phase prepare $`(|0\rangle-\sigma v_s)/\sqrt2`$, erasing the branch by excitation parity. This eigenstate scores $`-1`$. An independent evaluator measures the objective after submission, with no feedback. One measurement gives a binary sample. Estimating the mean requires repetitions. Merely predicting the number $`F_{\rm new}`$ is easier still for a classical file, since one controlled test on a two-excitation label reveals $`\sigma`$.
2. **Deliver the prescribed root state.** Start with $`(|0\rangle+\sigma v_s)/\sqrt2`$ from one call. Set the amplitudes for flag outcome zero to $`c^n/\sqrt2`$ on the vacuum and $`-\sqrt n\,a c^{j-1}/\sqrt2`$ on marker $`j`$. The successful component is exactly $`\psi'/2`$. One [amplitude amplification](../references/README.md#tools-used-in-the-proofs) iteration takes amplitude $`1/2`$ to one. The preparation, its inverse and the preparation again use **three calls** with ideal known rotations. Synthesis can reach any fixed positive tolerance. The state can be saved before the cutoff.
3. **Run on an arbitrary future input.** A root state alone gives no such guarantee. The [processor below](#one-arbitrary-future-input) uses a constant number of calls in $`n`$. Its accuracy dependence can make that constant large.

## What a classical file must remember

Restrict to $`\sigma=1`$ and uniform independent signs. Purify any adaptive builder making at most $`q`$ controlled calls, retaining every work register and recording the file $`f`$ coherently. Matrix entries of the objective have degree at most two in the signs. Known gates preserve this bound on the degree added per query. Reducing $`s_j^2=1`$ and applying Parseval gives

```math
\Phi_s=\sum_{|T|\le2q}\chi_T(s)v_T,\quad
\chi_T(s)=\prod_{j\in T}s_j,\qquad \sum_T\|v_T\|^2=1 .
```

For any real unit-ball vector $`b(f)`$, let $`B_j`$ multiply the file basis by $`b_j(f)`$. Then $`\sum_j B_j^2\le I`$. Orthogonality leaves pairs differing by one index, so

```math
\begin{aligned}
\mathbb E_{s,f}\,s\cdot b(f)
&=2\mathrm{Re}\sum_{T,j\notin T}\langle v_{T\cup\{j\}}|B_j|v_T\rangle\\
&\le2\left(\sum_U |U|\|v_U\|^2\right)^{1/2}
\left(\sum_{T,j}\|B_jv_T\|^2\right)^{1/2}\le2\sqrt{2q}.
\end{aligned}
```

**Score alone.** Let $`\rho_f`$ be the submitted state conditional on the file. Set $`b_j=-2\,\mathrm{Re}\langle j|\rho_f|0\rangle`$. Positivity gives $`\|b\|^2\le4\rho_{00}(1-\rho_{00})\le1`$. Since $`\rho_{00}+\langle v_s|\rho_f|v_s\rangle\le1`$, the negative expected score conditional on $`s,f`$ is at most $`s\cdot b/\sqrt n`$. Providing an expected decrease $`\gamma\gt0`$ for every objective requires $`q\ge\gamma^2 n/8`$. This proves the linear call lower bound even for a weaker task. The one-call optimum above illustrates a [general limitation for one reflection](score.md). The [phase test](feedback.md) changes the loss to isolate what a newly chosen probe can reveal.

**Faithful root.** Every ideal root-to-marker coherence has magnitude $`a c^{n+j-1}\ge0.97\beta/\sqrt n`$. The [column decoding argument](records.md#a-file-must-reveal-many-signs) gives mean bit error $`p_e\le2\epsilon/(0.97\beta)^2`$. Using the decoded signs divided by $`\sqrt n`$ as $`b`$ gives $`q\ge(1-2p_e)^2 n/8`$.

**A finite comparison.** The chance of decoding *all* signs is at least $`1-np_e`$. The vectors $`\Phi_s`$ span at most $`R=\sum_{i=0}^{\min(2q,n)}\binom ni`$ dimensions. Any measurement decoding a uniform sign string succeeds with probability at most $`R/2^n`$, since each state is bounded by the projector onto that span and the decoding effects sum to identity. At $`n=32`$, $`\beta=1/8`$ and $`\epsilon=\beta^2/10^4`$, success must be at least $`0.993198`$. With eleven calls it is at most $`0.989970`$. Thus **at least twelve calls** are needed with a classical file, while three suffice with a quantum state. This compares root preparation only. The ideal score is about $`-0.24710`$ for either branch sign.

## One arbitrary future input

Set $`y_j=d_j/\sqrt n`$. The ordered rotations act as identity outside the vacuum and markers. On this subspace their product is

```math
\begin{aligned}
U_{00}&=c^n,& U_{j0}&=-\sqrt n\,a\,c^{j-1}y_j,\\
U_{0l}&=\sqrt n\,a\,c^{n-l}y_l,& D_{jl}&=\mathbf1_{j\gt l}c^{j-l-1},\\
U_{jl}&=c\,\mathbf1_{j=l}-na^2 D_{jl}y_j y_l .
\end{aligned}
```

Indeed input marker $`l`$ first feeds the root at visit $`l`$, then passes through $`j-l-1`$ root attenuations before reaching a later marker $`j`$.

### A compact quantum program

Save $`m`$ copies of $`\chi=(|\perp\rangle+\sum_j y_j|j\rangle)/\sqrt2`$ in compact labels. Each uses one controlled call. On these registers take the column

```math
V_j=\frac1m\sum_{r=1}^m(|\perp\rangle\langle j|)_r,\qquad
v_j=y_j/2,\quad \Delta=V-v\otimes I .
```

A uniform selection of a copy, a swap with a fresh reference, acceptance of a marker in the fresh register and reversal of selection give $`V`$ as a block of a unitary. No outcome is measured. It is a contraction. With $`J`$ appending $`\chi^{\otimes m}`$, the [single-copy calculation](precision.md#direct-program-for-a-real-objective) gives $`J^\dagger\Delta J=0`$ and $`\|\Delta J\|,\|\Delta^\dagger J\|\le1/\sqrt m`$. Here the average is unscaled, with no symmetric projection required.

Replace the outgoing $`y_j`$ by $`2V_j`$, the incoming $`y_l`$ by $`2V_l^\dagger`$ and the product by $`4V_l^\dagger V_j`$. In the last term produce $`j`$ while retaining $`l`$, apply the diagonal mask $`D_{jl}`$ on the pair and then contract $`l`$. This order matters on a shared copy. With the identity and two diagonal corrections the sum of combination weights is at most

```math
1+(1-c^n)+(1-c)+4\sqrt n\,a+4na^2\le1+4\beta+5\beta^2\lt2 .
```

Pad with cancelling terms to weight two. Denote the normalized block by $`A`$, its ideal value by $`A_0=U\otimes I/2`$ and their difference by $`E`$. For the quadratic block, write $`T(X,Y)_{jl}=D_{jl}Y_l^\dagger X_j`$. The factorization above gives $`\|T(X,Y)\|\le\|X\|\|Y\|`$. Telescope as $`T(\Delta,V)+T(v,\Delta)`$ and analogously in reverse for its adjoint. Only $`T(\Delta,\Delta)`$ survives compression of the difference by $`J`$. Thus

```math
\max(\|EJ\|,\|E^\dagger J\|)\le b/\sqrt m,\quad
b=2\beta+4\beta^2,\qquad \|J^\dagger E J\|\le 2\beta^2/m .
```

One [oblivious amplification](compiler.md#precision-and-its-converse) iteration gives $`3A-4AA^\dagger A`$. Reflect only on clean auxiliary flags, keeping the program in the signal space. The three terms from the cubic each have two ideal factors of norm $`1/2`$. Including the $`3A`$ term, the linear terms after projection cost at most $`6\|J^\dagger E J\|`$. The nonlinear remainder in $`AA^\dagger A`$ equals

```math
EE^\dagger A_0+A_0 E^\dagger E+EA^\dagger E .
```

Its compression costs at most $`2b^2/m`$. Hence the projected error is at most $`(12\beta^2+8b^2)/m\le62\beta^2/m`$. As in the [Kraus estimate](precision.md#summing-the-products-and-reusing-the-program), the projected term and all other outputs each cost at most twice this error. The diamond error is therefore at most $`248\beta^2/m`$ before synthesis. At the 32-qubit parameters above, reserving half the tolerance for synthesis gives a **sufficient** $`4{,}960{,}000`$ copies. This conservative bound gives no practical crossover.

### Counting the other gates

**Routing.** Compute the parity and the XOR of the zero-based indices of occupied qubits. A binary tree computes all subtree parities. XOR the right-child parities at each depth to get one index bit, then uncompute the tree. For odd parity decode the candidate index down a binary tree to a single excitation, otherwise decode the vacuum. XOR that word off the input and clean the decoding scratch. The residual is zero exactly on the vacuum and single excitations. Run the compact operation only on zero residual, clear the test and reverse the encoding, recomputing the index from the possibly changed word. Every other basis state is restored coherently. Each pass uses $`O(n)`$ gates. The same encoding compresses each program copy before storage.

**Quantum work.** The number of copies and block operations is fixed in $`n`$. Selection and swaps of compact labels, comparisons and subtraction use $`O_{\beta,\epsilon}(\log n)`$ gates. To approximate $`c^r`$ for $`0\le r\le n`$, keep a fixed number of high bits of $`r/n`$, since $`-n\log c=O(\beta^2)`$. Approximate the corresponding flag rotations to fixed operator error, refining the mesh as needed by uniform continuity. Only a constant number of such rotations and selection weights need synthesis. Reversible Boolean logic is exact. This gives $`O_{\beta,\epsilon}(n)`$ gates in all. Opposite branch signs yield distinct root outputs separated by $`4c^n\sqrt{1-c^{2n}}`$ in trace norm, greater than $`2\epsilon`$, so at least one invocation is necessary.

**Classical file.** Take $`M`$ independent [parity records](records.md#a-classical-file-from-independent-measurements) and estimate each sign $`d_j`$ by majority. Its sample mean has magnitude of expectation $`1/\sqrt n`$ and variance at most $`1/M`$. The expected fraction of wrong signs is at most $`n/M`$. The [first derivative bound](records.md#from-angle-error-to-joint-error) and Jensen give diamond error at most $`4\beta\sqrt{n/M}`$. Take $`M=O_{\beta,\epsilon}(n)`$ for half the tolerance. Here each marker is one bit, so forming the records and balanced addition trees costs $`O(nM)`$ bit operations. Store only the $`n`$ signs. Each of the $`n`$ rotations conditioned on all other bits being zero uses $`O(n)`$ gates, including [polylogarithmic synthesis](../references/README.md#tools-used-in-the-proofs) at operator error $`O(\epsilon/n)`$ with a sufficiently small prefactor. The device lower bound already forces $`\Omega(n^2)`$ gates.

## Applying the comparison elsewhere

For a construction making $`m`$ interference records and running the old frame once more at execution, charge $`m(D+2F)+F+P+R`$ in common units. Here $`D`$ prices the controlled device, $`F`$ prices a frame or inverse at working accuracy, $`P`$ covers all remaining processing beyond the displayed traversals and $`R`$ prices storage. If this is below a proved classical lower bound $`q_{\rm c}D`$, a saving follows. A general classical strategy need not traverse the frame twice per query. Failing this sufficient test is inconclusive.

If the objective can be exported and rebuilt by the receiver, both sides may need zero calls to the original device. A dense known frame may dominate both costs. The [delayed one-bit test](validation.md) illustrates how even the choice of final output changes the comparison.
