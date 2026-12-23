# What does one update add to the old frame?

[Model](model.md) · [Compiler](compiler.md) · [Initialization bounds](initialization.md) · [Checks](../verification/README.md)

After disconnection the processor applies a correction on a short list of markers, then runs the known old frame $`W`$ **once**. The builder has already made all objective calls. Even if $`W`$ is expensive, we can price the correction separately.

## One use at fixed accuracy

Take the signed real tree, a phase-calibrated controlled real reflection, fixed $`0\lt\beta=2\eta\le1/8`$ and fixed positive error. Put $`N=2^n`$ and $`d(p)=2^{C\sqrt{\log_2\log_2(p+4)}}`$ for a sufficiently large absolute constant $`C`$. A traversal means $`W`$ or its actual inverse at a sufficiently small **fixed** tolerance. Write $`q`$ for the controlled objective calls at a given stage. In each construction $`q=O_{\beta,\epsilon}(1)`$. The first two rows form a single protocol.

| Stage | Calls | Traversals |
|---|---:|---:|
| [Build the program](#disconnecting-the-objective) | $`q`$ | $`2q`$ |
| Run it later | 0 | 1 |
| Live, compact | $`q`$ | $`2q+1`$ |
| [Live, one or two helpers](grouped.md#explicit-call-budgets) at $`1/64`$ | $`q`$ | $`2q+1`$ |
| [Live, no initialized helpers](initialization.md#no-initialized-helpers-at-error-164) at $`1/64`$ | $`q`$ | $`q+1`$ |

The [two compact live budgets](#two-live-call-budgets) give upper bounds of 6 and 18 calls. At $`1/64`$, zero, one and two initialized helpers give respective caps of 71,540, 616 and 360 controlled calls. The [general tradeoff](grouped.md) gives the same gate bounds at fixed parameters. At $`\beta=1/8`$ and error $`1/64`$, [six calls require at least two initialized helpers](initialization.md#six-calls-and-one-clean-helper) in the worst case, or at least three if every call uses a separate control bit outside the port.

The builder uses $`n+O(\log n)`$ initialized qubits. Only $`O(\log n)`$ program qubits need to survive and the processor uses $`O(\log n)`$ extra helpers. The compact live circuit uses $`\log_2 n+O(1)`$ initialized helpers. At $`\epsilon\le\beta^2/10^4`$ the [saved size](storage.md#one-use) and the [initialized workspace](initialization.md) are tight in order, including the logarithmic excess over $`n`$ in the builder.

**Gate theorem.** Count elementary Cliffords $`G`$, T and inverse T gates $`T`$, native T layers $`D_T`$ and borrowed qubits $`b`$. For each row, set $`r_0=\lceil\log_2(n+1)\rceil`$. The following bounds hold simultaneously.

| Resource | Correction alone | With [frames](../references/README.md#tools-used-in-the-proofs) |
|---|---:|---:|
| $`T`$ | $`O(n)`$ | $`O(\sqrt N)`$ |
| $`G+T`$ | $`O(n^2/\log_2(n+2))`$ | $`O(N/n)`$ |
| $`D_T`$ | $`O(d(r_0))`$ | $`O(d(n))`$ |
| $`b`$ | $`O(n)`$ | $`O(\sqrt N)`$ |

The zero-helper row counts the borrowed control and all internal work, with approximate joint return. Its final traversal uses the [real-frame reduction](#real-traversals-without-initialized-helpers) below. The correction includes all work outside full frame traversals and objective calls. The direct construction takes $`O(n^2)`$ gates before [Clifford resynthesis](#summing-the-costs). Add the physical gates and depth of every controlled objective call and account for its workspace. The [sealed device](device.md) gives a separate end-to-end gate separation. General query savings alone imply no such separation. Even $`O=I`$ leaves the full task of compiling $`W`$.

Use measurement-free Clifford+T with arbitrary connectivity. Classical preprocessing of certified old data is unrestricted. No free memory lookup is assumed. Borrowed inputs are arbitrary, possibly entangled with a reference, and must be returned jointly within the error budget. Live error is operator norm on the clean inclusion, including literal phase. Detached error is the unhalved diamond norm after averaging private outcomes. Constants may be large. These gate bounds concern one use, with no claim of uniformity as precision or reuse increases.

## A correction on few markers

Write $`x=|0^n\rangle`$, $`v_j=\langle m_j|W^\dagger OW|x\rangle`$, $`y_j=a_jv_j`$. At each depth $`\sum_j a_j^2=1`$. For fixed $`0\lt\tau\lt1`$ choose a separating threshold in $`(\tau/2,\tau)`$ and retain nodes above it in $`|a_j|`$. Search rational candidates with interval certificates in parallel to avoid deciding equality. There are at most $`4/\tau^2`$ retained nodes per depth. Their ancestors are retained because absolute amplitudes never increase down a path.

Zero the other increments. Their Euclidean norm is at most $`\beta\tau`$ since $`\|v\|_2\le1`$. The [frame derivative bound](records.md#from-angle-error-to-joint-error) charges at most $`\beta\tau`$ operator error. For the truncated update $`W_J`$, move each increment back through its old prefix. In tree order, $`W^\dagger W_J`$ rotates the planes spanned by $`|m_j\rangle`$ and $`c_j=W^\dagger s_j`$, the old left anchor pulled back through its prefix. Each $`c_j`$ uses only $`x`$ and strict ancestor markers, by reversing that prefix. The correction therefore fixes the entire complement of the root and retained markers.

### Short reversible addresses

Suppose there are at most $`K`$ retained nodes per depth. Choose the least $`r`$ with $`2^r\gt K(1+Kn)`$, taking $`K\ge1`$. Thus $`r=\log_2 n+O(1)`$. For $`n\le r`$ keep the original labels. Otherwise construct a binary linear address in tree order. Start with the first $`r`$ columns equal to the identity. The root and markers introduced through these levels are distinguished.

At the next level each new marker equals its left anchor XOR the new unit bit. The anchors are distinct and each is the root or an earlier retained marker. The new addresses are therefore distinct from one another for **any** common new column. Forbid the XOR of each anchor address with each old address. At most $`K(1+Kn)`$ choices are forbidden. This proves the induction.

Replace the first $`r`$ bits by this address, keeping the remainder. The identity prefix makes this a reversible CNOT operation. XOR the prescribed remainder for the address into the remaining bits, filling unused rows arbitrarily. This one word lookup sends selected labels to remainder zero. The root has address zero. Unused addresses in that sector receive the identity correction.

## One port for the full computation

Flag the zero remainder. On that sector swap the short address into $`r`$ initialized wires, making the original $`n`$ wires a blank port. Outside it skip the correction coherently. In the compact coordinates the [transfer formula](compiler.md#a-formula-for-all-changed-rotations) for the correction has first term $`I`$, endpoints $`G_0^\dagger,G_0`$ and connector $`T_0`$, with

```math
\begin{aligned}
B_0&=D_y [c_j]_j^\dagger,\qquad
G_0=\begin{bmatrix} B_0\\ P\end{bmatrix},\\
T_0&=\begin{bmatrix} R & B_0 P^\dagger\\0&0\end{bmatrix},\\
R_{jk}&=\mathbf1_{d_k\lt d_j}y_j y_k\langle c_j,c_k\rangle .
\end{aligned}
```

Here $`P`$ selects retained marker addresses, padding the other rows with zero. This is the original formula multiplied on the left by $`W^\dagger`$ and restricted to the active coordinates.

A column preparation $`Y`$ applies $`W^\dagger OW`$ to the blank port, computes the short address and accepts valid markers with signed amplitude $`a_j`$. Its accepted column is $`y`$. Every accepted component has zero remainder. One call suffices. The following operations specify unitary blocks by their zero-work projections.

- For $`B_0`$, prepare $`Y`$, undo the preparation of $`c_j`$ on the data controlled by the port address $`j`$, then exchange the low port with the data. Project the port and flags onto zero. For $`B_0^\dagger`$ take the adjoint of this block. For $`D_y`$, XOR data into the prepared low port and project.
- For $`R`$, prepare $`Y`$ and apply a scalar acceptance rotation with amplitude $`\mathbf1_{d_k\lt d_j}\langle c_j,c_k\rangle`$ on the port and data labels $`j,k`$. Exchange them and project the old label against $`Y`$ using $`Y^\dagger`$ with a **fresh** zero acceptance flag. Keep the forward flag untouched and test both. This uses two calls.
- Guard a nonzero high port in a fresh flag before each exchange. For each factor, record failed projection in another fresh bit that later forward factors leave untouched. Thus a final clean projection selects exactly the product even when the port is reused. Reverse the actual circuit for its adjoint.

At fixed degree only constantly many flags and branch bits are needed. Every column or adjoint has a common $`W^\dagger OW`$ between known operations. Apply the two traversals unconditionally and control the objective in each slot. They cancel on disabled branches. Flag tests for amplification act on logical work, excluding the active-sector flag and temporary synthesis scratch. Restore the layout, erase the sector flag, invert the addressing permutation and apply $`W`$.

## Two live call budgets

The [degree count](compiler.md#one-call-per-degree) gives at most $`3D`$ calls. For explicit errors use the real path $`V(t)=W(\theta+t h)`$ with retained increments $`h`$ and $`b_0=\|h\|_2\le\beta`$. For every prefix and real $`t`$,

```math
\|V^{(k)}(t)\|\le k!\,b_0^k.
```

At order zero use unitarity. Assume the result through order $`k`$ for all prefixes. In the [generator](records.md#from-angle-error-to-joint-error) $`K=V^\dagger V'`$, the derivatives of each $`c_j`$ come from a prefix adjoint. The disjoint lower rows and skew symmetry give

```math
\|K^{(i)}\|^2\le\sum_j h_j^2\|c_j^{(i)}\|^2
\le (i!)^2 b_0^{2i+2}.
```

Differentiate $`V'=VK`$ another $`k`$ times. Each of the $`k+1`$ Leibniz terms, with its binomial coefficient, costs at most $`k!\,b_0^{k+1}`$. This closes the induction. Taylor's integral remainder bounds the error $`\delta`$ of the degree-$`D`$ compact polynomial $`M`$ against the exact correction $`U`$ by $`\beta^{D+1}`$.

For $`\delta\le0.002`$ write $`M=VB`$ in polar form with $`B`$ positive and put $`E=M-U`$. Then $`U^\dagger E-E^\dagger V=(U^\dagger V-I)(B+I)`$, giving $`\|V-U\|\le2\delta/(2-\delta)`$. The amplified block is $`Vf(B)`$ for $`f(s)=(3s-s^3)/2`$. Since $`2(1-f(s))=(s-1)^2(s+2)`$, the squared error including leakage is

```math
\begin{aligned}
&\|2I-U^\dagger Vf(B)-f(B)V^\dagger U\|\\
&\quad\le\|V-U\|^2+2\|I-f(B)\|\le (2.01\delta)^2 .
\end{aligned}
```

Add the cutoff error $`\beta\tau`$ and the total synthesis allowance $`\sigma`$, including zero tests and all traversals. These are upper bounds, with no optimality claim for the constants.

| Live budget | Error $`1/64`$ | Error $`\epsilon=\beta^2/10^4`$ |
|---|---:|---:|
| Degree | 2 | 6 |
| Cutoff $`\tau`$ | $`1/16`$ | $`\epsilon/(6\beta)`$ |
| Synthesis $`\sigma`$ | $`1/512`$ | $`\epsilon/6`$ |
| Calls | 6 | 18 |
| Traversals | 13 | 37 |

The first error is at most $`2.01/512+1/128+1/512\lt1/64`$. The second is at most $`2.01\beta^7+\epsilon/3\lt\epsilon`$. Smaller fixed errors use larger fixed degrees.

## Disconnecting the objective

We now build the short program without a fresh $`n`$-qubit port for each copy. Use the same retained markers. A single controlled column call in a preparation $`A`$ gives accepted amplitudes $`1/\sqrt2`$ on a reference and $`-y/2`$ on markers. Start with amplitudes $`1/\sqrt2,-1/2,1/2`$ for reference, column and dummy. The dummy always fails. Clear branch labels on success using the distinct addresses and move the accepted label to a short register, leaving the port blank. The bad probability $`b=(2-\|y\|^2)/4`$ lies between $`1/4`$ and $`1/2`$.

**Recover the port.** Mark the bad branch with a separate bit. On that branch undo a preparation of the normalized bad direction. For this preparation start at $`A_0=A`$ and use [Grover's fixed-point recursion](../references/README.md#tools-used-in-the-proofs)

```math
A_{i+1}=A_i S_{\rm zero}A_i^\dagger S_{\rm bad} A_i .
```

Each phase gate multiplies its indicated subspace by $`\omega=e^{i\pi/3}`$. If the probability outside the bad direction is $`f`$, its amplitude is multiplied by $`1+(\omega-1)((1-f)\omega+f)=-(\omega-1)^2f`$. The bad direction is preserved up to phase. After $`i`$ recursions the inverse therefore returns that direction to blank within $`\sqrt2(3/4)^{3^i/2}`$ in vector norm, up to phase. The zero test excludes the separate bit, previous copies, borrowed wires and compiler scratch. A conditional phase can use a controlled determinant-one rotation on a clean bit.

The resulting ideal short copy has form

```math
|\chi\rangle=|\perp\rangle/\sqrt2
-\tfrac12\sum_j y_j|j\rangle
+e^{i\phi}\sqrt b\,|\mathrm{junk}\rangle .
```

The junk has a distinct label, including the separate bit. Its unknown phase is immaterial. Each approximate copy takes $`1+3^i`$ calls. Reuse the port, comparing each step on ideal prefixes with blank port. The marker part of $`(I-2|\chi\rangle\langle\chi|)|\perp\rangle`$ is $`y/\sqrt2`$. Use this projected column instead of $`Y`$ on a short port with $`\beta'=\sqrt2\beta`$. Each degree is homogeneous in the product of step and column, so the desired polynomial and its Taylor error are unchanged. The weight estimate still permits padding to two since $`2(e^{\beta'}-1)\lt1/2`$.

**Use the copies.** Take $`m+1`$ a power of two. Prepare a uniform selector for the identity and the $`m`$ swaps of the query with one copy, perform the selected operation and undo selector preparation. Call this unitary $`V`$. Its zero-selector block is the average of these swaps. Conjugate a zero-selector sign by $`V`$, controlling just the sign when required. Parallel to $`\chi`$ this gives the exact minus sign. For a perpendicular input the average has norm $`1/\sqrt{m+1}`$ by orthogonal placement. Thus the joint error including copies and selector is at most $`2/\sqrt{m+1}`$, also with a reference. This implements the [bank estimate](reuse.md#quantum-upper-bound-from-a-program-that-nearly-returns) without a sum over all permutations.

Choose the cutoff and degree for the internal vector tolerance first, then $`m`$ for the fixed number of reflection uses, then $`i`$ for all $`m`$ copies. Allocate the remaining error to gates. All choices are constant in $`n`$. Telescope on ideal prefixes with the copies unchanged. Tracing out private work gives at most twice the vector error in the channel norm. This proves the detached row without a claim of small numerical constants.

## Paying for controls and lookups

Use [Hopf Frame Compilation, Theorems 2 and 3](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/f733acaaebdb1f8968840838a3d8835879bd0c33/manuscript/PUBLICATION_SCOPE.md) with its [fixed-precision transfer](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/f733acaaebdb1f8968840838a3d8835879bd0c33/research/depth/QUERY_DEPTH_FRAME_TRANSFER.md). Each known frame is compiled to its allocated fixed error with one reusable helper. A zero-angle prefix selects suffix frames, including identity branches. The preparation of $`c_j`$ and the pairwise acceptance rotations each act on at most $`2r+O(1)`$ bits. Their T-count and borrowed width are $`O(n)`$ and depth is $`O(d(r))`$. Known operations on a constant number of flags cost a constant at fixed precision. Preserve conditional phases, for example by implementing a phase together with its conjugate on the unused level of a clean helper.

An exact XOR lookup with $`M`$ rows of $`s`$ bits and $`B=\Theta(n)`$ borrowed wires needs no initialized work. Its costs are

```math
\begin{aligned}
T&=O(\sqrt{Ms}+Ms/B),\qquad G=O(Ms),\\
D_T&=O(d(\log_2 M)+Ms/B^2).
\end{aligned}
```

All tables here have $`Ms=O(n^2)`$. An enable adds an address bit. For a controlled linear change $`h\gets h\oplus Lz`$, borrow a word $`u`$ of the size of $`h`$. Toggle $`h`$ by the enabled $`u`$, XOR $`Lz`$ into $`u`$, repeat the toggle and undo the XOR. Only the toggles use T gates. Shared-control Toffolis on disjoint pairs have constant T-depth. Conjugate targets by Hadamards and use

```math
\begin{aligned}
4cuv={}&c+u+v-(c\oplus u)-(c\oplus v)\\
       &-(u\oplus v)+(c\oplus u\oplus v).
\end{aligned}
```

For each parity type the forms are linearly independent across pairs, except repeated $`c`$ which combines into one phase. Change basis by CNOTs, phase in parallel and undo. This also implements controlled register swaps by surrounding a Toffoli batch with CNOTs.

### Testing a long zero register

Allocate fixed error $`2\mu`$ per test. Split the tested register into seed bits $`s`$ and remaining bits $`z`$. The seed is part of the input. Take $`M=\Theta_\mu(n)`$ a power of two, with $`\log_2 M`$ seed bits. Use direct lookup for shorter registers. Choose masks $`h_s`$ with

```math
\left|M^{-1}\sum_s (-1)^{h_s\cdot z}\right|\le\mu
\quad(z\ne0).
```

For independent uniform masks a union bound on the sign sums gives failure probability at most $`2^{|z|+1}\exp(-M\mu^2/2)`$, where $`|z|`$ is the register length. Choose $`M`$ large enough and search classically. Sandwich this sign diagonal between Hadamards on all seed bits to obtain $`V_z`$. To implement the diagonal, phase by the parity of the bitwise product of $`z`$ and a borrowed word, XOR $`h_s`$ into the word, repeat the parity phase and undo lookup. The dependence on the borrowed word cancels exactly.

Record $`s=0`$ in a clean flag, apply $`V_z`$, flip the target if the flag is set and the current seed is zero, then undo $`V_z`$ and the flag computation. For $`z=0`$ this is exact. Otherwise with $`P_0=|0\rangle\langle0|`$ on the seed, $`\|P_0V_zP_0\|\le\mu`$. The unwanted flip changes the vector by at most $`2\mu`$ including leakage. This holds on arbitrary superpositions by orthogonality of the $`z`$ sectors. Finish the uncomputation before using the target.

### Tests with no clean flag

Use the same seed and masks. Let $`P`$ test seed zero and the required short address or control pattern. Let $`Q=V_z^\dagger P V_z`$. Control X on a separate borrowed bit $`h`$ by $`P`$, giving $`A`$. Control a CNOT from $`h`$ to the desired target by $`Q`$, giving $`B`$. The target and $`h`$ are outside both tests. For $`z=0`$ the tests agree and $`ABAB`$ flips the target exactly on $`P`$. Otherwise $`\|PQ\|\le\mu`$, so

```math
\begin{aligned}
\|ABAB-I\|&=\|AB-BA\|\\
&\le 4(\|PQ\|+\|QP\|)\le8\mu .
\end{aligned}
```

Expand each gate as identity plus a projector times a gate difference. Replacing the CNOT by Z on $`h`$ gives a selective minus sign. The bounds hold on the entire space. Predicates including the extra control fit $`2\log_2 n+O(1)`$ bits. Two selected flips with opposite half-angle rotations give a selected real rotation by $`XR(t)X=R(-t)`$.

### Real traversals without initialized helpers

A one-helper compiler at any fixed precision suffices to compile a **real frame without initialized helpers** with the same asymptotic budgets at square-root borrowed width. Here $`\|\widehat W-W\otimes I_b\|_{\rm op}\le\eta`$ permits approximate joint return. The [exact factorization requirement](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/f733acaaebdb1f8968840838a3d8835879bd0c33/manuscript/PUBLICATION_SCOPE.md#complete-frames-without-initialized-helpers) is stronger.

**Conjugating a supported operation.** Write $`J_0`$ for insertion of a zero on a designated bit. If $`\|U J_0-J_0 V\|\le\nu`$, a unitary $`S`$ acting only on that sector satisfies

```math
\|U S U^\dagger-\overline V S\overline V^\dagger\|\le4\nu ,
\qquad \overline V J_0=J_0 V .
```

Indeed $`S-I=J_0(S_0-I)J_0^\dagger`$ and $`\|S_0-I\|\le2`$. This works for arbitrary inputs to the designated bit. Use the actual inverse each time. The same reasoning applies with the designated bit flipped.

**Removing many layers at once.** With $`m`$ layers left after an unchanged prefix of length $`n-m`$, put $`c=\lceil\log_2(m+1)\rceil`$, $`t=m-c-1`$. If $`t\gt0`$, take the final $`c+1`$ data bits as a clock and a bit $`h`$. The next $`t`$ layers act only when all these bits are zero. On the remaining $`n-c-1`$ bits let their matrices be $`G_1,\ldots,G_t`$ in time order, including the prefix dependence.

Cycle $`2^c-1`$ clock words starting at zero, leaving one fixed. Multiplication by a primitive element of $`\mathbb F_{2^c}`$ cycles the nonzero words. Translate by a nonzero word before and after to include zero. This affine permutation $`A`$ is Clifford. Borrow a word $`w`$ and let $`F`$ swap clock and word on $`h=0`$. Then $`S=F A_w F A_w^\dagger`$ acts there as $`A\otimes A^\dagger`$ and elsewhere as identity. The extra inverse on $`w`$ cancels below. The shared-control swaps have constant T-depth.

Index the orbit from $`j=0`$. Form two known frames on **all but** $`h`$, ordering the clock first and setting all clock and inherited prefix angles to zero. Their conditional subtrees are

```math
\begin{aligned}
V_j&=G_{\min(j,t)}\cdots G_1,\\
R_j&=\begin{cases}G_j^{1/2}&1\le j\le t,\\I&\text{otherwise}.\end{cases}
\end{aligned}
```

Use $`V_0=I`$, both identities at the fixed word, and half of each prescribed angle for the square root. Let $`D`$ negate states at $`h=0`$ and $`1\le j\le t`$ when data bit $`n-m+j`$ is one (one-based). This exact Boolean sign costs two lookup calls around Z on a borrowed bit, followed by Z again.

On $`h=0`$ the blocks of $`C=VSV^\dagger S^\dagger`$ are $`V_j V_{j-1}^\dagger`$ with cyclic predecessor. They are $`V_t^\dagger`$ at zero, $`G_j`$ for $`1\le j\le t`$, identity otherwise. Meanwhile $`RDR^\dagger D`$ supplies precisely those $`G_j`$ away from zero, since the sign reverses each active rotation. Hence

```math
C^\dagger RDR^\dagger D
```

applies $`G_t\cdots G_1`$ only at the all-zero suffix, as required. Both conjugations use the one-helper compiler with $`h`$ itself, costing at most $`8\nu`$ full-space error together. No clock input is promised. The [finite checks](../verification/verify_clock.py) include arbitrary unitary completions on the other sector.

**Finishing the tree.** Do this twice starting at $`m=n`$, replacing $`m`$ by $`c+1`$ each time and stopping early if $`t\le0`$. Only $`O(\log\log(n+4))`$ layers remain. Fix $`L\ge6`$ with $`2^{-L}\le\eta`$ and use $`\nu=2^{-L}/64`$. For a layer with $`j`$ trailing bits, approximate its angles within one grid spacing modulo $`2\pi`$ to $`k=L+j+6`$ binary digits of a turn. Implement each digit by a rotation selected on the prefix digit and zero suffix. For a selected flip, XOR the prefix digit into a borrowed bit, flip the target if that bit is one and the suffix zero, then repeat both operations. The unknown bit cancels. Both tests use exact lookup. Synthesize each unconditional half rotation to $`2^{-L-j}/(32k)`$ by [fixed-set synthesis](../references/README.md#tools-used-in-the-proofs). Total error is at most

```math
16\nu+\sum_{j\ge0}\left(2\pi\,2^{-L-j-6}+2^{-L-j}/16\right)\lt\eta .
```

Per digit, T-count and borrowed width are $`O(\sqrt{N/2^j}+2^{j/2}+\mathrm{poly}(k))`$. The counts sum to $`O_L(\sqrt N)`$ by geometric decay. The Clifford sum before resynthesis is $`O_L(N)`$. The extra polynomial in $`\log\log(n+4)`$ multiplying $`d(n)`$ is absorbed by increasing its absolute exponent constant. Apply the same construction on the short address at its own width. The reduction needs only the one-helper frame theorem, exact lookup and elementary gate synthesis.

### Summing the costs

At fixed accuracy the number of traversals and correction primitives is bounded independently of $`n`$. For the compact circuits telescope on ideal prefixes with the designated clean scratch, excluding it from its own predicates. For the grouped circuits use the full-space bounds above. For each zero-helper traversal resynthesize its full word at width and T-count $`O(\sqrt N)`$. Within each segment between full frames and objective calls the active width $`w`$ and T-count $`t`$ are both $`O(n)`$. Apply [exact Clifford resynthesis](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/f733acaaebdb1f8968840838a3d8835879bd0c33/research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md) separately to each segment. It gives $`O((w^2+wt)/\log_2(w+2))`$ Cliffords without increasing T-depth, T-count or width. Unused frame workspace stays idle. This proves the stated bounds without resynthesizing across a device call.
