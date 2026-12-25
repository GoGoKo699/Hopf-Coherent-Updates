# How many qubits must start clean?

[Gate counts](gates.md) · [Saved memory](storage.md) · [Model](model.md)

A live circuit can use the input register as its query port once it has moved the active data into a short register. A builder that disconnects before the input arrives has to supply a port itself.

Take the [real one-step problem](model.md) at fixed $`0\lt\beta=2\eta\le1/8`$. Use a measurement-free circuit with $`q`$ calibrated objective calls, arbitrary intervening unitaries independent of the objective and any number of borrowed wires. Count all initialized wires supplied, with no free resets, fresh purity or correlated side channel. In a live circuit exclude the input. In a detached build include the initialized part of the query port.

**Live tradeoff.** Write $`a`$ for the initialized helpers. For $`\beta^2\le\epsilon\le\beta/4`$ and sufficiently large $`n`$ depending on the step and tolerance, the [worst-case number of calls](grouped.md) is

```math
\Theta\!\left(\max\left\{1,\frac{\beta^2}{2^a\epsilon^2}\right\}\right).
```

The implicit constants are absolute. The lower bound comes from many possible single-marker rotations. The upper bound groups their incoming vectors and uses the initialized space for batch labels. The [ordered signal](#an-ordered-signal-in-the-live-update) gives a finite obstruction at smaller errors.

**Sharp live threshold.** With the call cap allowed to depend on the fixed step and error, the [infimum error without initialized helpers](threshold.md) is $`\epsilon_*(\beta)`$. It is approximately $`0.004965727624`$ at $`\beta=1/8`$. A stronger middle marker sharpens the ordered signal. [Comparing selected pairs](order.md) attains every strictly larger tolerance with zero initialization. At any fixed positive error below the threshold, bounded calls require $`\log_2 n-O(1)`$ helpers.

**Fixed positive error below the threshold.** The [optimal live call count](live-law.md) starts at order $`\log^2 n`$ with zero initialization. It falls to order $`\log n`$ at $`\log_2\log_2 n+O(1)`$ helpers and stays there until $`2^a`$ reaches order $`n/\log n`$. The [short-address construction](live-construction.md#when-an-address-fits-next-to-the-port) then gives order $`n/2^a`$ down to a constant.

**At equality.** The [two-input bound](endpoint.md) forces $`q2^a=\Omega_\beta(\log\log n)`$. The [matching call count](endpoint-tradeoff.md) is $`\Theta_\beta(\max\{1,(\log\log n)/2^a\})`$ uniformly in $`a`$. Two special cases illustrate the resource costs.

| Constraint | Necessary at equality | Sufficient at equality |
|---|---|---|
| Bounded calls | $`\log_2\log_2\log_2 n-O_{\beta,q}(1)`$ initialized helpers | [One reusable register](endpoint-helpers.md) with $`\log_2\log_2\log_2 n+O_\beta(1)`$ initialized helpers |
| Zero initialized helpers | $`\Omega_\beta(\log\log n)`$ calls | [Geometric groups and a prefix comparison](endpoint-rate.md) with $`O_\beta(\log\log n)`$ calls |

Both rows are sharp on general signed trees. The first lower bound applies for every fixed positive call cap $`q`$, and the upper bound holds for every $`q\ge Q_\beta`$ for a sufficiently large constant $`Q_\beta`$. On the [all-zero old tree](endpoint-chain.md), zero initialization and bounded calls suffice. The [separate construction below threshold](borrowed-scaling.md) reaches $`\beta^2/4`$ with $`O_\beta(\log^2(n+1))`$ calls and only $`\log_2\log_2(n+1)+O_\beta(1)`$ borrowed qubits. All these query bounds allow unrestricted known gates.

## Live call budgets

At live operator error $`1/64`$ and $`0\lt\beta\le1/8`$, the following are **sufficient** budgets. Each construction uses the same [asymptotic gate counts and T-depth](gates.md#one-use-at-fixed-accuracy) with borrowed workspace. The constants can be large.

| Initialized helpers beyond the input | Upper bound on controlled calls |
|---|---:|
| [Zero](#no-initialized-helpers-at-error-164) | 71,540 |
| [One](grouped.md#explicit-call-budgets) | 616 |
| [Two](grouped.md#explicit-call-budgets) | 360 |
| [A compact register](gates.md#two-live-call-budgets) of $`\log_2 n+O(1)`$ qubits | 6 |

## Smaller errors and disconnection

For bounded $`q`$ let $`u=\log_2 n`$. Fix $`0\lt\epsilon\le\beta^2/10^4`$, in live operator norm or detached diamond norm as appropriate.

| Task | Sufficient | Necessary |
|---|---:|---:|
| Live, small error | $`u+O(1)`$ | $`u-O(1)`$ |
| Build, small error | $`n+O(u)`$ | $`n+u-O(1)`$ |

Only $`O(\log n)`$ program qubits survive disconnection in the [construction](gates.md#disconnecting-the-objective). The builder lower bound concerns all pure inputs supplied during the build. It makes no assertion about peak width with free resets. The two upper bounds for small error are proved in the [gate theorem](gates.md).

## Six calls and one clean helper

At $`\beta=1/8`$ and live operator error $`1/64`$, **six calls and one initialized helper cannot be combined**. A family that works for all trees at arbitrarily large $`n`$ with fixed budgets of $`q`$ calls and $`a`$ initialized helpers must satisfy

```math
q\,2^a\ge16.
```

This holds even with unrestricted gates and borrowed workspace. A bare call applies the reflection unconditionally. More generally a call can apply $`O`$ on an $`n`$-qubit port when any known projector on the other wires is enabled, acting as identity otherwise. Known routing can change at each slot. The following necessary bounds distinguish how the device is controlled.

| Calls allowed | Calls with one helper | Helpers with six calls |
|---|---:|---:|
| Arbitrary enabling projectors | At least 8 | At least 2 |
| Bare or controlled by one separate wire | At least 9 | At least 2 |
| Every call controlled by one separate wire | At least 16 | At least 3 |

These are lower bounds. Whether two helpers suffice for six calls when bare calls are allowed remains open here.

### A tree with many possible updates

Write $`B=2^b`$ for the dimension of the borrowed register. The inclusion $`J`$ appends $`a`$ initialized zeros to arbitrary joint data and borrowed inputs. For a given tree the circuit and its controls are fixed. Only the reflection supplied at the query slots varies. With $`W'_O`$ the [updated frame](model.md#the-update), require

```math
\sup_O\|U_OJ-J(W'_O\otimes I_B)\|_{\rm op}\le\epsilon .
```

Choose $`1\le h\lt n`$, $`m=2^h`$, $`L=n-h`$. Set the first $`h`$ levels to $`\pi/4`$ and all others to zero. For each $`h`$-bit prefix $`i`$ and $`1\le\ell\le L`$ put

```math
\begin{aligned}
 y_i&=|i0^L\rangle,\qquad c_i=W^\dagger y_i,\\
 z_{i\ell}&=|i0^{\ell-1}10^{L-\ell}\rangle .
\end{aligned}
```

The old frame acts only among the $`y_i`$, with $`\psi=m^{-1/2}\sum_i y_i`$. Each $`z=z_{i\ell}`$ is a fresh right marker on a chain with left anchor $`y_i`$ and incoming amplitude $`1/\sqrt m`$. For $`s=\pm1`$ take

```math
O_{s,z}=I-(\psi-sz)(\psi-sz)^\dagger .
```

It sends $`\psi`$ to $`sz`$ and $`W^\dagger z=z`$. Exactly one split changes. Since all lower levels were identities, the full target is $`W'_{s,z}=R_{y_i,z}(-s\beta/\sqrt m)W`$, with the [usual rotation](model.md#the-old-model) on that ordered pair.

### What the calls miss

Run the circuit with identity queries for analysis. Denote the unitary before slot $`t`$ by $`V_t`$ and the final unitary by $`V`$. Let $`E_t`$ embed the enabled side space of rank $`r_t`$ into the $`2^aB`$ dimensions outside the port. Define isometries and a normalized rank sum by

```math
\begin{aligned}
 X_t&=V_t^\dagger(\psi\otimes E_t),\\
 Z_{t,z}&=V_t^\dagger(z\otimes E_t),\\
 \rho&=\sum_t r_t/B\le q2^a .
\end{aligned}
```

Assume $`\rho\lt m`$. Write $`C_i v=J(c_i\otimes v)`$. Within the direct sum of their ranges take the subspace $`K`$ orthogonal to every column of every $`X_t`$. Its projector $`P`$ has rank $`k\ge(m-\rho)B`$. Borrowing more wires multiplies both the input dimension and the per-call rank bound by $`B`$.

Averaging the diagonal of $`P`$ gives a basis vector $`w=C_i e_j`$ with $`p=\langle w,Pw\rangle\ge k/(mB)`$. Then $`u=Pw/\sqrt p`$ has $`\|C_i^\dagger u\|\ge\sqrt p`$. For this $`i`$, orthogonality over $`\ell`$ at each slot gives some $`z=z_{i\ell}`$ with $`\sum_t\|Z_{t,z}^\dagger u\|^2\le q/L`$.

Since $`X_t^\dagger u=0`$, restoring one query at the reference prefix costs $`\sqrt2\|Z_{t,z}^\dagger u\|`$ for either sign. Telescoping with actual suffixes bounds $`\|(U_{s,z}-V)u\|`$ by $`q\sqrt{2/L}`$. The two ideal outputs on $`u`$ have half-distance $`\sin(\beta/\sqrt m)\|C_i^\dagger u\|`$. Thus

```math
\epsilon\ge
\sin(\beta/\sqrt m)\sqrt{1-\rho/m}
-q\sqrt{2/L}.
```

Take $`m=32`$, $`\beta=1/8`$ and let $`L`$ grow. Any uniform upper bound on $`\rho`$ at error $`1/64`$ must be at least

```math
32\left(1-\frac{(1/64)^2}{\sin^2(\sqrt2/64)}\right)\gt15.
```

Indeed $`\sin x\ge x-x^3/6`$ reduces the strict inequality to $`17(1-1/12288)^2\gt16`$. The integer $`q2^a`$ must therefore be at least 16. The normalized rank itself need not be integral.

### Counting physical controls

On this same tree the full objective class also contains a reflection $`O`$ swapping $`\psi`$ and the old root tangent $`W|m_{\rm root}\rangle`$, and its negative $`-O`$. These change only the root split, in opposite directions. The relative ideal unitary contains a rotation by $`2\beta`$. Its skew-Hermitian part has norm $`\sin(2\beta)`$.

A bare call contributes a global minus sign when the objective is negated. With at most one controlled slot, $`U_O^\dagger U_{-O}`$ is therefore a signed identity or a signed unitary conjugate of the control reflection $`I-2E_tE_t^\dagger`$ on the side wires. Its compression by $`J`$ is Hermitian. The two isometry guarantees put this compression within $`2\epsilon`$ of the relative target, impossible since $`\sin(1/4)\gt 2/64`$.

Hence at least two slots need control. Each physical control bit outside the port halves the enabled rank. With $`c`$ such slots and the rest bare, $`\rho=(q-c/2)2^a\le(q-1)2^a`$. If all calls are controlled then $`\rho=q2^{a-1}`$. Applying the same cutoff proves the table.

### A finite bound from the signed output

One can replace the loss $`q\sqrt{2/L}`$ above by

```math
\frac{q+\sqrt2\,q^2}{L}\sqrt{\rho/m}.
```

For example, at $`m=32`$ this already excludes six calls with one helper for $`n\ge19{,}005`$ even with arbitrary enables. This [sufficient threshold](../verification/verify_live_calls.py) need not be sharp.

Let $`R`$ project onto the combined column span of the $`X_t`$, with rank $`d\le\rho B`$. Put $`F=I-2R`$, $`H_i=PC_i`$ and $`Y_z v=V^\dagger J(z\otimes v)`$. Thus $`\sum_i\|H_i\|_{\rm F}^2=k`$. Fix $`z=z_{i\ell}`$ and abbreviate $`Z_t=Z_{t,z}`$. In reference coordinates the actual calls and suffixes are

```math
\begin{aligned}
 Q_t^s&=I-(X_t-sZ_t)(X_t-sZ_t)^\dagger,\\
 S_t^s&=Q_q^s\cdots Q_{t+1}^s,\\
 A_s&=V^\dagger U_{s,z}=Q_q^s\cdots Q_1^s .
\end{aligned}
```

Since $`X_t^\dagger H_i=0`$, telescoping each product from identity prefixes gives

```math
\begin{aligned}
 Y_z^\dagger(A_+-A_-)H_i/2
 &=\sum_t M_{t,z}Z_t^\dagger H_i,\\
 2M_{t,z}&=Y_z^\dagger\big[S_t^+(X_t-Z_t)\\
 &\qquad+S_t^-(X_t+Z_t)\big].
\end{aligned}
```

Conjugating by $`F`$ nearly flips the sign. The isometries $`D=(X_t+Z_t)/\sqrt2`$ and $`G=-F(X_t-Z_t)/\sqrt2`$ differ by $`\sqrt2 RZ_t`$. The Frobenius distance between their range projectors equals $`\sqrt2\|(I-GG^\dagger)D\|_{\rm F}\le\sqrt2\|D-G\|_{\rm F}`$. Thus $`\|Q_t^--FQ_t^+F\|_{\rm F}\le4\|RZ_t\|_{\rm F}`$. Telescope this estimate over the suffix. Substituting $`FS_t^+F`$ for $`S_t^-`$, use $`F(X_t+Z_t)=-(X_t-Z_t)-2RZ_t`$ and $`\|X_t\pm Z_t\|_{\rm op}=\sqrt2`$ to get

```math
\begin{aligned}
 \|M_{t,z}\|_{\rm F}
 &\le\sqrt2\|RY_z\|_{\rm F}+\|RZ_t\|_{\rm F}\\
 &\quad+2\sqrt2\sum_{j\gt t}\|RZ_j\|_{\rm F}.
\end{aligned}
```

Sum the traces of the signed blocks over all $`i,\ell`$. The ranges of $`Y_z`$ are orthogonal over $`z`$, as are those of $`Z_{j,z}`$ for fixed $`j`$. Each family therefore has total squared Frobenius norm at most $`d`$ after projection by $`R`$. Summing over $`\ell`$ first for each $`i`$ gives $`\sum_{i,\ell}\|Z_{t,z}^\dagger H_i\|_{\rm F}^2\le k`$. Cauchy–Schwarz and the triangle inequality in the square sum over $`z`$ bound the absolute summed trace by

```math
\begin{aligned}
 &\sqrt{dk}\sum_{t=1}^q[1+\sqrt2+2\sqrt2(q-t)]\\
 &\qquad=(q+\sqrt2\,q^2)\sqrt{dk}.
\end{aligned}
```

The ideal signed block is $`-\sin(\beta/\sqrt m)C_i^\dagger PC_i`$ and its summed trace is $`-Lk\sin(\beta/\sqrt m)`$. The columns of $`H_i`$ lie in the initialized subspace. The trace error per marker is at most $`\epsilon\sqrt B\|H_i\|_{\rm F}`$ by trace Cauchy–Schwarz with the isometry $`Y_z`$, hence at most $`\epsilon L\sqrt{mBk}`$ in total. Divide by $`L\sqrt{mBk}`$ and use $`k\ge(m-\rho)B`$, $`d\le\rho B`$ to obtain the stated improvement.

## An ordered signal in the live update

Set every old angle to zero. The $`n`$ active markers are the single excitations on the root path in tree order. Let $`x=|0^n\rangle`$. Take an interval of $`M`$ consecutive markers, $`M`$ even. Choose independent uniform signs $`\sigma_j`$ and let $`\lambda_j`$ equal $`+1`$ on the first half and $`-1`$ on the second. Put

```math
\begin{aligned}
v&=M^{-1/2}\sum_j\sigma_j|m_j\rangle,\\
p&=M^{-1/2}\sum_j\lambda_j\sigma_j|m_j\rangle,\\
O_v&=I-(x-v)(x-v)^\dagger .
\end{aligned}
```

This reflection exchanges $`x`$ and $`v`$. Any rotation in their plane fixes $`p`$. The prescribed frame $`U`$ instead rotates $`x`$ against each marker in order by $`-\sigma_j t`$ with $`t=\beta/\sqrt M`$. Put $`c=\cos t`$. The selected marker block has diagonal $`c`$, zeros above it and entries $`-\sigma_j\sigma_k\sin^2 t\,c^{j-k-1}`$ for $`j\gt k`$. Contributions within the two halves cancel in $`\langle v,Up\rangle`$. Crossing from the earlier half to the later one gives

```math
\begin{aligned}
|\langle v,Up\rangle|
&=\frac{\sin^2 t}{M}\left(\sum_{j=0}^{M/2-1}c^j\right)^2\\
&\ge\gamma_\beta=\frac{\beta^2}{4}(1-\beta^2/8)^2 .
\end{aligned}
```

Use $`\sin t/t\ge1-t^2/6`$ and the mean of $`c^j\ge1-jt^2/2`$ over the displayed range. This second-order effect is the signal that forces more workspace.

### Averaging the identity prefixes

Let $`a`$ be the number of clean helpers and $`L=\lfloor\log_2 n\rfloor-a\gt0`$. We show

```math
\gamma_\beta-\epsilon
\le \frac{\sqrt3+2\sqrt2\,q}{\sqrt L}.
```

Take $`b`$ borrowed qubits maximally mixed, purified against an untouched reference. Let $`\xi`$ include those registers and the initialized zeros. Replace all calls by identities. At any resulting pre-query prefix $`V`$, or at the output, identify the port with the data position by known routing. Define side vectors $`b_{ij}=(\langle i|V|j\rangle)\xi`$. Unitarity gives

```math
\sum_i\|b_{ij}\|^2=1,\qquad
\sum_j\|b_{ij}\|^2\le2^a.
```

For the row bound trace against the side density, bounded by $`I/2^b`$ on $`2^{a+b}`$ dimensions.

Partition the first $`2^{\lfloor\log_2 n\rfloor}`$ markers by repeated halving. Choose a level uniformly from $`0,\ldots,L-1`$, then an interval uniformly there, then its signs. Thus $`\mathbb E(1/M)\lt2^{-a}/L`$. Define $`z=(\langle x|V|p\rangle)\xi`$ and $`w=(\langle v|V|p\rangle)\xi`$.

- The root term $`z`$ has conditional second moment at most $`2^a/M`$ by the row bound.
- In $`w`$ the off-diagonal terms have mean zero and second moment at most $`2/M`$. Pair transposed indices, then use sign orthogonality and the column bound.
- The diagonal part is half the difference between child averages of $`b_{ii}`$. Its squared norm equals the increase in mean squared norm from the parent to the two children. These increases telescope over levels to at most one, giving at most $`1/L`$ on average.

Hence $`\mathbb E\|z\|^2\le1/L`$ and $`\mathbb E\|w\|^2\le3/L`$. Reversing every sign changes $`z`$ to $`-z`$ and fixes $`w`$, so $`\mathbb E\|z-w\|^2\le4/L`$. Restore the calls by telescoping with identity prefixes and actual suffixes. Each change costs at most $`\sqrt2\|z-w\|`$, even with an enable, since $`\|x-v\|=\sqrt2`$. The identity output contributes at most $`\sqrt{3/L}`$ in mean projected norm. Compare with the ideal amplitude minus the promised error. This proves the inequality. At any fixed $`\epsilon\lt\gamma_\beta`$, bounded $`q`$ forces $`a\ge\log_2 n-O(1)`$, and bounded $`a`$ forces $`q=\Omega(\sqrt{\log n})`$.

The [middle-marker input](threshold.md#a-hard-input-with-a-middle-marker) extends the asymptotic obstruction to every fixed $`\epsilon\lt\epsilon_*`$. The inequality above retains explicit finite constants.

## The builder before disconnection

Use the same reflection on **all** $`n`$ markers with uniform signs $`s_i`$. Write $`v_s=n^{-1/2}\sum_i s_i|m_i\rangle`$ and $`U_s`$ for the updated frame. With $`a`$ initialized and $`b`$ maximally mixed borrowed qubits there is no data input. Keep discarded wires inert. Immediately before discard all output densities $`\rho_s`$ satisfy, for a common projector $`\Pi`$,

```math
\begin{aligned}
\rho_s&\le2^{-b}\Pi,\\
\mathrm{rank}\,\Pi&\le 2^b+q(n+1)2^{a+b-n}.
\end{aligned}
```

Unitarity fixes the largest eigenvalue at $`2^{-b}`$. The identity circuit occupies dimension $`2^b`$. Telescope now with **identity suffixes**. Each changed query has range in the root and $`n`$ markers tensored with the other wires. Its image under the fixed suffix adds at most $`(n+1)2^{a+b-n}`$ dimensions. Controls only reduce the bound. The query port requires $`a+b\ge n`$ when used.

Use the unnormalized test vector $`w_s=n^{-1}\sum_{i\ne j}s_i s_j|i,j\rangle`$. Its mean outer product has norm $`2/n^2`$ because the two orders of each unordered pair form a separate all-ones block divided by $`n^2`$. Removing the diagonal eliminates a larger eigenvalue. For any fixed decoding channel $`\Phi`$ including the builder's discard,

```math
\mathbb E_s\langle w_s,\Phi(\rho_s)w_s\rangle
\le \frac{2}{n^2}\left[1+q(n+1)2^{a-n}\right].
```

Apply positivity to the common bound and take the trace. Independent public coins may be kept as a classical label and the domination applied block by block. The decoder below uses the averaged program. It never assumes success for each seed.

### Extracting two signed outputs

Purify the known processor to a unitary $`A`$ and the input program and fresh work to $`p_s`$. The [pure-target dilation bound](precision-lower.md#reversing-a-known-processor) gives an environment state $`e_s`$ independent of the data. On any input, $`A`$ with $`p_s`$ implements $`U_s`$ with $`e_s`$ to vector error $`\sqrt\epsilon`$, and $`A^\dagger`$ with $`e_s`$ implements $`U_s^\dagger`$ with $`p_s`$ to the same error. Purifying references remain untouched. This is a mathematical decoder acting on the program after disconnection.

Let $`t=\beta/\sqrt n`$, $`c=\cos t`$, $`\alpha=\arccos(c^n)`$. Both $`U_s x`$ and $`U_s^\dagger x`$ have root amplitude $`c^n`$. Their marker entries are respectively $`-s_i\sin t\,c^{i-1}`$ and $`s_i\sin t\,c^{n-i}`$. Comparing smallest and largest weights gives absolute overlap at least $`c^n\ge1-\beta^2/2`$ of each normalized marker direction with $`v_s`$. Also $`\alpha\ge\beta/\sqrt2`$ since $`c^n\le e^{-\beta^2/2}\le1-\beta^2/4`$.

Choose the odd integer $`l`$ nearest $`\pi/(2\alpha)`$. With $`Z=I-2xx^\dagger`$ on data apply

```math
B=(AZA^\dagger Z)^{(l-1)/2} A
```

to the root. Park this output. Apply $`B^\dagger`$ to a fresh root with the same environment. Ideally the two marker amplitudes have magnitude $`\sin(l\alpha)\ge\cos\alpha`$. Indeed $`U_s ZU_s^\dagger Z`$ rotates the root and forward marker plane by $`2\alpha`$, and the inverse construction gives the other direction. Alternating the dilation bounds gives total vector error $`2l\sqrt\epsilon\lt0.047`$ for $`\epsilon\le\beta^2/10^4`$.

The ideal product has overlap magnitude at least $`(1-\beta^2/2)^4`$ with $`v_s^{\otimes2}`$. Dropping repeated indices costs $`1/\sqrt n`$. At $`n\ge16`$ the test probability is at least

```math
[(1-\beta^2/2)^4-1/\sqrt n-0.047]^2\gt0.4.
```

Comparison with the dimension estimate forces $`a\ge n+\log_2 n-\log_2 q-O(1)`$. Only the logarithmic order of the excess is claimed sharp.

<a id="one-helper-at-error-164"></a>

## No initialized helpers at error 1/64

At this tolerance we can omit the ordered effect. Even the control used to read the objective can start in an arbitrary state. The [real-frame reduction](gates.md#real-traversals-without-initialized-helpers) removes the last initialized helper while preserving both counts and T-depth. All borrowed work returns within the joint operator error.

Let $`x`$ be the root, $`H=W^\dagger OW`$, $`r_j=\langle m_j|Hx\rangle`$ and $`v_j=a_jc_j`$ with $`c_j=W^\dagger s_j`$ in the old frame. Set

```math
A=\sum_j r_j|m_j\rangle v_j^\dagger,\qquad K_0=A-A^\dagger .
```

Along $`V(t)=W(\theta-t\beta y)`$ the [generator](records.md#from-angle-error-to-joint-error) $`K=V^\dagger V'`$ starts at $`-\beta K_0`$ and $`\|\dot K\|\le\beta^2/\sqrt2`$. Differentiate $`V(t)e^{(1-t)K(0)}`$ and integrate. Thus $`\|V(1)-We^{-\beta K_0}\|\le\beta^2/(2\sqrt2)`$.

### Group markers with similar incoming vectors

If $`\Pi_j`$ projects onto descendant leaves, $`v_j=W^\dagger\Pi_j Wx`$ since those leaves receive exactly $`a_j`$ times the propagated anchor. For ancestor $`k`$ of $`j`$, nesting gives $`\|v_j-v_k\|^2=p_k-p_j`$ with $`p_j=a_j^2`$.

Choose a width $`0\lt w\lt1`$ avoiding equality of $`p_j`$ to any positive multiple of $`w`$. For the explicit cap take $`w\in(1/257,1/256)`$. Search rational candidates in parallel with interval certificates. Label by $`\lfloor p_j/w\rfloor`$, discard zero labels and join adjacent equal positive labels. Child labels sum to at most the parent label. Each component is a chain, and only its bottom can have children of smaller positive label. After contraction a subtree of label $`l`$ has at most $`2l-1`$ groups by induction, using strict decrease for a single child. For the explicit cap the root label is 256, so $`m\le511`$ groups remain.

Replace each $`v_j`$ by the vector at its group top $`k`$, and by zero for discarded rows. Write $`\widetilde A,\widetilde K_0`$ for the results. The row errors are at most $`|r_j|\sqrt w`$ and remain strictly lower triangular in marker order. By the skew norm bound,

```math
\|\widetilde K_0-K_0\|\le\|\widetilde A-A\|_{\rm F}
\le\sqrt w .
```

### Four conjugates per group

For one group let $`P`$ project onto its markers, $`X=xx^\dagger`$, $`D=I-2P`$, $`Z=I-2X`$. Then

```math
\begin{aligned}
4B&=H-DHD-ZHZ+DZHZD,\\
B&=PHX+XHP.
\end{aligned}
```

The unit vector $`u=v_k/\sqrt{p_k}`$ is orthogonal to the group and $`\langle x,u\rangle=\sqrt{p_k}`$. The Householder reflection $`Q`$ normal to $`x+u`$ sends $`x`$ to $`-u`$ and fixes the group. Borrow a bit with Pauli $`Z_h`$. In its sector $`z=\pm1`$ replace $`H`$ throughout the four conjugates by $`zH`$ and use $`F_z=I+(iz-1)P`$. Both sectors give the **same** generator,

```math
\begin{aligned}
F_z(zB)F_z^\dagger&=i(PHX-XHP),\\
i\widetilde K_g&=-\sqrt{p_k}\, QF_z(zB)F_z^\dagger Q .
\end{aligned}
```

Implement $`F_z`$ simultaneously as the product $`X_hY_h=iZ_h`$ selected on $`P`$. A selected Y is a selected X conjugated by S. Use [flag-free tests](gates.md#tests-with-no-clean-flag) on the [short addresses](gates.md#short-reversible-addresses) of the root and positive-label markers. These include every ancestor needed for $`u`$. Conjugate a full root sign by a short zero-helper real frame preparing the normalized $`x+u`$ to implement $`Q`$. Undo the address map for original-basis operations.

For each exponential use $`W`$, then $`e^{itO\otimes Z_h}`$, then $`W^\dagger`$, with the indicated conjugations and signed time. Between two Hadamards on $`h`$ a controlled $`O`$ gives $`T=O_+\otimes I+O_-\otimes X_h`$ for spectral projectors $`O_\pm`$. Thus

```math
T(I\otimes e^{itZ_h})T=e^{itO\otimes Z_h}.
```

There are two calls and one traversal pair. The single-qubit rotation has determinant one. The ideal group simulation is analyzed on both sectors in operator norm, so superpositions and reference entanglement are covered. Approximate primitives are charged separately.

### A conservative query cap

Use five slices of length $`t=\beta/5`$ for $`e^{-\beta\widetilde K_0}`$. Apply group half steps in forward then reverse order. For skew generators $`A,B`$ with norms $`a,b`$, the symmetric split $`S=e^{tA/2}e^{tB}e^{tA/2}`$ has error at most $`t^3(a^2 b/6+ab^2/3)`$. To see this, conjugate $`S'S^\dagger-A-B`$ by $`e^{-tA/2}`$ to get

```math
B-e^{-tA/2}Be^{tA/2}+(e^{tB}Ae^{-tB}-A)/2 .
```

Linear terms cancel. Double commutators bound the remainders by $`t^2(a^2b/2+ab^2)`$. Integrate and telescope successive splits.

The group norms have sum of squares at most one by restriction of $`r`$ to disjoint groups. Each tail sum has norm at most one by the disjoint lower rows. Splitting groups from their tails therefore costs at most $`t^3(1/6+\sqrt m/3)`$ per slice. Within each half step split the four conjugates symmetrically. At $`a=1/4`$ and successive $`b=3/4,2/4,1/4`$ the three cubic coefficients sum to $`17/192`$. Two half steps per group add $`t^3\,17m/768`$. The combined coefficient is below 20.

Summing the frozen generator, grouping, splitting and total synthesis errors, including the final $`W`$, gives

```math
\begin{gathered}
\frac{1}{128\sqrt2}+\frac1{128}
+\frac{20}{512\cdot25}+\frac1{2048}\\
\lt 0.015388\lt 1/64 .
\end{gathered}
```

Each half step uses seven exponentials after combining its middle pair. This gives at most $`5\cdot511\cdot2\cdot7\cdot2=71{,}540`$ calls. Finer grouping and more slices suffice for every fixed tolerance above $`\beta^2/(2\sqrt2)`$. The [sharp construction](threshold.md#from-one-chain-to-the-full-tree) keeps the order during grouping and corrects selected pairs. It lowers the sufficient error to every $`\epsilon\gt\epsilon_*`$ in the query model without giving a comparable explicit call cap or gate estimate.
