# Can the score force a gradient step?

[Science guide](README.md) · [Phase test](feedback.md) · [Tree checks](../verification/verify_local_tree.py) · [Query checks](../verification/verify_local_access.py)

An unrestricted learner can win the [phase test](feedback.md#the-phase-test) with a specially chosen input. Here the device accepts **fresh probes from a local change of the model**. The learner chooses every angle and may adapt coherently. The verifier still scores only the final state.

The vacuum path gives a constant call count. The balanced tree gives exact necessity at a higher cost. Each example starts with one call that reveals a pattern of $`m`$ signs. Counts below are **additional** calls.

| Tree | What the score forces |
|---|---|
| [Vacuum path](#eleven-calls-on-the-vacuum-path) | Ten calls cannot reach 94%. Eleven using one ordinary step exceed 94.24%. Matching that strategy requires a setting within 0.57% of the step length from the ordinary step. |
| [Balanced prefix](#a-balanced-tree-forces-the-exact-step) | At the optimum before perfect success, the first fresh probe must be the exact ordinary step. A fixed improvement above the initial ceiling costs order $`m^2`$ calls. |

**What does feedback buy?** On the vacuum path, eleven parallel probes already clear 94%. Raising the target to **94.2%** separates two strategies. Eleven calls in two batches suffice with one coherent control between them. [Classically chosen fresh batches](#what-does-coherent-control-buy) need twelve. At the eleven-call budget, a [randomly selected probe](#how-often-must-the-learner-approach-the-step) is likely to be close to the ordinary step.

The restriction matters. With arbitrary input states one further call wins perfectly in both examples. Even with local probes, a circuit can generate the winning angles directly. The score can force the **physical setting** without identifying how a learner computed it.

## The experiment

Take four orthonormal real kets $`x,A,B,v`$ with $`x`$ the old root. Put

```math
p=(A+B)/\sqrt2,\qquad q=(A-B)/\sqrt2 .
```

The real reflection $`O_\tau`$ swaps $`x\leftrightarrow p`$ and $`q\leftrightarrow\tau v`$, fixing the orthogonal complement. The bit $`\tau\in\{-1,1\}`$ is hidden. A known reflection $`Z`$ negates $`A`$ and fixes $`x,B,v`$.

**Test.** After disconnection submit any state $`\rho`$. The verifier applies identity or $`Z`$ with equal probability and measures $`O_\tau`$ once. Minus wins in the first case and plus in the second. This separate verifier call gives no feedback. Count every trial and maximize the worst-case win probability. As in the phase test, only couplings across the phase sectors survive. With $`X(f,g)=fg^\dagger+gf^\dagger`$,

```math
H_\tau=\frac{O_\tau-ZO_\tau Z}{2}
=X\left(A,\frac{x+\tau v}{\sqrt2}\right),\qquad
P_\tau(\rho)=\frac{1-\operatorname{Tr}(H_\tau\rho)}2 .
```

**Initialization.** Both examples use $`m=2^d`$ signs $`s_i=(-1)^{w\cdot(i-1)}`$ with a hidden $`d`$-bit word $`w`$ and binary dot product. In $`p`$, each index has amplitude $`s_i/\sqrt m`$ times the same two-label superposition. Relabel the index and apply a Walsh transform to learn $`w`$ exactly. Give this word away in the lower bounds. Even unlimited initial responses $`O_\tau x=p`$ and $`-ZO_\tau Zx=q`$ contain no $`\tau`$. Averaging $`H_\tau`$ over the bit gives the ceiling $`P_0=(1+1/\sqrt2)/2`$, attained by $`(x-A)/\sqrt2`$.

**Local access.** Each call uses a new state prepared from the old model. Earlier outputs can guide the settings but cannot be fed back as data. Let $`\psi_h`$ be the root of the [real tree](model.md#the-old-model) after adding the real vector $`h`$ to the original angles. The calibrated forward call, with phases as written, is

```math
|h\rangle|\mathrm{blank}\rangle
\longmapsto |h\rangle O_\tau\psi_h,\qquad
\|h\|_2\le R,\quad \langle A,\psi_h\rangle\le0 .
```

Every setting is measured from the same starting angles. The radius is the length of one [ordinary step](model.md#the-update) $`h_*=-\nabla\langle H_\tau\rangle/16`$ at initialization. All coordinates may move. The second condition requires nonincreasing training loss since $`\|\psi_h-x\|\le R\le1/(8\sqrt2)`$ implies $`\langle x+\tau v,\psi_h\rangle\gt0`$. The condition is independent of the hidden bit. It selects descent over the opposite sign. In these examples reversing the step preserves its information about the bit.

Allow arbitrary finite superpositions of orthogonal setting labels, quantum memory, adaptive processing and controlled skips with the enable flag preserved. Each call uses a fresh blank. There is no inverse preparation. All known operations are ideal. These query bounds give no gate or T-depth bound.

**Unrestricted comparison.** Send $`(x+q)/\sqrt2`$. The two responses $`(p+\tau v)/\sqrt2`$ are orthogonal. Read the bit and submit $`(A-(x+\tau v)/\sqrt2)/\sqrt2`$, a minus eigenvector of $`H_\tau`$. In particular, supplying the inverse of the full unitary $`O_\tau W`$ on arbitrary data also permits this shortcut, by applying the known old frame $`W`$ afterward.

## Adaptive probes

Only the plane of $`q,v`$ carries the sign. Define

```math
t(h)^2=|\langle q,\psi_h\rangle|^2+|\langle v,\psi_h\rangle|^2,
\qquad u=\max_h t(h).
```

The permitted set is compact. Purify all processing, using the same circuit for both bit values. Just before call $`j`$ write the two states as $`E_j+\tau D_j`$, so $`E_j,D_j`$ are the half-sum and half-difference. Their squared norms sum to one. They need not be orthogonal. Initially $`D_1=0`$.

Write the response isometry as $`U+\tau V`$. Within each enabled label the two ranges are orthogonal because $`V`$ maps into the sign plane and $`U`$ into its complement. Different labels remain orthogonal. Including identity on spectators and zero signal on skipped calls gives

```math
U^\dagger V=0,\qquad V^\dagger V=C=\operatorname{diag}_h(t(h)^2),
\qquad U^\dagger U=I-C .
```

Let $`r_j`$ be the squared norm of the half-difference after this call. Intervening isometries preserve it. Thus $`r_0=0`$ and

```math
\begin{aligned}
r_j&=\|UD_j+VE_j\|^2\\
&=r_{j-1}+\langle E_j,CE_j\rangle-\langle D_j,CD_j\rangle\\
&\le r_{j-1}+u^2(1-r_{j-1}),\\
r_N&\le 1-(1-u^2)^N .
\end{aligned}
```

For $`0\lt u\lt1`$, equality in the last line forces all of each $`E_j`$ onto maximizing settings and all of each $`D_j`$ onto zero-signal settings. Every earlier deficit would otherwise survive with a positive multiplier.

**Attainment.** Route the normalized common vector to a maximizing setting and the normalized difference vector to $`h=0`$. Initially only the common vector is present. The two new vectors remain orthogonal by the distinct labels and orthogonal ranges. Both are known from the two possible responses, without knowing which bit is present. One known isometry can therefore route them again. Compressing the final pair gives

```math
\sqrt{1-T^2}|0\rangle+\tau T|1\rangle,\qquad
T=\sqrt{1-(1-u^2)^N}.
```

Choosing a fixed setting of smaller signal instead achieves the same formula with its own signal. Repeated calls can use a single update and the old setting throughout.

## From signal to score

For $`0\le T\le1/2`$ the exact optimal score is

```math
\begin{aligned}
b&=\frac{\sqrt{8-7T^2}-T}{4},\qquad a=\sqrt{1-b^2-T^2},\\
S(T)&=\frac12+\frac{a(b+T)}{\sqrt2}.
\end{aligned}
```

Indeed $`a^2=b(b+T)`$ and $`b\ge T`$. Map the compressed pair isometrically to $`bx-aA+\tau Tv`$. Both signs win with probability $`S(T)`$.

For an arbitrary final channel keep its environment and write the final purifications as $`E+\tau D`$. Then $`\|D\|^2\le T^2`$. For $`i=x,A,v`$, write $`e_i,d_i`$ for the norms of the environment components of $`E,D`$ at ket $`i`$. Expanding the score and using Cauchy–Schwarz bounds the mean win $`\bar P`$ over the two signs, hence also the worse sign,

```math
\sqrt2(\bar P-1/2)\le e_A(e_x+d_v)+d_A(d_x+e_v).
```

For $`T\gt0`$ put $`\lambda=a/(2b)`$, $`\mu=a/(2T)\ge\lambda`$. Completing squares gives

```math
z(y+w)\le\lambda(z^2+y^2)+\mu w^2,\qquad
\lambda=\frac1{4\lambda}+\frac1{4\mu}.
```

Apply this to $`(e_A,e_x,d_v)`$ and $`(d_A,e_v,d_x)`$, increasing the coefficient of $`d_A^2`$ to $`\mu`$. The total is at most

```math
\lambda\|E\|^2+\mu\|D\|^2
\le\lambda(1-T^2)+\mu T^2=a(b+T).
```

At zero use $`P_0`$. Since $`\sqrt2 S'(T)=a(1-T/b)`$, the score increases strictly up to $`S(1/2)=1`$. Before this point every optimum must saturate the adaptive bound. If the bound crosses $`r=1/4`$, stop at the first crossing. From the previous value $`r\lt1/4`$, route only weight $`(1/4-r)/[(1-r)u^2]`$ of the normalized common component to the maximizing probe. Coherently skip the rest on a separate label. This gives squared difference exactly $`1/4`$ and perfect success.

## Eleven calls on the vacuum path

Use $`n=m+3`$ qubits, all angles initially zero and $`x`$ the vacuum. Let $`e_i`$ denote an excitation on wire $`i`$ among the first $`m`$. Choose

```math
\begin{aligned}
A&=\frac1{\sqrt m}\sum_i s_i|e_i,000\rangle,\\
B&=\frac1{\sqrt m}\sum_i s_i|e_i,110\rangle,\qquad
v=\frac1{\sqrt m}\sum_i |e_i,101\rangle .
\end{aligned}
```

Take $`Z`$ to be the product of Pauli Z on the first $`m+1`$ wires. Put $`R=1/(8\sqrt2)`$, $`\epsilon=R/\sqrt m`$ and $`c=\cos\epsilon`$. Since $`H_\tau x=A/\sqrt2`$, the marker derivative gives $`h_{*,i}=-s_i\epsilon`$ on the first $`m`$ vacuum-path splits and zero elsewhere. The loss decreases for both bits. The signal of this step is

```math
t_*=\frac{\sin\epsilon}{\sqrt{2m}}\sum_{i=1}^m c^{i-1},
\qquad \frac{1-R^2/4}{16}\le t_*\le\frac1{16}.
```

Use $`\sin\epsilon/\epsilon\ge1-\epsilon^2/6`$ and the lower bound $`1-(m-1)\epsilon^2/4`$ on the average of the powers.

### A bound for every move

Put $`\Delta_h=\|h-h_*\|`$. The sign condition and the sum of absolute values give

```math
t(h)\le\max_{\sigma,\xi=\pm1}
\left\langle\frac{-A+\sigma B}{\sqrt2}+\xi v,\psi_h\right\rangle .
```

At $`h_*`$ all four functionals equal $`t_*`$. The amplitudes along $`B,v`$ and their derivatives vanish there because each needs two additional sine factors. The contribution to $`A`$ from marker $`i`$ contains its sine times the earlier path cosines. All remaining factors are cosines at zero. Differentiating gives gradient entries $`-s_i b_i/\sqrt{2m}`$ on the path and zero elsewhere, with

```math
b_i=c^i-\sin^2\epsilon\sum_{j\gt i}c^{j-2},
\qquad b_{i+1}-b_i=c^{i-1}(1-c).
```

Thus $`1-R^2\le b_i\le1`$ by bounding the sum by $`m-i`$ and using $`c^i\ge1-i\epsilon^2/2`$. The range has width at most $`R^2/2`$. Let $`\bar b`$ be its midpoint. The gradient differs from $`8\bar b\, h_*`$ by at most $`R^2/(4\sqrt2)`$ in norm.

The [frame curvature bound](records.md#from-angle-error-to-joint-error) gives Hessian norm at most $`1+\sqrt2`$ since the testing vector has norm $`\sqrt2`$. The radius implies $`\langle h_*,h-h_*\rangle\le-\Delta_h^2/2`$. Taylor expansion therefore gives

```math
\begin{aligned}
t(h)&\le t_*+e\Delta_h-\gamma\Delta_h^2,\\
e&=0.001382,\qquad \gamma=2.76,
\end{aligned}
```

using $`4(1-R^2)-(1+\sqrt2)/2\gt2.76`$. In particular $`u\le t_*+e^2/(4\gamma)\lt0.062501`$. For $`m\gt1`$ the unequal $`b_i`$ also give a feasible tangential improvement on the radius sphere. The ordinary step is close to the optimum here. Exact equality is proved in the [balanced example](#a-balanced-tree-forces-the-exact-step).

### The threshold and the stronger comparison

The [rational enclosures](../verification/verify_local_access.py) give

```math
\begin{aligned}
S\!\left(\sqrt{1-(1-0.062501^2)^{10}}\right)&\lt0.93922,\\
S\!\left(\sqrt{1-(1-0.0623779^2)^{11}}\right)&\gt0.9424 .
\end{aligned}
```

The first line bounds every ten-call strategy. The second is a lower bound for eleven calls using $`h_*`$ since $`t_*\gt0.0623779`$. Even the optimal eleven-call score is below $`0.94258`$. Thus **eleven further calls are necessary and sufficient for 94%**. Reaching 94% alone does not imply close agreement with $`h_*`$. The same sine and cosine bounds give $`t(0.97h_*)\ge0.97(0.0623779)`$, enough for more than $`0.94027`$ in eleven calls.

Now require an eleven-call strategy to **match the score obtained using the full step**. Write $`E_j(h),D_j(h)`$ for the components at label $`h`$, treating skips as separate zero-signal copies of the old setting. Subtract the recurrence at $`t_*`$ from the actual recurrence and telescope. By strict increase of $`S`$, the final squared difference must reach at least $`1-(1-t_*^2)^{11}`$. Hence, with $`w_j=(1-t_*^2)^{11-j}`$,

```math
\sum_{j,h} w_j\left[(t(h)^2-t_*^2)\|E_j(h)\|^2
-t(h)^2\|D_j(h)\|^2\right]\ge0 .
```

Some term with nonzero common part is nonnegative. There $`t(h)\ge t_*`$ and $`\|D_j(h)\|\lt\|E_j(h)\|`$. That setting has nonzero support for **both** hidden signs and satisfies $`\Delta_h\le e/\gamma\lt0.0057R`$.

A weighted statement follows by dropping the negative term. Put $`W_{jh}=w_j\|E_j(h)\|^2`$. Use $`t_*\le t(h)+t_*\le2.01t_*`$ on the negative and positive terms of the Taylor estimate respectively, then apply Cauchy–Schwarz. This gives

```math
\sqrt{\frac{\sum_{j,h}W_{jh}\Delta_h^2}{\sum_{j,h}W_{jh}}}
\le 2.01e/\gamma\lt0.0115R .
```

These weights describe the common components in the purified comparison. They are not frequencies of observed settings.

### Changing only a few splits

Suppose at most $`k`$ of the first $`m`$ vacuum-path splits move in each label. The subset may change between calls and branches. The sum of absolute sines on those splits is at most $`R\sqrt k`$. Each contribution to $`B,v`$ also requires two further sines with product at most $`R^2/2`$. Thus

```math
t(h)\le(1/\sqrt2+R^2)R\sqrt{k/m}.
```

At $`k=0`$ the bit is invisible. For $`1\le k\le m`$ the call cost for 94% is $`\Theta(m/k)`$. Indeed $`T^2\le Nu^2`$ forces the lower bound. Moving any $`k`$ splits by $`-s_i R/\sqrt k`$ gives signal at least $`\sqrt{k/m}/17`$ by the same ordered sum, so order $`m/k`$ calls suffice. At $`k\le0.9m`$ the bound gives $`t\lt0.059948`$ and an eleven-call score below $`0.93963`$.

## A balanced tree forces the exact step

Use $`d+4`$ qubits, equal positive splits at the first $`d`$ levels and zero suffix angles. Label the $`m`$ addresses by $`i`$ in binary order. Set

```math
\begin{aligned}
x&=\frac1{\sqrt m}\sum_i|i,0000\rangle,&
A&=\frac1{\sqrt m}\sum_i s_i|i,1000\rangle,\\
B&=\frac1{\sqrt m}\sum_i s_i|i,0110\rangle,&
v&=\frac1{\sqrt m}\sum_i|i,0101\rangle .
\end{aligned}
```

Use Pauli Z on the first suffix bit. Each first suffix split receives amplitude $`1/\sqrt m`$. The ordinary step moves just these splits by $`-s_i\delta`$, where

```math
\begin{aligned}
\delta&=\frac1{8\sqrt2\,m},\qquad R=\sqrt m\,\delta,\\
\psi_{h_*}&=\cos\delta\,x-\sin\delta\,A,\qquad
t_*=\sin\delta/\sqrt2 .
\end{aligned}
```

At $`h_*`$ the same four bounding functionals again equal $`t_*`$. The derivatives along $`B,v`$ vanish as before. On the address levels the $`A`$ overlap is $`-\sin\delta`$ times the overlap of the address state with its original uniform value. Its derivative vanishes at the uniform state. The only nonzero derivatives of each functional are $`-s_i\cos\delta/(\sqrt2\,m)`$ on the first suffix splits. Thus its gradient is exactly $`8\cos\delta\,h_*`$. The same Taylor argument now gives

```math
t(h)\le t_*-\left(4\cos\delta-\frac{1+\sqrt2}{2}\right)\Delta_h^2
\le t_*-2.77\Delta_h^2 .
```

This proves uniqueness over the full tree. For $`0\lt T=\sqrt{1-(1-t_*^2)^N}\lt1/2`$, **every optimal strategy must use the exact ordinary step on its common component at every call**. In particular the first fresh probe must use $`h_*`$ since its difference component is zero. The final submission remains unrestricted.

The price is $`t_*=\Theta(1/m)`$, so a fixed improvement above $`P_0`$ up to perfect success costs $`\Theta(m^2)`$ calls. For $`N=11m^2`$ put $`f(z)=-\log(1-\sin^2 z/2)`$. Using $`f(z)\ge\sin^2z/2`$, $`\sin\delta\ge\delta(1-\delta^2/6)`$ and $`f'(z)\le z`$ on this interval by $`2\cos z\le1+\cos^2 z`$, one obtains

```math
\frac{11}{256}(1-1/768)^2\le Nf(\delta)\le\frac{11}{256}.
```

Hence $`0.9424\lt S(\sqrt{1-\exp(-Nf(\delta))})\lt0.9426`$. For example, four addresses use six qubits and four changes of magnitude $`1/(32\sqrt2)`$. With 176 calls after initialization the optimal score forces that exact first probe. At 94.2% even starting with the old setting works here. Using the step with coherent routing for the remaining 175 calls gives more than 94.23%, just below the optimum of about 94.25%.

## What does coherent control buy?

Give the learner the word from initialization. Compare coherent control with **classically chosen fresh batches**. In the latter model the learner may keep quantum memory, process all previous outputs jointly and choose the next batch from measurement outcomes. A known procedure prepares each batch of controls, including enable flags and ancillas, from blanks using only the word and classical history. These controls share no quantum state with the retained memory. They may be entangled within the batch. Charge at most $`N`$ calls on every history.

**Classical feedback is equivalent to one parallel batch here.** Write $`g=1-2u^2\gt0`$. At any setting the two possible responses have inner product $`1-2t(h)^2`$. For a fresh batch of $`b`$ calls, purify its controls. Since all labels survive, the two outputs have overlap $`c`$ equal to a weighted average of products of these factors, with factor one for a skip. Thus $`g^b\le c\le1`$.

Prepare $`N`$ responses at a maximizing setting in parallel. Any requested batch can be simulated from $`b`$ unused responses. Their pair of possible states has overlap $`g^b`$. Append to each desired output a flag so that the two flags have overlap $`g^b/c`$. Equal Gram matrices give a single isometry independent of the hidden bit. Discard the flag. This reproduces the required batch beside the untouched memory, so the simulation continues on each history. The converse uses a single batch.

The half-difference of the two parallel states has squared norm $`(1-g^N)/2`$, and their half-sum is orthogonal to it. The [decoder](#from-signal-to-score) therefore gives the exact score

```math
S\left(\min\left\{\tfrac12,\sqrt{(1-g^N)/2}\right\}\right).
```

If $`g^N\le1/2`$, use the same flag argument to reach the perfect pair of overlap $`1/2`$.

**One coherent decision.** Use the ordinary step in a batch of $`b_1`$ probes. Enable the next $`b_2`$ probes at that step on the normalized common component and skip them on the normalized difference component. This is a known control in the orthogonal basis of the first pair. With $`g_*=1-2t_*^2`$, the common mass is multiplied by $`(1+g_*^{b_2})/2`$. Thus the final squared difference parameter is

```math
r=1-\frac{(1+g_*^{b_1})(1+g_*^{b_2})}4.
```

The two new components remain orthogonal since the enabled outputs have orthogonal even and odd parts and the skip flag survives. The decoder attains $`S(\sqrt r)`$ in the range below. The angles can be fixed in advance. Coherent control of the **enable** alone suffices.

**Same comparison on both trees.** Put $`\ell=1`$ on the path and $`\ell=m`$ on the balanced tree. In both cases

```math
1-2(0.062501)^2\lt g^{\ell^2}
\le g_*^{\ell^2}\lt 1-2(0.06237)^2 .
```

On the path use the signal bounds above. On the balanced tree $`g=g_*=\cos^2\delta`$. Bernoulli's inequality gives $`g^{m^2}\ge1-1/128`$. Integrating $`\tan z\ge z`$ gives $`g^{m^2}\le e^{-1/128}`$. Take $`b_1=5\ell^2`$ and $`b_2=6\ell^2`$. Substituting the overlap bounds in the monotone score formula gives these [certified bounds](../verification/verify_local_access.py) after initialization.

| Calls | Strategy | Win probability |
|---|---|---:|
| $`11\ell^2`$ | Parallel at the ordinary step | above 94.17% |
| $`11\ell^2`$ | Any classically chosen fresh batches | below 94.19% |
| $`(5+6)\ell^2`$ | Two batches at the step with coherent enable | above 94.21% |
| $`12\ell^2`$ | Parallel at the step | above 94.47% |

On the path, the ten-call bound now gives exact costs for 94.2%. Coherent control saves one call, eleven versus twelve. These are query counts. They exclude the gates implementing the control and decoder.

## How often must the learner approach the step?

Take $`N=11\ell^2`$ and any strategy scoring at least **94.2%** for both bits. Pad shorter branches with skips, counted as $`h=0`$. In a separate run inspect the setting just before **one** uniformly random call, leaving every earlier control untouched. For either bit,

```math
\Pr\{\|h-h_*\|\lt R/2\}\gt 3/4 .
```

This test may disturb later calls. It makes no assertion about the score on the inspected run.

To see this, write $`r_{\max}=1-(1-u^2)^N`$. The decoder gives $`r_N\gt0.04145`$ since $`S(\sqrt{0.04145})\lt0.942`$. On the path $`r_{\max}\lt1-(1-0.062501^2)^{11}`$, and on the balanced tree $`r_{\max}\le1-e^{-11/256}`$. Both are below $`0.04215`$. Subtracting the actual recurrence from the optimal one and dropping a nonnegative term gives

```math
0.00070\gt r_{\max}-r_N
\ge\sum_{j,h}(1-u^2)^{N-j}
  (u^2-t(h)^2)\|E_j(h)\|^2 .
```

Call a setting far if $`\Delta_h\ge R/2`$. Both quadratic bounds above give $`\ell\,t(h)\lt0.0572`$ there, whereas $`0.06237\lt\ell u\lt0.062501`$ by the step and signal bounds. Thus $`\ell^2(u^2-t(h)^2)\gt0.00061`$ on far labels. Each discount exceeds $`0.957`$. Consequently

```math
\begin{aligned}
\frac1N\sum_j\sum_{h\ \mathrm{far}}\|E_j(h)\|^2
&\lt\frac{0.00070}{11\cdot0.957\cdot0.00061}\lt0.11,\\
\frac1N\sum_j\|D_j\|^2
&\le (N-1)u^2/2\lt0.022 .
\end{aligned}
```

The second line uses $`r_{j-1}\le(j-1)u^2`$. Apply the triangle inequality to the far components of $`E_j+\tau D_j`$ stacked over the call index. The probability of a far setting is at most $`(\sqrt{0.11}+\sqrt{0.022})^2\lt1/4`$. This concerns physical angles. A circuit can compute them directly from the word.
