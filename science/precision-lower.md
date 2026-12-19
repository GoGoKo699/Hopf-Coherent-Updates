# What a precise quantum program must reveal

[Science guide](README.md) · [Matching upper bounds](precision.md) · [Sources](../references/README.md)

In the [detached model](model.md), the builder makes at most $`q`$ objective calls before the first input arrives. A tester can use the same updated frame $`k`$ times, with feedback and a reference. Average over private randomness before taking the trace norm of the final state difference. Let $`\epsilon`$ bound this norm for every tester, with no factor of $`1/2`$.

Take $`n\ge2`$, $`k\ge1`$, $`0\lt\beta\le1/8`$ and $`0\lt\epsilon\le\beta^2/10^4`$. Write $`K=k/\sqrt{\epsilon}`$. The worst-case query lower bounds are

```math
\begin{aligned}
q&=\Omega_\beta(\min\{K^2,K\sqrt n\}) &&\text{for real reflections},\\
q&=\Omega_\beta(K\sqrt n) &&\text{for complex reflections without conjugate access}.
\end{aligned}
```

Why does $`K`$ appear? If the processor is accurate, a measurement on its program can run a known circuit forward and backward, recovering the program with vector error of order $`\sqrt\epsilon`$. Repeating this cycle about $`1/\sqrt\epsilon`$ times amplifies a small rotation. The proof works even if the processor normally consumes its program.

## Reversing a known processor

Fix a feedback test that feeds each output into the next use, possibly applying known unitaries in between or before the first use. Its ideal action on the data is a unitary $`T`$. Purify the actual processor and the feedback operations into a known unitary $`A`$, keeping all work and measurement records. Write $`p`$ for a purification of the saved program together with the initial processor work. Extend $`A`$ by the identity on the inaccessible purifying registers of the builder.

For each objective there is a unit environment vector $`e`$, common to all data inputs, such that in operator norm

```math
\begin{aligned}
\|A(\,\cdot\,\otimes p)-(T\,\cdot\,)\otimes e\|&\le\sqrt\epsilon,\\
\|A^\dagger(\,\cdot\,\otimes e)-(T^\dagger\,\cdot\,)\otimes p\|&\le\sqrt\epsilon .
\end{aligned}
```

Here is a direct proof of this special case of [continuity of Stinespring dilations by Kretschmann, Schlingemann and Werner](../references/README.md). In an environment basis let $`K_a=\langle a|A|p\rangle`$. For a data density matrix $`\rho`$ put

```math
x_a(\rho)=\mathrm{Tr}(\rho T^\dagger K_a).
```

Feed a purification of $`\rho`$ into the test and project the final data and reference onto their pure ideal state. The acceptance probability is $`\|x(\rho)\|^2`$. The trace norm guarantee gives $`\|x(\rho)\|^2\ge1-\epsilon/2`$.

The vectors $`x(\rho)`$ form a compact convex set. Let $`x_*`$ be its point nearest zero. Differentiating the squared norm along the segment from $`x_*`$ to $`x(\rho)`$ gives $`\mathrm{Re}\langle x_*,x(\rho)\rangle\ge\|x_*\|^2`$. Set $`e=x_*/\|x_*\|`$. For every pure data input the squared vector error in the first inequality is at most

```math
2-2\|x_*\|\le 2-2\sqrt{1-\epsilon/2}\le\epsilon .
```

Apply $`A^\dagger`$ and change the input by $`T^\dagger`$ to get the second inequality. Both bounds remain true with an arbitrary reference.

Let $`G`$ be a known unitary involution acting only on the data. One cycle $`GA^\dagger GA`$ first carries $`p`$ approximately to $`e`$, then back to $`p`$. Telescoping against the ideal cycles gives, for any unit input $`b`$,

```math
\|(GA^\dagger GA)^\ell(b\otimes p)
 - (GT^\dagger GT)^\ell b\otimes p\|\le 2\ell\sqrt\epsilon .
```

Only the original feedback test needs the promised $`k`$ forward uses. The cycles define a **decoder on the saved register** for the lower bound. It can implement $`A`$ and $`A^\dagger`$ using the known processor and fresh work. It never prepares $`e`$, accesses the builder's purifier or reverses the builder. Thus every measurement after these cycles is a measurement on one copy of the program, with no further objective calls.

## Real objectives

Start with all old angles zero. The frame is the identity and the $`n`$ markers on the all-left path have incoming weight one. Every other marker has weight zero. Since $`2^n-1\gt n`$, there is an inactive marker $`|\mathrm{aux}\rangle`$ even when we use the whole path.

Choose $`1\le d\le n`$ path markers and independent uniform signs $`s_i\in\{-1,1\}`$. For $`0\lt\lambda\le1`$ set

```math
v_s=\frac{\lambda}{\sqrt d}\sum_{i=1}^d s_i|i\rangle
 +\sqrt{1-\lambda^2}\,|\mathrm{aux}\rangle,\qquad
w_s=\frac{|0\rangle-v_s}{\sqrt2}.
```

The reflection $`O_s=I-2w_sw_s^\dagger`$ sends the root to $`v_s`$. The update $`U`$ rotates the root against the chosen markers in tree order, with angles $`t_i=-s_i t`$ and $`t=\beta\lambda/\sqrt d`$.

### Choose the address after disconnection

To read sign $`j`$, let $`F`$ negate all the other chosen markers and let $`G`$ negate just $`j`$. Use $`T=(UF)^k`$. We need an operator estimate for the [forward sign test](reuse.md#quantum-lower-bound-by-selecting-a-late-address) because each cycle also uses the inverse of the known circuit.

Write $`U=A_1R_j(t_j)A_2`$ and $`D=A_1A_2F`$. Then $`D`$ fixes both $`|j\rangle`$ and the unit vector

```math
a\ \propto\ |0\rangle+\sum_{i\ne j}\tan(t_i/2)|i\rangle .
```

Indeed, $`F`$ negates these marker amplitudes and each remaining rotation sends $`(1,-\tan(t_i/2))`$ to $`(1,\tan(t_i/2))`$. In $`UF=(A_1R_j(t_j)A_1^\dagger)D`$, the rotation pairs $`|j\rangle`$ with $`A_1|0\rangle`$. The latter is within $`2\beta\lambda`$ of the root by the [path bound](programs.md#converting-angle-accuracy-to-frame-accuracy). The vector $`a`$ is within $`\beta\lambda`$ of the root since $`|\tan(t_i/2)|\le|t_i|`$.

Write $`R_{a,j}(\theta)`$ for the rotation that sends $`a`$ to $`\cos\theta\,a+\sin\theta\,|j\rangle`$. Its generator is $`|j\rangle\langle a|-|a\rangle\langle j|`$. Changing the axis changes the generator by at most twice the axis distance. Integrating the rotation therefore costs at most $`6|t|\beta\lambda`$ per sweep when replacing $`A_1|0\rangle`$ by $`a`$.

The new rotation commutes with $`D`$. Also $`G`$ commutes with $`D`$ and reverses this rotation. Telescoping the sweeps and then the two factors involving $`T`$ gives

```math
\begin{aligned}
\|T-R_{a,j}(kt_j)D^k\|&\le6k|t|\beta\lambda,\\
\|GT^\dagger GT-R_{a,j}(2kt_j)\|&\le12k|t|\beta\lambda .
\end{aligned}
```

### Set the signal strength

Choose

```math
\begin{aligned}
\ell&=\left\lfloor\frac{1}{32\sqrt\epsilon}\right\rfloor,
&h&=\beta k\ell,\\
d&=\min\{n,\max\{1,\lfloor h^2/100\rfloor\}\},
&\lambda&=\frac{\pi\sqrt d}{8h}.
\end{aligned}
```

We have $`h\ge k(100/32-\beta)\ge3`$, so $`\sqrt d\le\max\{1,h/10\}`$ gives $`\lambda\le\pi/24`$. The angle after $`\ell`$ idealized cycles is $`2\ell kt_j=-s_j\pi/4`$. Replacing the root input by $`a`$ and then replacing $`a`$ in the rotated output by the root costs at most $`2\beta\lambda`$ in total. The decoder's vector error relative to $`(|0\rangle-s_j|j\rangle)\otimes p/\sqrt2`$ is at most

```math
2\ell\sqrt\epsilon+(2+12\ell k|t|)\beta\lambda
\le \frac1{16}+\left(2+\frac{3\pi}{2}\right)\frac{\pi}{192}
\lt 0.18 .
```

The two possible data targets are orthogonal. Measuring in their basis, with any decision on the orthogonal complement, errs with probability at most $`0.18^2\lt1/4`$. The same saved program admits such a measurement for every choice of $`j`$.

Let $`\xi_s`$ be the purified state after construction and $`s^{(j)}`$ the sign string with bit $`j`$ flipped. The [overlap bound](lookup.md#progress-under-one-reflection) measures progress by

```math
\sum_{j=1}^d\left(1-\mathbb E_s\,\mathrm{Re}\langle\xi_s|\xi_{s^{(j)}}\rangle\right).
```

It starts at zero. Binary distinguishability requires at least $`d(1-\sqrt3/2)`$ at disconnection. Flipping bit $`j`$ changes the normalized reflecting vector $`w_s`$ by $`\sqrt{2/d}\,\lambda`$ along address $`j`$. These directions are orthogonal, so one query increases the sum by at most $`4\sqrt2\,\lambda`$. Since $`h=\Theta_\beta(K)`$ and $`d=\Theta(\min\{n,h^2\})`$, we obtain

```math
q=\Omega(d/\lambda)=\Omega(h\sqrt d)
 =\Omega_\beta(\min\{K^2,K\sqrt n\}).
```

## Complex objectives

A Hermitian reflection is its own adjoint. We allow controlled calls and adjoints, with no oracle for the entrywise conjugate. The [clean-output argument](complex.md) counts Fourier modes with a negative exponent. A detached processor may leave unknown phase information in discarded work. To handle it, we compare the marker amplitudes with the root amplitude **in the same work registers**.

### Accumulate the real parts

Use the zero tree and all $`n`$ path markers. Set

```math
\ell=\left\lfloor\frac{\beta}{50\sqrt\epsilon}\right\rfloor,\qquad
r=2k\ell .
```

The quantity inside the floor is at least two, so $`\beta K/50\le r\le\beta K/25`$. For independent uniform phases $`z_j`$ on the unit circle define

```math
\begin{aligned}
v_z&=\frac{1}{r\sqrt n}\sum_{j=1}^n z_j|j\rangle
 +\sqrt{1-r^{-2}}\,|\mathrm{aux}\rangle,\\
w_z&=|0\rangle-v_z,\qquad O_z=I-w_zw_z^\dagger .
\end{aligned}
```

Here $`\|w_z\|=\sqrt2`$, so $`O_z`$ is a reflection sending the root to $`v_z`$. The update angles are $`\delta_j=-\beta\,\mathrm{Re}(z_j)/(r\sqrt n)`$. Take $`T=U^k`$ and let $`G`$ negate all path markers. Conjugating $`U^\dagger`$ by $`G`$ restores the sign of every angle and leaves the sweep order reversed. Hence $`(GT^\dagger GT)^\ell`$ makes $`r`$ sweeps, visiting each marker once per sweep.

Let $`c`$ and $`u`$ be the final ideal root amplitude and marker vector on root input. Every full or partial sweep moves a unit vector by at most $`2\|\delta\|\le2\beta/r`$ by the path bound. This also covers reverse order by taking the adjoint of a forward sweep with negated angles. Thus every prefix stays within $`2\beta`$ of the root. As all these rotations are real, every root amplitude lies in $`[1-2\beta^2,1]`$.

At visit $`a`$ to marker $`j`$, let $`c_{j,a}`$ be the root amplitude just before its rotation. Each later visit attenuates the contribution by $`\cos\delta_j`$, giving

```math
u_j=\sin\delta_j\sum_{a=1}^r c_{j,a}(\cos\delta_j)^{r-a}.
```

Use $`|c_{j,a}-c|\le2\beta^2`$, $`1-\cos^r\delta_j\le r\delta_j^2/2`$ and the cubic sine remainder. Then

```math
|u_j-r\delta_jc|
\le r|\delta_j|\left(2\beta^2+\frac{r\delta_j^2}{2}+\frac{\delta_j^2}{6}\right),
\qquad \|u-r\delta c\|\le3\beta^3 .
```

### Keep the discarded registers

Purify the builder from the start, retaining measurement outcomes and using controlled queries to pad shorter branches to $`q`$ calls. Choose $`p_z`$ in the decoder proof to be this actual purification at disconnection with the processor work appended. Run the known decoder. In its full output write $`g(z)`$ for the work vector at the root and $`M_j(z)`$ for the work vector at marker $`j`$. This includes every inaccessible register.

The decoder bound gives vector error at most $`2\ell\sqrt\epsilon\le\beta/25`$ relative to the ideal data tensored with $`p_z`$. In particular $`g`$ is within $`\beta/25`$ of $`c p_z`$ and $`M=(M_j)_j`$ is within $`\beta/25`$ of $`u\otimes p_z`$. Write $`r\delta g`$ for the vector with entries $`r\delta_jg`$. Apply the triangle inequality pointwise and use $`r\|\delta\|\le\beta`$. Integrating over the normalized phase torus gives

```math
\begin{aligned}
\|g\|_{L^2}&\ge 1-2\beta^2-\beta/25\ge0.95,\\
\|M-r\delta g\|_{L^2}&\le3\beta^3+(1+\beta)\beta/25\lt0.1\beta .
\end{aligned}
```

The Fourier argument below uses the actual vectors $`g,M`$. It needs no choice of phase or regularity for the auxiliary environment vector $`e`$ in the dilation proof.

### Bound the negative modes produced by queries

Write the Fourier modes as $`z^\alpha=\prod_j z_j^{\alpha_j}`$ for $`\alpha\in\mathbb Z^n`$. Let $`P_-`$ project onto modes with at least one negative exponent. All norms below are $`L^2`$ norms, including the work registers. Known operations preserve Fourier support. Initially only the constant mode is present.

Consider one query on an input $`f`$ supported on nonnegative modes. Only the bra $`w_z^\dagger`$ can introduce negative exponents. Its term at address $`j`$ multiplies by $`-\bar z_j/(r\sqrt n)`$ and can cross into $`P_-`$ only from modes with $`\alpha_j=0`$. Crossings at different addresses have their unique negative coordinate in different positions, so they are orthogonal. With $`f_j`$ the input component at address $`j`$, Parseval gives

```math
\|P_-(w_z^\dagger f)\|^2
\le\frac{1}{r^2n}\sum_j\|f_j\|^2
\le\frac{\|f\|^2}{r^2n}.
```

Multiplication by $`w_z`$ has norm $`\sqrt2`$ and creates no negative exponents from nonnegative ones. For the part of the input already in $`P_-`$, unitarity bounds its contribution by its previous norm. A control only restricts the input to the enabled sector. Thus each query adds at most $`\sqrt2/(r\sqrt n)`$ to the negative norm. The decoder is independent of $`z`$, including its uses of $`A^\dagger`$. Consequently

```math
\|P_-g\|,\ \|P_-M\|\le D,\qquad
D=\frac{q\sqrt2}{r\sqrt n}.
```

### Count how many coordinates can hide a conjugate

Each oracle entry is a linear combination of constants, $`z_i`$, $`\bar z_j`$ and $`z_i\bar z_j`$. One call therefore increases the total signed exponent $`\sum_j\alpha_j`$ by at most one. Suppose $`q\lt n/2`$. Every mode of $`g_+=(I-P_-)g`$ has nonnegative exponents of sum at most $`q`$, so at least $`n/2`$ coordinates are zero.

At each such coordinate $`j`$, multiplying by $`r\delta_j=-\beta(z_j+\bar z_j)/(2\sqrt n)`$ creates a negative mode in the corresponding marker component. For a fixed marker the shift is injective, and different markers are orthogonal. Thus

```math
\begin{aligned}
\|P_-(r\delta g_+)\|^2
 &=\frac{\beta^2}{4n}\sum_{\alpha\ge0}
 \#\{j:\alpha_j=0\}\,\|\widehat g(\alpha)\|^2\\
 &\ge\frac{\beta^2}{8}\|g_+\|^2 .
\end{aligned}
```

If $`D\lt\beta/8`$, then $`\|g_+\|\ge0.95-D\ge0.93`$. Replacing $`g_+`$ by $`g`$ costs at most $`\beta D`$. The marker estimate would give

```math
\|P_-M\|\ge \frac{0.93\beta}{\sqrt8}-0.1\beta-\beta D
\gt \frac{\beta}{8}\gt D,
```

contradicting the query bound. Hence

```math
q\ge\min\left\{\frac n2,\frac{\beta r\sqrt n}{8\sqrt2}\right\}.
```

For $`K\le\sqrt n`$, this is $`\Omega_\beta(K\sqrt n)`$ since $`r\ge\beta K/50`$. For $`K\ge\sqrt n`$, the [real lower bound](#real-objectives) already gives that order on a subfamily of complex Hermitian reflections. Together these bounds match the [program constructions](precision.md) throughout the stated precision range.
