# How much quantum memory must cross the cutoff?

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

In the [reuse experiment](reuse.md), a builder disconnects the objective before any input arrives. How many qubits must it leave behind for $`k`$ uses of the same updated frame? Write $`S(n,k)`$ for the smallest worst-case size of a quantum program over the known trees of depth $`n`$ and the allowed objectives. Count every saved classical bit as one qubit. No preshared resource bypasses the cutoff. The old circuit, its known control table and the processor's workspace are excluded.

Take $`n\ge2`$, $`N=2^n`$ and $`k\ge1`$. Fix the step $`0\lt\beta\le1/8`$ and joint trace norm error $`0\lt\epsilon\le\beta^2/10^4`$. Real and complex reflections have the same worst-case storage orders.

| Future uses | Saved qubits $`S(n,k)`$ |
|---|---|
| $`1\le k\le\sqrt n`$ | $`\Theta(k^2\log(1+n/k^2))`$ |
| $`\sqrt n\le k\le N`$ | $`\Theta(k\sqrt{1+\log_2(N/k)})`$ |
| $`k\ge N`$ | $`\Theta(N\log(1+k/N))`$ |

The constants depend only on the fixed step and error. Adjacent formulas agree in order at each transition. For $`k`$ of order $`\sqrt n`$ the size is linear in $`n`$. At $`k=N`$ it is linear in $`N`$. The construction simultaneously attains the [query bounds](joint.md) of order $`\min\{k^2,k\sqrt n\}`$ for real reflections and $`k\sqrt n`$ for complex reflections without a conjugate oracle. The lower bounds on storage hold even with unlimited builder queries.

## One use

One use takes $`\Theta(\log(n+1))`$ qubits. To see why the address fits, recall that the incoming squared amplitudes $`a_j^2`$ sum to one at each depth. Only $`O(n)`$ markers can carry a weight above a fixed threshold. For real reflections the [one-use circuit](gates.md#disconnecting-the-objective) achieves this with constant calls and $`n+O(\log n)`$ initialized builder qubits. The [builder lower bound](initialization.md#the-builder-before-disconnection) explains why that temporary allocation is larger.

For many uses we can do better than storing a separate address in every copy. We encode the number of copies at each marker, charging more for markers with small incoming amplitude.

**Classical capacity.** For one use the minimum worst-case classical register has $`\Theta_{\beta,\epsilon}(n)`$ bits, even allowing randomized files and unlimited computation. Omit changes where $`|a_j|\lt\tau=\epsilon/(8\beta)`$. By the [frame derivative bound](records.md#from-angle-error-to-joint-error) this costs at most $`\epsilon/4`$ in diamond norm. At most $`d=n/\tau^2`$ coordinates remain. Use $`M`$ [parity records](records.md#a-classical-file-from-independent-measurements) and project the estimate on those coordinates onto the unit ball. Projection cannot increase its error. The expected Euclidean error is at most $`\sqrt{n/M}`$. Choose $`M=O_{\beta,\epsilon}(n)`$ large enough to make this at most $`\tau`$. Round to a known $`\tau`$-net of the ball. A maximal separated set has at most $`(1+2/\tau)^d`$ points by packing disjoint balls of radius $`\tau/2`$. Only its index crosses the cutoff. Estimation and rounding together add at most $`4\beta\tau`$ to the averaged error. The net need not admit efficient decoding.

**Two short converses.** Take the [all-left sign family](programs.md#lower-bound-even-when-the-classical-record-is-hidden) with $`\lambda=1`$ and uniform signs. A classical file $`f`$ decodes the $`n`$ signs with mean bit error $`p_e\le 4\epsilon/(0.97\beta)^2`$ by the root-column argument there. Conditional subadditivity and concavity of binary entropy give $`H(s\mid f)\le n h_2(p_e)`$. A register of $`b`$ bits therefore needs $`b\ge n(1-h_2(p_e))`$, no matter how the writer learned the signs.

For a quantum program $`\omega_s`$ of dimension $`D`$, let $`\Phi`$ be the processor on the fixed root input. Since $`\omega_s\le I_D`$ and $`\mathbb E_s v_s v_s^\dagger`$ is the projector onto the active markers divided by $`n`$,

```math
\mathbb E_s\langle v_s|\Phi(\omega_s)|v_s\rangle\le\frac{\mathrm{Tr}\,\Phi(I_D)}{n}=\frac Dn .
```

The ideal root has overlap magnitude at least $`0.97\beta`$ with $`v_s`$, since all signed marker contributions align. The left side must be at least $`(0.97\beta)^2-\epsilon`$, giving $`D=\Omega_\beta(n)`$. The [device example](device.md) realizes both one-use orders with explicit gate counts.

## Compressing the program

The [weighted copies](joint.md) supply $`m=\lceil C k^2\rceil`$ identical successful states in the ideal preparation, with $`C`$ a sufficiently large fixed constant. Conditional on enough successes, the copies reserved for the processor have the form

```math
\begin{gathered}
\zeta_w^{\otimes m},\qquad |w_j|\le|a_j v_j|,\\
\zeta_w=\frac{|\perp\rangle-\sum_j w_j|j\rangle}{\sqrt{1+\|w\|^2}} .
\end{gathered}
```

Here $`v_j=\langle e_j|O|\psi\rangle`$, so $`\sum_j |v_j|^2\le1`$. The direct real preparation takes $`w=y`$. The count used to estimate the attenuation takes $`O(\log(k+1))`$ classical bits, which fits all three bounds.

### A weighted occupation basis

The copies lie in the symmetric subspace. Its occupation basis has one normalized symmetric vector for each list of marker counts $`b_j\ge0`$ with $`\sum_j b_j\le m`$. The reference symbol fills the remaining slots. Drop markers with $`a_j=0`$. Charge each occurrence of marker $`j`$ a cost of $`1/a_j^2`$. Its expected count is $`m|w_j|^2/(1+\|w\|^2)`$, so the expected total cost in the product state is

```math
\mathbb E\sum_j\frac{b_j}{a_j^2}
=\frac{m}{1+\|w\|^2}\sum_j\frac{|w_j|^2}{a_j^2}\le m.
```

Project onto the span of labels with total cost at most $`C_1m`$, preserving all coherences within that span. Encode it isometrically in $`\lceil\log_2 D\rceil`$ qubits, where $`D`$ is its dimension. Map the entire orthogonal complement to a fixed replacement, including any component outside the symmetric subspace. This gives a size bound on every outcome. The processor reverses the encoding on the retained span and can then use the copies as a [shared bank](reuse.md).

By Markov's inequality the lost probability on the ideal product state is at most $`1/C_1`$. The trace norm error from the projection and replacement is at most $`2/\sqrt{C_1}+2/C_1`$. Choose $`C_1`$ large enough for a fixed share of the error budget. The encoding, decoding and full interaction with any tester form a channel, so the preparation error is paid only once by contractivity. If there are too few successes the builder uses a default program, charging at most twice that event's probability in trace norm. All basis changes and label lists depend only on known data. Their implementation costs are outside the storage bound.

### Counting the labels

Use natural logarithms in the count. For $`t\gt0`$ and $`0\lt z\le1`$, each retained tuple has weight

```math
z^{\sum_j b_j}\exp\left(-t\sum_j b_j/a_j^2\right)
\ge z^m e^{-tC_1m}.
```

Summing over all nonnegative integer tuples gives a product of geometric series. Thus

```math
\begin{aligned}
\log D &\le C_1tm + m\log(1/z)\\
&\quad -\sum_j\log(1-ze^{-t/a_j^2}).
\end{aligned}
```

**Up to $`\sqrt n`$ uses.** Take $`t=1`$ and $`z=k^2/(n+k^2)\le1/2`$. Since $`e^{-1/a_j^2}\le a_j^2`$, the last term is at most $`2z\sum_j a_j^2=2zn\le2k^2`$. The full bound is $`O(k^2\log(1+n/k^2))`$.

For both larger ranges take $`z=1`$ and write $`G=1/t`$. Use $`-\log(1-e^{-x})\le\log(1+1/x)`$ for $`x\gt0`$. Concavity of $`\log(1+G a_j^2)`$ in the squared amplitude gives, depth by depth,

```math
\log D\le C_1m/G+\sum_{d=0}^{n-1}2^d\log(1+G/2^d).
```

**From $`\sqrt n`$ to $`N`$ uses.** Set $`H=1+\log_2(N/k)`$ and $`G=k/\sqrt H`$. Depths with $`2^d\le G`$ contribute $`O(G)`$ in total. Counting back $`i`$ levels from the last such depth bounds each term by $`O(G(i+1)2^{-i})`$. Each deeper level contributes at most $`G`$, and there are at most $`1+\log_2(N/G)=H+\tfrac12\log_2 H`$ of them. Hence $`\log D=O(m/G+GH)=O(k\sqrt H)`$.

**At least $`N`$ uses.** Set $`G=k^2/N`$, so $`m/G=O(N)`$. Writing $`d=n-\ell`$ bounds the depth sum by

```math
\begin{gathered}
N\sum_{\ell\ge1}2^{-\ell}[\ell\log 2+\log(1+(k/N)^2)]\\
=O(N\log(1+k/N)).
\end{gathered}
```

## A later choice forces information to survive

All lower bounds use real reflections. Suppose independent uniform symbols $`X_i`$ from an alphabet of size $`q\ge2`$ determine the objective. After the cutoff the tester can choose any one symbol and read it with error at most $`1/4`$. The tester may use a different measurement for each choice. This is the random access setting of [Nayak](../references/README.md). By data processing and Fano's inequality, the saved program $`P`$ satisfies

```math
\begin{aligned}
I(X_i:P)&\ge\log_2 q-h_2(1/4)\\
&\quad-\tfrac14\log_2(q-1)\\
&=\Omega(\log_2 q),
\end{aligned}
```

where $`h_2`$ is binary entropy. For $`X=(X_i)_i`$, independence, the chain rule and the Holevo bound give

```math
\sum_i I(X_i:P)\le I(X:P)\le\log_2\dim P.
```

The size is nondecreasing in $`k`$ because the tester can ignore extra calls. This will also cover the short intervals where integer rounding leaves too few symbols.

### Up to the square root of the depth

For one use, set all old angles to zero and choose one of the $`n`$ all-left markers uniformly as the only nonzero response. Applying the new frame to the root yields that marker with probability $`\sin^2\beta`$. Measuring the output guesses its identity with probability at least $`\sin^2\beta-\epsilon`$. Fano's inequality gives at least $`(\sin^2\beta-\epsilon)\log_2 n-1`$ bits. For bounded $`n`$, even two different markers require a nonzero program since their ideal output distributions differ by more than twice the allowed error.

Keep the tree at zero. For $`1\le k\le\sqrt n`$, set $`m=\lfloor10^{-4}\beta^2 k^2\rfloor`$. When $`m\ge1`$, reserve $`m`$ disjoint groups of $`d=\lfloor n/m\rfloor`$ all-left markers each. In each group choose one uniform active address independently. Use the [spine reflection](programs.md#lower-bound-even-when-the-classical-record-is-hidden) with positive amplitude $`\lambda/\sqrt m`$ on those addresses and the remaining norm in an inactive off-spine marker. Set $`\lambda=\pi\sqrt m/(2\beta k)`$.

The late tester chooses a group, fixes the root and all markers in that group, and negates the other groups before each forward call. Unused markers do not rotate. There is exactly one active address in the selected group. The [forward-only rotation argument](reuse.md#quantum-lower-bound-by-selecting-a-late-address) applies with $`t=\beta\lambda/\sqrt m`$ and $`kt=\pi/2`$. Its ideal vector error is at most $`(2+3\pi)\pi/200\lt0.18`$. Thus the tester can guess the requested symbol with error below $`1/4`$, including the joint implementation error.

The program needs $`\Omega(m\log d)=\Omega_\beta(k^2\log(1+n/k^2))`$ qubits. When $`m=0`$, $`k`$ is bounded in terms of the step and the one-use argument suffices. In particular $`\lfloor\sqrt n\rfloor`$ uses already require $`\Omega_\beta(n)`$ qubits.

### From the square root of the depth to the number of leaves

Choose the largest power of two $`B\le N/2`$ satisfying

```math
B\sqrt d\le\beta k/100,\qquad d=n-\log_2 B.
```

If none exists then $`k\lt100\sqrt n/\beta`$, so $`k\sqrt{1+\log_2(N/k)}=O_\beta(n)`$. Monotonicity supplies the lower bound. Otherwise $`B\lt N/2`$ because $`k\le N`$. Doubling fails, which gives $`B\sqrt d\gt\beta k/200`$. Also $`B\le k/2`$, so $`d\ge1+\log_2(N/k)`$.

Balance the top $`\log_2 B`$ levels with angles $`\pi/4`$ and set all lower angles to zero. Each of the $`B`$ subtrees has an all-left path of $`d`$ markers with incoming amplitude $`1/\sqrt B`$. Use independent uniform signs $`s_j`$ on these $`Bd`$ markers and set

```math
\begin{aligned}
W^\dagger O W|0\rangle&=\sqrt{1-\lambda^2}|0\rangle\\
&\quad+\frac{\lambda}{\sqrt{Bd}}\sum_j s_j|j\rangle,\\
\lambda&=\frac{\pi B\sqrt d}{4\beta k}\le\frac{\pi}{400}.
\end{aligned}
```

A real Householder reflection can send the root to this unit vector. Conjugating it by $`W`$ gives $`O`$. All top angles stay fixed. Before each forward call to the updated frame $`U`$, apply the known $`W^\dagger`$. The product $`UW^\dagger`$ cancels the top levels exactly. Each subtree now has only rotations pairing its local root with its path markers, with angles $`-s_j\pi/(4k)`$.

To read any sign, start at that subtree's root and negate its other path markers before each application of $`UW^\dagger`$. The local vector of angles has norm $`\beta\lambda/B`$. With $`kt=\pi/4`$, the [forward estimate](reuse.md#quantum-lower-bound-by-selecting-a-late-address) bounds the distance to $`(|\mathrm{root}\rangle-s_j|j\rangle)/\sqrt2`$ by $`(2+3\pi/2)\beta\lambda/B\lt0.01`$. A measurement in the plus and minus basis reads the sign with error below $`1/4`$, including implementation error. Hence

```math
\begin{aligned}
S(n,k)&=\Omega(Bd)\\
&=\Omega_\beta\!\left(k\sqrt{1+\log_2(N/k)}\right).
\end{aligned}
```

### At least as many uses as leaves

Take $`B=N/2`$ with the same balanced top and zero bottom angles. Choose independent uniform integer symbols $`h_j`$ for the bottom pairs and prescribe their updated angles by

```math
\theta_j=\frac{\pi h_j}{k+1},\qquad
0\le h_j\le\left\lfloor\frac{\beta(k+1)}{\pi B}\right\rfloor.
```

Set $`v_j=-\sqrt B\,\theta_j/\beta`$ on the bottom markers. Since $`\theta_j\le\beta/B`$, each $`|v_j|^2\le1/B`$ and their sum is at most one. Put the remaining norm on the root and use a real reflection as above. If the response is the root itself, take a reflection fixing it.

Cancel the top levels as before. On the selected pair the two known rotation eigenvectors have eigenvalues $`e^{\pm i\theta_j}`$. For each $`\ell=0,\ldots,k`$, choose one product string of $`\ell`$ positive and $`k-\ell`$ negative eigenvectors. Prepare the uniform superposition of these $`k+1`$ orthogonal strings and send each register through one forward call with the known cancellation. Up to a common phase the string amplitudes acquire the factors

```math
e^{2i\ell\theta_j}=\exp\left(\frac{2\pi i\ell h_j}{k+1}\right).
```

An inverse Fourier transform on the string labels reads $`h_j`$ exactly for the ideal calls, since the symbols lie in $`\{0,\ldots,k\}`$. The joint error keeps the failure probability below $`1/4`$. For $`k\ge\pi N/\beta`$ the alphabet has size $`1+\lfloor\beta(k+1)/(\pi B)\rfloor`$, giving $`\Omega_\beta(N\log(1+k/N))`$ qubits across the $`B`$ symbols. Between $`N`$ and this threshold the bound at $`N`$ suffices by monotonicity.
