# What does measuring the QBP record cost?

[Science guide](README.md) · [Model](model.md) · [Device example](device.md) · [Checks](../verification/verify_records.py)

Stop [Hopf QBP](../references/README.md#from-a-gradient-to-an-operation) just before the Hadamard measurement. Give either builder independent copies of the same state

```math
|\Omega_r\rangle=\frac{|0\rangle|0^n\rangle+|1\rangle|r\rangle}{\sqrt2},
\qquad r=W^\dagger OW|0^n\rangle .
```

One copy can be prepared with one controlled reflection, one old frame and its inverse. The relative phase matters. The uncontrolled channels for $`O`$ and $`-O`$ coincide, yet a signed swap of the root with the first marker in the zero-angle tree gives opposite steps. Their root outputs differ by $`2\sin(2\beta)`$ in trace norm.

**Copy model.** The source supplies no choice of input, inverse preparation, conjugate state or extra access to the objective. One builder can keep a consumable quantum program. The other may measure *all copies jointly* and keep an unlimited classical file. Either can use a quantum processor later. Use the [same detached test](model.md#when-is-a-program-successful) for $`k\ge1`$ adaptive uses of the entire updated frame, averaging private randomness before taking the unhalved trace norm.

For $`n\ge2`$, fixed $`0\lt\beta\le1/8`$ and $`0\lt\epsilon\le\beta^2/10^4`$, the worst-case **numbers of copies** over trees and responses are

| Response of the real tree | Quantum program | Classical file |
|---|---:|---:|
| Real $`r`$ | $`\Theta_\beta(k^2/\epsilon)`$ | $`\Theta_\beta(nk^2/\epsilon)`$ |
| Arbitrary complex $`r`$ | $`\Theta_\beta(nk^2/\epsilon)`$ | $`\Theta_\beta(nk^2/\epsilon)`$ |

A [programmable call](reuse.md#query-bounds) can make a copy. It also allows other inputs and coherent reuse of the device during construction. In particular the factor of $`n`$ in the real row holds for every $`k`$ here. It need not persist at large $`k`$ in the stronger access model.

For the cost of producing the next record **after** one hidden update while the objective is live, see [the next QBP step](next-qbp.md). The copy experiment here starts with records already supplied.

## From angle error to joint error

Write $`m_j`$ for the fresh marker and $`b_j`$ for the left anchor of split $`j`$. Along $`\theta+t h`$, let $`W_{\lt j}`$ be the product before split $`j`$ and $`c_j=W_{\lt j}^\dagger|b_j\rangle`$. Differentiating in tree order gives

```math
K=W^\dagger\dot W
=\sum_j h_j(|m_j\rangle\langle c_j|-|c_j\rangle\langle m_j|).
```

Each $`c_j`$ is supported on the root and earlier markers. Thus the summands have disjoint matrix entries. Nonzero singular values of a real skew matrix occur in pairs, so $`\|K\|\le\|K\|_{\rm F}/\sqrt2=\|h\|_2`$. The same holds for every prefix, giving $`\|\dot c_j\|\le\|h_{\lt j}\|_2`$. The support argument still applies after differentiation. Hence

```math
\begin{aligned}
\|\dot K\|^2 &\le\sum_j h_j^2\|h_{\lt j}\|_2^2\le\frac12\|h\|_2^4,\\
\|\dot W\|&\le\|h\|_2,\qquad
\|\ddot W\|\le(1+1/\sqrt2)\|h\|_2^2 .
\end{aligned}
```

Differentiate $`W(\cdot)W^\dagger`$ to get diamond bounds $`2\|h\|_2`$ and $`(4+\sqrt2)\|h\|_2^2`$. In a tester, the second derivative has $`k`$ single terms and $`k(k-1)`$ ordered pairs of first derivatives. Intermediate channels are contractive, even with memory. For a single random increment $`h`$ of mean zero added to the ideal updated angles **once and used throughout**, the linear term vanishes in expectation. Taylor's integral remainder bounds the joint error by

```math
(2+1/\sqrt2) k^2\,\mathbb E\|h\|_2^2 .
```

## A classical file from independent measurements

The [parity estimator](programs.md#a-description-that-is-itself-reliable) of the half-gradient is $`Y_j=a_j(-1)^{b+m_j\cdot z}`$, for branch and data outcomes $`b,z`$ in the Hadamard basis. Here $`a_j`$ is the signed incoming amplitude. Interference gives $`\mathbb E Y_j=y_j=a_j\mathrm{Re}\,r_{m_j}`$ even for complex responses. Since $`\|Y\|_2^2=n`$, the average of $`m`$ independent samples gives

```math
h=-\beta(\overline Y-y),\qquad
\mathbb E\|h\|_2^2=\beta^2(n-\|y\|_2^2)/m .
```

This proves both classical upper bounds. A quantum builder can always use this strategy.

**A tree where the advantage can disappear.** For $`0\lt\tau\le1`$, omit the changes at splits with $`|a_j|\lt\tau`$. The omitted squared half-gradient mass is at most $`\tau^2`$ since $`\|r\|=1`$. The first derivative bound charges at most $`2k\beta\tau`$ for this bias. Apply the centered estimate only on retained coordinates with $`\sum_{|a_j|\ge\tau}a_j^2`$ in place of $`n`$. For equal splits this sum is $`\min\{n,1+\lfloor 2\log_2(1/\tau)\rfloor\}`$, counting depths from zero. With $`\tau=\epsilon/(4k\beta)`$ even the classical cost stays bounded in $`n`$ for fixed $`k,\beta,\epsilon`$. Executing the old frame may still be expensive.

## Quantum program for real responses

On the response branch, give each marker signed acceptance amplitude $`a_j`$ and send the root and all rejected components into orthogonal work. Keep the reference as $`|\perp\rangle`$. Reality gives exactly the state $`\chi=(|\perp\rangle+\sum_j y_j|j\rangle+|\mathrm{junk}\rangle)/\sqrt2`$ of the [direct program](precision.md#direct-program-for-a-real-objective). The preparation uses only known gates on the supplied copy.

For $`m\ge8`$, the collective column $`C_j=(2/m)\sum_\ell(|\perp\rangle\langle j|)_\ell`$ on the symmetric subspace has norm at most $`9/8`$ as a column, mean $`y`$ and both centered errors at most $`2/\sqrt m`$. The [ordered product bound](precision.md#a-sufficient-condition-on-the-program) therefore gives joint error $`O(k^2/m)`$ without any further access. At fixed error for one use, the [direct filtering alternative](joint.md) and [storage construction](storage.md#compressing-the-program) also start from these copies and retain only $`O(\log(n+1))`$ qubits.

**Necessity.** Take the zero-angle tree. Its $`n`$ active markers are the single excitations. Choose one of them $`j`$, a weight-two inactive label $`a`$ and $`r_\pm=\pm\lambda|j\rangle+\sqrt{1-\lambda^2}|a\rangle`$, with $`\lambda=4\sqrt\epsilon/(\beta k)\le0.04`$. Reflecting about the orthogonal complement of $`(|0\rangle-r_\pm)/\sqrt2`$ realizes each response. The copies have inner product $`g=1-\lambda^2`$. Feeding outputs back through $`k`$ uses gives ideal rotations $`T_\pm`$ by opposite angles of magnitude $`k\beta\lambda`$.

Purify the entire builder and processor as a common isometry on the copies and input. By the [pure-target dilation estimate](precision-lower.md#reversing-a-known-processor), the two restrictions are within $`\sqrt\epsilon`$ in operator norm of $`T_\pm\otimes |e_\pm\rangle`$ for unit environment vectors independent of the input. Preservation of inner products implies

```math
\|g^m I-\langle e_+|e_-\rangle T_+^\dagger T_-\|\le2\sqrt\epsilon .
```

The two eigenvalues $`e^{\pm2ik\beta\lambda}`$ force the left side to be at least $`g^m\sin(2k\beta\lambda)`$ by taking half the distance between the two possible rotated values of $`g^m`$. Thus $`g^m\lt1/3`$ and $`m=\Omega(\beta^2 k^2/\epsilon)`$.

## A common test for the other lower bounds

Use all $`n`$ active markers of the same tree. Let $`z_j`$ be unit phases and set

```math
\begin{aligned}
\lambda&=\frac{10\sqrt\epsilon}{\beta k},\qquad D=k\beta\lambda\le1/80,\\
r_z&=\frac{\lambda}{\sqrt n}\sum_j z_j|j\rangle+\sqrt{1-\lambda^2}|a\rangle.
\end{aligned}
```

Again $`O_z=I-(|0\rangle-r_z)(\langle0|-r_z^\dagger)`$ realizes the response. Each sweep rotates the root against marker $`j`$ by $`\delta_j=-\beta\lambda\,\mathrm{Re}\,z_j/\sqrt n`$. Feed the root through $`k`$ sweeps. Write $`c,u`$ for its final root and marker amplitudes, and $`c_{j,l}`$ for the root just before visit $`l`$ to $`j`$. The prefix derivative bound puts every intermediate state within $`D`$ of the root in vector norm. All root amplitudes lie in $`[1-D^2/2,1]`$. Thus

```math
u_j=\sin\delta_j\sum_{l=1}^k c_{j,l}(\cos\delta_j)^{k-l},
\qquad \|u-k\delta c\|_2\le 2D^3 .
```

Indeed the component error is at most $`k|\delta_j|(D^2/2+k\delta_j^2/2+\delta_j^2/6)`$ by the sine and cosine remainders.

### A file must reveal many signs

Choose independent uniform $`z_j=\pm1`$. Then $`cu_j`$ has sign $`-z_j`$ and magnitude at least $`0.97D/\sqrt n`$. For each file $`f`$ the conditional output $`\rho_f`$ on this test is determined by the file alone. For the pure ideal output $`\pi`$, testing the projector $`\pi`$ gives

```math
\mathbb E_f\|\rho_f-\pi\|_1^2
\le4\mathbb E_f(1-\mathrm{Tr}\,\rho_f\pi)\le2\epsilon .
```

The squared error of one column is at most the squared trace norm. Decode by negating the signs of its real marker entries, breaking ties arbitrarily. The mean bit error is $`p\le2\epsilon/(0.97D)^2\lt0.022`$.

Even given every other sign, the two possible single copies have overlap $`1-\lambda^2/n`$. Binary discrimination on $`m`$ copies, averaged over indices and the other signs, implies

```math
1-2p\le\sqrt{1-(1-\lambda^2/n)^{2m}}\le\sqrt{2m\lambda^2/n}.
```

This proves the classical lower bound for arbitrary collective measurements.

### Complex copies lack negative frequencies

Choose independent uniform phases on the circle. Purify all processing by an isometry independent of $`z`$, retaining even discarded work. Denote the work vector at the root by $`g(z)`$ and the list at the markers by $`M(z)`$. Projection onto the pure ideal output gives a unit vector $`e_z`$ for which the purified state is within $`\sqrt\epsilon`$ of the ideal times $`e_z`$. Consequently with normalized Haar measure,

```math
\|g\|_{L^2}\ge0.99,\qquad
\|M-k\delta g\|_{L^2}
\le (1+D)\sqrt\epsilon+2D^3\le0.11D .
```

All Fourier exponents in the purified state are nonnegative by linearity on input copies. Distinct tensor words in the input label basis are orthogonal. Each copy contributes degree one with squared weight $`\lambda^2/2`$. The isometry preserves each Fourier coefficient norm, and root projection cannot increase it. Thus $`\sum_\alpha|\alpha|_1\|\widehat g_\alpha\|^2\le m\lambda^2/2`$.

For each mode $`\alpha`$ of $`g`$, at least $`n-|\alpha|_1`$ coordinates are absent. For every such $`j`$, the $`\bar z_j`$ part of $`k\delta_j g`$ creates a distinct negative frequency in component $`j`$. Neither $`M`$ nor the positive part can cancel it. Orthogonal projection $`P_-`$ onto modes with any negative exponent therefore yields

```math
(0.11D)^2\ge\|P_- k\delta g\|_{L^2}^2
\ge\frac{D^2}{4}\left(0.99^2-\frac{m\lambda^2}{2n}\right).
```

This forces $`m=\Omega_\beta(nk^2/\epsilon)`$ even with quantum retention. Providing a coherent [conjugate oracle](complex.md) changes the experiment.
