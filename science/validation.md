# A delayed question with one output bit

[Science guide](README.md) · [Hidden-sign device](device.md) · [Checks](../verification/verify_signs.py)

What if the user only wants a classical prediction? Use the [same sealed device](device.md#a-controlled-reflection-with-hidden-signs). After disconnection, supply a perfect matching $`M`$ of the $`n`$ modes with edge weights $`w_{ij}=b\,s_i s_j`$ for one unknown $`b\in\{-1,1\}`$. The processor must report $`b`$ with probability at least $`2/3`$ for every valid instance. The matching is unavailable to the builder.

This variant of [Boolean Hidden Matching](../references/README.md#what-can-be-saved-for-later) counts **preparation queries**, allowing an unlimited classical message. A quantum record needs one call. A classical record needs $`\Theta(\sqrt n)`$. This is a separate prediction task with no requirement to implement a frame.

## A measurement after the matching arrives

Keep $`\sigma v_s`$ from one call. Measure each matched pair in its symmetric and antisymmetric modes and multiply the observed sign by its edge weight. This gives $`b`$ exactly. Zero calls fail because flipping one endpoint of each pair and reversing $`b`$ leaves the supplied data unchanged.

The actual updated root also works with repetition. With $`a=\sin(\beta/\sqrt n)`$, $`c=\cos(\beta/\sqrt n)`$, assign zero to a vacuum outcome. For the resulting variable $`X`$,

```math
\mathbb E[b X]=2a^2\sum_{ij\in M}c^{i+j-2}
\ge\beta^2(1-\beta^2)(1-\beta^2/3).
```

Indeed $`c^{2n}\ge1-\beta^2`$ and $`na^2\ge\beta^2(1-\beta^2/3)`$. The nonvacuum probability $`1-c^{2n}`$ lies between $`1-e^{-\beta^2}`$ and $`\beta^2`$. Take the first nonvacuum answer from 32 independent ideal roots, guessing fairly if all fail. At $`\beta=1/8`$ success is at least

```math
\tfrac12+\tfrac12(1-e^{-32\beta^2})(1-\beta^2)(1-\beta^2/3)\gt0.69265 .
```

All trials count. A [detached program](reuse.md#query-bounds) can serve the same test on 32 fresh vacuum inputs. The whole measurement is one binary decision on the joint output, so unhalved joint trace error $`\epsilon`$ reduces success by at most $`\epsilon/2`$, even for correlated errors. Success still exceeds $`2/3`$ in the stated error range. The direct one-call solution avoids the gradient step entirely.

## A classical record

Interfere a known uniform one-excitation state with $`\sigma v_s`$ on a branch flag. Measuring the flag in the Hadamard basis and the mode in the standard basis returns a uniform index $`j`$ and $`\sigma s_j`$ in one call. Repeat $`t=\lceil2\sqrt n\rceil`$ times. Any sampled edge reveals $`b`$. For a fixed matching the number of unordered pairs of draws that are mates has mean $`\mu=t(t-1)/(2n)\ge3/2`$. The indicators are pairwise independent, even for overlapping draws by conditioning on the common index. Variance is at most $`\mu`$, so the chance of no hit is at most $`1/\mu\le2/3`$. Guessing on failure suffices.

## Why fewer calls cannot suffice

Take $`\sigma=1`$ and uniform independent $`s,M,b`$. Condition on any file $`f`$ of positive probability. By projecting the [purified builder](device.md#what-a-classical-file-must-remember) onto this file and normalizing by $`\sqrt{\Pr(f)}`$, its likelihood is

```math
L(s)=\frac{\Pr(f\mid s)}{\Pr(f)}
=\left\|\sum_{|A|\le2q} v_A\chi_A(s)\right\|^2,\qquad
\sum_A\|v_A\|^2=1 .
```

Set $`a_I^2=\sum_{A\supseteq I}\|v_A\|^2`$ with $`a_I\ge0`$. Group the Fourier coefficient at $`C=A\triangle B`$ by $`I=A\setminus B`$. Cauchy–Schwarz on the common part $`A\cap B`$ gives

```math
|\widehat L(C)|\le\sum_{I\subseteq C}a_I a_{C\setminus I},\qquad
\sum_{|C|=2l}|\widehat L(C)|^2\le4^l\binom{4q}{2l}.
```

For the second bound, squaring costs at most $`2^{2l}`$ terms by Cauchy–Schwarz. Drop disjointness in the sum of products of squares, use $`\sum_{|I|=j}a_I^2\le\binom{2q}j`$ and sum by size using Vandermonde's identity.

For $`S\subseteq M`$ the conditional moment of the product of weights in $`S`$ is $`b^{|S|}\widehat L(V(S))`$, where $`V(S)`$ lists the endpoints. Only odd levels differ under the two bits. Parseval on densities relative to uniform weights and Cauchy–Schwarz bound the squared total variation distance by the sum of squared odd moments. Each set of $`2l`$ endpoints occurs with probability $`\binom{n/2}l/\binom n{2l}`$. For $`4q\le n`$,

```math
\mathbb E_M\,{\rm TV}^2
\le\sum_{l\ {\rm odd}}\binom{n/2}l\,4^l
  \frac{\binom{4q}{2l}}{\binom n{2l}}
\le\sum_{l\ {\rm odd}}\frac{(32q^2/n)^l}{l!}
=\sinh(32q^2/n).
```

The finite sum runs to $`n/2`$ and uses the binomial ratio bound $`(4q/n)^{2l}`$. The bound is uniform in the file. Success at least $`2/3`$ requires mean total variation at least $`1/3`$, giving $`q=\Omega(\sqrt n)`$. Larger $`q`$ already satisfy this order.

Each call costs $`\Theta(n)`$ logical gates. Preparing the uniform excitation and measuring the matched pairs use $`O(n)`$ gates with arbitrary connectivity. Thus the quantum gate counts are $`\Theta(n)`$ with a quantum record and $`\Theta(n^{3/2})`$ with a classical record. Reading the matching as an explicit list also costs $`O(n\log n)`$ classical bits.
