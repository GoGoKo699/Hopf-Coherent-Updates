# How much quantum memory must cross the cutoff?

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

The [query bound](reuse.md) counts uses of the objective. The original program for $`k`$ later calls stores $`O(k^2)`$ copies of a column on $`O(n)`$ qubits each. Here we remove most of the address width. All constants in this section may depend on the fixed step and fixed joint error of the [reuse experiment](reuse.md). Count all objective-dependent storage, including classical bits, in qubit equivalents. No preshared resource bypasses the cutoff.

## One use

At fixed accuracy the optimal worst-case program size for one use is $`\Theta(\log(n+1))`$ qubits. The upper construction still uses a constant number of objective calls. The compression applies only to the response column. The old circuit and the map of its known parameters remain available on both sides.

## Compressing the program

Fix a threshold $`\tau=c/k`$ with a sufficiently small positive constant $`c`$. Retain markers with $`|a_j|\gt \tau`$. There are at most $`n/\tau^2`$ by the squared mass per depth. Write $`r_H`$ for the retained projection of the [response column](programs.md). Project each program copy onto the reference plus these markers. The success probability and conditional vector are

```math
p=(1+\|r_H\|^2)/2\ge1/2,\qquad
\zeta=(|\perp\rangle-r_H)/\sqrt{2p}.
```

Each success can be relabeled into the retained list plus one reference symbol. The processor knows the inverse relabeling. Applying the reflection that negates $`\zeta`$ to $`|\perp\rangle`$ and projecting the output block onto the retained markers gives $`r_H/p`$. This projection is part of the block encoding. Attenuate this block by the empirical success fraction $`\hat p`$ using a single controlled rotation. The effective response is a contraction because $`\|r_H\|\le p`$. The associated half-gradient $`\tilde y`$ satisfies

```math
\|\tilde y-y\|_2\le \tau+|\hat p-p|.
```

The omitted part uses $`\|r\|_2=1`$. The retained error uses $`|a_j|\le1`$. Apply the [path bound](programs.md#converting-angle-accuracy-to-frame-accuracy) and telescope over $`k`$ uses. It suffices to have $`|\hat p-p|\le c/k`$. A fixed, sufficiently large multiple of $`k^2`$ independent trials supplies enough successes for the [symmetric banks](reuse.md) and the required frequency accuracy except with an arbitrarily small fixed probability by Hoeffding's bound. Conditional on the flags the successful copies are identical. On failure the processor may output any channel, charging twice the failure probability in trace norm. No run is discarded.

With a small enough $`c`$ and separate error allowances for the compiler and bank simulation, the joint error stays within the target. The same compiler works for $`\tilde y`$ since it requires only a projected real column of norm at most one. The size is $`O(k^2\log(nk+2))`$ qubits plus $`O(\log(k+1))`$ bits for the count. Enumerating and accessing the retained labels is an additional old-model cost.

## A later choice forces information to survive

For a single use choose one of the $`n`$ all-left markers uniformly as the only nonzero response. Applying the new frame to the root yields that marker with probability $`\sin^2\beta`$. Hence the late processor can guess its identity with probability at least $`\sin^2\beta-\epsilon`$ by measuring the output. Fano's inequality gives information at least $`(\sin^2\beta-\epsilon)\log_2 n-1`$ bits. Data processing and the entropy bound on a program of dimension $`D`$ limit this to $`\log_2 D`$. Together with the nonzero cost for two distinguishable objectives, this proves the single-use claim.

For $`1\le k\le\sqrt{n}`$ a more general lower bound is

```math
\log_2 D=\Omega_{\beta,\epsilon}\!\left(k^2\log(1+n/k^2)\right).
```

For $`m=\lfloor10^{-4}\beta^2 k^2\rfloor\ge1`$, reserve $`m`$ disjoint groups of $`d=\lfloor n/m\rfloor`$ markers each. In each group choose one uniform active address independently. Use the [spine reflection](programs.md#lower-bound-even-when-the-classical-record-is-hidden) with positive amplitude $`\lambda/\sqrt{m}`$ on those addresses and the remaining norm in the inactive off-spine marker. Set $`\lambda=\pi\sqrt{m}/(2\beta k)`$. The late tester chooses a group, fixes the root and all its markers, and negates the other groups. Unused markers do not rotate. There is exactly one active address in the selected group.

The [forward-only rotation argument](reuse.md#quantum-lower-bound-by-selecting-a-late-address) applies with $`kt=\pi/2`$. Its ideal vector error is at most $`(2+3\pi)\pi/200\lt 0.18`$. Thus the tester can guess the requested symbol with error below $`1/4`$, including the joint implementation error. By Fano, each independent symbol has mutual information at least $`\log_2 d-h_2(1/4)-\tfrac14\log_2(d-1)`$ with the stored program, where $`h_2`$ is binary entropy. The chain rule and independence bound the sum of these mutual informations by $`\log_2 D`$. This gives the stated bound. For bounded $`k`$ with $`m=0`$, the one-use argument suffices, since the tester may ignore the remaining calls.

The storage bounds agree in order for $`n\ge k^{2+\delta}`$ with fixed $`\delta\gt 0`$. A logarithmic gap can remain near $`k=\sqrt{n}`$. The program size excludes processing workspace and the known old control table. It gives no promise of sublinear physical hardware.
