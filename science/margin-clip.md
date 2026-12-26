# Bound the amplitude using an earlier grid point

[Stratified comparison](margin-strata.md) · [Starting estimates](margin-small.md#starting-estimates)

Let $`q=\lceil\ln L\rceil`$, $`k_0=\lfloor q/(100\ln q)\rfloor`$ and $`k=\lceil q^{2.2}\rceil`$. Use $`qk_0`$ fixed grid depths with gaps at most $`\lceil L/(qk_0)\rceil`$ including both boundary gaps from zero and up to $`L`$. For example take the depths $`\lceil jL/(qk_0)\rceil`$ for $`1\le j\le qk_0`$. Write $`Z=\max_{d\ {\rm on\ the\ grid}}D_d`$. For a group $`G`$ containing at most one depth from each of the $`k`$ consecutive strata of lengths differing by at most one, put

```math
D_G=\frac1k\sum_{d\in G}D_d,\qquad
H=q^{-1.99},\qquad N=\lfloor q^{.995}\rfloor,\qquad T=q^{2.2}(\ln q)^2/L .
```

Use the same divisor $`k`$ when some strata are missing. The grid and the strata need not be aligned.

For $`d\in G`$ let $`g(d)`$ be the last grid depth **strictly before** $`d`$, using depth zero if none exists. The empty prefix is shared by all addresses and $`D_0=0`$. At depth $`d`$ retain only the prefixes $`c\ne h_d`$ whose ancestor at depth $`g(d)`$ is $`h_{g(d)}`$. Write $`\widetilde D_d`$ for the sum of $`m_{dc}^2`$ over these retained prefixes and $`\widetilde D_G=k^{-1}\sum_{d\in G}\widetilde D_d`$. Then

```math
0\le D_G-\widetilde D_G\le Z,\qquad 0\le\widetilde D_G\le H . \tag{C1}
```

These bounds hold for any nonnegative marker masses of total at most one and any candidate $`h`$.

Indeed the omitted off-path prefixes descend from the off-path cells at $`g(d)`$. Within each such cell the sum of descendant squares is at most the square of its mass. For the second bound partition the depths into intervals $`(g_i,g_{i+1}]`$ between grid points, with zero adjoined and a final endpoint $`L`$ if needed. Let $`b_i`$ denote the total mass of markers first differing from $`h`$ in this interval. For $`d`$ in the interval the retained mass is at most $`b_i`$, so $`\widetilde D_d\le b_i^2`$. An interval of length $`s`$ intersects at most $`2+s/\lfloor L/k\rfloor`$ strata, since all but at most two are fully contained. Consequently

```math
\widetilde D_G\le
\max_i\frac{|G\cap(g_i,g_{i+1}]|}{k}\sum_i b_i^2
\le C\left(k^{-1}+\frac{\ln q}{q^2}\right)=o(H).
```

Here $`\sum_i b_i\le1`$ by disjointness. In particular the second bound of (C1) is uniform for large $`L`$.

## A polynomial bounded on the restricted range

Let $`\mathcal T_N`$ denote the Chebyshev polynomial with $`\mathcal T_N(\cos v)=\cos(Nv)`$. Use the normalized Fejér polynomial

```math
P(t)=\frac{1-\mathcal T_N(1-2t/H)}{N^2(2t/H)},\qquad P(0)=1 .
```

The numerator vanishes at zero. For $`0\le t\le H`$ put $`u=\arcsin\sqrt{t/H}`$. Then

```math
P(t)=\left(\frac{\sin(Nu)}{N\sin u}\right)^2,\qquad
0\le P(t)\le1,\qquad
\sqrt t\,P(t)\le\sqrt H/N .
```

At zero use continuity. The two upper bounds follow from $`|\sin(Nu)|\le\min\{N\sin u,1\}`$ on this interval. For $`t\le H/(100N^2)`$ one has $`Nu\le\pi/20`$ by $`\arcsin v\le\pi v/2`$ on $`[0,1]`$. Thus $`P(t)\ge .99`$ by $`\sin(Nu)\ge Nu(1-(Nu)^2/6)`$ and $`\sin u\le u`$.

Set $`P_G=P(\widetilde D_G)`$. It follows from (C1) that

```math
\begin{aligned}
0\le P_G&\le1,\qquad
\sqrt{D_G}\,P_G\le \sqrt H/N+\sqrt Z\le q^{-1.98}+\sqrt Z,\\
P_G&\ge .99\quad\text{if }D_G\le H/(100N^2).
\end{aligned} \tag{C2}
```

The slack in the exponent absorbs rounding of $`N`$ since $`\sqrt H/N=(1+o(1))q^{-1.99}`$. Thus $`T\sqrt{D_G}\,P_G\le q^{.22}(\ln q)^2/L+T\sqrt Z`$. The restriction was used only to evaluate the scalar. The vector it multiplies can still use every off-path prefix in $`G`$.

## Compute the scalar on a full borrowed label

Use one coordinate $`(d,c)`$ per prefix at every chosen depth and take

```math
g_i^G=\frac1{\sqrt k}\sum_{d\in G}e_{d,c_d(i)},\qquad
a=\sum_i x_i g_i^G .
```

Pad missing slots by zero. Let $`S_h`$ be diagonal, equal to $`\operatorname{sgn}(c-h_d)`$ at retained coordinates and zero elsewhere. Then $`\|S_h a\|^2=\widetilde D_G`$. With real symmetric Clifford generators on a full exterior algebra the exact square $`\Gamma(S_h a)^2`$ equals $`\widetilde D_G I`$.

Here and below the circuit uses the physical high-path list $`\widehat u`$ and ideal restricted rotations. The [internal sums](endpoint-words.md#internal-sums-as-compressed-columns) with known contractions $`\Gamma(g_i^G)`$ provide $`\Gamma(\sum_i \widehat u_i^2 g_i^G)`$ at a fixed divisor. Its unscaled error relative to $`\Gamma(a)`$ is at most $`K`$ in concentration by the squared-list bound and $`\|g_i^G\|\le1`$. For each candidate $`h`$ express $`S_h`$ as the average of two diagonal orthogonals, both using the desired sign on retained coordinates and opposite signs elsewhere. Their exterior lifts conjugate Clifford generators by these orthogonals. Replace each of the two conjugating factors separately by its [polynomial selector](margin-small.md#realize-the-sibling-weights-without-identifying-the-marker) over all candidates. The known candidate signs use only prefix comparisons. Each selector error is $`O_\beta(K)`$ in operator norm and the factors remain bounded on every response. Averaging the conjugates gives $`\Gamma(S_h a)+O_\beta(K)`$ before division. Multiplying two copies with fresh failure labels gives an internal block $`A_G`$ for which

```math
\|A_G\|\le1,\qquad
\|A_G-(\widetilde D_G/B)I\|\le C_\beta K
```

in concentration, with a common known constant $`B\ge1`$. Contractivity holds throughout the response domain. The use of $`h`$ and the retained set in the ideal estimate does not supply either to the circuit. Each block costs a fixed number of restricted rotations. Omitting the earlier-ancestor condition gives the analogous block for $`D_G`$.

Write $`P(t)=\sum_{j=0}^{N-1}p_jt^j`$ and $`S=\sum_j|p_j|B^j`$. Then

```math
1\le S\le \exp(O_\beta(N\ln q))=L^{o(1)} .
```

Indeed the sum of absolute coefficients of $`\mathcal T_N(x)`$ is at most $`3^N`$ by its two-term recurrence. Substitution of $`1-2t/H`$ increases the coefficient sum weighted by $`B^j`$ by at most $`(1+2B/H)^N`$. Subtracting from one cancels the constant term and division by $`2N^2t/H`$ costs at most a factor $`H/(2N^2B)`$ on this nonconstant part. The last asymptotic follows from $`q^{.995}\ln q=o(\ln L)`$.

The [single sequence of powers](margin-variable.md#evaluate-the-polynomial-using-one-sequence-of-powers) realizes the internal block

```math
\frac{\widehat P_G}{S}=\frac1S\sum_{j=0}^{N-1} p_j B^j A_G^j .
```

At power $`j`$ split off a fraction $`\sqrt{|p_j|B^j/\sum_{i\ge j}|p_i|B^i}`$ of the continuing success amplitude, skipping zero coefficients. Continue on the remaining amplitude with the next application of $`A_G`$. Combine the selected outputs by a known unit row with entries $`\operatorname{sgn}(p_j)\sqrt{|p_j|B^j/S}`$. All unused outputs are routed to disjoint labels. This requires $`O_\beta(N)`$ rotations and $`O_\beta(N(n+1))`$ data labels. The same template applies in direct sum over the borrowed group labels, with known gates depending on the group and a common objective port. No input label is prepared.

By telescoping powers of contractions the unscaled estimate is

```math
\|\widehat P_G-P_G I\|\le C_\beta N S K\le L^{.01}K
```

in concentration for sufficiently large $`L`$. The divisor $`S`$ is also at most $`L^{.01}`$. On all responses $`\|\widehat P_G\|\le S`$. Thus the scalar bound (C2) is used at the ideal argument even when the implemented matrix is perturbed. No polynomial estimate outside $`[0,H]`$ is needed. Physical replacement of the restricted rotations is charged by the enclosing word.
