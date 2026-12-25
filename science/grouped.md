# Trading initialized qubits for live calls

[Initialization bounds](initialization.md) · [Gate counts](gates.md) · [Model](model.md)

**Theorem.** Let $`q_a`$ be the minimum worst-case number of objective calls for the real [live update](model.md#the-update) with at most $`a\ge0`$ initialized helpers, in addition to the input. Allow arbitrary borrowed work, no resets and joint operator error on every input. Write $`R=(\beta/\epsilon)^2`$. For $`0\lt\beta\le1/8`$ and $`\beta^2\le\epsilon\le\beta/4`$,

```math
\boxed{q_a=\Theta\!\left(\max\{1,R/2^a\}\right).}
```

The constants are absolute for sufficiently large $`n`$ depending only on $`\beta,\epsilon`$. A single-wire controlled reflection suffices for the upper bound. The lower bound even allows arbitrary enabling projectors. At fixed step and tolerance the construction has the [same counts, borrowed width and T-depth](gates.md#one-use-at-fixed-accuracy) as the other live circuits. The gate constants can depend on step and tolerance.

A factor of two in side dimension lets a query serve twice as many groups of rotations, up to constant factors and the constant-call floor. This statement does not extend to arbitrarily high accuracy. Below the [sharp live threshold](threshold.md), bounded calls require at least $`\log_2 n-O(1)`$ initialized helpers. The [optimal rates there](live-law.md) include an interval where extra initialization leaves the call order unchanged. See [explicit call budgets](#explicit-call-budgets) for the point $`\beta=1/8,\epsilon=1/64`$.

## Why fewer calls fail

Use the [signed-marker inequality](initialization.md#what-the-calls-miss) with $`m`$ the largest power of two at most $`R/2`$, and $`L=n-\log_2 m`$. If $`q2^a\le R/16`$, then $`\rho/m\lt1/4`$ since $`m\gt R/4`$. Since $`\sin x\ge x(1-x^2/6)`$ for $`0\le x\le1/8`$, the required error satisfies

```math
\begin{aligned}
\epsilon&\ge\sin(\beta/\sqrt m)\sqrt{1-\rho/m}-q\sqrt{2/L}\\
&\ge\frac{383}{384}\sqrt{3/2}\,\epsilon-q\sqrt{2/L}.
\end{aligned}
```

This is impossible, for example, for $`L\ge 50(R/16)^2/\epsilon^2`$. Opposite root rotations require at least one call at these tolerances. The width cutoff is only sufficient.

## How to share the calls

Use the [frozen generator and grouping rule](initialization.md#no-initialized-helpers-at-error-164) with a separating width $`1/(65R)\lt w\lt1/(64R)`$. There are fewer than $`130R`$ groups. Write $`s_g=P_g Hx`$ for the response on the markers in group $`g`$ and $`v_g`$ for the old vector at its top. Put $`u\wedge v=uv^\dagger-vu^\dagger`$. The grouped generator is $`K=\sum_g s_g\wedge v_g`$. Freezing costs $`\beta^2/(2\sqrt2)`$ and grouping costs at most $`\beta\sqrt w\le\epsilon/8`$ by integrating the exponential difference.

**Batching.** Order the groups with ancestors first, and divide into consecutive batches. Let $`K_i`$ sum batch $`i`$, $`b_i=\sum_{g\in i}\|s_g\|^2`$, so $`\sum_i b_i\le1`$. Replace $`e^{-\beta K}`$ by the product of $`e^{-\beta K_i}`$ in that order. This costs at most another $`\beta^2/(2\sqrt2)`$.

Indeed, scale all exponents by $`s\in[0,1]`$ and let $`U_{\lt i}`$ be the preceding product. The body generator (product adjoint times derivative) replaces each $`v_g`$ by $`U_{\lt i}^\dagger v_g`$ because preceding batches fix its marker rows. The vectors still use only earlier coordinates. The strictly lower rows are disjoint. Using $`\|A\|\le\|A\|_{\rm F}/\sqrt2`$ for real skew matrices gives

```math
\begin{gathered}
\|U_{\lt i}-I\|\le s\beta\sqrt{\sum_{j\lt i} b_j},\\
\|U^\dagger U'+\beta K\|\\
\le s\beta^2\sqrt{\sum_i b_i\sum_{j\lt i}b_j}\le s\beta^2/\sqrt2 .
\end{gathered}
```

In detail, a prefix has generator norm at most $`\beta\sqrt{\sum_{j\lt i}b_j}`$ by the disjoint rows. Integrating gives the first inequality. For the second use the row differences and $`\|v_g\|\le1`$. Integrate against the remaining frozen evolution.

### One port with several tags

For $`a\ge3`$ take batches of at most $`r=2^{a-2}`$ groups. One bit enables the query. The other $`a-1`$ bits provide $`2r`$ tags. Let $`w_\ell`$ be a real orthonormal basis of the span of the batch's top vectors, of dimension at most $`r`$. Let $`P`$ project onto that span. Put $`e_\ell=|0,\ell\rangle x`$ and $`f_\ell(y)=|1,\ell\rangle y`$. Reserve two unused disabled tags with inclusions $`J_1,J_2`$. For a marker $`m_j`$ in this batch put $`d_j=v_{g(j)}`$, otherwise set $`d_j=0`$ (also zero on the root). Let $`D`$ be diagonal with entries $`\sqrt{1-\|d_j\|^2}`$. For $`\xi_j=\langle m_j,\xi\rangle`$ use the known encoding

```math
\begin{aligned}
\sqrt2 V\xi
={}&\sum_\ell e_\ell\langle w_\ell,\xi\rangle+J_1(I-P)\xi\\
&+\sum_{j,\ell} f_\ell(m_j)\langle w_\ell,d_j\rangle\xi_j+J_2D\xi .
\end{aligned}
```

Each line separately has norm $`\|\xi\|`$ and the two ranges are orthogonal. For $`A=\sum_\ell f_\ell(Hx)\wedge e_\ell`$ and $`B=(2VV^\dagger-I)A(2VV^\dagger-I)`$, direct compression gives

```math
2V^\dagger A V=K_i,\qquad (A+B)V=VK_i .
```

Indeed $`V^\dagger e_\ell=w_\ell/\sqrt2`$ and the marker coordinates of $`V^\dagger f_\ell(Hx)`$ are $`r_j\langle w_\ell,d_j\rangle/\sqrt2`$. Conjugation cancels the blocks between the encoded space and its complement. Each exponential of $`A`$ uses two calls. Conjugate simultaneous known rotations between $`e_\ell`$ and $`f_\ell(x)`$ by the same controlled $`H=W^\dagger OW`$. Exponentiating $`B`$ uses the same calls between known reflections. Decode after the batch. This handles comparable groups and any overlap of their incoming vectors.

For $`a\le2`$ take single groups and use the [four signed conjugates](initialization.md#four-conjugates-per-group) with a borrowed control. This loses only a constant factor. In either case the number of batches is $`O(1+R/2^a)`$.

### Uniform simulation cost per batch

In both cases the skew terms have sum of norms at most two. Let $`S(t)`$ apply their half steps forward and then backward. Set $`u=1/(2-2^{1/3})`$ and form

```math
S(ut)S((1-2u)t)S(ut).
```

Its Taylor series agrees with the exact exponential through degree four. The logarithm near zero is odd by time reversal, the first coefficient is the desired generator and the cubic error cancels since $`2u^3+(1-2u)^3=0`$. Commutators involving the cubic term first enter at degree four. The sum of exponent norms per unit time is at most $`2(4u-1)\lt9`$. On the real axis the product rule and unitarity bound the fifth derivative by $`9^5`$ and the exact one by $`2^5`$. Thus the error per step is at most $`500|t|^5`$.

Use 16 steps per batch at $`t=-\beta/16`$ with generators summing to $`K_i`$ on the encoded space. Telescope with ideal prefixes, which return the helpers. Total simulation error is at most

```math
130R\,500\beta^5/16^4\le0.124\,\epsilon
```

since $`\beta^7/\epsilon^3\le\beta\le1/8`$. Freezing, grouping, batching and simulation together cost at most $`(1/\sqrt2+1/8+0.124)\epsilon`$. This leaves more than $`0.04\epsilon`$ for synthesis. Each step uses three symmetric products of at most four terms, so the call count per batch is bounded by an absolute constant.

### Cost of the known encoding

At fixed parameters ignore excess helpers once a single batch holds every group. Use the [short addresses](gates.md#short-reversible-addresses) of the root and retained markers. They contain every top vector. Split equally into the two spare tags. On the first, align the basis $`w_\ell`$ with distinct short coordinates by at most one Householder per vector, exchange those coordinates with $`e_\ell`$ and undo the alignment on the spare tag. On the second, rotate each marker's tag into the stated amplitudes. One fixed tag rotation per group suffices. Reflect about the encoded subspace by conjugating the all-helpers-zero sign by this encoding.

Each Householder is a full zero sign conjugated by a [real short frame](gates.md#real-traversals-without-initialized-helpers) preparing its normal, with control tags included in the sign. A fixed basis exchange uses an affine change of coordinates and a [selected flip](gates.md#tests-with-no-clean-flag). Group membership uses the same tests. Undo the address map before a traversal. All operations have full-space guarantees. To avoid deciding exact rank, search finite candidate orthogonal alignments and coordinates to the allocated tolerance, certifying the reconstructed top vectors by intervals. The exact span above proves existence, and the sum of squared response amplitudes is at most one, so a uniform vector tolerance bounds the generator error by at most twice that tolerance. Only constantly many such operations occur at fixed parameters. The [gate bounds](gates.md#one-use-at-fixed-accuracy) follow. The [batch checks](../verification/verify_batches.py) test compression, fourth-order cancellation and leakage across batches.

## Explicit call budgets

Here we sharpen the constants at $`\epsilon=1/64`$, $`0\lt\beta\le\bar\beta=1/8`$. One initialized helper suffices for **616** calls. Two suffice for **360**. These are upper bounds with [the same gate costs](gates.md). Instead of splitting into many small steps, we use four calls per stage and bound the leakage that survives to the end.

### Scheduling the groups

Use $`\tau=0.01525`$, $`D=10^6`$, $`T=D\tau`$. Start at $`k_0=0,k_1=T`$. For $`i\ge1`$ take $`k_{i+1}`$ to be the largest integer $`y\ge k_i`$ satisfying

```math
704D(y-k_i)+5y^2\le640DT .
```

[Integer evaluation](../verification/verify_grouped.py) gives $`k_{90}=994261`$, $`k_{91}=1001008`$. Successive gaps decrease by at least seven. Set $`l_0=0`$, $`l_i=k_i/D-\delta`$ for positive indices, choosing $`0\lt\delta\lt10^{-6}`$ by parallel interval tests to avoid every mass tie. Thus $`l_1\lt\tau`$ and for positive labels

```math
1.1(l_{i+1}-l_i)+l_{i+1}^2/128\le\tau .
```

Label each node by the largest cut reached by its mass $`p_j`$. Decreasing spacings imply $`l_{a+b}\le l_a+l_b`$. A sum of labels above 90 would already force total mass at least $`l_{91}\gt1`$ by reducing to sum 91. Thus child labels sum to at most the parent label. Discard zero and contract adjacent equal positive labels into chains as before.

A subtree of label $`i`$ fits in $`i`$ stages of at most two incomparable groups, with its root alone first. A single child has smaller label. For children of labels $`a,b`$ run both child roots together after the parent, then append their remaining schedules serially. This uses at most $`1+1+(a-1)+(b-1)\le i`$ stages. With one helper serialize all groups. There are $`K\le65`$ terminal groups since their top masses are disjoint and at least $`l_1\gt1/66`$. Each unary edge consumes a label and binary splitting never increases the sum. The number of groups is at most $`(90-K)+(K-1)+K\le154`$.

### Replacing a chain by one rotation

For group $`g`$ use its top vector $`v`$, mass $`p`$, width $`w=p-p_{\rm bottom}`$ and $`a=\|s_g\|`$. Replace the [exact ordered product](gates.md#a-correction-on-few-markers) of its increments $`T_g`$ by $`A_g=\exp[-\beta(s_g\wedge v)]`$. With subscripts denoting groups, put

```math
S=\sum_g p_g^2 a_g^2(1-a_g^2).
```

We will need the negative term in the estimate

```math
\left\|W^\dagger W'_O-\prod_g^\leftarrow A_g\right\|^2
\le \bar\beta^2\tau-\bar\beta^4 S/2 .
```

Scale all exponents by $`s\in[0,1]`$. Connect $`A_g`$ to $`T_g`$ by $`T_g(s)A_g(1-s)`$. Its body generator is conjugate to

```math
-\beta\sum_{j\in g} r_j\, m_j\wedge(T_{g,\lt j}(s)^\dagger v_j-v)
```

because preceding factors fix $`m_j`$. In the basis $`v/\sqrt p`$ followed by group markers, each parenthesis uses only earlier coordinates by the child recurrence below. In the norm $`\|K\|_*=\|K\|_{\rm F}/\sqrt2`$ the squared speed is exactly $`\beta^2\sum_j r_j^2\|T_{g,\lt j}(s)^\dagger v_j-v\|^2`$.

Number the chain locally. For each edge set $`h_i=p_i-p_{i+1}`$. Its child amplitude factor $`b_i`$ is a signed sine or cosine with $`b_i^2=p_{i+1}/p_i`$. The child anchor is $`c_{i+1}=b_i c_i+\dot b_i m_i`$, with the dot denoting angle derivative. Undoing the scaled increment replaces the coefficient of $`c_i`$ by $`b_i'=b_i\cos\Delta_i+\dot b_i\sin\Delta_i`$ at shift $`\Delta_i=-s\beta a_i r_i`$, where $`a_i`$ is the signed node amplitude. Thus

```math
\begin{gathered}
v^\dagger T_{g,\lt j}(s)^\dagger v_j=p_j\prod_{i\lt j}b'_i/b_i,\\
b'_i/b_i\ge1-|\Delta_i|\sqrt{h_i/p_{i+1}}-\Delta_i^2/2\gt0 .
\end{gathered}
```

Indeed $`h_i\le w\le p_{i+1}`$ by the cut spacings. Bound the product below by one minus the sum of losses. Use $`p_j\sqrt{p_i/p_{i+1}}\le p`$. For $`a\gt0`$ set $`z_i=|r_i|/a`$, $`X_i=\sum_{j\gt i}z_j^2`$. Since $`\sum_i z_i^2X_i\le1/2`$, the squared speed divided by $`\beta^2 a^2`$ is at most

```math
\sum_i X_i(h_i+2s\beta p a\sqrt{h_i}\,z_i)+s^2\beta^2 p^2 a^2/2 .
```

Integrate from zero to one and complete the square in $`\sqrt{h_i}`$ with $`\lambda=1.1`$. The resulting bound is

```math
\begin{aligned}
&\lambda w+\beta^2p^2a^2
\left(\frac16+\frac14\sum_i z_i^2\frac{X_i^2}{\lambda-X_i}\right)\\
&\le\lambda w+\bar\beta^2p^2a^2/2
\le\tau-\bar\beta^2p^2(1-a^2)/2 .
\end{aligned}
```

The sum is a lower Riemann sum for $`x^2/(\lambda-x)`$ on the unit interval. Its integral is $`1.21\log(11)-1.6\lt4/3`$. Zero-response groups are constant.

Run all paths at the same $`s`$. Move discarded increments last, parents first, and run each as a singleton from identity at speed at most $`\beta|r_j|\sqrt\tau`$. Each derivative is real skew on its own markers plus one earlier line. Conjugating by preceding paths moves only that line. There are no entries entirely on earlier coordinates because a skew matrix vanishes on a single real line. Thus the squared $`\|\cdot\|_*`$ norms add. Bound operator norm by $`\|\cdot\|_*`$ and squared distance by integrated squared speed. Summing with $`\sum_j r_j^2\le1`$ proves the chain estimate.


### Four calls per stage

Give each group a different tag $`\ell=0,1`$. Write $`J_\ell^+ y=|1,\ell\rangle y`$ and $`Jy=|0,0\rangle y`$. With one helper omit the tag. Incomparable groups have orthogonal incoming vectors, each perpendicular to both marker spaces. For each group let $`u=v/\sqrt p`$, $`t=\beta\sqrt p`$.

- $`E`$ swaps $`Jm_j`$ with $`J_\ell^+m_j`$ on the group's markers.
- $`D`$ negates the range of $`J_\ell^+(I-P_g)`$ on each assigned tag and fixes the rest.
- $`Q`$ applies $`H`$ on first helper one. Both tags share the same controlled call.
- $`L`$ rotates each ordered pair $`(Ju,J_\ell^+x)`$ by $`-\theta`$ with $`\theta=\arcsin(t/2)`$. Set $`R=QLQ`$ and apply $`EDRDRE`$ rightmost first.

Write $`c=\sqrt{1-a^2}`$, $`e=Ju`$, $`b=Js_g/a`$, $`d=J_\ell^+(I-P_g)Hx/c`$. The two rotations pair $`e`$ first with $`ab+cd`$, then with $`ab-cd`$. The triples are mutually orthogonal within a stage. Take zero norms by continuity. With $`\kappa=1-\sqrt{1-t^2/4}`$, multiplication gives the clean input columns in coordinates $`e,b,d`$,

```math
\begin{pmatrix}
1-t^2a^2/2 & ta(1-\kappa a^2)\\
-ta(1-\kappa a^2)&1-t^2a^2/2-2\kappa^2a^2c^2\\
-t\kappa a^2c&2\kappa ac(1-\kappa a^2)
\end{pmatrix}.
```

All other clean directions are fixed. The desired angle is $`-ta`$. Since $`t^2/8\le\kappa\le0.1255t^2`$, sine Taylor bounds through degree five give off-diagonal error at most $`(ta)^3/24`$. Diagonal errors are at most $`(ta)^4/24+2\kappa^2a^2c^2`$. Summing the clean block errors costs at most

```math
C_0=\bar\beta^3/24+(1/24+2\cdot0.126^2)\bar\beta^4 .
```

Telescope on a clean unit input $`\xi`$ with ideal prefixes and actual suffixes. Earlier ideal rotations fix every later $`b_g`$, so $`\sum_g|\langle b_g,\xi\rangle|^2\le1`$. The sum of leakage norms is at most

```math
\begin{aligned}
&\sum_g(0.126\,t_g^3a_g^2 c_g+
0.251\,t_g^2 a_g c_g |\langle b_g,\xi\rangle|)\\
&\le L_0\sqrt S,\qquad
L_0=(0.126\bar\beta+0.251)\bar\beta^2 .
\end{aligned}
```

Cauchy–Schwarz uses $`\sum_g p_ga_g^2\le1`$. Each suffix obeys the same estimates on clean inputs, so its clean-to-leakage norm is at most $`C_0+L_0`$. The reverse block has equal norm by unitarity, as both are determined by the smallest singular value of the square clean block.

Transport the local leakage through the actual suffixes. Its final clean component costs at most $`(C_0+L_0)L_0`$. Its orthogonal component costs at most $`L_0\sqrt S`$ and its square is absorbed by the chain estimate since $`L_0^2\lt\bar\beta^4/2`$. Charge the local clean errors separately. Including synthesis gives

```math
\begin{gathered}
\bar\beta\sqrt\tau+C_0+(C_0+L_0)L_0+1/32768\\
\lt0.015585\lt1/64 .
\end{gathered}
```

The [flag-free tests](gates.md#tests-with-no-clean-flag) implement $`D,E`$. For tag one, conjugate the tag-zero exchange by a CNOT from flag to tag. To implement $`L`$, similarly bring its active tag to zero. On the clean sector the Householder normal to $`x+u`$ sends $`x`$ to $`-u`$. Conjugate a selected flag rotation at data zero by this reflection, reversing its angle for the minus sign. Compile the reflection as for the [borrowed control](initialization.md#four-conjugates-per-group). Every use of $`Q`$ takes two traversals and one call. No helper is reset. At four calls per stage the caps are $`4\cdot154`$ and $`4\cdot90`$.
