# An independent Gaussian lower bound for repeated updates

[Hierarchy](hierarchy.md) · [Haar reduction](hierarchy-haar.md) · [Update rule](model.md#the-update) · [Matching algorithm](hierarchy-upper.md)

Fix $`s\ge1`$ and $`0\lt\beta_1,\ldots,\beta_s\le1/8`$. Start with all angles zero in the signed real tree of depth $`n`$. For sufficiently small fixed unhalved trace error, producing even the final root state requires

```math
\Omega_{s,\boldsymbol\beta}\!\left(n^{s/(s+1)}\right)
```

worst-case calls to one repeated complex Hermitian reflection. Controls, inverses, adaptive measurements, unlimited initialized memory and private discards are allowed. There is no conjugate port or advice about the reflection.

This proof derives the exponent without the Haar word theorem. A single reflection contains a path of independent random blocks. In the root coherence the alternating orientations of the blocks identify one contribution from each update. A joint estimate on derivatives of the **same** circuit state limits how rapidly a processor can produce that correlation. The proof has its own sufficiently small error condition and treats one fixed horizon. See the [Haar reduction](hierarchy-haar.md) for explicit tolerances.

## A reflection containing a path

Put $`d=\lfloor n/s\rfloor`$. Take spaces $`V_0,\ldots,V_s`$ of dimensions $`1,d,\ldots,d`$. For $`1\le i\le s`$ let $`G_i:V_{i-1}\to V_i`$ have independent standard complex Gaussian entries of density $`e^{-|z|^2}/\pi`$, independent across all edges. Put $`M_i=G_i/\sqrt d`$. The Hermitian block matrix $`T`$ has forward blocks $`M_i`$, reverse blocks $`M_i^\dagger`$ and all other blocks zero. Use the random column

```math
Y=d^{-s/2}Z_s\cdots Z_1,\qquad
Z_i=\begin{cases}
\overline{G_i} & s-i\text{ even},\\
G_i & s-i\text{ odd}.
\end{cases}
```

Conditioning on the preceding edges gives $`\mathbb E\|Y\|^2=1`$. For any sufficiently large fixed $`K`$ the event $`\max_i\|M_i\|\le K`$ fails with probability $`e^{-\Omega(d)}`$. All fixed moments of this maximum are bounded uniformly in $`d`$. Indeed, quarter-nets of the two unit spheres have at most $`9^{4d}`$ pairs by volume comparison. Their largest tested modulus is at least half the operator norm, and each test has tail $`e^{-dt^2}`$ at threshold $`t`$. A union bound and integration give both claims.

Identify $`V_0`$ with the root $`|0\rangle`$. Map $`V_1,\ldots,V_s`$ in order onto $`sd`$ successive markers on the all-left spine. Duplicate these spaces on distinct labels of Hamming weight at least three, available for all large $`n`$. On the two copies use the reflection

```math
O_\lambda=\begin{pmatrix}
\sin(\lambda T)&\cos(\lambda T)\\
\cos(\lambda T)&-\sin(\lambda T)
\end{pmatrix}
```

with a small fixed $`\lambda\gt0`$, and use identity elsewhere. It is a Hermitian involution for **every** sample. On the displayed space it equals $`X\otimes I`$ conjugated by $`\exp(i\lambda Y_{\mathrm{Pauli}}\otimes T/2)`$, with $`X,Y_{\mathrm{Pauli}}`$ the Pauli matrices. One call, also under control, is therefore simulated by known operations and evolutions with generator $`T`$ tensored with known Hermitian factors of norm at most one, at total absolute evolution time $`\lambda`$.

Only the selected spine angles can change. Suppose this holds before a step. The state lies on the root and selected markers. Any off-spine split with nonzero arrival has exactly one right turn in its prefix. Its fresh right anchor has weight two, and its marker column remains that basis vector. It is orthogonal to the objective response, which lies in the selected spaces and their duplicate. Unused spine markers also have zero response. This gives the induction, even if the duplicate carries substantial amplitude after a call.

## Which term survives the ordinary update?

Write $`\rho_*`$ for the ideal final state and $`f_*=\Pi_s\rho_*|0\rangle`$ for its root column restricted to $`V_s`$. We claim

```math
\mathbb E\langle Y,f_*\rangle
=(-\lambda/2)^s\prod_{t=1}^s\beta_t
 +O_{s,\boldsymbol\beta,K}(\lambda^{s+2})+o_d(1).
\tag{1}
```

First work on the bounded-norm event. Write $`\theta_i,\psi_i`$ for the angle and state blocks on $`V_i`$. At step $`t`$ the simultaneous change at split $`h`$ is $`-\beta_t a_h\mathrm{Re}\langle e_h|O_\lambda|\psi\rangle`$, with the current signed arrival and marker column. At every time through step $`s`$ we have, uniformly in $`d`$ and in Euclidean norm,

```math
\theta_i=\lambda^i u_i+O(\lambda^{i+2}),\qquad
\psi_i=\lambda^i u_i+O(\lambda^{i+2})\quad(i\ge1).
```

Keep $`u_0=1`$ and start all positive blocks at zero. The leading coefficients obey

```math
u_i'=u_i-\beta_t
\sum_{\substack{0\le j\lt i\\i-j\ \mathrm{odd}}}
\frac{(-1)^{(i-j-1)/2}}{(i-j)!}
\mathrm{Re}(M_i\cdots M_{j+1})u_j.
\tag{2}
```

To verify the induction, the total angle norm before the step is $`O(\lambda)`$. Every spine arrival and the root amplitude are cosine products differing from one by at most half the sum of squares of the angles. Replacing the sine by its argument in block $`i`$ costs $`O(\|\theta_i\|^3)`$. Each leading coefficient stays bounded at fixed $`s,K`$.

In $`\sin(\lambda T)`$ a shortest path from $`j\lt i`$ to $`i`$ uses the $`i-j`$ consecutive forward edges. Only odd distances contribute, since the path is bipartite. A longer path costs at least two additional powers of $`\lambda`$, uniformly because $`\|T\|\le2K`$. Reverse contributions from $`j\gt i`$ have order $`O(\lambda^{2j-i})`$. Thus the first-copy response has block norm $`O(\lambda^i)`$ and root component $`O(\lambda^2)`$.

To account for moving markers, the spine frame minus identity in marker block $`(i,j)`$ has operator norm $`O(\|\theta_i\|\|\theta_j\|)`$. Each strict triangular entry is bounded in magnitude by the product of the two corresponding absolute angles, since a marker must first rotate to the root and then leave it. The opposite triangle vanishes. Diagonal errors are at most half the squared angles. The Frobenius bound gives the claim. The root row on block $`i`$ has norm at most $`\|\theta_i\|`$. Hence applying the transposed frame to the response changes block $`i`$ by $`O(\lambda^{i+2})`$, as does multiplying by the arrivals. This proves (2) and the stated expansions after the simultaneous update.

Each term reaching $`u_s`$ is a product of real parts of consecutive path segments. Expanding a real part gives two terms, each with one orientation for the entire segment. The bounded-norm event preserves independent scalar phase rotations of the $`G_i`$. In the expected inner product against $`Y`$, every edge must therefore have its specified orientation. Alternation forces all segments to be single edges. These require all $`s`$ updates in order, with coefficient $`(-1/2)^s\prod_t\beta_t`$. The final root amplitude contributes $`1+O(\lambda^2)`$. On the complementary event the actual correlation and the leading term contribute $`o_d(1)`$ by the moment estimates, Cauchy–Schwarz and $`\|f_*\|\le1`$. This proves (1).

## Gaussian differentiation of a query circuit

Let $`\Phi`$ be the joint state at any point in a circuit with fixed initial state, known interleaved operations and total absolute evolution time at most $`q`$ of the kind above. For any $`d`$ fixed orthonormal output labels define $`f_a=\langle a|\Phi\rangle`$. We will prove

```math
|\mathbb E\langle Y,f\rangle|
\le C_s q^{(s+1)/2}d^{-s/2},\qquad 1\le q\le d.
\tag{3}
```

All norms in the proof of (3) include Gaussian integration, the quantum registers and square summation over every free label. For each entry $`z`$ of $`Z_i`$ put

```math
D_z=\partial_z,\qquad A_z=\bar z-\partial_z=(\partial_{\bar z})^\dagger .
```

The adjoint identity is Gaussian integration by parts. Let $`\mathcal N`$ be total Hermite degree in the independent real coordinates $`\sqrt2\,\mathrm{Re}\,z,\sqrt2\,\mathrm{Im}\,z`$. Put $`W_q=1+\mathcal N/q`$ and $`\|v\|_r=\|W_q^{r/2}v\|_{L^2}`$ for nonnegative integers $`r`$.

### Three ways to contract labels

At Hermite degree $`k`$ the full derivative column has norm $`\sqrt k`$. The pair of Wirtinger derivatives is a unitary change of the two real lowering operators, which lower the normalized Hermite basis with coefficients equal to the square roots of the respective degrees. By adjunction the creation row costs at most $`\sqrt{k+1}`$.

A matrix of derivatives or creations consuming one index and emitting the other costs at most $`\sqrt{d+k+1}`$. Indeed, let $`B_{ij}`$ be the derivatives in either orientation on one edge and let $`b\le d`$ count the possible $`j`$. The canonical commutator $`[B_{i'j'},B_{ij}^\dagger]=\delta_{ii'}\delta_{jj'}`$ and Cauchy–Schwarz give

```math
\begin{aligned}
\sum_j\Big\|\sum_i B_{ij}^\dagger v_i\Big\|_0^2
&=b\sum_i\|v_i\|_0^2+
 \sum_{i,i',j}\langle B_{i'j}v_i,B_{ij}v_{i'}\rangle_{L^2}\\
&\le(d+k)\sum_i\|v_i\|_0^2.
\end{aligned}
```

The derivative matrix bound follows by adjunction between neighboring degrees. Each operator shifts degree by just one. Dividing by the extra weight $`\sqrt{1+k/q}`$ and using $`q\le d`$ gives three bounds from norm $`r+1`$ to norm $`r`$, with constants depending only on $`r`$.

* A derivative $`D`$ emitting both labels costs $`O_r(\sqrt q)`$.
* A creation $`A`$ consuming both labels costs $`O_r(\sqrt q)`$.
* Either matrix consuming one label and emitting the other costs $`O_r(\sqrt d)`$, in either index order.

The bounds include singleton labels and any spectator registers.

### Propagation of weighted norms

Multiplication by $`T`$ shifts degree up or down by one with norm $`O_s(\sqrt{1+k/d})`$ on degree $`k`$, by the matrix estimate and $`D_z+A_z=\bar z`$ and its conjugate. The ratio of neighboring weights is $`1+O_r((q+k)^{-1})`$, so

```math
\|[W_q^{r/2},T]W_q^{-r/2}\|
\le C_{s,r}\sup_{k\ge0}\frac{\sqrt{1+k/d}}{q+k}\le C_{s,r}/q.
```

The estimate also holds with $`\mathcal N`$ capped at any finite degree in $`W_q`$. Capped weights are scalar plus a correction supported on finitely many degrees and preserve the domain of multiplication by $`T`$. Conjugating the unitary evolution by the capped weight thus adds a bounded perturbation of norm at most $`C_{s,r}/q`$ to its skew-adjoint generator. Integration for total time at most $`q`$ bounds the propagator by $`e^{C_{s,r}}`$ in the capped norm. Known gates commute with the weights, and controls and the auxiliary generator factors preserve the bound. Remove the cap by monotone convergence. This argument also bounds propagation starting at any intermediate time.

## Joint progress on path intervals

For an edge $`i`$ from $`u\in V_{i-1}`$ to $`v\in V_i`$ write $`D_i,A_i`$ for the matrices with entries indexed by $`(v,u)`$. On a direct edge $`Z_i=G_i`$ the commutator $`[D_{i,vu},T]`$ is $`|v\rangle\langle u|/\sqrt d`$. On a conjugated edge it is $`|u\rangle\langle v|/\sqrt d`$. For $`A`$ the signs reverse. Call the bra vertex the source and the ket vertex the sink. The orientations alternate, so each internal vertex is either a common source or a common sink.

Write strings in path order, contracting the label at each internal vertex and retaining both endpoint labels. A source at an endpoint contributes the derivative $`D`$ on its one incident edge. At an internal source use the pair

```math
F_{j,j+1}=D_jD_{j+1}+A_jD_{j+1}+D_jA_{j+1}.
```

For example, the first term between endpoints $`u,w`$ means $`\sum_v D_{j,vu}D_{j+1,wv}`$, summed over the common source $`v`$. Every edge occurs once. The correction ensures that when the generator hits one edge of a pair, only a creation remains on its partner.

Call an interval **complete** if it has two source endpoints, or one source endpoint and the one-dimensional root as a sink. A **boundary** interval ends at a designated sink and has a source or the original singleton sink at its other endpoint. Include the empty boundary at the singleton. In the table, signs are listed from left to right along the original path. Each $`F`$ covers a consecutive $`-,+`$ pair, and $`k\ge0`$.

| Class | String | Placement |
|---|---|---|
| Complete | $`D F^k D`$ | Starts direct, ends conjugated |
| Complete | $`F^k D`$ | Starts conjugated at the singleton root, ends conjugated |
| Boundary | $`D F^k`$ | Starts and ends direct |
| Boundary | $`F^k D`$ | Starts and ends conjugated |
| Boundary | $`F^k`$ | Starts conjugated at the singleton root and ends direct, or is empty there |

An interval eligible for both classes may also be given the weaker boundary estimate. Let $`P`$ be the product of a collection of edge-disjoint intervals. If two intervals touch, use separate free copies of the shared endpoint label. Write $`L`$ for the total edge count and $`m`$ for the number of complete intervals. At every time the **joint** estimate is

```math
\|P\Phi\|_r\le C_{s,r}\,q^{(L+m)/2}d^{-m/2}.
\tag{4}
```

Induct on $`L`$ for all fixed weights simultaneously. The empty collection follows by weighted propagation from degree zero. Throughout the induction the other intervals remain in the expression acting on the same state. All operators on distinct edges commute.

### Reducing a boundary interval

For a single edge apply the derivative column at cost $`O_r(\sqrt q)`$ to the shorter collection in norm $`r+1`$. For a longer boundary interval read toward its designated sink, reversing the order of the two indices when reading backwards. Write $`j,j'`$ for the last two edges in this order. The last pair expands as

```math
B=B_0D_j(D_{j'}+A_{j'})+B_0 A_jD_{j'}.
```

In the first term $`B_0D_j`$ is complete. The shorter collection has $`L-1`$ edges and $`m+1`$ complete intervals. Its extra factor $`1/\sqrt d`$ at weight $`r+1`$ pays for the final matrix. In the second term the collection containing $`B_0`$ has $`L-2`$ edges and $`m`$ complete intervals. Starting at weight $`r+2`$, emit both labels of $`D_{j'}`$, then consume its source and the old endpoint of $`B_0`$ with $`A_j`$. This costs $`O_r(q)`$ in total. The old endpoint is the singleton label if $`B_0`$ is empty. Both terms obey (4).

### Reducing complete intervals

If every interval is complete and the collection is nonempty, $`P`$ annihilates the initial constant since every interval has an endpoint derivative on its own edge. Commute $`P`$ through the evolution. The inhomogeneous equation for $`P\Phi`$ has forcing terms from $`[P,T]\Phi`$ with the same auxiliary controls. Each term hits one edge, since $`T`$ is linear in the matrix entries. Known interleavings commute with $`P`$. The derivatives can be taken pointwise in the Gaussian variables. Weighted propagation at all fixed orders and the three contraction bounds give finite norms for the differentiated expressions and justify integration.

* **Endpoint derivative.** Removing the edge leaves a boundary interval, possibly empty at the singleton. The source index is an external label. Forming its components by the quantum input bras costs at most one by orthogonality. The newly exposed sink index becomes an orthogonal output ket. This leaves $`L-1`$ edges and $`m-1`$ complete intervals.
* **Internal pair.** In $`[F,T]`$ a hit on the first edge leaves $`[D_j,T]A_{j+1}`$ and a hit on the second leaves $`A_j[D_{j+1},T]`$, since $`[D_i+A_i,T]=0`$. Remove the pair and keep both boundary fragments. There are $`L-2`$ edges and $`m-1`$ complete intervals. Apply induction at weight $`r+1`$. For a hit on the first edge, its ket carries the right endpoint of the left fragment and its bra supplies the common source label. The remaining creation consumes this label and the left endpoint of the right fragment. A hit on the second edge exchanges left and right. Extracting the bra label is contractive, supplying the free ket is isometric, and the creation row costs $`O_r(\sqrt q)`$.

Including $`1/\sqrt d`$ from the hit, either forcing term costs at most $`C_{s,r}q^{(L+m-2)/2}d^{-m/2}`$. There are at most $`s`$ possible hits. Integrating with the bounded weighted propagator costs $`O_{s,r}(q)`$, proving (4).

### Reading the correlation

The full path is complete. It has string $`D F^{s/2-1} D`$ for even $`s`$ and $`F^{(s-1)/2}D`$ for odd $`s`$. Call its column $`H`$. Every term with a creation has zero Gaussian expectation by adjunction against the constant, since its edge is independent of the other operators. The all-derivative term has coefficient one. Applying $`\mathbb E\,\partial_z g=\mathbb E\,\bar z g`$ on each edge and Cauchy–Schwarz over the $`d`$ final labels gives

```math
|\mathbb E\langle Y,f\rangle|
=d^{-s/2}\Big|\sum_a\mathbb E\langle a|H_a\Phi\rangle\Big|
\le d^{-(s-1)/2}\|H\Phi\|_0
\le C_s q^{(s+1)/2}d^{-s/2}.
```

This proves (3) using (4) with $`L=s`$ and $`m=1`$.

## Recovering the test after discards

Purify the processor as $`B|0\rangle=\sum_j |j\rangle|g_j\rangle`$, recording measurement histories and deferring all discards. Pad every branch to the worst-case budget $`Q`$ with controlled bypasses and known routing. Either direction uses the same reflection. Swap the output into a fresh zero register, apply $`B^\dagger`$ to the original registers, and select amplitudes with those registers all zero. On the final block these amplitudes are

```math
f_a=\langle g_0|g_a\rangle=\rho_{a0},
```

where $`\rho`$ is the processor's actual output after discards. This is an amplitude test on a circuit with at most $`2Q`$ calls. There is no renormalization or use of a conjugated oracle. A detached protocol gives such a circuit by composing training and execution on the root input.

If $`\|\rho-\rho_*\|_1\le\epsilon`$ on every instance, applying the difference to the root yields $`\|f-f_*\|\le\epsilon`$ pointwise. Thus $`\mathbb E\|Y\|^2=1`$ bounds the change in expected correlation by $`\epsilon`$. First choose $`\lambda`$ small enough that (1) stays bounded away from zero for all large $`d`$, then fix $`\epsilon`$ smaller than half that bound. Apply (3) with $`q=\max\{1,2\lambda Q\}`$. If $`q\gt d`$ the required bound holds already. Otherwise (3) forces

```math
Q=\Omega_{s,\boldsymbol\beta}\!\left(d^{s/(s+1)}\right)
 =\Omega_{s,\boldsymbol\beta}\!\left(n^{s/(s+1)}\right).
```

A clean frame with isometry error $`\delta`$ yields the root state with unhalved trace error at most $`2\delta`$. This gives the same lower bound for the full frame.
