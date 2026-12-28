# Compiling the frame after several complex updates

[Update hierarchy](hierarchy.md) · [Haar lower bound](hierarchy-haar.md) · [Science guide](README.md) · [Sources](../references/README.md)

Fix $`s\ge1`$, $`0\lt\beta_j\le1/8`$ and $`\epsilon\gt0`$. Start with any known signed real tree of depth $`n`$. At step $`j`$ apply the [ordinary simultaneous update](model.md#the-update) with a controlled complex Hermitian reflection $`O_j`$. Devices may repeat. With direct and inverse access, unrestricted known operations and initialized temporary space, the complete final frame has a clean implementation with operator error at most $`\epsilon`$ using

```math
O_{s,\epsilon}\!\left(n^{s/(s+1)}\right)
```

worst-case calls. The root input gives a state within $`2\epsilon`$ in unhalved trace norm. The [detached variant](#fixed-uses-after-disconnection) allows a fixed number of adaptive uses.

The full state has $`2^n`$ coordinates. We first learn where a tree with only $`O(n)`$ active coordinates suffices. On this tree each new step adds at most one unknown factor to a product of matrices acting on a **known** starting vector. The query cost comes from applying the conjugated factors of this product.

## Selecting the active tree

Use [the frame notation](model.md#the-old-model) $`W,\psi,e_i,s_i,a_i`$. Write $`\Pi_i`$ for projection onto the leaves below split $`i`$, so $`\Pi_i\psi=a_i s_i`$. Differentiating the rotations gives

```math
(\partial_u W)W^\dagger=\sum_i u_i(e_i s_i^\dagger-s_i e_i^\dagger),
\qquad \|\partial_u W\|_F^2=2\|u\|^2.
```

The marker columns are orthonormal and for $`i\ne k`$ the product $`\langle s_i,e_k\rangle\langle s_k,e_i\rangle`$ vanishes by disjointness or ancestry. Singular values of a real skew matrix occur in pairs. Thus the frame is 1-Lipschitz from Euclidean angle distance to operator norm. The same argument for prefixes gives this bound for each signed arrival. The half-gradient $`y`$ has norm at most one and is 3-Lipschitz by varying the arrival diagonal, the marker map and the state separately.

Start with no active splits. Before each step take $`b`$ independent samples of the current truncated root state, grouping the leaves by frontier subtrees of the active tree. The initial frontier has one cell. In each sampled nonterminal cell activate all splits whose **conditional** arrival has magnitude at least $`\tau\in(0,1)`$ when starting at its top with amplitude one. All angles there are still the original known angles. Keep earlier active splits. Each addition is closed under ancestry within its cell and adds at most $`n/\tau^2`$ splits by summing squared arrivals at each depth. Even a bad history has $`O_{s,b,\tau}(n)`$ active splits.

Conditional on the history, ideal sampling misses some cell of mass at least $`\tau^2`$ with probability at most $`\tau^{-2}(1-\tau^2)^b`$. Fresh approximate samples add at most the sum of their trace errors. Take $`b`$ and the sample accuracies to make the total failure probability arbitrarily small at fixed parameters. On a good record every omitted split has incoming magnitude at most $`\tau`$. The unweighted response vector has norm at most one, so omitting **all** those increments costs at most $`\beta_j\tau`$ in Euclidean norm at the truncated point. Propagating through the remaining full steps bounds the final frame error by

```math
\tau\sum_{j=1}^s\beta_j\prod_{\ell\gt j}(1+3\beta_\ell).
```

For each partial record, rerun from the beginning in its last active tree, masking each update to the splits active at that time. By ancestry closure and commutation of disjoint rotations the physical frame factors as $`F(W\oplus I)`$, where $`F`$ is the known product of outside rotations. Now $`W`$ acts on the root and active markers, equivalently the $`d=O(n)`$ anchors of frontier cells. With $`J`$ their inclusion, the compressed device

```math
U_j=J^\dagger F^\dagger O_j FJ
```

is a contraction available as a projected block in one call. Its adjoint is available too. The response on active markers uses exactly this compression. Measuring the active root state gives the grouped distribution because $`F`$ maps each anchor within its cell. The following construction works for each fixed record. Sampling a frontier requires only a shorter rerun with already chosen masks.

## Preparing a column of a product

A projected block is taken between specified clean subspaces of a unitary. Products use fresh flags, known contractions use known unitary dilations and sums use coherent selection with normalization equal to the absolute coefficient sum. Pad rectangular maps as needed.

Consider a word of $`j\le s`$ factors $`\mathrm{Re}\,U_i`$ interspersed with known real contractions, applied to a known real vector of norm at most one. We can encode its column divided by a bounded known normalization, to any fixed additive error **before** division, in $`O(n^{j/(j+1)})`$ calls. All known maps may depend on the record, even if correlated with the devices.

Expand each real part as $`(U_i+\overline{U_i})/2`$. Group consecutive conjugated factors with the intervening real maps as $`\overline M`$. Both $`M`$ and $`M^\dagger`$ have projected implementations using $`O(s)`$ calls. Direct runs already give projected contractions. The following exchange handles a conjugated run.

### Exchanging a batch

A site has a reference label $`0`$, $`d`$ signal labels and extra failure labels. For the pure site $`\xi=\alpha|0\rangle+|v\rangle+|\mathrm{failure}\rangle`$ its mean is $`w=2\bar\alpha v`$, of norm at most one. More generally use $`w_k=2\langle k|\rho|0\rangle`$ for a site with density matrix $`\rho`$. Start with a balanced superposition of the reference and the known input padded to unit norm on the failure labels. Its mean is that input. A direct contraction on the signal with fresh flags preserves the reference, sends unsuccessful components to new failure labels and bypasses old failures. This applies the contraction to the mean.

Suppose each of $`t`$ source marginals is within unhalved trace norm $`\delta`$ of the same pure $`\xi`$, with arbitrary correlations. For $`1\le m\le t`$ targets initialized to $`0`$, set

```math
\begin{gathered}
A_b=\frac2t\sum_{i=1}^t |0\rangle\langle b|_i,\qquad
B_a=\sum_{\ell=1}^m |a\rangle\langle0|_\ell,\\
L=\sum_{a,b}\overline M_{ab} B_a A_b,\qquad G=L-L^\dagger.
\end{gathered}
```

For fixed $`0\lt h\lt 1/2`$, simulate $`\exp(hG)`$ to clean error $`\nu`$. Each target marginal separately is within $`O(\delta^{1/4}+t^{-1/2}+m/t+\nu)`$ in trace norm of

```math
c_h(z)=\cos(h\|z\|)|0\rangle+\sin(h\|z\|)|z\rangle/\|z\|,
\qquad z=\overline M w,
```

with the continuous value at zero.

**Simulation cost.** Apply the column $`(B_a)_a`$, the block $`M^\dagger`$ on the index, then the row $`(A_b)_b`$. The entry is $`(M^\dagger)_{ba}=\overline M_{ab}`$. The column and row norms are bounded by $`\sqrt{m(d+m-1)}`$ and $`(2/t)\sqrt{t(d+t-1)}`$. In their squared norms each same-site term costs at most $`d`$ and each distinct-site term is a partial swap of norm one before prefactors. Known dilations and equal-weight selection with the adjoint thus encode $`iG/\Lambda`$ for

```math
\Lambda=4\sqrt{(m/t)(d+m-1)(d+t-1)}.
```

For its unitary encoding $`Q`$ form the reflection $`S`$ with off-diagonal blocks $`Q,Q^\dagger`$. Include the new flag in $`|+\rangle`$ in the clean inclusion $`J_0`$. Then $`J_0^\dagger S J_0=iG/\Lambda`$. The walk $`V=S(2J_0J_0^\dagger-I)`$ satisfies $`(V+V^\dagger)J_0/2=J_0 iG/\Lambda`$. It suffices to apply the eigenphase function $`e^{-ih\Lambda\cos\theta}`$ to $`V`$.

Use the [sine clock](../references/README.md) with weights $`\sqrt{2/D}\sin(\pi k/D)`$ for $`0\le k\lt D`$, apply controlled powers $`V^k`$ and an inverse Fourier transform. On eigenphase $`\theta`$, the estimate $`x=2\pi l/D`$ satisfies $`\mathbb E e^{i(x-\theta)}=\cos(\pi/D)`$. Only adjacent weights contribute, their product sum equals this cosine by the sine recurrence and the wraparound term vanishes. Thus $`\mathbb E|e^{ix}-e^{i\theta}|^2\le\pi^2/D^2`$. Phase by $`e^{-ih\Lambda\cos x}`$ and reverse the estimation. The clean vector error is at most $`\pi h\Lambda/D`$ uniformly on every eigenspace. This uses $`O(1+h\Lambda/\nu)`$ controlled blocks, hence $`O(n\sqrt{m/t})`$ calls at fixed accuracy for $`d,t=O(n)`$.

**Effect of correlations.** For a purification $`\Phi`$ of the sources write $`A=\sum_b |b\rangle\otimes A_b`$ and $`Z=A-w\otimes I`$. This forward column satisfies $`\|A\|\le2`$ by summing single-site norms. Both fluctuations obey

```math
\|Z\Phi\|+\sup_{\|v\|=1}\|Z^\dagger(v\otimes\Phi)\|
=O(\delta^{1/4}+t^{-1/2}).
```

Expand the squared norms as averages over ordered pairs. Each centered single-site column has norm at most three. Distinct-site expectations vanish on $`\xi^{\otimes2}`$. The actual pair is within $`O(\sqrt\delta)`$ of this product by the union bound on the two commuting ideal projectors and the pure-target trace bound. Coincident sites cost $`O(1/t)`$ in the squared estimate.

Replace the couplings of one target $`\ell`$ by $`|z\rangle\langle0|-|0\rangle\langle z|`$ there. The comparison evolution leaves this target pure and independent of the rest. On the rest the two fluctuations increase by at most $`O(hm/t)`$. Indeed each source-target pair in $`L`$ acts by a contraction times $`2/t`$. Commuting $`Z`$ through the remaining generator, extended by identity on the label, leaves only terms meeting the same source. There are $`t(m-1)`$ such pairs of norm $`O(t^{-2})`$ each. Integration gives the bound, also for the adjoint. On the comparison state the generator difference is bounded by the forward fluctuation on the reference arm and the adjoint fluctuation against $`(\overline M)^\dagger`$ applied to the target signal. Integrate again by unitarity, trace down to site $`\ell`$ and add the simulation error. This gives the claimed marginal estimate without a product guarantee on the targets.

### Balancing calls and extracting the column

For $`b\gt0`$ conjugated runs let $`e=1`$ if a direct run precedes the first conjugated run in application order and zero otherwise. Put $`a=2b+e\le j+1`$ and use

```math
m_i=\left\lceil n^{1-(e+2i)/a}\right\rceil,\qquad 0\le i\le b.
```

Start with $`m_0`$ known sites. When present the initial direct run costs $`O(m_0)=O(n^{1-1/a})`$. Exchange $`i`$ uses $`m_{i-1}`$ sources to produce $`m_i`$ targets for $`O(n\sqrt{m_i/m_{i-1}})=O(n^{1-1/a})`$ calls. A following direct run costs $`O(m_i)`$ and acts separately on each site with fresh flags, so marginal errors cannot increase. All costs fit $`O(n^{j/(j+1)})`$. For $`b=0`$ use the direct product.

Each ideal exchange has output mean $`2h\,\mathrm{sinc}(2h\|z\|)\,z`$ where $`\mathrm{sinc}(u)=\sin(u)/u`$. After division by $`(2h)^b`$ the final ideal mean is the intended complex word times a scalar in $`[(1-(2h)^2/6)^b,1]`$. Choose $`h`$ small for the desired additive error, then choose exchange accuracies backwards for the scaled tolerance. Both $`m_i/m_{i-1}`$ and $`1/m_{i-1}`$ tend to zero. With a fixed number of exchanges the marginal recursion can therefore reach any fixed tolerance. For the bounded exceptional range of $`n`$, increase the source sizes backwards by fixed factors. Marginal trace errors bound mean-vector errors independently of dimension by testing against arbitrary unit vectors.

At the last site $`m_b=1`$, insert the known contraction $`\sum_k |k\rangle\otimes|0\rangle\langle k|`$ on the signal labels between the purified builder and its actual inverse on the builder registers. The projected output on the extra register is half the actual mean, including its phase. Thus a complex word has normalization $`2/(2h)^b`$ up to the prescribed unscaled error. Combine the $`2^j`$ terms coherently. This constructs the requested column. It gives no conjugated gate on arbitrary unknown data.

## Keeping one new letter per step

Represent a vector by a list of the real words above with known real coefficients. Represent a matrix by a bounded known real matrix plus a sum of outer products of such vectors. The list sizes, known norm bounds and total absolute coefficient weights are bounded independently of $`n`$ at each fixed tolerance. They may depend on earlier tolerances and records. Scale known maps to contractions when necessary.

To learn an inner product, compose one projected column with the adjoint of the other using distinct clean flags. Measure the real part of the resulting scalar block by controlled interference. Fix the unscaled accuracy first and then take enough independent trials for the known normalizations and desired confidence. Applying a represented matrix to a vector or multiplying two such matrices reduces to known maps, bounded sums and these scalar estimates. This preserves the maximum word length. A real transpose swaps the outer-product vectors and transposes known maps. Only multiplication by the next $`\mathrm{Re}\,U_j`$ adds a letter.

### Estimating all prefix masses

Measure a projected column of denominator $`A`$, putting failures after the last label. In unscaled units the approximation error changes the squared mass of any set by at most $`\|v-\tilde v\|(\|v\|+\|\tilde v\|)`$. For sampling, partition the true distribution into $`O(1/\eta)`$ consecutive cells of mass at most $`2\eta`$ or single heavy atoms by greedy grouping. Concentration of the empirical distribution at the cell endpoints and monotonicity between them give uniform $`O(\eta)`$ prefix error with a constant sample count at fixed confidence. This partition is used only in the proof. Rescale by $`A^2`$ and choose the sample count after $`A`$ is fixed.

To obtain consecutive cells with true unscaled mass at most $`\gamma`$ except singletons, use empirical threshold $`\gamma/2`$ and unscaled prefix error at most $`\gamma/4`$. Greedily group adjacent items that fit and keep each excessive atom alone. Two successive cells together exceed the threshold, bounding their number by a constant from the total mass. Cap the count with a default partition on overflow. The same argument applies after grouping markers at each depth into one atom.

### Transferring all columns

For the current active frame let $`P`$ select the marker labels, $`E=WP^\dagger`$, $`\psi=W|0\rangle`$ and $`r=P W^\dagger(\mathrm{Re}\,U_j)\psi`$. Zero the entries of $`r`$ outside the allowed split set for this step. Write $`y_i=a_i r_i`$ and let $`d_i`$ be depth. In the [all-column identity](compiler.md#a-formula-for-all-changed-rotations) at $`t=1`$ the needed blocks are

```math
\begin{gathered}
B_{i\ell}=r_i\psi_\ell\,\mathbf1_{\ell\ \mathrm{below}\ i},\qquad
R_{ik}=\mathbf1_{d_k\lt d_i}(BB^\dagger)_{ik},\\
T=\begin{bmatrix}R&BE\\0&0\end{bmatrix},\qquad
L=[B^\dagger\ \ E],\qquad G=\begin{bmatrix}BW\\P\end{bmatrix},\\
H=\begin{bmatrix}h&-f\\ f&hD_y^2\end{bmatrix},\qquad
W_+=W+LH(I-TH)^{-1}G.
\end{gathered}
```

Here $`D_y=\mathrm{diag}(y)`$ and $`h,f`$ are diagonal with entries $`(\cos(\beta_j y_i)-1)/y_i^2`$ and $`-\sin(\beta_j y_i)/y_i`$ using continuous limits at zero. Indeed the $`i`$th row of $`B`$ equals $`y_i s_i^\dagger`$ by $`\Pi_i\psi=a_i s_i`$, retaining the sign. The identity holds for masked increments. At an excluded split the first input of the local pair is zero because $`y_i=0`$, and the first output is multiplied by $`y_i s_i=0`$. This kills its contribution even though the trigonometric quotients have nonzero limits. The bounds $`\|B\|_F,\|R\|_F\le1`$, $`\|T\|,\|L\|,\|G\|\le\sqrt2`$ and $`\|H\|\le\beta_j+\beta_j^2/2`$ allow a fixed Neumann truncation.

The starting frame is known exactly. Given $`W`$ up to prescribed operator error with words of length at most $`j-1`$, form $`\psi,r`$ to fixed accuracy with length at most $`j`$. Three uses of prefix masses suffice for the remaining factors.

1. Partition the ordered frontier leaves by $`\psi_\ell^2`$ at tolerance $`\gamma`$. Approximate each descendant interval by the cells wholly inside it. Each cell contributes one outer product of a known mask on $`r`$ and a known mask on $`\psi`$. At most two nonsingleton partial cells per row are lost. The squared Frobenius loss is at most $`2\gamma\|r\|^2`$.
2. Partition depths by $`\sum_{i:d_i=d} r_i^2`$, respecting ties. Replace strict depth order by strict cell order. A singleton depth loses no pair. For the exact Gram matrix the squared Frobenius loss is at most $`\gamma\|r\|^2\|\psi\|^4`$ since $`|(BB^\dagger)_{ik}|\le|r_i r_k|\|\psi\|^2`$. A cell pair acts by known row and column masks. The error from replacing $`B`$ by $`C`$ in the Gram product is at most $`(\|B\|+\|C\|)\|B-C\|_F`$ in Frobenius norm, which entrywise restriction contracts.
3. Estimate $`y_i^2=r_i^2\sum_{\ell\ \mathrm{below}\ i}\psi_\ell^2`$ uniformly by differencing prefix tables for individual markers and leaf intervals. Clip to $`[0,1]`$. Both trigonometric quotients are continuous functions of the squared value, so the entire $`H`$ is known to any fixed operator accuracy.

Apply these bounds to the vectors defined by the approximate lists for $`r,\psi`$. On bounded vectors the unmasked outer product is Lipschitz in Frobenius norm and the incidence mask contracts that norm. The same continuity holds for the Gram product and depth mask. This allows the input errors to be chosen **before** the random cuts. First choose the degree of the transfer polynomial and the required factor tolerances from the bounded exact norms. Then choose the input and mass tolerances. Once the size bounds on the lists are fixed, request the remaining finitely many scalar estimates accurately enough for those sizes. Cap coefficients and counts on bad histories. This completes the induction without requiring a table of updated angles.

## Returning the work

Encode the final matrix by coherent selection of known maps and projected outer products with fresh work and actual inverses. On good records let its unscaled approximation $`V`$ differ from the final active frame $`W`$ by at most $`\eta\lt1/4`$. Pad the denominator by cancelling branches to $`a=\csc(\pi/(4l+2))`$ above the total weight, for some integer $`l\ge1`$. After $`l`$ oblivious amplification rounds the response on singular value $`\sigma`$ is

```math
\sin((2l+1)\arcsin(\sigma/a)).
```

Indeed the pair of clean-subspace reflections rotates each singular plane through twice its initial angle, with the sign as in the [one-step construction](compiler.md#one-call-per-degree). The response is one at $`\sigma=1`$ and its derivative is bounded uniformly on $`[1-\eta,1+\eta]`$ because $`a\ge2`$ and $`(2l+1)/a\le\pi/2`$. The polar unitary of $`V`$ is within $`\eta`$ of $`V`$ and thus within $`2\eta`$ of $`W`$. The projected error is therefore $`O(\eta)`$ **independently of the denominator**. Projected error $`\xi`$ against a unitary implies clean isometry error at most $`\sqrt{2\xi}`$ by expanding the squared vector distance. Extend by identity with the same phase on inactive inputs and apply the known outside rotations.

Prepare all records before touching the eventual data. Purify the learning process by retaining outcomes orthogonally and keeping all discarded work. Conditional on each history, estimates use fresh reruns. A union bound for the bounded number of tests gives any required total bad probability $`p`$. Frontier samplers need only shorter masked histories, so the recursion terminates. Pad branches and multiplex a query slot by controlled calls to at most the fixed number of ports and directions.

Let $`\Delta`$ bound the clean decoder error plus truncation on every good history. Comparing with the **same** ideal physical frame on every branch costs at most $`\Delta+2\sqrt p`$ in vector norm. Reversing the complete record builder by its actual inverse cleans its registers with that same bound, uniformly with a reference. Choose the terms to sum to at most $`\epsilon`$. Every word has length at most $`s`$, every estimate has a fixed cap and reversal costs only a fixed factor.

If controlled conjugate access is supplied, each $`\mathrm{Re}\,U_i`$ is directly available by coherent averaging. For real devices this already holds. The rest of the proof is unchanged and the fixed-accuracy cost becomes $`O_{s,\epsilon}(1)`$.

## Fixed uses after disconnection

For a fixed number $`k`$ of adaptive forward uses in the [detached experiment](model.md#when-is-a-program-successful), retain the learning record privately and program the columns conditional on it. A projected column circuit prepares a pure state $`|b\rangle`$ including its work, with signal component $`v`$ including normalization. Choose a reference orthogonal to this space and before disconnection prepare independent copies of

```math
|\alpha\rangle=(|\mathrm{ref}\rangle+|b\rangle)/\sqrt2.
```

For $`R=I-2|\alpha\rangle\langle\alpha|`$ one has $`-\Pi_{\mathrm{sig}}R|\mathrm{ref}\rangle=v`$ including its phase. The reverse block supplies the adjoint. Replace each normalized column of the final decoder by this block using separate flags and the same coefficients. The projected matrix is unchanged and the amplification above works for this dilation.

Use a [programmable reflection](https://arxiv.org/abs/2411.03648). Given $`m`$ copies, let $`C`$ rotate the input and copies cyclically. The known operator

```math
\widetilde R=I-\frac{2}{m+1}\sum_{\ell=0}^{m}C^\ell
```

is a reflection since the average is a projection. It agrees with $`R\otimes I`$ on $`|\alpha\rangle^{\otimes(m+1)}`$. For unit input orthogonal to $`\alpha`$, the $`m+1`$ cyclic shifts are orthonormal. The joint vector error on the specified program is at most $`2/\sqrt{m+1}`$. This operator bound extends to controls and arbitrary references.

Use a fresh pack for each occurrence, including inverse and controlled uses. If there are at most $`L`$ slots across all $`k`$ uses, telescoping on ideal program inputs costs at most $`2L/\sqrt{m+1}`$ in vector norm. Purify the adaptive tester. With the good-record error $`\Delta`$ above, the joint unhalved trace error after averaging is at most

```math
4L/\sqrt{m+1}+2k\Delta+2p.
```

Choose the learning and decoder accuracies first, then the pack size. Both $`L`$ and $`m`$ are bounded independently of $`n`$ because the column normalizations, list sizes and amplification degree are bounded at fixed parameters. Preparing the program therefore costs the same query order. For a fixed number of joint root copies, independent preparation suffices. These bounds do not optimize dependence on reuse count, precision or stored space.
