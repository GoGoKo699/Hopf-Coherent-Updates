# A limit on reweighting all depths with exterior products

[Moving interval construction](margin-ramps.md) · [Stratified ceiling](margin-ceiling.md) · [Ordered pair test](margin-ordered.md) · [Finite checks](../verification/verify_endpoint_coherent.py)

The [stratified ceiling](margin-ceiling.md) uses a borrowed input that misses the active depths. Here we allow extra columns that **see every depth on that input**. We prove a ceiling on the actual error for a class of such columns, allowing a different nonlinear weight in every row. The test uses the change of the circuit under two opposite transfers. The same transfers admit a [different comparison](margin-ramps.md) with a larger improvement.

## Extra columns and statement

Take $`n=2^L-2`$, $`q=\lceil\ln L\rceil`$, fixed $`0\lt \beta\le1/8`$, zero initialized helpers and the zero tree. Use the prefix vectors $`g_i`$ on $`L`$ bits normalized by $`1/\sqrt L`$. On their real coordinate space of dimension $`N=2^{L+1}-2`$ use degree $`k=\lfloor N/64\rfloor`$ of the exterior algebra of dimension $`D_e=\binom Nk`$ in that degree. Put $`p=k/N`$, $`d`$ the largest power of two at most $`D_e`$, and $`J`$ a fixed real isometry from dimension $`d`$ to that degree. Use $`1\le m\le Cq`$ independent real Haar orthogonals $`U_l`$ of size $`D_e`$, chosen once, and set

```math
M_l(v,z)=J^T U_l^T\left(a(v)a^\dagger(z)-a^\dagger(v)a(z)\right)U_l J .
```

As in the [sibling comparison](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations), these real symmetric matrices may be tensored with an arbitrary identity, using the same embedding for all rows. The whole borrowed dimension is $`B`$. We insert one product of $`m`$ root corrections between the starting circuit $`C_{\rm in}`$ and the grouped corrections $`C_{\rm out}`$ of the stratified ceiling. Either or both of the starting prefix and sibling corrections may be omitted, and the grouped corrections are optional. Use [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) per extra row with fixed sine $`1/4`$ and active column on marker $`i`$ given by

```math
(Z_l)_i=m^{-1}u_i M_l(g_i,z_l),\qquad
r^2=m^{-1}\sum_l\|z_l\|^2\le c_*^2/m .                             \tag{1}
```

Here $`u`$ is the real marker response. The real vectors $`z_l`$ may depend on the objective, including the signs of $`u`$, and on all known gates. Assume (1) on the test family below, with $`c_*`$ sufficiently small depending only on fixed parameters. We only require that each actual column be the active block of a unitary with $`O(q)`$ calls on the same full borrowed space and fixed embeddings. We do not assume a separately available encoding or a prescribed formula for $`z_l`$. The total update uses $`O(q)`$ calls. The completions fix the root and use the active and failure labels of the indicated four rotations. The smallness assumption concerns the net column weights, allowing weights much larger than $`1/L`$.

**Theorem.** With probability tending to one in the initial choice of $`U_l`$, uniformly for these circuits,

```math
\epsilon_*-\epsilon_{\rm worst}\le \frac{\operatorname{poly}(q)}{L^3}.    \tag{2}
```

The estimate holds already on (1) of the [moving interval family](margin-ramps.md#results-on-a-moving-interval) with length $`M=2\lfloor L/(2q^6)\rfloor`$ and transfers $`+t`$ on the first half and $`-t`$ on the second, $`|t|\le1/4`$. It includes $`t=0`$. There is no claim for specially correlated conjugations, unrelated marker tags, arbitrary interleavings, or a general quantum update. Below $`\lesssim_*`$ allows fixed powers of $`q`$.

## A negative eigenspace for arbitrary row weights

With high probability, simultaneously for real unit $`v`$ and all tuples of weights, the matrix

```math
T=m^{-1}\sum_l M_l(v,z_l)-(1-2p)\langle v,\bar z\rangle I,
\qquad \bar z=m^{-1}\sum_l z_l
```

satisfies

```math
\|T\|\le C r/\sqrt m,\qquad
\operatorname{tr}_d T^2\ge c r^2/m,\qquad
|\operatorname{tr}_d T|\le \eta r/\sqrt m                            \tag{3}
```

for any sufficiently small fixed $`\eta\gt 0`$. The trace is normalized. For $`r\gt 0`$, at least a fixed fraction of the eigenvalues are at most $`-c' r/\sqrt m`$. Indeed the first two bounds give $`\operatorname{tr}_d|T|\ge c''r/\sqrt m`$, and the last makes the normalized trace of the negative part at least a fixed multiple of the same scale. The same estimates hold for each row separately with $`m=1`$. In particular, with $`|X|_2^2=\operatorname{Tr}(X^\dagger X)/B`$ on the entire borrowed space,

```math
|M_l(v,z)|_2\ge c\|z\|,\qquad
\left|m^{-1}\sum_l M_l(v,z_l)\right|_2\ge c r/\sqrt m .              \tag{4}
```

Adding a scalar cannot reduce variance.

To prove (3) take $`r=1`$ by homogeneity. Before conjugation and compression let $`S_l`$ be the centered operator for row $`l`$. For unit arguments and $`b=\langle v,z\rangle`$ the full normalized trace is zero and the second moment is

```math
4p(1-p)b^2+\frac{2k(N-k)}{N(N-1)}(1-b^2)\ge c_0 .
```

In a basis starting with $`v`$ and the orthogonal component of $`z`$, the two contributions come from the centered occupation of the first coordinate and the swap when exactly one of the first two coordinates is occupied. They are orthogonal in trace. Each $`S_l`$ has norm at most $`C\|z_l\|`$.

For the operator bound, the [sphere tail](margin-small.md#a-uniform-estimate-for-the-orthogonal-conjugations) and polarization give $`\mathbb E\exp(cD_e |\xi^T J^T U_l^T S_l U_l J\xi|^2)\le C`$ at unit arguments and fixed real unit $`\xi`$. Independence bounds the probability that the sum of these squares exceeds a sufficiently large constant by $`C^m e^{-c' D_e}`$ with $`c'`$ arbitrarily large. Use Cauchy–Schwarz with the lengths $`\|z_l\|`$ to obtain the $`1/\sqrt m`$ bound. A fixed fine net on the unit spheres for $`\xi,v`$ and the normalized tuple costs $`\exp(O(d+N+mN))`$. Extend from the nets by linearity in each vector argument and polarization in $`\xi`$.

For two distinct columns $`u,w`$ of a Haar frame,

```math
\mathbb E(u^T S_l w)^2=\frac{\operatorname{Tr}(S_l^2)}{(D_e-1)(D_e+2)}.
```

Condition on $`u`$, use the uniform direction in $`u^\perp`$ and the spherical fourth moment $`\mathbb E(u^T S_l u)^2=2\operatorname{Tr}(S_l^2)/(D_e(D_e+2))`$, obtained by normalizing a Gaussian. Summing off-diagonal entries and using independence gives $`\mathbb E\operatorname{tr}_d T^2\ge c/m`$, while $`\mathbb E\operatorname{tr}_d T=0`$. Reveal the $`md`$ frame columns one at a time. Couple two conditional completions by a reflection fixing all earlier columns of that frame and taking one possible next column to the other. This changes $`T`$ by rank at most two and norm $`O(\|z_l\|/m)`$. As $`\|T\|\le C`$ deterministically at $`r=1`$, either normalized trace changes by $`O(\|z_l\|/(md))`$. The sum of squared bounds is $`O(1/(md))`$. The bounded-difference martingale inequality at tolerance $`\eta'/m`$ gives failure probability $`2\exp(-c_{\eta'}d/m)`$ for each trace. This covers nets of mesh $`c_{\eta'}/m`$ for $`v`$ and the normalized tuple, since $`d`$ grows exponentially in $`N`$. Deterministic Lipschitz bounds extend both estimates. A union bound also gives the one-row versions.

## A weight change forced by the actual unitary

Choose the interval uniformly inside the middle third of band indices, $`h`$ uniformly in $`[2^{L-2},3\cdot2^{L-2})`$, and independent fair signs for the square roots. Couple $`0,t,-t`$ by the same signs, using the harmonic masses specified in the theorem. On these profiles a unitary realizing (1) necessarily satisfies

```math
\left(\mathbb E\,m^{-1}\sum_l\|z_l(t)-z_l(0)\|^2\right)^{1/2}
       \lesssim_* |t|/L+e^{-cL}.                                    \tag{5}
```

Here the readout can use the exceptional marker in the **analysis**. For a row unitary take as input the entire borrowed register on its fixed input label and extract the block on output marker $`h`$. Both embeddings are fixed conditional on $`h`$. The block is $`u_h M_l(g_h,z_l)/m`$. Since $`|u_h|=\sqrt{x_*}`$, (4) converts its normalized Hilbert–Schmidt change to a bound on the vector change.

In detail the [stacked query formula](margin-many.md#express-a-block-in-terms-of-query-projections) for the block is $`X=X_{\rm fixed}-W^\dagger T^{-1}R`$ with $`Q=O(q)`$ calls. Here $`T`$ denotes the triangular query matrix only. The two outer factors change by exponentially little in root mean square normalized Hilbert–Schmidt norm, conditional on $`h`$. Each such block uses one fixed isometry and a signed response. Sum the squared block norms of the isometry over all markers and use the exponentially small largest weak mass. The fixed isometry on the output may depend on $`h`$ in this step.

For each strict lower block of $`T`$, the [weak-sign reduction](margin-many.md#reduce-changes-to-translated-diagonal-sums) gives its change up to exponentially small mean square errors as

```math
\frac{tw}{2}\sum_{\ell\ {\rm active}}\frac{\sigma_\ell}{H_\ell}
   \sum_{a=2^\ell}^{2^{\ell+1}-1}\frac{D_{h+a}-D_{h-a}}a ,
```

where $`w=(1-x_*)/M`$, $`\sigma_\ell`$ is the half-window sign and $`D_i`$ are fixed contractions independent of $`h`$. This independence holds because only the query prefixes enter $`T`$. The Fourier multiplier of the odd sum on one band is bounded at $`0\lt |\omega|\le\pi`$ by $`C\min(2^\ell|\omega|,1/(2^\ell|\omega|))`$ using the sine bound and summation by parts. At zero it vanishes. The sum of these bounds is constant. Extend by zero and apply Parseval, noting that the set of centers has size comparable to the entire marker range. The root mean square change is $`O(|t|/M)`$ per block. Use the resolvent identity and the operator bounds $`2Q`$ on the inverse and $`O(\sqrt Q)`$ on the outer factors. Thus the extracted block changes by at most $`\operatorname{poly}(q)|t|/M`$ in root mean square up to exponentially small error. This proves (5) without any assumption of sign independence for the weights.

## Keep one input space for the three draws

Use ordinary unshifted prefixes for the extra rows. At exponent $`j=L-d`$ the mean over $`h`$ of the squared off-path mass has the same bound as for the shifted grids in [(2) of the moving interval proof](margin-ramps.md#average-grids-coherently), up to a constant. The center interval is a fixed fraction of the marker range. With high constant probability $`D=O(1/(LM))`$ simultaneously on all three draws. The same holds directly by domination by the balanced masses. Write

```math
v_t=\sum_i u_i(t)\operatorname{Im} y_i(t)\,g_i,\qquad
y_i=\frac{\tan(\beta u_i/2)}{\sqrt{z_*}}\cos\alpha_i\,e^{\mathrm i\phi_i}.
```

Up to a fixed positive scalar this is the prefix sine vector to exponential accuracy. The weak coefficient error sums to $`O(\sum_{i\ne h}x_i^2)`$, and $`\phi_h`$ is exponentially small. On the path, before normalization, it therefore equals a fixed multiple of $`\sin P_j\sin b_j(t)`$ up to $`O(\sqrt{D_j}+\varepsilon)`$, where $`D_j`$ is the off-path mass square sum and $`P_j`$ is independent of $`t`$. The off-path norm is $`O(\sqrt D)`$. The cumulative imbalance is triangular of height comparable to $`|t|`$ and changes sign under reversal. Since $`\sin P_j\ge c_\beta`$, for $`\delta=(LM)^{-1/2}`$ this gives

```math
\|v_0\|+\|v_t+v_{-t}\|\le C\delta,\qquad
c|t|\sqrt{M/L}-C\delta\le\|v_{\pm t}\|\le C(|t|\sqrt{M/L}+\delta).       \tag{6}
```

Here $`v_0`$ denotes the sine vector at zero transfer, not the cosine vector.

Mark all occupied band indices enlarged at each end by $`\lceil100\log_2 L\rceil`$, converting indices to depths by $`d=L-j`$. With probability $`1-o(1)`$ no coarser unmarked cell boundary separates any support point from $`h`$, by the boundary count and a geometric sum. At finer unmarked depths the path contains only $`h`$ and each weak cell has mass $`O(L^{-100})`$ by the harmonic density bound. Consequently $`D_d+C_d^2=O(L^{-100})`$ at unmarked depths, where $`C_d`$ is the path center.

The [common-subspace argument](margin-ceiling.md#an-interval-with-a-common-borrowed-input) applies simultaneously. The stratified rows use $`O(q^{11/5}\ln q)`$ slots in total per input, each marked with probability $`O(M/L)`$. With high probability the discarded rank fraction is $`o(1)`$ and the grid misses. On the common retained space $`\mathcal H`$,

```math
\|(C_{\rm out}^\dagger-I)b_s\xi\|\le L^{-10}\quad
 (\xi\in\mathcal H,\ \|\xi\|=1,\ s=\pm1).                             \tag{7}
```

Indeed the group sine norm, off-path norm and center differences are $`O(L^{-50})`$ on retained groups, and the [column estimates](margin-strata.md#the-cosine-term) and the digit estimates lose at most a fixed power smaller than $`L^2`$. This uses the same group labels at all three transfers and a telescope on the original input.

For $`t`$ any fixed power of $`q`$ divided by $`L`$, intersect these good events with the Markov bounds from (5) for both changes. This leaves a draw with all the stated estimates and root mean square over rows of the weight changes $`\lesssim_* |t|/L`$ for either transfer. All subsequent estimates use this draw.

## Test the full product

Use the [critical input and output](margin-ceiling.md#the-starting-circuit-on-this-input) $`p_s,b_s=(d_0 x+y_s)/N_0`$ with $`y_+=y`$, $`y_-=\bar y`$, and $`d_0,N_0`$ bounded above and below by positive constants. At each draw $`Up_s=e^{\mathrm i s A_*}b_s+O(\varepsilon)`$ for the target $`U`$. The same starting estimates give

```math
e_s=C_{\rm in}p_s-b_s,\qquad
\|e_s\|\lesssim_* L^{-2},\qquad
\|b_s^\dagger e_s\|\lesssim_* L^{-3}.                               \tag{8}
```

Indeed there is a single occupied bin of mass one and no geometric drift. The padded sine and sibling norms are $`O(\|v_t\|+\delta)\lesssim_*1/L`$ by (6) and the off-path mass estimate. Their skews have these norm bounds, and their signed compressions are bilinear with both factors $`\lesssim_*1/L`$. Their times are $`O(q^2/L)`$. The zero-tree endpoint substitutions before these corrections cost only exponentially small errors as in the cited argument.

Let $`C`$ be the product of the extra rows and define

```math
G=\sum_l(Z_l x^\dagger-x Z_l^\dagger).
```

The four-rotation expansion and $`\sum_l\|Z_l\|\le C_1 r`$ give $`C=I-G+O(r^2)`$ and $`\|C-I\|\le C_2r`$, with $`r`$ evaluated at the draw in question. For the signed imaginary part we also need the bound

```math
\left|\frac12\sum_{s=\pm1}s\operatorname{Im}
        \langle b_s\xi,(C-I)b_s\xi\rangle\right|
          \le C_3 r\|v_t\| .                                         \tag{9}
```

In fact write $`b_s=F+\mathrm i s P`$ with $`F,P`$ real. The average keeps only the cross terms. Each row and its adjoint differ from identity on $`P`$ by at most $`C\|Z_l^\dagger P\|\le C\|z_l\|\|v_t\|/m`$. To see this directly in [the rotation formula](endpoint-prefix.md#four-rotations-and-all-inactive-inputs), $`P`$ is on the active markers, orthogonal to the root and failure labels. Hence the conjugated rotation and its adjoint change $`P`$ by at most a constant times the active projection norm in that formula. The inactive sign fixes $`P`$. Telescope on $`P`$ for the entire product and its adjoint to prove (9).

If the worst-case error exceeds $`\epsilon_*`$ there is nothing to prove. Otherwise the gain

```math
\operatorname{Re}\langle U p_s\xi,C_{\rm out} C C_{\rm in}p_s\xi\rangle
              -\cos A_*
```

is nonnegative for every unit $`\xi`$. On $`\mathcal H`$, (7) and (8) replace this expression by

```math
\operatorname{Re}\left[e^{-\mathrm i s A_*}
       \langle b_s\xi,(C-I)b_s\xi\rangle\right]
       +O_*(L^{-3}+r L^{-2}).                                        \tag{10}
```

The error term follows by writing $`C e_s=e_s+(C-I)e_s`$. Here $`O_*`$ allows the same fixed logarithmic factors as $`\lesssim_*`$.

First use $`t=0`$. On a constant fraction of directions, the block of $`\sum_l Z_l`$ at $`h`$ has norm from below $`c r/\sqrt m`$. Indeed by (3) the centered matrix has normalized squared norm at least $`cr^2/m`$ and operator norm at most $`Cr/\sqrt m`$. After adding its scalar part the variance persists. If that scalar exceeds twice the operator bound, every direction works. Otherwise the second moment and operator bound give the stated fraction by singular value counting. Include the fixed factor $`|u_h|`$. Intersect this subspace with $`\mathcal H`$ and take a unit $`\xi`$ there. The marker part of $`G b_s\xi`$ is $`d_0(\sum_l Z_l)\xi/N_0`$, so

```math
\|(C-I)b_s\xi\|\ge c r/\sqrt m-C' r^2\ge c' r/\sqrt m
```

by the small constant in (1). Average (10) over signs. Its real-part contribution equals minus $`(\cos A_*)/2`$ times the mean squared displacement by unitarity. Equation (9) therefore implies

```math
r(0)^2/m\lesssim_* r(0)/L+L^{-3},\qquad r(0)\lesssim_*1/L .           \tag{11}
```

The logarithmic exponent in (11) uses only the baseline draw, not the power of $`q`$ in the chosen transfer.

Now take $`t=q^{20}/L`$. More explicitly, at baseline (8) holds with first bound $`O(q^2\delta/L)`$ and second bound $`O(q^2\delta^2/L)`$ by the same argument. Hence (11) gives $`r(0)=O(q\delta)`$, and (5) changes the weights by only $`O_*(L^{-2})`$ in root mean square over rows. In (10) replace $`C-I`$ by $`-G`$ with error $`O(r(\pm t)^2)`$, and in the linear signed compression replace all weights by the baseline tuple. The latter replacement costs $`O_*(L^{-3})`$ by (5) and (6). Indeed the real symmetric terms cancel exactly and the linear gain is

```math
\frac{2d_0\sin A_*}{N_0^2}
      \left\langle \xi,\left[m^{-1}\sum_l M_l(v_{\pm t},z_l)\right]\xi\right\rangle .
```

The scalar coefficient is uniformly positive.

By (6) one transfer sign has $`\langle v_{\pm t},\bar z(0)\rangle\le C\delta r(0)`$. For that sign intersect the negative eigenspace in (3) with $`\mathcal H`$. On a unit input there, the linear term with the frozen tuple is bounded above by

```math
C\delta r(0)-c|t|\sqrt{M/L}\,r(0)/\sqrt m .
```

If $`r(0)=0`$ the same upper bound holds trivially. Since $`|t|\sqrt{M/L}/\sqrt m\gg q\delta`$, this pays for the positive first term and the $`O(r(0)^2)`$ remainder. The resulting gain is at most $`O_*(L^{-3})`$. Squared error equals two minus twice the real overlap. Since $`\epsilon_*\gt 0`$ is fixed this proves (2).

The large negative subspace in (3) and the full-space extraction in (5) are both important. Neither follows from an upper norm estimate on an arbitrary bilinear comparison. In particular this argument leaves open cancellations between a cosine prediction and an all-depth Clifford product.
