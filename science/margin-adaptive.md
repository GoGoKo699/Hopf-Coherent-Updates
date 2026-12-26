# When the direction of a Clifford product can depend on the response

[Combined ceiling](margin-combined.md) · [Fixed targets](margin-wide.md) · [Cosine cancellation](margin-cosine.md) · [Shifted grids](margin-ramps.md) · [Exterior products](margin-exterior.md)

The [moving split test](margin-wide.md) fixes the direction of the desired commutator. An update could adapt its direction, reduce its strength on difficult profiles, or use a separate matrix to cancel the skew without ever computing a cosine vector. We give a test allowing all three choices. It uses two independent oscillations of the cosine vector as functions of a **single** mass parameter. If both the direction and the compensating matrix look polynomial on this test, the direction must be small.

## The inputs and two gaps

Use the [zero-helper model](margin-many.md#statement) on the zero tree with $`n=2^L-2`$, $`q=\lceil\ln L\rceil`$, fixed $`0\lt \beta\le1/8`$ and the swapping reflection for a real unit marker response $`u`$. Use the [threshold parameters](margin-ramps.md#results-on-a-moving-interval) $`z_*,x_*,a=\alpha(x_*),\nu,\Phi_*`$. Write $`x_i=u_i^2`$, $`\alpha_i=\alpha(x_i)`$ and $`\phi_i=\sum_j\operatorname{sgn}(i-j)\alpha_j`$. For grid exponent $`j=0,\ldots,L-1`$ take cells $`c_{jp}(i)=\lfloor(i+p)/2^j\rfloor`$, using either $`S=1`$ or $`S=2^L`$ shifts $`0\le p\lt S`$. Set

```math
g_i=(LS)^{-1/2}\sum_{j,p}e_{jp,c_{jp}(i)},\qquad
v_0+\mathrm i v=\sum_i\sin\alpha_i\,e^{\mathrm i\phi_i}g_i .
```

Write $`\lesssim_*`$ for a bound allowing fixed powers of $`q`$.

Fix $`0\lt \gamma\lt 1`$, $`M=\lfloor L^\gamma\rfloor`$, $`K_0=\lfloor L/(4M)\rfloor`$, $`s=\lfloor K_0/9\rfloor`$. Place $`M`$ consecutive disjoint windows of $`K_0`$ band indices starting at $`\lceil L/3\rceil`$. Choose one window uniformly and independently a uniform integer $`h\in[2^{L-2},3\cdot2^{L-2})`$. Give $`h`$ mass $`x_*`$. Relative to the start of that window occupy the three ranges $`[0,s),[4s,5s),[8s,9s)`$, with respective coefficients $`\theta_\ell=1,1,-2`$. For distances $`2^\ell\le r\lt 2^{\ell+1}`$ in an occupied band assign

```math
x_{h\pm r}=\frac{(1-x_*)(1+t\theta_\ell)}{6s r H_\ell},
\qquad H_\ell=\sum_{r=2^\ell}^{2^{\ell+1}-1}1/r,\qquad |t|\le1/4 .
```

All other masses vanish. Use independent fair signs on square roots, the same signs for all $`t`$. Total mass is one, $`\phi_h=0`$ and the largest weak mass is exponentially small.

Put $`\sigma=\sqrt M/L`$. With probability at least $`0.95`$, simultaneously in $`t`$ and for both grid choices,

```math
D\le C\sigma^2,\qquad \|v\|\le C\sigma,\qquad \|v_0\|\le C,                 \tag{1}
```

where $`D`$ averages the squared off-path cell masses summed within each grid. Indeed the [shifted grid estimate](margin-ramps.md#average-grids-coherently) gives mean $`O(s^{-1}/L)`$ by summing the squared band totals and dividing by $`L`$. For the single grid take expectation over $`h`$ with the same boundary count up to a constant. Masses at zero dominate all others up to a factor $`3/2`$. Symmetry gives zero cutoff imbalance at every exponent, so the path centers are bounded by a constant times the square root of the respective squared off-path mass sum up to exponentially small errors. Cell integration gives (1).

Let $`E_1,E_2`$ be unit vectors uniform on the path coordinates of $`h`$ at relative exponents in $`[2s,3s),[6s,7s)`$ respectively, including all shifts. With probability $`1-o(1)`$, uniformly in $`t`$,

```math
E_b\cdot v_0=\lambda f_b(t)+O(L^{-100}),\qquad
\lambda=\sqrt{s/L},\qquad
f_b(t)=\sin\left(a+b\nu(1-x_*)(1+t)/3\right),\quad b=1,2.               \tag{2}
```

The farther bands cannot meet the path cell. The nearer ones all fit except for a fraction $`O(2^{-s})`$ of shifts, or for the single grid except on a set of centers of probability $`O(L2^{-s})`$. When they fit the center is zero and integration gives the sine of the radius. Use $`\alpha(X)=\nu X+O(X^2)`$ on weak masses. In particular the error in (2) can be replaced by any fixed inverse power.

We also have

```math
\|v_0(t)-v_0(0)\|\le C\lambda .
```

In fact approximate each path coefficient before normalization by $`\sin(a+\nu\sum_{0\lt |i-h|\lt 2^j} x_i)`$. The error in norm is $`O(\sigma)`$ by (1), the [cutoff estimate](margin-ramps.md#average-grids-coherently) and the off-path mass bound. The cutoff approximation varies only in the selected window. Its change has norm at most $`2\sqrt{K_0/L}`$, and $`\sigma=O(\lambda)`$.

## A test allowing approximate cancellation

Use symmetric real Clifford matrices $`\Gamma`$ on the whole borrowed space of dimension $`B`$. Write $`\Gamma(v\wedge z)=[\Gamma(v),\Gamma(z)]/2`$ and extend linearly on two-forms. For $`1\le m\le Cq`$ write $`\mathcal U_l(A)=U_l^T A U_l`$ for known orthogonals. Assume

```math
\left|\sum_l\mathcal U_l(\Gamma(H_l))\right|_2^2\ge c\sum_l\|H_l\|^2       \tag{3}
```

for all real two-forms, using Euclidean norm in the increasing wedge basis and $`|A|_p^p=\operatorname{Tr}((A^\dagger A)^{p/2})/B`$.

This holds automatically for one row and with probability tending to one for independent Haar conjugations. Indeed the increasing products of two distinct generators are orthonormal for normalized trace, since conjugating by one participating generator negates a nonempty even product of distinct generators. All even monomials are likewise orthonormal, so $`B^2\ge2^{N-1}`$ for $`N`$ generators. Across independent rows a pair of basis images has mean squared inner product $`2/(B(B-1))`$. Conjugation by signed permutations makes the covariance of a random image diagonal with equal entries in the orthonormal real skew basis, and the trace of the covariance is one. A union bound over $`O(m^2 N^4)`$ pairs bounds every cross inner product by $`1/(2mN^2)`$ with high probability. The off-diagonal absolute row sums in the Gram matrix are then below $`1/2`$.

Allow a readout to sum at most $`\operatorname{poly}(q)`$ blocks, each extracted by two fixed isometries from all $`B`$ borrowed dimensions. These are blocks of fixed $`O(q)`$-call circuits, or their adjoints, multiplied on either side by known matrix polynomials of bounded degree in $`t`$ with polynomially bounded coefficients in $`L`$. Include fixed polynomial terms. The embeddings and polynomial coefficients may depend on $`h`$ and the selected window for analysis. The circuits themselves are fixed before the draw. All degree and polynomial growth bounds are fixed in advance.

**Lemma.** There is a fixed finite set of nodes in $`[-1/4,1/4]`$ including zero such that with probability at least $`0.9`$ the draw satisfies (1)–(2) and the following implication for given readouts $`Z_l,X`$. Suppose at each node there are arbitrary real vectors $`z_l`$ satisfying

```math
|Z_l-\Gamma(z_l)|_1\le L^{-10},\qquad
\left\|P\left(X-\frac1m\sum_l\mathcal U_l(\Gamma(v_0\wedge z_l))\right)P\right\|
\le\eta .                                                           \tag{4}
```

Here $`P`$ is any orthogonal projection of codimension $`o(B/q)`$, possibly different at every node. Then

```math
\max_{t,l}\|z_l(t)\|\lesssim_* \sqrt M(\eta+L^{-10}) .                     \tag{5}
```

The maximum is over the nodes. The same conclusion holds for normalized trace norm error $`\eta`$ in the second test. No regularity of the vectors, or independence from the random choices, is required.

### Low degree up to a small exceptional rank

For any fixed number of nodes, with probability $`1-o(1)`$ each readout there is a matrix polynomial of degree less than a fixed $`d`$, plus errors of operator norm $`L^{-20}`$ and rank $`o(B/q)`$ respectively. The degree bound is independent of the number and locations of these fixed nodes.

Indeed use the [stacked calculation](margin-wide.md#what-a-circuit-can-supply) for each circuit, with $`Q=O(q)`$ queries. Its block is $`X_{\rm fixed}-W_t^\dagger T_t^{-1}R_t`$, with inverse norm at most $`2Q`$ and outer norms at most $`\sqrt{2Q}`$. Zero calls give a constant block. Up to exponentially small normalized Hilbert–Schmidt errors with high probability, the outer factors are unchanged from zero and $`T_t-T_0=tF`$. Sign orthogonality gives the same error bounds as in that calculation since the largest weak mass is exponentially small. The embeddings may depend on the center and window in the outer estimates. Each strict lower block of $`F`$ uses a diagonal sequence $`D_i`$ of contractions independent of both, in the sum

```math
\frac{1-x_*}{6s}\sum_{\ell\ {\rm occupied}}\frac{\theta_\ell}{H_\ell}
\sum_{r=2^\ell}^{2^{\ell+1}-1}\frac{D_{h+r}+D_{h-r}}r .
```

The multiplier vanishes at zero since $`\sum_\ell\theta_\ell=0`$. At frequency $`0\lt |\xi|\le\pi`$ its absolute value is bounded by $`C2^{-\operatorname{dist}(\log_2(1/|\xi|),I)}`$ for the selected window $`I`$, by absolute summation within the window, subtracting the value at zero for lower frequencies and summation by parts for higher ones. Squaring and summing over windows costs a constant. Parseval after zero extension gives $`\mathbb E|F|_2^2\le CQ^2/M`$ with denominator $`B`$ even on the stack. Also $`\|F\|\le CQ`$.

For $`\Delta=T_t-T_0`$ expand exactly

```math
T_t^{-1}=\sum_{i=0}^{k-1}(-T_0^{-1}\Delta)^i T_0^{-1}
                   +(-T_0^{-1}\Delta)^k T_t^{-1}.
```

Freeze the outer factors and replace $`\Delta`$ by $`tF`$ throughout at exponentially small Hilbert–Schmidt cost. In the remainder alone cut $`F`$ at singular value $`q^A/\sqrt M`$. For $`A`$ large the sum of discarded ranks over all occurrences is $`o(B/q)`$ with high probability by the second moment and Markov's inequality. Telescoping bounds the rank cost by this sum. The remaining operator error after all fixed multiplications is at most $`L^b\operatorname{poly}(q)M^{-k/2}`$ for some fixed $`b`$. Choose $`k`$ with $`\gamma k/2\gt b+22`$, then $`d`$ larger than the resulting polynomial degrees. Exponentially small errors can also be cut at $`L^{-21}`$ with negligible rank cost. This proves the assertion.

### Separate the two oscillations

Choose $`3d`$ distinct nodes including zero at which the evaluation matrix of

```math
t^i,\quad t^i f_1(t),\quad t^i f_2(t),\qquad 0\le i\lt d
```

is invertible. These functions are independent since an entire identity along the positive imaginary axis first forces the polynomial multiplying the faster exponential to vanish, then the slower one, then the remaining polynomial. Thus the evaluation rows span and the nonzero row at zero can be extended to a basis. All interpolation constants are fixed.

Subtract interpolation at the first $`d`$ nodes from each further value, writing $`\mathcal D`$ for any such difference. The polynomial part of each readout disappears. Intersect the retained spaces and kernels of all rank errors in this difference. Trace errors can be cut at $`q^4`$ times their bounds, costing $`o(B/q)`$ dimensions including all $`m`$ rows. On the remaining space of codimension $`o(B/q)`$ the two target differences in (4), compressed on both sides, have norm $`\lesssim_*\eta+O_*(L^{-10})`$. Here $`O_*`$ allows fixed logarithmic powers.

For the first target all singular values before compression equal $`\|\mathcal D z_l\|`$. For the second put $`H_l=\mathcal D(v_0\wedge z_l)`$. Each form is supported on at most $`2(d+1)`$ vector dimensions, hence $`\|\Gamma(H_l)\|\le C_d\|H_l\|`$ by expansion in that basis. By (3) the operator norm of the sum is at most $`C_d\sqrt m`$ times its normalized Hilbert–Schmidt norm. Removing rank fraction $`\delta=o(1/q)`$ on both sides loses at most $`2\sqrt\delta`$ times the operator norm in normalized Hilbert–Schmidt norm. Consequently (3) bounds every $`\|H_l\|`$ by $`\operatorname{poly}(q)(\eta+L^{-10})`$. The first target gives the same bound on $`\|\mathcal D z_l\|`$ using its own $`L^{-10}`$ tolerance.

Thus on the nodes each row has vector and two-form polynomials $`P_z,H`$ of degree less than $`d`$ approximating $`z_l,v_0\wedge z_l`$ within $`\tau=\operatorname{poly}(q)(\eta+L^{-10})`$. In particular $`v_0\wedge P_z=H+O(\tau)`$ there. The values of $`P_z`$ have at most polynomial growth by the first readout bound, so take the error in (2) sufficiently small. Write subscripts for components along $`E_1,E_2`$. Then

```math
f_1(P_z)_2-f_2(P_z)_1-H_{12}/\lambda=O(\tau/\lambda).
```

Invertibility bounds both components by $`C_d\tau/\lambda`$. For any unit $`F`$ perpendicular to both directions the $`1,F`$ equation now gives

```math
f_1(P_z)_F-\left(H_{1F}+(F\cdot v_0(0))(P_z)_1\right)/\lambda
=O_d(\tau/\lambda).
```

Indeed $`F\cdot(v_0(t)-v_0(0))=O(\lambda)`$ multiplies a component already bounded by $`C_d\tau/\lambda`$. The parenthesis is a polynomial of degree less than $`d`$. Invert again and take the supremum over $`F`$. Since $`\lambda^{-1}=O(\sqrt M)`$ this proves (5).

## A ceiling on the update itself

Use $`C_{\rm out} C C_{\rm in}`$ with the [starting and grouped circuits](margin-exterior.md#extra-columns-and-statement), with the same optional omissions. Let $`C`$ use $`m`$ extra [four-rotation corrections](endpoint-prefix.md#four-rotations-and-all-inactive-inputs), sine $`1/4`$, with active columns $`W_l`$. Assume the entire update uses $`O(q)`$ objective calls, and each active column is a block of a fixed $`O(q)`$-call unitary on the same borrowed space. On the test inputs suppose, up to operator error $`L^{-20}`$ on each whole column,

```math
\begin{aligned}
(W_l)_i&=\frac{u_i}{m}\left(a_0 R_{li}+\Delta\,\Gamma'_{li}\Gamma'_{lh} R_{lh}\right),\\
R_{li}&=\mathcal U_l(\Gamma(g_i)\Gamma(z_l))+X_l,\qquad
\|X_l\|\le C_0\|z_l\|,\qquad
r_z^2=\frac1m\sum_l\|z_l\|^2\le c_*^2/m .
\end{aligned}                                                       \tag{6}
```

Here $`a_0=\beta/(2\sqrt{z_*})`$, $`\Delta=\tan(\beta\sqrt{x_*}/2)/\sqrt{z_*x_*}-a_0`$, and $`\Gamma'_{li}`$ are any symmetric real marker Clifford generators within each row, possibly different between rows, as in the [exceptional correction](endpoint-prefix.md#the-exceptional-marker-without-an-index-oracle). Take $`c_*\gt 0`$ sufficiently small for fixed constants. Assume (3). The real $`z_l`$ and matrices $`X_l`$ can depend arbitrarily on the objective and known gates. Neither is required as a separate circuit output. In particular the subtracted predictor times the right factor of the [cosine column](margin-cosine.md#remove-the-real-skew-term) can be included in $`X_l`$.

**Theorem.** On the above test family the worst-case error satisfies

```math
\epsilon_*-\epsilon_{\rm worst}\lesssim_* M/L^3 .
```

Thus a circuit satisfying these conditions for every fixed sufficiently small positive $`\gamma`$ cannot improve the power of $`L`$ beyond $`L^{-3}`$, since $`\gamma`$ can be arbitrarily small. This leaves open other marker tags, specially correlated rows failing (3), larger columns and other products or interleavings.

### Extract the unknown direction

Fix the sign of $`u_h`$ positive throughout the test, which leaves the weak-sign argument unchanged. Read the marker $`h`$ block times $`m/(u_h(a_0+\Delta))`$ to obtain $`A_l=R_{lh}`$ up to $`O(mL^{-20})`$. Read also

```math
B_l=\left(m\sum_i u_i(W_l)_i-\Delta x_* A_l\right)/a_0
=\mathcal U_l(\Gamma(\bar g)\Gamma(z_l))+X_l+O(mL^{-20}),
\qquad \bar g=\sum_i x_i g_i .
```

The projection onto $`u`$ costs one additional swap. The weak terms of the exceptional correction are negligible since $`\|\sum_{i\ne h}x_i\Gamma'_{li}\|=(\sum_{i\ne h}x_i^2)^{1/2}`$. Put $`d_g=g_h-\bar g`$, $`w=\|d_g\|^2`$. Then $`w\asymp1`$ because for $`j\le L/4`$ all weak positions lie outside the path. Both $`d_g`$ and $`w`$ are known polynomials in the test parameter conditional on $`h`$ and the window. Therefore

```math
Z_l=\Gamma(d_g)\mathcal U_l^{-1}(A_l-B_l),\qquad
Y_l=w A_l-\mathcal U_l(\Gamma(g_h) Z_l)
```

are admissible readouts giving $`\Gamma(w z_l)`$ and $`w X_l`$ respectively within $`O(mL^{-20})`$.

### Use both critical signs

Take the draw of the lemma for these first readouts and second readout

```math
X=-\frac{\sin\Phi_*}{2m}\sum_l(Y_l-Y_l^\dagger).
```

Impose also the [common space condition](margin-exterior.md#keep-one-input-space-for-the-three-draws). Explicitly mark the selected window enlarged by $`\lceil100\log_2 L\rceil`$ at both ends in the unshifted grid. Each slot is marked with probability $`O(1/M)`$. The expected discarded rank fraction is $`O_*(1/M)`$ including grid hits, hence with high probability the common retained space has codimension $`o(B/q)`$. With high probability no coarser unmarked boundary separates any support point from $`h`$ by summing the geometric boundary probabilities. Finer unmarked cells isolate $`h`$ and have weak masses $`O(L^{-100})`$ by the density bound. Thus off-path squared mass and squared center at unmarked depths are $`O(L^{-100})`$. The cited group displacement estimate gives $`\|(C_{\rm out}^\dagger-I)b_\pm\xi\|\le L^{-10}`$ on retained unit inputs $`\xi`$ at all nodes.

Use the [critical vectors](margin-ceiling.md#the-starting-circuit-on-this-input) $`p_e,b_e=(d_0 x+y_e)/N_0`$, $`e=\pm1`$, with root $`x`$ and $`(y_e)_i=\tan(\beta u_i/2)\cos\alpha_i\,e^{\mathrm i e\phi_i}/\sqrt{z_*}`$. The target $`U`$ has $`Up_e=e^{\mathrm i e A_*}b_e`$ up to exponentially small errors. Put $`Y=\sigma^2/L`$. By the same starting estimates

```math
e'_e=C_{\rm in}p_e-b_e,\qquad \|e'_e\|\lesssim_* \sigma/L,\qquad
\|b_e^\dagger e'_e\|\lesssim_*Y .
```

Indeed the padded sine norm is $`O(\sigma)`$ by (1) and the negligible weak fourth moment. The sibling norm is also $`O(\sigma)`$ since each sibling mass square is counted in the unshifted off-path sum at that depth. The two comparisons have times $`O_*(1/L)`$ and bilinear compression bounds $`O(\sigma^2)`$.

Write $`G=\sum_l(W_l x^\dagger-x W_l^\dagger)`$. We suppress errors $`O_*(L^{-20})`$ from (6) below, absorbed in $`O_*(Y)`$. The rotation expansion gives $`C=I-G+O(r_z^2)`$ and $`\|C-I\|\le C_1r_z`$. Assume worst-case error at most $`\epsilon_*`$, since otherwise the claim holds immediately. As in the [full product test](margin-exterior.md#test-the-full-product), the gain $`\operatorname{Re}\langle Up_e\xi,C_{\rm out}CC_{\rm in}p_e\xi\rangle-\cos A_*`$ for every retained unit $`\xi`$ is nonnegative and equals

```math
\operatorname{Re}\left[e^{-\mathrm i e A_*}
\langle b_e\xi,(C-I)b_e\xi\rangle\right]+O_*(Y+\sigma r_z/L).         \tag{7}
```

On averaging signs the signed imaginary contribution is bounded in magnitude by $`C_2\sigma r_z`$. Indeed for $`P_0=\operatorname{Im} b_+`$ each rotation row and its adjoint change $`P_0`$ by at most a constant times $`\|W_l^\dagger P_0\|`$. This is $`O(\sigma\|z_l\|/m)`$ up to negligible errors by (1), (6) and the exceptional correction calculation. Explicitly,

```math
y_e^\dagger W_l=\frac1m\left[\mathcal U_l((\Gamma(v_0)-\mathrm i e\Gamma(v))\Gamma(z_l))
+\sin\Phi_* X_l\right]+O(L^{-20}).
```

Here $`a_0u_i`$ replaces the weak tangent coefficient with summed projection error $`O(\sum_{i\ne h}x_i^2)`$, the exceptional term is exact at $`h`$, and its weak leakage is bounded by the Clifford norm of the scalar coefficients $`\bar y_{e,i}u_i`$. Cell integration gives the scalar $`\sin\Phi_*`$ up to exponentially small error. Telescope both products on $`P_0`$ and use $`b_e=\operatorname{Re} b_+ +\mathrm i e P_0`$.

### Displacement cannot disappear into the offset

The sum of active columns has norm at least $`c r_z/\sqrt m`$ on a subspace of dimension at least $`c B/m`$, up to negligible error. To see this partition each occupied band on each side into consecutive blocks $`J`$ of length $`b=2^{\lfloor L/10\rfloor}`$, omitting $`h`$. Put $`p_J=\sum_{i\in J}x_i`$ and $`g_J=\sum_{i\in J}x_i g_i/p_J`$. Project the marker outputs onto the orthonormal vectors $`u|_J/\sqrt{p_J}`$, then remove the component along $`(\sqrt{p_J})_J`$. These contractions remove the marker-independent offsets in the first term of (6). The second term has exponentially small norm after the first projection. Indeed

```math
\left\|\sum_{i\in J}x_i\Gamma'_{li}\right\|^2
=\sum_{i\in J} x_i^2\le 2p_J^2/b
```

by the harmonic weights. Divide by $`p_J`$ in the squared projection bound, sum over blocks and then use the triangle inequality over rows.

Write $`\bar g_w=\sum_J p_J g_J/(1-x_*)`$. The remaining centered matrices are scalar plus real skew, orthogonal in trace. By (3) their column has squared normalized Hilbert–Schmidt norm at least

```math
\frac c{m^2}\sum_{l,J} p_J\|(g_J-\bar g_w)\wedge z_l\|^2\ge c' r_z^2/m .
```

For the last inequality restrict coordinates to $`L/6\le j\le L/4`$. Each $`g_J`$ retains squared norm bounded below since $`J`$ meets at most two cells per grid in this range. The uncentered second moment under weights $`p_J/(1-x_*)`$ there has exponentially small operator norm. By Jensen's inequality it suffices to check the individual weak vectors with weights $`x_i/(1-x_*)`$. For a unit test vector its squared inner product with such a restricted $`g_i`$ is bounded by the sum over retained grids of the squared test entries at the selected cells, by Cauchy–Schwarz and the factor $`1/\sqrt{LS}`$. Average in $`i`$ and use the exponentially small largest weak cell mass in each retained grid. Centering loses exponentially little trace since the squared mean norm is bounded by that operator norm. Projecting further perpendicular to $`z_l`$ within these coordinates costs at most one more such eigenvalue. The wedge identity now gives the claim. The centered column has operator norm $`O(r_z)`$, so counting squared singular values proves the subspace bound, including after restoring the negligible errors.

Intersect this subspace with the retained space and choose a unit vector there. The marker part of $`G b_e\xi`$ equals $`d_0\sum_l W_l\xi/N_0`$. The quadratic remainder is absorbed by the small constant in (6). Thus the displacement is at least $`c r_z/\sqrt m`$ up to negligible error. The averaged real contribution in (7) is minus $`\cos A_*/2`$ times mean squared displacement by unitarity. Consequently

```math
r_z^2\lesssim_*\sigma r_z+Y .
```

Returning to arbitrary retained inputs, replace $`C-I`$ by $`-G`$ in (7) with error $`O_*(\sigma r_z+Y)`$. The projected formula above gives the linear term as the quadratic form of

```math
\frac{d_0\sin A_*}{N_0^2}
\left[2(v\cdot\bar z)I+\frac{\mathrm i e}{m}
\sum_l\left(2\mathcal U_l(\Gamma(v_0\wedge z_l))+
\sin\Phi_*(X_l-X_l^\dagger)\right)\right],
\qquad \bar z=m^{-1}\sum_l z_l .
```

Both signs must be nonnegative within the error and the scalar has size $`O(\sigma r_z)`$. Multiplying by $`w`$ now gives (4) for vectors $`w z_l`$ with $`\eta\lesssim_*\sigma R+Y`$, where $`R`$ is the maximum of $`r_z`$ on the nodes. By (5),

```math
R\lesssim_* \sqrt M(\sigma R+Y),\qquad R\lesssim_* \sqrt M Y
```

since $`\sqrt M\sigma=M/L`$ decays polynomially. Finally the sign average in (7) is at most $`O_*(Y+\sigma R)=O_*(Y)`$ by the imaginary bound and unitarity. Some sign therefore has at most this gain. Squared joint error is at least two minus twice this real overlap, giving the claimed ceiling since $`\epsilon_*\gt 0`$ is fixed.
