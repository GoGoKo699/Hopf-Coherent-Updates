# Calls at the exact threshold without initialized helpers

[Sharp threshold](threshold.md) · [Full tradeoff](endpoint-tradeoff.md) · [Lower bound](endpoint.md) · [One common anchor](endpoint-chain.md) · [Finite checks](../verification/verify_endpoint_transport.py)

**Theorem.** Fix $`0\lt \beta\le1/8`$ in the [ordinary real live update](threshold.md#the-sharp-infimum). Let $`q_0(n)`$ be the minimum worst-case call count for joint operator error at most $`\epsilon_*(\beta)`$ on every signed old tree of depth $`n`$, with zero initialized helpers. Put $`L=\lceil\log_2(n+2)\rceil`$. For all sufficiently large $`n`$,

```math
q_0(n)=\Theta_\beta(\ln L)=\Theta_\beta(\log\log n).
```

**A shrinking improvement.** [Sampling across depth intervals](margin-strata.md) strengthens the margin to $`c_\beta(\ln L)^{21/5}\ln\ln L/L^3`$. The proof here gives the initial prefix construction. For some $`c_\beta\gt0`$, the same call order achieves joint error at most $`\epsilon_*-c_\beta/L^3`$. Thus the matching order holds throughout the interval from this tolerance up to $`\epsilon_*`$. For every fixed number $`a`$ of initialized helpers it still holds, since the [lower bound](endpoint.md) on $`q2^a`$ loses only a factor $`2^a`$ and the upper bound uses no initialized helpers.

The lower bound uses changing incoming directions. On the [all-zero old tree](endpoint-chain.md#the-all-zero-tree) bounded calls suffice at equality, even though a fixed positive error strictly below it costs [order $`L^2`$ calls](live-law.md) on that same tree. With a [positive slack](#uniform-slack-above-the-threshold) $`\nu`$ uniform in depth, the optimal cap on general trees has order $`\ln(1/\nu)`$ as $`\nu`$ tends to zero.

The circuit knows the old tree before receiving the reflection. It can use arbitrary known gates and finite borrowed space. The error includes literal phase and joint return on every input. There is no preparation, reset or measurement of helpers. These are objective-call bounds only. No efficient gate or borrowed-space bound is claimed.

## Proof strategy

Use [finite interpolation](endpoint-words.md) to realize the [common-anchor approximation](endpoint-chain.md). Group the path of high incoming probability in geometric intervals. A signed square-root comparison pays for rounding inside the most important interval. To stop the refinement early, use a [prefix comparison](endpoint-prefix.md) on the whole high path. A linear moment replaces the sine on each prefix. A symmetric matrix on borrowed qubits cancels the other phase component exactly. This keeps the number of calls for the final comparison bounded as $`n`$ grows.

We first prove the simpler $`O_\beta(\log n)`$ call bound without the prefix comparison. Then we cut off the geometric mesh earlier and add that comparison once. Let $`0\lt \beta\le1/8`$, $`z=z(\beta)`$, $`A=2\arctan z`$. Suppress tensor identities on arbitrary borrowed work. The letters $`c,C`$ denote positive constants that may change and may depend on $`\beta`$ and the fixed constants in the common-anchor estimates. They are independent of depth and the geometric mesh.

## Common-anchor estimates

For anchor $`a`$ and fresh ordered markers $`e_i`$, write $`u_i=\sqrt{p_{\rm top}}\rho_i`$, $`x_i=u_i^2`$, $`m=\sum x_i`$, $`\theta_i=\beta u_i`$, where the probability $`p_{\rm top}`$ is known. Denote the exact ordered product by $`T`$ and the [real approximation](chain-margin.md) with weak coefficient zero by $`V`$ (previously $`V_f`$). Its angle bound is $`A m^{3/4}`$, with an additional saving $`cK`$ for $`m\ge.9`$, where

```math
K=1-m+(\max x_i-x_*)^2+\sum' x_i^2 .
```

The prime omits one maximum. Also $`\|V-T\|\le C m`$. For $`m\le1/4`$ this follows from the bare Cayley approximation and $`z\|S\|\le\|t\|^2=O(m)`$, and for larger $`m`$ by boundedness. Any real approximation with these properties supported on the anchor and its markers works.

Use $`B`$ for the joined approximation of the common-anchor section, including its one separate spectator on the dominant group when needed. Away from a small fixed neighborhood it equals $`V`$ after dropping this spectator. For sufficiently small $`K`$ we proved the following estimates. Use the chain notation at fixed $`z`$, namely

```math
\begin{aligned}
&t_i=\tan(\theta_i/2),\quad r_i=t_i/\sqrt z,\\
&\alpha_i=\arctan r_i^2,\quad \Phi=\sum_i\alpha_i,
\end{aligned}
```

```math
\begin{aligned}
&\phi_i=2\sum_{j\lt i}\alpha_j+\alpha_i-\Phi,\\
&y_i=r_i\cos\alpha_i\exp(\mathrm i\phi_i).
\end{aligned}
```

Put $`N^2=\|y\|^2+|t^Ty|^2`$ and define

```math
\begin{aligned}
&p=(-a\,t^Ty+y)/N,\\
&b=(a\,t^Ty+y)/N .
\end{aligned}
```

Here $`a`$ is the unit incoming anchor, and $`y`$ is embedded on the markers. Thus $`b=C(T_{\rm star})p`$, where $`T_{\rm star}=a t^T-t a^T`$. Use $`p_+=p`$, $`b_+=b`$, $`p_-=\bar p`$, $`b_-=\bar b`$, $`P_s=p_s p_s^\dagger\otimes I`$, $`s=\pm1`$. The resulting bounds are

```math
\begin{aligned}
&\|(B p_s-b_s)\|\le C\sqrt K,\\
&\sin A\,I-s\operatorname{Im}(B^\dagger T)\succeq c(K I+I-P_s),\\
&\operatorname{Im} Q=(Q-Q^\dagger)/(2\mathrm i).
\end{aligned}
```

The first norm treats vectors as maps on borrowed work. Also $`T p_s=e^{\mathrm i s A} b_s+O(K)`$ by the critical-vector calculation. All positive lower constants and finite upper constants here can be fixed in a neighborhood independent of the final switching cutoffs.

## Geometric bins

Use old coordinates, with root $`x`$, $`v_i=W^T\Pi_iWx`$, incoming probabilities $`p_i=\|v_i\|^2`$, objective response $`v=W^TOWx`$ and $`\rho_i=e_i^Tv`$. By the [old-frame identity](threshold.md#from-one-chain-to-the-full-tree), the true generators are $`\beta\rho_i(v_i e_i^T-e_i v_i^T)`$. The nodes with $`p_i\gt 1/2`$ form an initial path. Process it first. Give them nondecreasing coordinate $`d_i=1/p_i-1`$ in $`[0,1)`$. For $`\lambda=n^{-1/2}`$ and a small fixed $`\delta\gt 0`$, start at $`l=0`$ and use successive bins

```math
[l,l+w),\qquad w=\delta(l+\lambda).
```

There are $`O_\delta(\log(n+2))`$ bins since $`l+\lambda`$ grows by factor $`1+\delta`$. Keep the full indicated width for the last bin. In each nonempty bin replace every $`v_i`$ by the first $`v_{\rm top}=\sqrt{p_{\rm top}}a`$. The other subtrees are disjoint. Use the [positive-label grouping](initialization.md#group-markers-with-similar-incoming-vectors) with labels $`\lfloor p_i/w_0\rfloor`$ at a fixed width $`w_0`$ in $`(\delta/2,\delta)`$, merging consecutive equal positive labels and discarding label zero. Each remaining group is a chain. The bound $`2j-1`$ for a subtree of positive integer label $`j`$ and the sum of root labels $`\le2/\delta`$ give $`O(1/\delta)`$ groups there. Order them consecutively after the high path, respecting ancestry. In every retained group apply its common-anchor circuit with $`u_i=\sqrt{p_{\rm top}}\rho_i`$. The sum of all masses is at most one. For the low groups $`p_{\rm top}\ge\delta/2`$ so their [query-rotation accuracies](endpoint-words.md#internal-sums-as-compressed-columns) can be chosen after $`\delta`$ is fixed. This affects the call constant, leaving the analytical estimates uniform.

Every vector change is at most $`\sqrt{2\delta}`$ by nested projections, including discards. On any outside list of total unweighted response $`\sum_i\rho_i^2\le r`$, the uniform prefix proof gives

```math
\begin{aligned}
&\|U_{\rm true}-U_{\rm round}\|\le C\sqrt{\delta r},\\
&\|U_{\rm true}-I\|+\|U_{\rm round}-I\|\le C\sqrt r.
\end{aligned}
```

The first difference equals the sum of the individual generator differences plus $`O(\sqrt\delta\,r)`$. For details, scale generators by $`s`$. Each prefix $`Q`$ has body derivative $`Q^TQ'`$ made of the original generators conjugated by earlier prefixes. The fresh lower rows give $`\|Q^TQ'\|\le\beta\sqrt r`$ and a difference bounded by $`\beta\sqrt r(\sqrt{2\delta}+e(s))`$ for the maximum prefix difference $`e`$. Integrate on the relative product to get the first bounds. Subtract the generator differences at zero from the difference of body derivatives. For each lower row the additional pulled-back vector costs $`C\sqrt{\delta r}`$ by the first bounds, so the norm cost is $`C\sqrt\delta\,r`$. In $`Q'=Q(Q^TQ')`$ the remaining product differences have the same bound. Integrating proves the expansion.

## A single comparison coordinate

For the $`i`$th marker on the entire high path, numbered starting at one, use

```math
s_i=\tfrac12\left((d_i-l)/w+i/n\right)\in[0,1].
```

Use $`s_i=0`$ on every other data coordinate. Within any bin this is increasing and for distinct positions $`|s_i-s_j|\ge1/(2n)`$. The reset across bins is intentional. No estimate for its order across different bins will be needed.

Choose positive weights $`c_k`$ and frequencies $`\omega_k`$, with $`O(\log(n+2))`$ terms and $`\sum c_k=O(1)`$, so

```math
\begin{aligned}
&f(d)=\sum c_k\sin(\omega_k d),\\
&|f(d)-\sqrt d|\le.01\sqrt d\\
&(1/(2n)\le d\le1),
\end{aligned}
```

```math
\sum c_k|\sin(\omega_k d)|\le C\sqrt{|d|}\quad(|d|\le1).
```

Indeed $`I=\int_0^\infty t^{-3/2}\sin t\,dt`$ is finite and positive by pairing half-periods. Use a quadrature rule for $`I^{-1}\int_0^\infty \omega^{-3/2}\sin(\omega d)\,d\omega`$ by retaining $`\omega\in[a,2bn]`$, in geometric intervals of ratio $`1+h`$. Use the left frequency and exact integral of the positive weight on each interval. The omitted tails cost at most $`I^{-1}(2\sqrt a+2/\sqrt b)\sqrt d`$ in the indicated range. The sampling error is at most the integral of $`I^{-1}\omega^{-3/2}\min(2,h\omega d)`$, hence $`O(\sqrt h\sqrt d)`$. Fix $`a`$ small, $`b`$ large, then $`h`$ small. The last estimate follows by the same integral with $`\min(1,\omega|d|)`$.

Let $`D_k`$ be diagonal with entries $`e^{\mathrm i\omega_k s_i}`$ and let $`P_u=uu^\dagger`$ for unit vectors. For fixed small $`\tau\gt 0`$ form

```math
\begin{aligned}
&F=\prod_k e^{\mathrm i\tau c_k P_{D_kv}}e^{-\mathrm i\tau c_k P_{D_k^\dagger v}},\\
&\mathcal R=F Z F Z,\quad Z=I-2xx^T.
\end{aligned}
```

Each rank-one phase uses two objective calls by conjugating the known root phase by $`D_k^{\pm1}W^T O W`$. Apply $`\mathcal R`$ after all common-anchor circuits. This costs $`O(\log(n+2))`$ calls with no initialized helper. The entire comparison is $`O(\tau)`$ from identity uniformly.

## Separate the concentrated case

Fix a small concentration threshold $`K_0`$ within that neighborhood. Choose the switch so it is already one whenever $`K\ge K_0`$. Outside concentration the real data approximation applies to every group. In concentration keep $`B`$ on the dominant group, including its spectator, and the real data approximation elsewhere. The total joint error from replacing all actual circuits by these ideal ones is $`O(\eta)`$ uniformly and $`O(\eta K)`$ in concentration, by the common-anchor construction with final accuracy $`\eta`$. Indeed the dominant error is $`\eta m K`$ and the sum of all other masses is at most $`1-m\le K`$. This telescope uses no promise on intermediate states.

Choose the largest-mass group. If its $`K`$ stays above a fixed small threshold, the real rounded product has an angle bounded away from $`A`$. Indeed the [exterior-square bound](threshold.md#from-one-chain-to-the-full-tree) on the root sum of squared group angles gives $`A(\max m_h)^{1/4}`$ using $`\sum m_h\le1`$, and near $`\max m_h=1`$ the saving $`cK`$ on that group persists after taking the root sum of squares. Rounding, all circuit errors and the final comparison then cost at most $`C\sqrt\delta+C\eta+C\tau`$. These are chosen small after fixing the concentration threshold.

For the cited bound, move each real group along the relative principal logarithm. Its conjugated generator is supported on its own fresh markers and one earlier direction. Every exterior basis pair in this support has its larger coordinate in that group, so the exterior squares are orthogonal across groups. For a real orthonormal pair the matrix element of a generator is bounded by its norm times the area of the projected pair. Cauchy–Schwarz and the sum of squared areas at most one give the root sum of squares speed bound. Integrate on the sphere.

In the remaining case the largest group is a high-path bin since $`p_{\rm top}\le1/2`$ elsewhere. Write $`m=1-R`$ for its mass, $`K\ge R`$ for its chain parameter, $`w`$ for its geometric width and $`T,B`$ for its rounded target and circuit. We have

```math
\begin{aligned}
&\sum_{\rm outside}\rho_i^2\le R,\quad 1-p_{\rm top}\le R,\\
&w\le\delta(2R+\lambda),\quad \|a-x\|\le C\sqrt R.
\end{aligned}
```

The last estimate uses $`\langle x,a\rangle=\sqrt{p_{\rm top}}`$. Outside includes discarded low groups. Replace each circuit before or after $`B`$ by its ideal real $`V_h`$. The cost in joint norm is at most $`C\eta\sum_{h\ne{\rm dom}}m_h\le C\eta R`$, by telescoping on the entire input. This works even if the output of $`B`$ is outside its designated subspace.

Write the true product as $`U_+ U_d U_-`$ and the comparison circuit after this analytical replacement as $`\mathcal R V_+ B V_-`$. Here $`+`$ denotes after the dominant bin and $`-`$ before. Conjugate the relative unitary by $`V_-`$, giving

```math
Q=B^\dagger V_+^T \mathcal R^\dagger U_+ U_d U_- V_-^T .
```

The outside motion common to both products cancels exactly if $`\mathcal R=I`$ and the corresponding outside factors agree. This requires no support condition on $`B`$.

Put $`J_+=V_+^T U_+-I`$, $`J_-=U_-V_-^T-I`$. Then

```math
\begin{aligned}
&\|J_\pm\|\le C(R+\sqrt{\delta R}),\\
&\|\Pi J_\pm \Pi\|\le C(R^{3/2}+\sqrt\delta R),
\end{aligned}
```

where $`\Pi`$ projects onto the root and dominant markers. Indeed every leading outside rounding difference contains its outside marker and vanishes under compression. Each ideal outside discrepancy $`V_h^T T_h-I`$ has norm $`O(m_h)`$. Its real skew part is supported on its anchor and markers. Its symmetric part is $`O(m_h^2)`$ by orthogonality. Since the group's markers miss $`\Pi`$, compressing the skew part retains at most the compression of its zero anchor-anchor block. Summing product errors costs $`O(R^{3/2})`$ beyond these leading terms, since all outside true and rounded prefixes and suffixes are $`O(\sqrt R)`$ from identity and all ideal ones differ by at most $`C\sum m_h`$. This includes the low groups. For the late low path the leading rounding generator has zero compression even to the entire high path plus root.

These two perturbations to $`Q`$ have norm $`O(R+\sqrt{\delta R})`$ and compression to $`P_s`$ bounded by $`C(\sqrt K+\sqrt\delta)K`$ when other perturbations are omitted. Indeed $`p_s,b_s`$ have components off $`\Pi`$ of norm $`O(\sqrt R)`$, $`T p_s=e^{\mathrm i s A}b_s+O(K)`$, $`B p_s=b_s+O(\sqrt K)`$ and $`T^\dagger B p_s=e^{-\mathrm i s A}p_s+O(\sqrt K)`$. Use the first pair for the late discrepancy and the last identity for the early one.

## Drift inside the dominant bin

Define

```math
E=\sum_{i\lt j\ \text{in bin}} x_i x_j\sqrt{|s_i-s_j|}.
```

For sufficiently small $`K`$, $`\max x_i\lt .01`$ and $`m\gt .99`$, so the merged coordinate gives $`c\lambda\le E\le1`$. Indeed $`\sum_{i\lt j}x_ix_j=(m^2-\sum x_i^2)/2`$ is bounded below, and distinct coordinates have spacing at least $`1/(2n)`$. The rounded bin changes by

```math
\begin{aligned}
&\|U_d-T\|\le C\sqrt w,\\
&\|P_s B^\dagger(U_d-T)P_s\|\\
&\quad\le C\left(\sqrt{wE}+w+\sqrt{wK}\right).
\end{aligned}
```

The norm of a compression includes all borrowed columns. An unprojected $`O(\sqrt w)`$ estimate would be too large.

The pulled-back path satisfies

```math
\begin{aligned}
&a_i/\sqrt{p_i}=a/\sqrt{p_{\rm top}}+\sum_{j\lt i}q_j e_j,\\
&q_j^2=1/p_{j+1}-1/p_j .
\end{aligned}
```

Here $`a_i=v_i/\sqrt{p_i}`$ and $`j`$ runs from the top of the bin to the predecessor of $`i`$. The relation follows by one old split, dividing the new incoming vector by its squared incoming probability. The component in the old anchor direction remains unchanged and the fresh component has the indicated squared norm. Thus $`v_i=(p_i/\sqrt{p_{\rm top}})a+p_i\sum_{j\lt i}q_j e_j`$. Write $`v_i'=v_i-\sqrt{p_{\rm top}}a`$ and interpolate generators with $`\sqrt{p_{\rm top}}a+t v_i'`$ for $`0\le t\le1`$. These vectors change by $`O(\sqrt w)`$ and their lengths stay bounded below. Their lengths have first and second derivatives $`O(w)`$, as $`a^T v_i'=O(w)`$, and normalized directions have derivatives $`O(\sqrt w),O(w)`$.

For a single factor with unit direction $`c(t)`$, angle $`\vartheta(t)`$ and fixed marker $`e_i`$, its body derivative is a sum of $`\vartheta' c\wedge e_i`$, $`\sin\vartheta\, c'\wedge e_i`$ and a signed $`(1-\cos\vartheta)c'\wedge c`$, using $`a\wedge b=ab^T-ba^T`$. A prefix body derivative conjugates these by preceding prefixes. All terms carrying $`e_i`$ sum in norm by their distinct fresh rows, with row sizes $`O(|u_i|\sqrt w)`$. The remaining terms sum absolutely by $`O(x_i\sqrt w)`$. The bound is $`O(\sqrt w)`$ for every prefix derivative. Differentiating again, the differentiated conjugating prefixes cost $`O(\sqrt w)`$ and the fresh marker factor stays fixed, so rows now cost $`O(|u_i|w)`$ and remaining terms $`O(x_i w)`$. The second derivative of the prefix is consequently $`O(w)`$. This proves the unprojected estimate and an operator Taylor remainder $`O(w)`$.

At $`t=0`$, each rounded subproduct or its inverse acting on $`p_s`$ or $`b_s`$ retains coordinate bounds $`C|u_j|`$ at the markers, since a marker is touched only once with sine $`O(|u_j|)`$. Differentiating the product directly, matrix elements against $`b_s,p_s`$ are bounded in absolute sum by

```math
Cw+C\sum_i x_i\sum_{j\lt i}|q_j u_j|.
```

The differentiated sine cross term has a factor $`O(|u_i|)`$, the fresh coordinate supplies another, and the derivative of the direction tests earlier coordinates against $`q_j`$. The cosine term already carries $`O(x_i)`$. The changes of angles cost $`O(w)`$ in total. Since $`d_i-d_j=\sum_{j\le k\lt i}q_k^2`$,

```math
\sum_{j\lt i}\frac{q_j^2}{\sqrt{(d_i-d_j)/w}}\le2w
```

by integrating $`\sqrt{w/t}`$ over the successive distance intervals. Terms at zero distance vanish and are omitted. Cauchy–Schwarz at fixed $`i`$ and then against $`x_i`$ gives $`C\sqrt{wE}`$ because $`(d_i-d_j)/w\le2(s_i-s_j)`$. Replacing $`b_s`$ by $`B p_s`$ costs $`C\sqrt{wK}`$, proving the projected estimate.

## The gain of a signed square root

Write $`D_f`$ for the skew matrix with entries $`v_i^{\rm coord}v_j^{\rm coord}f(s_i-s_j)`$, where $`v^{\rm coord}`$ denotes the response vector in data coordinates. On the dominant marker set $`H`$ these entries are $`\rho_i\rho_j f(s_i-s_j)`$. For $`s=+1`$,

```math
\begin{aligned}
&g_i=\rho_i r_i\cos\alpha_i,\\
&b^\dagger(D_f)_{HH}b=-\frac{2\mathrm i}{N^2}\sum_{i\lt j\in H}g_i g_j\\
&\qquad{}\times\sin(\phi_j-\phi_i)\,f(s_j-s_i).
\end{aligned}
```

The coefficient of $`-\mathrm i`$ is at least $`c E`$. This needs a check since the phase exceeds $`\pi`$ slightly over the full chain.

Let $`q_i=(\sum_{j\lt i}\alpha_j+\alpha_i/2)/\Phi`$ be the centers of consecutive cells partitioning the unit interval. Take $`K`$ small enough that $`1.56\lt \Phi\lt 1.575`$, $`x_i\lt .005`$, and $`.95 x_i\le\alpha_i/\Phi\le1.05 x_i`$. These estimates follow from $`.158\beta^2\lt z\lt .16\beta^2`$, the tangent bounds and $`x_*\lt .004`$. Call a pair good if $`|q_i-q_j|\in[.08,.9]`$. Its sine in the ordered sum is at least $`.24`$, since the angle is $`2\Phi |q_i-q_j|`$. Every other sine is at least $`-.009`$.

For any $`i,j`$, the $`k`$ with $`q_k\in[.1,.9]`$ and distances at least $`.08`$ from both $`q_i,q_j`$ have mass at least $`.35`$. The remaining intervals have length at least $`.8-.32=.48`$ in total and at most three components. Losing $`.01`$ at each of at most six endpoints and dividing by $`1.05`$ still suffices. Both resulting pairs are good. The triangle inequality for $`\sqrt{|s_i-s_j|}`$ and summation against $`x_i x_j x_k`$ give $`.35 E\le2 E_{\rm good}`$, using $`\sum x_i\le1`$. Each $`\rho_i r_i\cos\alpha_i`$ is $`x_i`$ times $`\beta/(2\sqrt{p_{\rm top}z})`$ within a factor $`1\pm .02`$. Together with the quadrature tolerance this proves the stated gain. Complex conjugation gives the reversed imaginary sign for $`s=-1`$.

## Products of phases and the root

Put $`a_k=\tau c_k`$, $`P_{k,\pm}=P_{D_k^{\pm1}v}`$ and $`F_k=e^{\mathrm i a_k P_{k,+}} e^{-\mathrm i a_k P_{k,-}}`$. Write $`\xi_k=e^{\mathrm i a_k}-1`$. The exact identity

```math
F_k-I=\xi_k(P_{k,+}-P_{k,-})(I+\bar\xi_k P_{k,-})
```

shows why no separate simulation precision is needed. The linear part of $`F-I`$ is $`-2\tau D_f`$. Its remaining terms in the following estimates always contain at least one projector difference.

For a detailed bound put $`r'_i=|v_i^{\rm coord}|`$, $`M=r'(r')^T`$, $`N'_{ij}=r'_i r'_j\sqrt{|s_i-s_j|}`$. Both are nonnegative entrywise, $`M^2=M`$, and the quadrature gives

```math
\sum_k c_k |P_{k,+}-P_{k,-}|_{\rm entry}\le C N'.
```

Therefore $`|F-I+2\tau D_f|_{\rm entry}`$ is bounded by $`C\tau^2(I+M)N'(I+M)`$. Indeed the one-factor remainder follows from $`|\xi_k-\mathrm i a_k|\le a_k^2/2`$. For products of two or more $`F_k-I`$ retain one projector difference, bound all other projectors entrywise by $`M`$, drop the index restrictions, and sum the resulting geometric series using $`\sum c_k=O(1)`$. Since $`\sum_{i\notin H}(r'_i)^2\le R`$, we have

```math
\begin{aligned}
&\|N'\|_{\rm F}^2\le C(E+R),\\
&(r')^T N' r'\le C(E+R),\\
&\|F-I\|\le C\tau\sqrt{E+R}.
\end{aligned}
```

The echo $`\mathcal R=F Z F Z`$ retains twice the root-root and nonroot-nonroot blocks of $`F-I`$ to first order in $`F-I`$, and cancels the root cross blocks. The product remainder costs $`C\tau^2(E+R)`$ in norm. In the nonroot projection of $`b_s`$, entries on $`H`$ satisfy $`|(b_s)_i|\le C r'_i`$, and the rest have total norm $`O(\sqrt R)`$ because $`a=x+O(\sqrt R)`$. Thus on compressing to $`b_s`$ the retained remainder from $`F-I+2\tau D_f`$ costs $`C\tau^2(E+R)`$. Indeed the two endpoints on $`H`$ use $`(r')^T N'r'`$, either nonroot outside endpoint costs $`O(\sqrt R)`$ against the norm bound, and the root diagonal carries $`(r'_x)^2\le R`$ in the entrywise envelope. For the linear term the outside cost is $`O(\tau R)`$ because every nonroot outside endpoint gains $`\sqrt R`$ from $`b_s`$ and $`\sqrt R`$ from $`r'`$. The echo matters here since the coordinate of $`b_s`$ on the root need not be small.

Consequently $`\|\mathcal R-I\|\le C\tau\sqrt{E+R}`$ and

```math
\begin{aligned}
&s\operatorname{Im}\big(e^{\mathrm i s A} b_s^\dagger(\mathcal R^\dagger-I)b_s\big)\\
&\qquad\le-c\tau E+C\tau R+C\tau^2(E+R).
\end{aligned}
```

The linear part of $`\mathcal R^\dagger-I`$ on the dominant markers is $`4\tau D_f`$, and the imaginary part after multiplication by $`e^{\mathrm i s A}`$ retains the factor $`\cos A`$ in the gain. In $`Q`$ the contribution from $`\mathcal R^\dagger-I`$ is $`B^\dagger V_+^T(\mathcal R^\dagger-I) U_+ U_d U_- V_-^T`$. Its compression to $`P_s`$ differs from this scalar test by at most

```math
C\tau\sqrt{E+R}(\sqrt K+\sqrt w)
```

since $`U_+,V_+`$ are $`O(\sqrt R)`$ from identity, $`B p_s=b_s+O(\sqrt K)`$, and $`U_d U_- V_-^Tp_s=e^{\mathrm i s A}b_s+O(K+\sqrt w+\sqrt{\delta R})`$.

## Combining the estimates

Write $`Q_0=B^\dagger T`$. Put $`D_s=s\operatorname{Im}(Q-Q_0)`$ and $`K\le K_0`$ in the concentration region. Since $`w\le C\delta(K+E)`$, the preceding estimates give

```math
\|D_s\|^2\le C\big[(K_0+\delta)K+\delta E+\tau^2(E+K)\big].
```

For the compression they give

```math
\begin{aligned}
&P_s D_s P_s\preceq(-c\tau E+C\Lambda)P_s,\\
&\Lambda=(\sqrt{K_0}+\sqrt\delta+\tau)K\\
&\qquad +(\sqrt\delta+\tau^2)E+\tau\sqrt{KE}.
\end{aligned}
```

The mixed products of $`J_\pm`$ with each other and with $`U_d-T`$ cost $`C[(K_0+\delta)K+\delta E]`$ by the squared norm bounds. Joint implementation errors add at most $`C\eta K`$ throughout.

Use $`C\tau\sqrt{KE}\le(c/4)\tau E+C'\tau K`$. By the fixed complementary gap of $`Q_0`$, taking $`\|D_s\|`$ sufficiently small and completing a square costs at most $`C\|D_s\|^2`$ on $`P_s`$. Choose $`K_0`$ sufficiently small first, then $`\tau`$ small compared with the concentration margin and the fixed far gap, then $`\delta`$ with $`\sqrt\delta\ll\tau`$, and finally $`\eta`$ small. The result is

```math
\begin{aligned}
&\sin A\, I-s\operatorname{Im}Q\succeq c'(K+\tau E)I,\\
&s=\pm1 .
\end{aligned}
```

The same inequality with reduced constant holds for the actual circuit because all telescoping errors have been allowed for. The relative unitary stays within distance less than one of identity by the norm bounds, so every angle is in $`(-\pi/2,\pi/2)`$. The two inequalities imply the desired chord error $`2\sin(A/2)`$ on all data and borrowed inputs.

## Variable geometric cutoff

The same proof works with any $`0\lt \lambda\le1`$ and a reset coordinate alone, $`s_i=(d_i-l)/w`$. Keep the quadrature for $`\lambda^2\le d\le1`$ by using the frequency interval $`[a,b/\lambda^2]`$. The bin count and phase count are both $`O(1+\log(1/\lambda))`$. The absolute sine envelope holds on the entire interval, including below cutoff. The lower bound on the compressed gain loses only $`C\tau\lambda`$ because the pairs with gap less than $`\lambda^2`$ carry at most $`\lambda`$ in the square-root sum. We still have $`w\le C\delta(K+\lambda)`$ but no longer assume $`E\ge c\lambda`$. The same product and drift estimates with $`K+E+\lambda`$ in place of $`K+E`$ in the width estimate yield

```math
\begin{aligned}
&\sin A\,I-s\operatorname{Im}Q\\
&\quad\succeq\big[c^\prime(K+\tau E)-C(\tau+\sqrt\delta)\lambda\big]I.
\end{aligned}
```

## Uniform slack above the threshold

Let $`q_{\rm unif}(\nu)`$ be the least cap that works at error $`\epsilon_*+\nu`$ for every depth and every signed old tree, with zero initialized helpers. The circuit can depend on the known tree. Here we omit the second comparison.

The variable-cutoff estimate including substitutions gives both sine bounds with deficit at most $`B_\beta\lambda`$. The relative unitary stays within distance one of identity, so every absolute eigenangle is at most $`\pi/3`$. Sine has derivative at least $`1/2`$ there and chord distance is 1-Lipschitz in angle. Thus the operator error is at most $`\epsilon_*+2 B_\beta\lambda`$. Choose $`\lambda=\nu/(2+2B_\beta)`$.

All word lengths per group and all accuracy choices prior to the cutoff depend only on $`\beta`$. The number of nonempty high bins is at most $`n`$ regardless of $`\nu`$. Each common-anchor word uses $`O_\beta(n+1)`$ data labels, reusable between groups, and the rank-one phases run in sequence without extra copies. Hence the [small-depth exception](#total-cost-and-scope) is independent of $`\nu`$. Including the [uniform lower bound](endpoint.md#a-uniform-tolerance-above-the-threshold) with zero initialized helpers gives

```math
q_{\rm unif}(\nu)=\Theta_\beta(\ln(1/\nu))
\quad(\nu\downarrow0).
```

## Closing the gap left by the cutoff

Take $`\lambda=L^{-4}`$. The last comparison acts on the **entire high path** $`H`$ after all groups and the reset comparison. It does not need to know whether there is a dominant bin.

### Keep the complementary gap

Write $`U`$ for the true product in old coordinates and $`V_{\rm cut}`$ for the circuit up to this point. In concentration multiply both on the right by the inverse of the ideal preceding product $`V_-`$, denoting the results by hats. As above $`Q=\widehat V_{\rm cut}^\dagger\widehat U`$ and $`P_s`$ includes the identity on every borrowed register. Write $`\Xi=K+E+\lambda`$. We use

```math
\begin{aligned}
&\sin A\,I-s\operatorname{Im} Q\\
&\quad\succeq[c(K+E)-C\lambda]I+c_0(I-P_s),
\end{aligned}
```

```math
\begin{aligned}
&\|\widehat V_{\rm cut}p_s-b_s\|\\
&\quad+\|\widehat U p_s-e^{\mathrm i sA}b_s\|
\le C\sqrt\Xi .
\end{aligned}
```

For the first estimate reserve half the fixed complementary gap in the [square completion](#combining-the-estimates). This changes only its constant cost on $`P_s`$. The fixed echo strength is absorbed into $`c`$. The second estimate follows from the common-anchor actions, bin drift $`O(\sqrt w)`$ with $`w\le C\delta(K+\lambda)`$, outside motions $`O(\sqrt{1-m})`$, echo $`O(\sqrt{E+K})`$ and joint substitutions $`O(K)`$. Both estimates include the separate spectator.

### Add the correction on the left

Use the [prefix comparison](endpoint-prefix.md) with $`t=1/(M_\beta L)`$, first with ideal query rotations. Its real skew $`G`$ is bounded everywhere, and in concentration there is a scalar $`.3/L\le\sigma\le C`$ such that

```math
\begin{aligned}
&\|G\|\le C(\sigma+\sqrt K),\\
&s\,b_s^\dagger\mathrm iG b_s\succeq(c\sigma^2-CK)I .
\end{aligned}
```

The [four rotations](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) give $`I-tG+O(t^2\|G\|^2)`$ on the full space. Taking the adjoint changes the sign. The change of $`Q`$ is therefore

```math
t\widehat V_{\rm cut}^\dagger G\widehat U
+O\big(t^2(\sigma^2+K)\big).
```

On compressing the change of $`s\operatorname{Im} Q`$ to $`P_s`$, the leading term is

```math
\begin{aligned}
&st\operatorname{Im}(e^{\mathrm i s A}b_s^\dagger G b_s)\\
&\qquad=-st\cos A\, b_s^\dagger\mathrm iG b_s .
\end{aligned}
```

Replacing both endpoint actions costs $`Ct\sqrt\Xi(\sigma+\sqrt K)`$. Absorb $`\sigma\sqrt\Xi`$ into a small fraction of the $`\sigma^2`$ gain plus a constant times $`\Xi`$. Together the compression is at most

```math
\big[-ct\sigma^2+Ct\Xi+Ct^2(\sigma^2+K)\big]I .
```

The full change has norm at most $`Ct(\sigma+\sqrt K)`$. For large $`L`$ this spends at most a quarter of $`c_0`$ on the complement. Completing a square against another quarter costs $`Ct^2(\sigma^2+K)`$ on $`P_s`$. The remaining half covers the new $`ct\sigma^2`$ margin on the complement. Since $`t\to0`$, both new signed gaps are at least

```math
\big[c(K+E+t\sigma^2)-C\lambda\big]I .
```

For the [physical substitution](endpoint-prefix.md#four-rotations-and-all-inactive-inputs) choose a fixed accuracy last. The total cost in joint norm is at most $`\eta m_H(1-m_H)`$, with $`m_H=\|\rho_H\|^2\ge m`$. This spends at most $`\eta K`$ in concentration. Away from concentration the ideal correction costs $`O(t)`$ and the fixed substitution error can be made smaller than half the existing fixed gap. The physical circuit need not fix the root exactly.

### Convert the margin to error

We have $`t\sigma^2\ge .09/(M_\beta L^3)`$, which dominates the $`O(L^{-4})`$ cutoff loss. The relative angles stay in $`(-\pi/2,\pi/2)`$ by the original distance bound and the small perturbations. The two signed inequalities now put every absolute angle below $`A`$ by at least $`c_\beta/L^3`$, since sine is 1-Lipschitz. Chord distance has derivative at least $`\cos(A/2)`$ on $`[0,A]`$. This gives joint error at most $`\epsilon_*-c'_\beta/L^3`$ for all sufficiently large $`n`$, including the region with fixed slack.

<a id="total-cost-and-the-open-factor"></a>

## Total cost and scope

The geometric groups and sine quadrature take $`O_\beta(1+\ln(1/\lambda))=O_\beta(\ln L)`$ calls. The prefix comparison adds $`O_\beta(1)`$ calls once. The [two-input lower bound](endpoint.md) applies also to every stricter tolerance. This proves the claimed order at equality and throughout the stated shrinking interval below it.

All labels, tags, words and times are fixed before the reflection is supplied. At the finitely many smaller depths without room for copies, use the [four conjugates](initialization.md#four-conjugates-per-group) to simulate each individual update exponential to error $`\epsilon_*/(2(2^n-1))`$. A fixed product formula suffices on this finite set. This also covers the small depths of the zero-tree result.

**Open questions.** The best leading constant and the largest improvement at zero initialization with this call order are unknown. The [improvement bounds](endpoint-margin.md) narrow the margin to between $`\Omega_\beta((\ln L)^{21/5}\ln\ln L/L^3)`$ and $`O_\beta((\ln L)/L^2)`$. With a [sufficiently large fixed call cap](endpoint-helpers.md), the minimum initialization at equality is known up to an additive constant.
