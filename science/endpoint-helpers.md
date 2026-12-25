# Minimum initialization at the live threshold

[Sharp threshold](threshold.md) · [Full tradeoff](endpoint-tradeoff.md) · [Necessary resources](endpoint.md) · [Zero initialized helpers](endpoint-rate.md) · [Feature and return checks](../verification/verify_endpoint_features.py) · [Drift checks](../verification/verify_endpoint_drift.py)

**Theorem.** Fix $`0\lt \beta\le1/8`$ in the [real live update](threshold.md#the-sharp-infimum). Let $`a_q(n)`$ be the least number of initialized helper qubits beyond the input needed to reach joint error at most $`\epsilon_*(\beta)`$ on every signed tree of depth $`n`$, with at most $`q`$ objective calls. Allow arbitrary known gates and finite borrowed space. A circuit can depend on the tree and must work for every real reflection. Set $`a_q(n)=+\infty`$ if the cap is infeasible.

There is a constant $`Q_\beta`$ such that for each fixed $`q\ge Q_\beta`$,

```math
a_q(n)=\log_2\log_2\log_2 n+O_{\beta,q}(1).
```

Equivalently the initialized dimension is of order $`\log\log n`$. The same asymptotic minimum holds at error $`\epsilon_*-c_\beta/L^3`$ for some $`c_\beta\gt 0`$, where $`L=\lceil\log_2(n+2)\rceil`$ is sufficiently large.

**Necessity.** The [two-input lower bound](endpoint.md) gives

```math
\begin{aligned}
\liminf_{n\to\infty}\frac{q(n)2^{a(n)}}{\log_2\log_2 n}
&\ge\frac{\ln 2}{\theta_\beta},\\
\theta_\beta&=\pi\tan(\pi\beta^2/8).
\end{aligned}
```

Taking logarithms gives the lower bound for every fixed positive cap, with additive term at least $`\log_2((\ln 2)/(q\theta_\beta))-o(1)`$. Extend any feasible subsequence at missing depths using the [zero-initialization circuit](endpoint-rate.md) with its own call budget. A stricter tolerance preserves necessity.

**How to reach this dimension.** The [multiscale circuit](endpoint-upper.md) uses polynomially many initialized basis states in $`L`$. Here we use $`O_\beta(\ln L)`$ states. Start with one chain on a short interval of incoming probabilities near one. Its common anchor is the root. Rotate it by an average of known generators weighted by the unknown response. The rotation tracks the anchor of any bin carrying almost all the mass.

A [signed square-root comparison](#a-comparison-without-a-frequency-register) pays for the remaining drift. A scalar cancellation makes the number of features independent of the marker spacing. A [prefix comparison](endpoint-prefix.md) covers even zero spacing. The [circuit](#fit-the-construction-in-one-large-label-register) needs only one initialized label register growing with depth. Two concentration cases are necessary because a group outside the initial path can still have mass close to one.

## Inputs from the chain proof

In the [ordinary real model](model.md#the-update), $`W`$ is the known old frame, $`x`$ the root input, $`e_i`$ the fresh marker of split $`i`$ and $`O`$ the unknown real reflection. The response is $`\rho_i=e_i^{\mathsf T} W^{\mathsf T} OW x`$. Here the markers are input labels. The angle change at split $`i`$ is $`-\beta`$ times $`\rho_i`$ times the signed incoming amplitude. Each controlled, ordinary or inverse use costs one call. For inclusion $`J`$ with the specified zeros, test $`\|C_OJ-J(W'_O\otimes I)\|_{\mathrm{op}}`$ uniformly in $`O`$. This includes leakage, phase and coherent return of arbitrary borrowed work. There are no measurements or resets.

### Threshold and old coordinates

Put $`h_0=\beta^2/4`$. Let $`z\gt 0`$ solve the [threshold equation](threshold.md) with maximizing $`b_*`$,

```math
\max_{0\le b\le\sqrt{h_0}}\left(\frac{h_0-b^2}{z}
+\arctan\frac{\tan^2 b}{z}\right)=\frac{\pi}{2}+\arctan z .
```

Set $`A=2\arctan z`$, $`\epsilon_*=2\sin(A/2)`$ and $`x_*=b_*^2/h_0`$. Use old coordinates so the target is $`W^{\mathsf T} W'_O`$. Write $`v_i=W^{\mathsf T}\Pi_iWx`$ for the pulled-back projection onto the leaves below split $`i`$, $`p_i=\|v_i\|^2`$, and $`a_i=v_i/\sqrt{p_i}`$ when $`p_i\gt 0`$. The exact ordered generators are $`\beta\rho_i v_i\wedge e_i`$, with $`u\wedge v=uv^{\mathsf T}-vu^{\mathsf T}`$. Markers are untouched before their own splits. Later operations multiply on the left.

### One common anchor

For a fixed unit anchor $`a`$ orthogonal to all its markers and real weights $`u_i`$, let $`T`$ be the ordered product with generators $`\beta u_i a\wedge e_i`$. Set $`x_i=u_i^2`$, $`m=\sum x_i\le1`$ and

```math
K=1-m+(x_{\max}-x_*)^2+\sum{}' x_i^2 ,
```

omitting one maximum. Use the [common-anchor circuit](endpoint-chain.md) with fixed accuracy $`\eta`$. Away from small $`K`$ its ideal version is a real data operation $`V_f`$ supported on the anchor and markers with

```math
\begin{aligned}
\operatorname{ang}(V_f^\dagger T)&\le A m^{3/4}-c K\,\mathbf{1}_{m\ge.9},\\
\|V_f-T\|&\le C m .
\end{aligned}
```

Here $`\operatorname{ang}`$ is maximum absolute principal eigenangle. For small $`K`$, the joined ideal circuit $`B_0`$ including its separate spectator obeys, for $`s=\pm1`$,

```math
\begin{aligned}
\sin A\, I-s\operatorname{Im}(B_0^\dagger T)&\succeq c(KI+I-P_s),\\
\operatorname{Im} Q&=(Q-Q^\dagger)/(2\mathrm{i}).
\end{aligned} \tag{1}
```

The [critical vectors](#critical-directions) use $`a`$ in place of $`x`$ for a general group. They satisfy $`B_0 p_s=b_s+O(\sqrt K)`$ and $`T p_s=e^{\mathrm{i} sA}b_s+O(K)`$. By the [concentration argument](endpoint-rate.md#separate-the-concentrated-case), choose the switch to $`V_f`$ within this neighborhood. Physical errors are bounded by $`\eta mK`$ when retaining the spectator and $`C\eta m`$ elsewhere. All constants $`c,C`$ may depend on $`\beta`$ and fixed chain choices. We keep them independent of depth and the bin widths.

The spectator is a unitary on additional data labels disjoint from this group's support. Its distance from identity is at most $`\eta m\sqrt K`$. Keeping it leaves the critical vectors unchanged and preserves a uniform complementary gap for small $`\eta`$. When estimating the other groups, drop it at cost $`O(\eta m)`$. The decision to keep or drop it is only an error estimate. The same circuit runs for every response. In what follows $`c,C`$ may change between estimates.

## One chain and a small set of possible anchors

Fix small constants $`0\lt D\lt 1/4`$ and $`0\lt \delta\lt 1/4`$ to be chosen later. Use the initial path

```math
H=\{i:p_i\gt 1/(1+D)\},\qquad d_i=1/p_i-1\in[0,D).
```

Process it before all remaining splits. The path is unique since two disjoint subtrees cannot each have probability above one half. Here $`d_i`$ is nondecreasing. Signed splits are allowed. By the [nested path identity](endpoint-rate.md#drift-inside-the-dominant-bin),

```math
\begin{aligned}
a_i&=\sqrt{p_i}\left(x+\sum_{j\lt i}q_j e_j\right),\\
q_j^2&=d_{j+1}-d_j,\qquad x^{\mathsf T} a_i=\sqrt{p_i}.
\end{aligned}
```

Use $`u_i=\sqrt{p_i}\rho_i`$ on $`H`$ with the *single* root anchor $`x`$ for $`T`$. Denote the actual path product with anchors $`a_i`$ by $`U_H`$. The loss of mass satisfies

```math
\sum_{i\in H}x_i d_i+\sum_{i\notin H}\rho_i^2\le1-m\le K. \tag{2}
```

Variable weights are allowed in the [column construction](endpoint-words.md#internal-sums-as-compressed-columns). Attach $`\sqrt{p_i}`$ to a marker endpoint and $`p_i`$ to an internal sum. For the unweighted path mass $`m'=\sum_H\rho_i^2`$, $`m\le m'\le(1+D)m`$, so the basic rotation error $`\eta m'(1-m')`$ is at most $`2\eta m(1-m)`$. In detail, apply the restricted response rotation for the unweighted list, then a known controlled attenuation on the selected output labels. This produces $`u_i/2`$ on success.

For known contractions $`T_i`$ on the borrowed space, let the tagged and untagged unitaries have columns at label $`r`$ given by

```math
\begin{aligned}
Y_T |r\rangle&=\tfrac12\sum_i |e_i\rangle u_i T_i+Z_T,\\
Y_I |r\rangle&=\tfrac12\sum_i |e_i\rangle u_i I+Z_I .
\end{aligned}
```

Route all other outputs, including residual root, rejected attenuation and rejected tag, into disjoint inactive sectors for $`Z_T,Z_I`$. Known permutations of $`O(n+1)`$ data labels suffice. Thus $`\langle r|Y_I^\dagger Y_T|r\rangle=\sum_i x_i T_i/4`$ on every borrowed input. Sharing the rejected attenuation sector would add $`\sum_i(1-p_i)\rho_i^2 I/4`$. These columns occur inside conjugations. No data label needs initialization. The same weighting works for the [prefix correction](endpoint-prefix.md) on all of $`H`$.

### Critical directions

In the small-$`K`$ region write

```math
\begin{aligned}
r_i&=\tan(\beta u_i/2)/\sqrt z,\qquad \alpha_i=\arctan r_i^2,\\
\Phi&=\sum_j\alpha_j,\qquad \phi_i=\sum_j\operatorname{sgn}(i-j)\alpha_j,\\
y_i&=r_i\cos\alpha_i\,e^{\mathrm{i}\phi_i}.
\end{aligned}
```

Embed $`y`$ on the markers. Put $`d_*=\sqrt z\sin\Phi`$, $`N_0^2=\|y\|^2+d_*^2\asymp_\beta1`$ and

```math
\begin{aligned}
p_+&=(-d_*x+y)/N_0,\qquad b_+=(d_*x+y)/N_0,\\
p_-&=\overline{p_+},\qquad b_-=\overline{b_+},\\
P_s&=p_s p_s^\dagger\otimes I.
\end{aligned}
```

Vectors in compressions carry the identity on all borrowed inputs. The [chain estimates](endpoint-chain.md) give $`1.56\lt \Phi\lt 1.575`$, $`x_i\lt .005`$, $`.95x_i\le\alpha_i/\Phi\le1.05x_i`$ and $`m\gt .999`$ after fixing a sufficiently small neighborhood.

### Geometric bins

Set $`\lambda=L^{-4}`$. Start at $`\ell_0=0`$ and use bins $`[\ell_h,\ell_h+w_h)`$ with $`w_h=\delta(\ell_h+\lambda)`$ and $`\ell_{h+1}=\ell_h+w_h`$. Stop upon reaching $`D`$. There are $`B=O_{\beta}(1+\ln L)`$ bins since $`\ell_h+\lambda=\lambda(1+\delta)^h`$. Write $`R_h=\sum_{i\in h}x_i`$, $`s_i=(d_i-\ell_h)/w_h`$ and $`a_h^*=\sqrt{\ell_h/D}`$. The star distinguishes this scalar from an anchor. We have $`\sum_h a_h^*\le C_\delta`$ since $`\ell_h/\ell_{h+1}\le1/(1+\delta)`$ and the last left endpoint is below $`D`$. Empty bins contribute zero. No heaviest bin is selected by the circuit.

## A comparison without a frequency register

**Lemma.** On $`[0,1]`$ there is a real antisymmetric kernel $`k(s,t)`$, a fixed finite sum of products of bounded functions of the separate arguments, with

```math
\left|k(s,t)-\operatorname{sgn}(t-s)\sqrt{|t-s|}\right|
\le .01\sqrt{|t-s|}. \tag{3}
```

Both the rank and the bounds on the factors are independent of the smallest positive spacing. We only use known feature values at the finitely many $`s_i`$.

### A convergent scalar quadrature

Let $`I=\int_0^\infty u^{-3/2}\sin u\,du\gt 0`$, positive by pairing half periods. At $`d=0`$ the identity is trivial. For $`0\lt d\le1`$, substitute $`u=\omega d`$ to express $`\sqrt d`$ as the same integral with $`\sin(\omega d)`$ and normalization $`I^{-1}`$. Omit $`0\lt \omega\lt a`$, at cost at most $`2\sqrt a\,d/I`$. Take $`\omega_j=a r^j`$, $`j\ge0`$, $`r=1+h\gt 1`$ and

```math
c_j=I^{-1}\int_{\omega_j}^{\omega_{j+1}}\omega^{-3/2}\,d\omega
=c_0 r^{-j/2}.
```

Sampling at left endpoints costs at most $`I^{-1}\int_0^\infty\omega^{-3/2}\min(2,h\omega d)\,d\omega=O(\sqrt{hd})`$. Choose $`a,h`$ fixed and small so the combined error is below $`.004\sqrt d`$. Also

```math
\sum_j c_j\min(2,\omega_j d)\le C\sqrt d
```

by the same integral with $`h=1`$. Negative differences use oddness.

### Cancel interactions of separated frequencies

Write $`[u,v]`$ for the two-dimensional determinant and
$`X_j(t)=\sqrt{c_j}(\cos(\omega_j t),\sin(\omega_j t))`$. Fix an integer $`M`$. In each residue class $`b`$ modulo $`M`$ sum $`Y_b=\sum_{j\equiv b} X_j`$ and set

```math
\begin{aligned}
Z(t)&=-\sum_{\substack{j\lt l\\ j\equiv l\pmod M}}[X_j(t),X_l(t)],\\
k(s,t)&=\sum_{b=0}^{M-1}[Y_b(s),Y_b(t)]+Z(t)-Z(s).
\end{aligned}
```

All sums converge absolutely and uniformly since $`\sum_j\sqrt{c_j}\lt \infty`$. The diagonal terms give exactly $`\sum_j c_j\sin(\omega_j(t-s))`$. For each $`j\lt l`$ in the same class, the cross terms and their two scalar corrections add up to

```math
[X_j(s)-X_j(t),\,X_l(s)+X_l(t)] .
```

Only the lower frequency needs a difference estimate. With $`d=|t-s|`$, the sum of absolute errors is bounded by

```math
2\sum_j c_j\min(2,\omega_j d)\sum_{b\ge1}r^{-bM/4}
\le 2C\sqrt d\,\frac{r^{-M/4}}{1-r^{-M/4}} .
```

Choose $`M`$ large enough for $`.005\sqrt d`$. This proves (3) with at most $`2M+2`$ separable terms. For a finite list set $`S=\sum_j\sqrt{c_j}`$ and $`T_N=\sum_{j\gt N}\sqrt{c_j}`$. Truncating both series at $`N`$ changes the kernel by at most $`4 S T_N`$ by bilinearity. Make this at most $`.001`$ times the smallest nonzero square-root spacing if one exists. Equal arguments give zero identically. No oracle is needed to set the features.

## Why the correction works on both signs

For distinct bins define $`d_{hk}^*=a_{\max(h,k)}^*`$, and put $`d_{hh}^*=0`$. This is an ultrametric on bins. Write

```math
\begin{aligned}
E_{\mathrm c}&=\sum_{h\lt k}R_h R_k d_{hk}^*,\\
E_h&=\sum_{\substack{i,j\in h\\i\lt j}}x_i x_j\sqrt{s_j-s_i},\\
E_{\mathrm{loc}}&=\sum_h R_h^2 E_h,\qquad E=E_{\mathrm c}+E_{\mathrm{loc}}.
\end{aligned}
```

Define the real skew $`F`$ on high markers, zero elsewhere, by the following entries for $`i\lt j`$ with $`i\in h,\ j\in k`$.

```math
F_{ij}=-u_i u_j
\begin{cases}
d_{hk}^*, &h\ne k,\\
R_h\, k(s_i,s_j), &h=k .
\end{cases} \tag{4}
```

Here $`k(s,t)`$ is the kernel in (3). Entrywise squaring gives $`\|F\|\le\|F\|_{\mathrm F}\le C\sqrt E`$ and also $`\|F\|\le C m`$ everywhere. We claim for small $`K`$ that

```math
s\, b_s^\dagger\mathrm{i} F b_s\ge cE,\qquad s=\pm1 . \tag{5}
```

For the plus sign the scalar is $`2/N_0^2`$ times a sum over $`i\lt j`$ of $`g_i g_j\sin(\phi_j-\phi_i)`$ times the nonnegative comparison weight in (4), where
$`g_i=u_i r_i\cos\alpha_i=(\beta/(2\sqrt z))x_i(1\pm .02)`$. The minus sign follows by conjugation.

### Cross-bin pairs and a bin of mass above .99

Let $`q_i'=(\phi_i+\Phi)/(2\Phi)`$ be the centers of adjacent cells partitioning $`[0,1]`$, of lengths $`\alpha_i/\Phi`$. For center distances in $`[.08,.9]`$ the sine is at least $`.24`$ and elsewhere at least $`-.009`$. For any two centers there is mass at least $`.35`$ of positions in $`[.1,.9]`$ at distance at least $`.08`$ from both. Indeed the retained intervals have length at least $`.48`$. Lose at most $`.01`$ at each of at most six endpoints and divide by $`1.05`$. Within a bin of mass above $`.99`$ we retain at least $`.34`$.

For any nonnegative symmetric distance satisfying the triangle inequality, sum that inequality through these intermediate positions with weights $`x_i x_j x_k`$. At least $`.34/2`$ of the pair sum comes from the good distances in center coordinates. Apply this to $`d_{hk}^*`$ globally and to $`\sqrt{|s_i-s_j|}`$ within the large bin. Even with the two $`.02`$ tolerances and (3), the positive part dominates with a fixed margin. After removing the common normalization, one lower bound on the ratio to the distance sum is

```math
.17\cdot .24\cdot .98^2\cdot .99-.009\cdot1.02^2\cdot1.01\gt .029 .
```

### A small bin needs a mass factor

If $`R_h\le .99`$, then $`\sum_{i\in h}\alpha_i\le 1.575-.95(1.56)(.009)\lt \pi/2`$. Thus on this bin the sine is at least $`c[(x_i+x_j)/2+\sum_{i\lt l\lt j}x_l]`$ by the phase formula and monotonicity of $`\sin t/t`$ on $`(0,\pi)`$. Multiplying the bracket by the pair weights of $`E_h`$ and summing gives at least $`R_h E_h/3`$. For three distinct indices the outer distance dominates the mean of all three distances, and for repeated indices the coefficient is $`1/2`$. The extra $`R_h`$ in (4) now gives (5) and keeps the squared norm at the same scale.

## Move the common anchor without measuring the bin

Let $`M_h`$ generate the shortest real rotation of the root $`x`$ to $`a_{t_h}`$ for the first marker $`t_h`$ in bin $`h`$, supported on their plane. Take zero for an empty bin or equal anchors. Put

```math
\overline M=\sum_h R_h M_h,\qquad \Omega=\exp \overline M.
```

More explicitly, if $`a_{t_h}=x\cos\theta_h+v_h\sin\theta_h`$ with $`v_h`$ unit and perpendicular to $`x`$, then $`M_h=\theta_h v_h\wedge x`$. The vector $`v_h`$ uses only markers before bin $`h`$. This support is important when a small earlier response causes a tilt at a later marker.

The angle $`\arctan\sqrt{d_{t_h}}`$ is at most $`\sqrt{d_{t_h}}`$. Thus $`\|\overline M\|\le m\sqrt D`$ and $`\|\overline M\|^2\le\sum x_i d_i\le K`$. The first bin contains the root split, so $`M_0=0`$. For $`h\ge1`$, $`w_h=\delta\ell_h+\delta\lambda\le(1+\delta)\ell_h`$, hence $`\|M_h\|\le2\sqrt D\,a_h^*`$.

### The drift bound

For small $`K`$ set $`D_U=\Omega^{\mathsf T} U_H\Omega-T`$. We will prove

```math
\|D_U\|^2+\max_s\|b_s^\dagger D_U p_s\|
\le C(\sqrt\delta+\sqrt D)(K+E+\lambda). \tag{6}
```

All constants here can be taken independent of $`D,\delta`$. If a bin $`h`$ has $`R_h\gt .99`$, use $`\Omega_*=\exp M_h`$ temporarily, otherwise use $`I`$. Let $`\mathcal J`$ be all markers outside this bin, or the entire path if there is no such bin. Write $`\ell_*=\ell_h`$ or zero respectively. We have

```math
\begin{aligned}
\ell_*&\le 2K,\\
\sum_{i\in\mathcal J} x_i(\sqrt{d_i}+\sqrt{\ell_*})&\le C\sqrt D\,E_{\mathrm c},\\
\|\Omega-\Omega_*\|&\le C\sqrt D\,(E_{\mathrm c}+K).
\end{aligned} \tag{7}
```

Indeed in the first case pair every outside bin with $`h`$. For $`k\ge1`$, $`d_i\le3\ell_k`$ in bin $`k`$, and in bin zero $`d_i\le\ell_1`$ when a second bin exists. In the second case every nonempty bin has outside mass at least $`.009`$, so pair with all other bins. For the rotation difference use the same estimates on $`M_k`$, and charge $`1-m`$ times $`M_h`$ to $`K`$ when needed. The exponential is 1-Lipschitz on real skews by integration.

### Inside the large bin

The inverse rotation brings the first anchor to $`x`$. It fixes every marker from $`t_h`$ onward, so in the pulled-back target the anchor becomes

```math
\Omega_*^{\mathsf T} a_i=\sqrt{p_i/p_{t_h}}\,x+
\sqrt{p_i}\sum_{t_h\le j\lt i}q_j e_j .
```

The coefficient of $`x`$ differs from one by $`O(w_h)`$. The [within-bin drift estimate](endpoint-rate.md) thus gives norm $`O(\sqrt{w_h})`$ and projected error $`O(w_h+\sqrt{w_h E_h})`$ against $`b_s,p_s`$ with common-chain factors on either side. We give details below. Since $`w_h\le C\delta(K+\lambda)`$ and $`E_h\le .99^{-2}E_{\mathrm{loc}}`$, both the squared norm and the projected cost fit (6).

## Control the drift on the critical vectors

### Two product estimates

Compare a product on any interval with fresh markers and unit anchors $`c_i`$ to its root version with the same $`u_i`$. If $`X=\sum x_i\|c_i-x\|^2`$, every prefix differs by at most $`C\sqrt X`$. Indeed scale the angles from zero to one. The body derivative of a prefix is the sum of the original skews conjugated by preceding prefixes. Each preceding prefix fixes its next marker, so the norm difference of body derivatives is at most $`2\beta(\sqrt X+e(s))`$ for the maximum prefix difference $`e(s)`$ at scale $`s`$. This uses the Frobenius norm on the one-sided rows before antisymmetrizing. Integrate the relative product and apply Grönwall. The same argument against identity gives distance $`O(\sqrt{\sum x_i})`$.

For the critical compression telescope with true prefixes and common suffixes. Both test vectors at position $`i`$ have marker component $`O(|u_i|)`$ because all factors before it fix $`e_i`$ and the common factors after it also fix $`e_i`$. The single-factor difference is

```math
\sin(\beta u_i)(c_i-x)\wedge e_i+
(\cos(\beta u_i)-1)(c_i c_i^{\mathsf T}-xx^{\mathsf T}).
```

Thus the absolute sum is at most $`C\sum x_i\|c_i-x\|`$. These arguments allow common subproducts on either end. The critical vectors after arbitrary partial common products still have each marker coordinate $`O(|u_j|)`$, since each marker is used once.

### The large bin requires a sharper projection

There $`X=O(w_h)`$. In the telescoping sine terms replace the true prefix on the non-marker side by the common prefix. This costs $`C\sum x_i\sqrt{w_h}\sqrt{w_h}=O(w_h)`$, and the fresh coordinate is unchanged. For the cosine terms test the difference $`c_i-x`$ in one slot, making the same replacement at the same cost. The pulled-back anchor formula now bounds the sum by

```math
Cw_h+C\sum_{i\in h}x_i\sum_{t_h\le j\lt i}|q_j u_j|.
```

Since $`q_j^2=d_{j+1}-d_j`$, integrating $`\sqrt{w_h/t}`$ over successive distances gives $`\sum_{j\lt i,\ j\in h}q_j^2/\sqrt{s_i-s_j}\le2w_h`$, omitting zero gaps. Two applications of Cauchy–Schwarz give the claimed $`C\sqrt{w_h E_h}`$ bound on the double sum.

### The intervals outside that bin

For either outside interval of mass $`r`$ (the whole list if no bin has mass above $`.99`$), put $`X'=\sum x_i d_i`$ there. Before conjugation its error has norm $`O(\sqrt{X'})`$ and compression $`O(\sqrt D\,E_{\mathrm c})`$ by (7). Conjugating that error costs $`O(\sqrt{\ell_*X'})`$. Conjugating the common product costs $`O(\sqrt{\ell_*r})`$ in norm. Its linear commutator with $`M_h`$ has compression $`O(r\sqrt{\ell_*})`$ by differentiating each factor. In the sine term $`M_h e_i`$ is parallel to $`x`$, leaving only $`(M_h x)\wedge e_i`$ up to sign. Cosine terms cost $`O(x_i\sqrt{\ell_*})`$. The second-order remainder is $`O(\ell_*\sqrt r)`$ by subtracting identity first. Use zero commutator when $`\Omega_*=I`$.

By (7), $`X'+r\ell_*\le CDE_{\mathrm c}`$ and $`\ell_*\le2K`$. Thus $`\sqrt{\ell_*X'}+\ell_*\sqrt r\le C\sqrt D(K+E_{\mathrm c})`$. Products of two or more interval errors cost at most a constant times the sum of their squared norms. Returning to $`\Omega`$ by (7) proves (6).

## Use fixed resolution off the initial path

After $`H`$ use the [positive-label grouping](initialization.md#group-markers-with-similar-incoming-vectors) with a fixed width $`w_0\in(w/2,w)`$ for small $`w`$. Label by $`\lfloor p_i/w_0\rfloor`$ and merge adjacent equal positive labels. Each positive component is a chain. Discard zero labels. Use its first incoming vector throughout each retained group, so the weights are $`u_i=\sqrt{p_{\mathrm{top}}}\rho_i`$. The roots of the remaining subtrees are disjoint, so their labels sum to at most $`1/w_0`$. A subtree of positive label $`l`$ gives at most $`2l-1`$ groups. Thus there are $`O(1/w)`$ outside groups. Round only the outside groups this way. The probability at the outside group tops is at most $`1/(1+D)`$. All group masses together sum to at most one.

### The candidate product

On $`H`$ the ideal operation is

```math
V_H=\Omega P\,e^{-\tau F} B_0 \Omega^{\mathsf T} . \tag{8}
```

In estimates use $`V_f`$ in place of $`B_0`$ away from small $`K`$. Here $`\tau\gt 0`$ is small and fixed. $`P`$ is the [four-rotation correction](endpoint-prefix.md) on $`H`$, with the weights $`u_i`$ on the initial path and root $`x`$. In particular for $`t=1/(M_\beta L)`$ with $`M_\beta`$ large and fixed,

```math
P=I-tG+O(t^2\|G\|^2),\qquad \|G\|\le C
```

and, in concentration, for some $`.3/L\le\sigma\le C`$,

```math
\begin{aligned}
\|G\|&\le C(\sigma+\sqrt K),\\
s\,b_s^\dagger\mathrm{i} G b_s&\succeq(c\sigma^2-CK)I .
\end{aligned} \tag{9}
```

In the linked proof evaluate both the column and its critical test on $`u`$ instead of $`\rho_H`$. In particular use its moment $`\widetilde b(u)`$ in both terms of the symmetric cancellation. Its comparison with the exact moment still costs $`O(\sqrt K)`$, by interpolation at $`0,x_*`$. No comparison of two different input lists is necessary. The term from moving the bin anchor vanishes because the anchor of $`T`$ is $`x`$. The physical substitution is at most $`\eta m'(1-m')`$. Neither the masses nor the maximizing index are supplied to the circuit. Both exponential corrections in (8) are ideal here. On the remaining groups apply the common-anchor circuits in path order respecting ancestry.

### A fixed gap away from concentration

Among the retained groups and $`H`$, choose a group of maximum mass for analysis. Call it concentrated if its $`K\le K_0`$ for a sufficiently small fixed $`K_0`$. Only one group can then be concentrated. Choose the common-anchor switch so the other groups use $`V_f`$. In the absence of concentration the [exterior-square bound](endpoint-rate.md#separate-the-concentrated-case) on the rounded relative angle gives at most

```math
A\sqrt{\sum_j m_j^{3/2}}\le A(\max_j m_j)^{1/4} .
```

For maximum mass at least $`.9`$, the strict saving of $`cK`$ on that group persists with a constant factor in the root sum of squares. Thus the gap is fixed. This bound uses the root version of $`H`$ and the fresh markers of the other groups. Replacing the targets costs $`O(\sqrt D+\sqrt w)`$ by the prefix argument. The corrections in (8) cost $`O(\sqrt D+\tau+t)`$, and fixed implementation errors can be chosen small. This covers the entire nonconcentrated region. All switches and comparisons of unknown masses in this argument describe estimates. The circuit itself uses neither a test of $`K`$ nor a measurement of any group mass.

## When another group carries the response

The second case is a concentrated group $`j`$ outside $`H`$. Here $`K_j\ge 1-m_j\ge D/(1+D)`$. In $`p_s,b_s`$ replace $`x`$ by the normalized first anchor $`a=v_{\mathrm{top}}/\sqrt{p_{\mathrm{top}}}`$ of this group. Keep the physical root $`x`$ in $`\Pi`$ below. A uniform $`O(\sqrt D)`$ rounding cost on $`H`$ would be too expensive. We isolate the first-order terms instead.

### A useful estimate on either outside list

Put $`R=1-m_j`$ and let $`\Pi`$ project onto the root and markers of the concentrated group. The total squared response on all other markers is at most $`R`$. First omit all three extra corrections $`\Omega,F,P`$ on $`H`$. Use $`U_\pm,V_\pm`$ for the true and ideal outside products, with $`+`$ after the concentrated group and $`-`$ before. Discarded markers are included on the true side. With $`b=\sqrt{D}+\sqrt w`$ set $`J_+=V_+^\dagger U_+-I`$ and $`J_-=U_-V_-^\dagger-I`$. Then

```math
\begin{aligned}
\|J_\pm\|&\le C(R+b\sqrt R),\\
\|\Pi J_\pm\Pi\|&\le C(R^{3/2}+bR).
\end{aligned} \tag{10}
```

To see this, each change to an **unnormalized** outside vector $`v_i`$, including discards, has norm at most $`Cb`$ before multiplying by $`\beta\rho_i`$. For $`H`$ this compares $`v_i`$ to $`\sqrt{p_i}x`$. The [outside prefix expansion](endpoint-rate.md#geometric-bins) yields the sum of generator differences plus $`O(bR)`$. Indeed all prefix motions are $`O(\sqrt R)`$, their differences $`O(b\sqrt R)`$, and subtracting the initial body derivatives costs $`O(bR)`$ in their difference by the fresh-row bound. Each leading difference has an outside marker and compresses to zero.

Each outside $`V_f`$ differs from its rounded target by $`O(m_l)`$. The real skew part of their relative difference has zero compression because its support uses just one anchor and outside markers. Its symmetric part is $`O(m_l^2)`$ by orthogonality. Moving all such differences through prefixes costs $`O(R^{3/2})`$, since $`\sum_{l\ne j}m_l\le R`$. This proves (10).

### Apply the two signed tests

After the common right change by $`V_-^\dagger`$ the relative unitary is $`B_0^\dagger(I+J_+)U_j(I+J_-)`$. Rounding $`U_j`$ itself costs $`C\sqrt w`$. For the remaining terms $`p_s,b_s`$ have norm $`O(\sqrt R)`$ off $`\Pi`$, since $`\|(I-\Pi)a\|^2\le 1-p_{\mathrm{top}}\le R`$. In particular

```math
|b_s^\dagger J_+ b_s|+|p_s^\dagger J_- p_s|\le C(R^{3/2}+bR)
```

by (10), using $`O(\sqrt R)`$ against the unrestricted norm in every term missing a projection. Use (10), the critical actions accompanying (1) and $`T^\dagger B_0p_s=e^{-\mathrm{i} s A}p_s+O(\sqrt{K_j})`$. Replacing the endpoint maps costs $`O(\sqrt{K_j}(R+b\sqrt R))`$. Thus the linear terms compressed to $`P_s`$ cost at most $`C(\sqrt{K_0}+b)K_j`$. Products and the square completion against (1) cost $`C(K_0+b^2)K_j`$.

The omitted corrections cost $`C((\tau+\sqrt D)m+t)`$, with $`m\le R`$ on $`H`$. We bound the [physical implementation errors below](#leakage-is-small-in-joint-norm). Choose $`K_0`$, then $`\tau,D`$ small, $`w`$ with $`\sqrt w\ll D`$, then take $`n`$ large. A fixed fraction of the $`K_j`$ margin remains. The outside case allows $`\tau`$ to be chosen before $`D`$, since the comparison costs $`O(\tau R)`$ and $`R\le K_j`$.

## Close the exact error bound on the initial path

Now $`H`$ is the concentrated group. Apply (10) to the later groups alone with $`b=\sqrt w`$ and $`R=1-m\le K`$. Both $`x`$ and the entire high path are in $`\Pi`$. The rotation $`\Omega`$ preserves $`\Pi`$. Conjugating the relative unitary to the common root coordinates gives

```math
\begin{aligned}
Q&=B_0^\dagger e^{\tau F}P^\dagger(I+J)(T+D_U),\\
J&=\Omega^{\mathsf T} J_+\Omega .
\end{aligned}
```

Write $`\gamma=\sqrt D+\sqrt\delta`$, $`\Xi=K+E+\lambda`$, and $`Q_0=B_0^\dagger T`$. By (6), (8)–(10),

```math
\begin{aligned}
\|Q-Q_0\|^2\le {}&C[\gamma\Xi+(K_0+w)K\\
&+\tau^2 E+t^2(\sigma^2+K)] .
\end{aligned} \tag{11}
```

The expression on the right bounds the sum of squared norms of all four factor changes. Thus it also bounds the quadratic and higher terms in the product, increasing $`C`$ if needed. In the compression to $`P_s`$, the linear drift and outside terms together cost at most

```math
C\big[\gamma\Xi+\sqrt K\sqrt{\gamma\Xi}+(\sqrt{K_0}+\sqrt w)K\big].
```

Indeed replace $`B_0p_s`$ by $`b_s`$, use (6), and use $`T p_s=e^{\mathrm{i} s A}b_s+O(K)`$ for $`J`$ with (10).

### Keep both gains

In $`s\operatorname{Im}(Q-Q_0)`$, replacing endpoints for the two remaining linear terms gives

```math
\begin{aligned}
&-s\cos A\, b_s^\dagger\mathrm{i}(\tau F+tG)b_s\\
&\qquad\preceq [-c\tau E-ct\sigma^2+CtK]I .
\end{aligned}
```

Indeed $`b_s^\dagger(\tau F+tG)b_s`$ is skew-Hermitian. Multiplication by $`e^{\mathrm{i} sA}`$ gives the displayed sign and factor $`\cos A`$ after taking the signed imaginary part. The replacement costs at most $`C\sqrt K(\tau\sqrt E+t(\sigma+\sqrt K))`$ by the critical actions. Each mixed term is at most a quarter of its corresponding gain plus $`C'(\tau+t)K`$. The drift cross term is bounded by $`C\sqrt\gamma\,\Xi`$.

### From the two signed tests to the full operator

In a gap $`gI+c_0(I-P_s)`$ a Hermitian change of norm $`e\lt c_0/4`$ costs at most $`4e^2/c_0`$ beyond its compressed cost on $`P_s`$, retaining a fixed gap on the complement. Indeed the cross term on components of lengths $`u,v`$ is at most $`2euv\le4e^2u^2/c_0+c_0v^2/4`$. Apply this to (1) using (11). Choose $`K_0`$ sufficiently small, then $`\tau`$ small compared with the fixed far gap and the $`K`$ margin, then $`D,\delta`$ small with $`\sqrt\gamma\ll\tau`$, then $`w`$ sufficiently small. For all large $`L`$, the ideal circuit has

```math
\begin{aligned}
&\sin A\,I-s\operatorname{Im} Q\\
&\qquad\succeq[c_1K+c_2\tau E+c_3t\sigma^2-C\lambda]I.
\end{aligned} \tag{12}
```

The positive constants can be fixed before the physical tolerances. The square completion holds uniformly on borrowed inputs because $`P_s`$ contains the full borrowed space. In particular the costs $`C\tau^2 E`$ and $`Ct^2(\sigma^2+K)`$ are absorbable. As $`t\sigma^2\ge .09/(M_\beta L^3)`$, it dominates $`\lambda=L^{-4}`$. The angles stay in $`(-\pi/2,\pi/2)`$ by the common-chain bound and the small perturbations. If the bracket in (12) is $`g\gt 0`$, each eigenangle has absolute value at most $`A-g`$ by the two signs and the 1-Lipschitz bound for sine. Thus the joint norm error is at most $`\epsilon_*-g\cos(A/2)`$ before implementation errors.

## Fit the construction in one large label register

A block of a unitary between initialized zeros encodes the desired matrix divided by a known constant. All projections below specify such blocks and are implemented coherently. Use a clean register of dimension $`O_\beta(B)`$ rounded up to a power of two, and a fixed number of extra flags. Here $`B`$ counts geometric bins. We detail where the data port is free.

### The comparison matrix

Write $`F_{ij}=u_i u_j\,\langle l_i,D_R r_j'\rangle`$ on $`H`$ with the following direct sum of features.

- For each bin $`h`$ take two coordinates. On a marker in bin $`k`$ put $`\sqrt{a_h^*}(\mathbf{1}_{k=h},\mathbf{1}_{k\lt h})`$ on the left and
$`\sqrt{a_h^*}(\mathbf{1}_{k\lt h},-\mathbf{1}_{k=h})`$ on the right. On these coordinates $`D_R`$ is identity. This gives the positive sign on the lower triangle. Each squared feature norm is at most $`\sum_h a_h^*=O_\delta(1)`$.
- In a separate summand use one copy per bin of the fixed features for $`-k(s_i,s_j)`$ from (3). A marker has nonzero entries only in its own copy. Here $`D_R`$ is diagonal, equal to $`R_h`$ on copy $`h`$. Each feature norm is bounded by a constant independent of depth.

The direct sum has dimension at most $`(2M+4)B`$. Normalize both feature maps by fixed constants. On input marker $`j`$ append its right feature with factor $`\sqrt{p_j}`$, rejecting all other labels outside $`H`$. Apply $`W^{\mathsf T} O W`$ to the data and select the root output. This gives the factor $`\rho_j`$ by symmetry, leaving just the feature and a blank port on success. Use the adjoint left operation for the output.

Between these operations, on a local copy, prepare $`W^{\mathsf T} O W x`$ on the free port. Multiply each marker component by $`p_i\mathbf{1}_{i\in h}`$ with zero elsewhere, using a known contraction controlled directly by marker and copy. Undo preparation and select the root. This inserts $`R_h`$ with two calls. Disable these calls on the cross-bin summand. No second copy of the bin index is stored. The scalar $`m`$ and all $`R_h`$ remain unknown to the circuit.

### The anchor rotation

The known span of $`x`$ and the first anchors has dimension at most $`B+1`$. Compress its projection into the same label register with a blank data port. Prepare the response on the port and condition the known contraction $`p_i M_{h(i)}`$ on marker $`i\in H`$, using zero elsewhere. Reverse the response and project onto the root. Expanding the compressed span gives $`\overline M`$, zero on its orthogonal complement. Again the current marker controls the matrix directly. The oracle is queried twice, independently of the bin count.

### Data labels and arbitrary borrowed inputs

The chain and prefix constructions use $`O_\beta(n+1)`$ data labels per group. The constants can depend on the chosen fixed accuracies. Labels can be reused because the resulting operations hold on the whole data and borrowed space. Even allocating separate copies for the fixed number of groups fits in $`2^n`$ at large depth. No borrowed register supplies a zero input.

## Return the label coherently and count the calls

### Products with one label

For $`X=-\tau F`$ use $`N=I+X`$. For $`X=\pm \overline M`$ use $`N=I+X+X^2/2`$. These are fixed sums of products of the preceding blocks. A constant-size selector with amplitudes proportional to square roots of the absolute coefficients, including block divisors, gives the sum after reversing the selector preparation. Put signs on the selected branches. Its total divisor is independent of $`n`$.

To compose two blocks use a fresh bit to record failure of the first zero test, and apply the second block only on success. The large label is then blank on the active branch and can be reused. All failed branches keep their states, with no reset. Use the same procedure for intermediate port tests and contraction flags. Each known contraction can be dilated using a flag and the same data and label spaces. The number of tests in a product is fixed. Their controls can be combined reversibly with constant additional flags. Consequently only *one initialized* register has dimension growing with $`B`$.

### Leakage is small in joint norm

Pad the divisor by a scalar contraction to $`\alpha=1/\sin(\pi/(2b))`$ with a sufficiently large fixed odd integer $`b\ge3`$. Apply the [two-reflection procedure](endpoint-upper.md#return-the-helpers). Write $`U`$ for the padded block unitary, $`J_0`$ for the clean inclusion and $`R=I-2J_0J_0^\dagger`$. Use

```math
(-U R U^\dagger R)^{(b-1)/2}U J_0,\qquad
J_0^\dagger U J_0=N/\alpha .
```

The minus sign fixes the phase. In each singular plane the initial angle from failure is $`\arcsin(s/\alpha)`$ for singular value $`s`$ of $`N`$. Each of $`(b-1)/2`$ reflection pairs adds twice this angle. Thus the clean amplitude in the polar direction is $`\sin(b\arcsin(s/\alpha))`$.

For $`.9\le s\le1.1`$ the angle differs from $`\pi/2`$ by at most $`2|s-1|`$ since $`\alpha\ge2`$ and $`b/\alpha\le\pi/2`$. Including all leakage, the squared distance to the ideal clean polar action is $`2-2\sin(b\arcsin(s/\alpha))`$ on that input. Orthogonality gives the maximum over singular values for the squared operator norm. The bound is uniform even for large divisors.

For $`\tau,D\le1/4`$ the singular values are in this interval since $`\|F\|\le1.01m`$ and $`\|\overline M\|\le\sqrt D`$. For skew eigenvalue $`\mathrm{i} r`$, $`s^2`$ equals $`1+r^2`$ or $`1+r^4/4`$, respectively. For Taylor order $`k`$ add the distance from the polar factor to $`N`$ and the exponential remainder. Unitarity along $`e^{tX}`$ bounds the joint error by

```math
3\max_s |s-1|+\|X\|^{k+1}/(k+1)!.
```

Thus the two errors are bounded respectively by

```math
\begin{aligned}
C\tau^2\|F\|^2&\le C'\tau^2\min(E,m^2),\\
C\|\overline M\|^3&\le C\sqrt D\,\min(K,Dm^3).
\end{aligned}
```

Here $`C,C'`$ are absolute, so fixing $`\delta`$ late in the proof is harmless.

### Finish

For two physical unitaries $`U_i`$ and ideal actions $`V_i`$, write

```math
\begin{aligned}
&U_2U_1J_0-J_0V_2V_1\\
&\quad=U_2(U_1J_0-J_0V_1)+(U_2J_0-J_0V_2)V_1.
\end{aligned}
```

The joint error is bounded by the sum of the two errors, even when a failed branch occupies the label needed by the next factor. Thus all three amplified operations reuse the same register.

In (12) absorb the amplification errors into the $`E,K`$ margins, and the chain and prefix errors $`O(\eta K)`$ into the latter. When another group is concentrated use $`m\le K_j`$ and choose $`\eta`$ sufficiently small. Without concentration there is fixed slack. The remaining $`L^{-3}`$ margin dominates $`L^{-4}`$. Restore $`W`$ on the data.

Each amplified block uses $`b`$ executions of its constituent block or inverse. Every controlled or inverse call counts. The number of chain circuits is $`1+O(1/w)`$ because $`H`$ is a single chain irrespective of $`B`$. Each comparison block uses four calls and each rotation generator block uses two. The polynomial degrees, word lengths and amplification lengths are bounded in terms of $`\beta`$ alone. The chain and prefix routines need no initialized helpers. Hence $`q\le Q_\beta`$ and $`2^a=O_\beta(B)=O_\beta(\ln L)`$, as claimed.

For the finitely many small depths one can enlarge the constant cap using the [individual-generator circuit](endpoint-rate.md#total-cost-and-scope). The smallest sufficient constant cap and the optimal additive qubit term are unknown. The construction gives no efficient gate or borrowed-qubit count.
