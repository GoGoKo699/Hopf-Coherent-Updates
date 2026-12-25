# A gain from every level of the marker tree

[Improvement bounds](endpoint-margin.md) · [One-chain construction](endpoint-helpers.md) · [Critical vectors](endpoint-chain.md) · [Call and space tradeoff](endpoint-tradeoff.md)

**Theorem.** Fix $`0\lt\beta\le1/8`$, put $`L=\lceil\log_2(n+2)\rceil`$ and let $`A=2^a`$ be the initialized dimension. For all sufficiently large depths, $`A\ge C_\beta L`$ suffices for a bounded number of objective calls and joint error at most

```math
\epsilon_*(\beta)-c_\beta/L
```

on every signed old tree. The same holds for $`A\ge L`$ by [splitting the level register](#fit-a-smaller-constant-multiple-of-the-level-count). The constants depend only on $`\beta`$. Borrowed work is arbitrary and the circuit is fixed before receiving the real reflection.

Each marker other than the exceptional one first differs from it at one bit. At that level we count the marker's mass once. Additional terms count squared masses at every level. These terms pay for the error when different prefixes share the same borrowed register.

## The common chain and its exceptional marker

Use the [initial path](endpoint-helpers.md#one-chain-and-a-small-set-of-possible-anchors) $`H`$, with root $`x`$, fresh markers $`e_i`$, known incoming probabilities $`p_i`$ and responses $`\rho_i`$ in old coordinates. Write

```math
\begin{aligned}
u_i&=\sqrt{p_i}\rho_i,\qquad x_i=u_i^2,\qquad m=\sum_H x_i\le1,\\
h&\in\arg\max_i x_i,\qquad J=\sum_{i\ne h}x_i^2,\\
K&=1-m+(x_h-x_*)^2+J .
\end{aligned}
```

Here $`x_*`$ is the [maximizing mass](threshold.md#the-sharp-infimum). The index $`h`$ is used only in the estimates. We can omit the correction for an empty path. Set

```math
\begin{aligned}
z&=z(\beta),\qquad A_*=2\arctan z,\qquad \Phi=\pi/2+\arctan z,\\
r_i&=\tan(\beta u_i/2)/\sqrt z,\qquad \alpha_i=\arctan(r_i^2),\\
R&=\sum_i\alpha_i,\qquad \phi_i=\sum_j\operatorname{sgn}(i-j)\alpha_j,\qquad
y_i=r_i\cos\alpha_i\,e^{\mathrm i\phi_i}.
\end{aligned}
```

In concentration on $`H`$, $`K`$ is sufficiently small. The [phase identities](endpoint-chain.md#the-exceptional-configuration) give $`R=\Phi+O_\beta(K)`$ and $`r^T y=\sin R`$. The [critical outputs](endpoint-helpers.md#critical-directions) are

```math
b_+=\frac{\sqrt z\sin R\,x+y}{N_0},\qquad
N_0^2=z\sin^2 R+\|y\|^2,\qquad b_-=\overline{b_+}.
```

The norms $`N_0`$ and $`1/N_0`$ are bounded. We tensor data kets with the identity on the full borrowed register and use operator norms throughout. Constants may depend on $`\beta`$.

### Columns for the critical phase

For known contractions $`U_i`$ write

```math
\begin{aligned}
C_U&=\sum_i |e_i\rangle\otimes u_i U_i,\qquad
H(U)=\sum_i H_0(x_i) U_i,\\
H_0(v)&=4(v/x_*)^3-3(v/x_*)^4 .
\end{aligned}
```

As $`H_0(x_*)=1`$ and $`H_0'(x_*)=0`$, uniformly in the tags,

```math
H(U)=U_h+O(K)
```

in concentration. Indeed the other terms cost $`O(\sum_{i\ne h}x_i^3)`$. All these operators are bounded even outside concentration.

Use the [phase columns](endpoint-chain.md#the-ordered-correction) with $`U_i`$ real symmetric Clifford involutions on an extra borrowed register. For instance take Pauli $`X`$ at $`i`$ preceded by Pauli $`Z`$ on all earlier positions. Their weighted sum with real coefficients has norm equal to the Euclidean coefficient norm by anticommutation. Complex coefficients cost at most an extra factor $`\sqrt2`$. Define

```math
\begin{aligned}
\alpha_0&=\beta/(2\sqrt z),\qquad r_*=\tan(\beta\sqrt{x_*}/2)/\sqrt z,\\
\alpha_*&=\arctan(r_*^2),\qquad d_*=\sqrt{x_*}r_*\cos\alpha_*,\\
W^\dagger&=H(U)C_U^\dagger/d_*,\\
(\sin\Phi)P^\dagger&=\alpha_0 C_I^\dagger+
(r_*-\alpha_0\sqrt{x_*})r_*\cos\alpha_* W^\dagger,\\
Z^\dagger&=W^\dagger+.06P^\dagger .
\end{aligned}
```

In this notation $`W`$ is a column, distinct from the old frame. In concentration,

```math
W^\dagger y=e^{\mathrm i\phi_h}I+O(\sqrt K),\qquad
P^\dagger y=I+O(\sqrt K).
```

Indeed $`|u_i y_i|\le Cx_i`$, so the nonexceptional Clifford sum costs $`O(\sqrt J)`$. The exceptional term in $`C_U^\dagger y`$ has coefficient $`d_* e^{\mathrm i\phi_h}+O(\sqrt K)`$ for either sign of $`u_h`$. For the second identity use $`r^Ty=\sin R`$ and $`r_i-\alpha_0u_i=O(|u_i|^3)`$ away from $`h`$. The sum of errors away from $`h`$ costs $`O(J)`$ and the exceptional coefficient is smooth in $`x_h`$ near $`x_*`$.

### How a signed weight improves both directions

For a real marker column $`D`$ set

```math
N=D^\dagger C_I,\qquad B^\dagger=D^\dagger/\alpha_0+.06NP^\dagger,\qquad G=B Z^\dagger-Z B^\dagger .
```

Suppose $`B^\dagger y`$ has a term $`w_i\operatorname{sgn}(i-h)(e^{\mathrm i\phi_i}+.06)I`$ for some $`i\ne h`$ and $`w_i\ge0`$. Using the leading value of $`Z^\dagger y`$, its contribution to $`y^\dagger\mathrm iG y`$ is

```math
2w_i\big[\sin d+.06\operatorname{sgn}(i-h)(\sin\phi_i-\sin\phi_h)\big]I,\qquad d=|\phi_i-\phi_h|.
```

For $`x_i\gt0`$ we have $`\alpha_*/2\le d\le2R`$ with $`R`$ close to $`\Phi\lt1.58`$. Since $`|(\phi_i+\phi_h)/2|\le R-d/2`$, the bracket is at least

```math
(1+.06\cos R)\sin d+.06\sin R(1-\cos d).
```

This has a positive lower bound depending only on $`\beta`$. On $`[\alpha_*/2,\pi/2]`$ use the first summand. On $`[\pi/2,\pi]`$ use the second. Beyond $`\pi`$ the first loses less than $`.019`$ and the second exceeds $`.11`$. The columns miss the root. Thus we divide the estimate by $`N_0^2`$ for $`b_+`$, and realness gives the same signed estimate for $`b_-`$.

## A uniform estimate across levels

Write the marker index in $`L`$ bits in increasing order, starting at one. At depth $`d=1,\ldots,L`$ denote its prefix by $`c_d(i)`$, and put $`h_d=c_d(h)`$. A prefix $`c`$ has mass $`m_{dc}=\sum_{i:c_d(i)=c} x_i`$. Use all binary prefixes, allowing zero mass. Define

```math
\Sigma=\sum_d\sum_{c\ne h_d}m_{dc}^2,\qquad S=(1+\Sigma)/L .
```

We will get a projected gain of order $`S`$, with an operator of norm $`O(\sqrt S+K)`$. In particular $`1/L\le S\le 1+1/L`$.

For each of $`r`$ tables, indexed by $`s`$, choose real orthogonals $`U_{sdc},V_{sdc}`$ on one common borrowed register. Put $`T_{sdc}=X_{dc}\otimes U_{sdc}`$ with commuting Pauli $`X_{dc}`$ on separate borrowed bits. Extend the $`V`$ matrices by identity on those bits. For arrays $`f,g`$ on $`c\ne h_d`$ define

```math
\begin{aligned}
\mathcal T(f,g)&=\frac1r\sum_{s,d}
\left(\sum_{c\ne h_d} f_{dc} T_{sdc}^\dagger\right)
\left(\sum_{c\ne h_d} g_{dc}(I-V_{sdh_d}^\dagger V_{sdc})T_{sdc}\right),\\
\|f\|_{\infty,2}&=\max_d\left(\sum_c |f_{dc}|^2\right)^{1/2},\qquad
\|g\|_2=\left(\sum_{d,c}|g_{dc}|^2\right)^{1/2}.
\end{aligned}
```

**Lemma.** For any fixed $`0\lt\eta\lt1`$ one can choose $`r=O(\eta^{-2})`$ and the tables so that simultaneously for all $`h,f,g`$,

```math
\left\|\mathcal T(f,g)-\sum_{d,c}f_{dc}g_{dc} I\right\|
\le \eta\|f\|_{\infty,2}\|g\|_2 .
```

In particular there is no factor $`\sqrt L`$ in front of the right side.

**Proof.** Draw all matrices independently from Haar measure on the orthogonal group of dimension $`b`$, a sufficiently large power of two. For a Haar matrix $`U`$ and fixed real vectors $`v,w`$,

```math
\mathbb E e^{t v^T U w}\le e^{t^2\|v\|^2\|w\|^2/(2b)} .
```

Indeed for unit vectors the odd moments vanish and the even moments are $`(2k-1)!!/[b(b+2)\cdots(b+2k-2)]`$ by normalizing a standard Gaussian. Diagonalize the commuting $`X_{dc}`$ and absorb their eigenvalue signs into both arrays. It suffices to prove the real estimate on the orthogonal register for all arrays. Complex arrays follow by splitting real and imaginary parts, starting with a smaller tolerance.

Normalize $`\|f\|_{\infty,2},\|g\|_2\le1`$. On the diagonal the identity terms give the claimed scalar exactly. Conditional on all $`U`$ and the $`V_{sdh_d}`$, the other diagonal terms use independent $`V_{sdc}`$ with $`c\ne h_d`$. In any fixed unit bilinear form their sum has exponential moment bounded by $`e^{t^2/(2rb)}`$, since $`\sum_{d,c}|f_{dc}g_{dc}|^2\le1`$.

For the off-diagonal terms put each pair $`(d,c)`$ independently into a subset $`F`$ with probability $`1/2`$. Retain left indices in $`F`$ and right indices outside it. The unrestricted off-diagonal sum is four times the average of these restricted sums. It suffices to bound all restrictions.

For fixed $`h,F,g`$, let $`Y_{sd}`$ denote the restricted right factor. Except on an event of probability at most $`2rL e^{-c b}`$ we have

```math
\|Y_{sd}\|\le C\|g_d\|_2\quad\text{for all }s,d
```

for an absolute constant $`C`$. In fact, conditional on $`V`$, the exponential moment for a unit bilinear form has variance bound $`4\|g_d\|_2^2/b`$. Use two $`1/4`$-nets of size at most $`9^b`$ and take $`C`$ large. Now condition on all $`V`$ and the $`U`$ outside $`F`$. Where the right factors satisfy the bound the restricted product sum, averaged over $`s`$, has conditional exponential moment in each unit bilinear form bounded by $`e^{C^2t^2/(2rb)}`$, using the independent left matrices and

```math
\sum_d\|f_d\|_2^2\|g_d\|_2^2\le1.
```

All bounds on the right factors involve only the conditioning variables for that restriction.

Let $`p`$ be the total number of prefix coordinates. Use $`1/4`$-nets in the two real coefficient unit balls in their respective norms, with at most $`9^{2p}`$ pairs by volume packing. There are at most $`2^p`$ restrictions and $`2^L`$ choices of the exceptional path. Take $`b`$ large compared with $`p+\ln(rL)`$. The exceptional probabilities for the right factors sum to less than $`1/4`$. For the diagonal and restricted products, at tolerance a sufficiently small constant times $`\eta`$, each fixed bilinear tail is at most $`2e^{-c' rb\eta^2}`$ by the moment bounds. Include two $`1/4`$-nets in the test vectors, costing $`9^{2b}`$. For $`r\ge C'\eta^{-2}`$ with a sufficiently large constant the union bound is less than $`1/2`$. Replacing one vector at a time increases the supremum by a factor at most two for the test vectors and two for the coefficient arrays. Averaging the restrictions and restoring complex coefficients proves the lemma. The successful choice works on the whole borrowed space, including arbitrary superpositions of the Pauli sectors.

## One weight for the first difference and one for the mass

Write $`\bar c`$ for the sibling obtained by flipping the last bit of $`c`$. For $`c\ne h_d`$ put

```math
f_{dc}=\operatorname{sgn}(c-h_d)\big(m_{dc}+\mathbf1_{c=\bar h_d}\big).
```

We identify prefixes of the same length with integers. These are the ideal weights in the proof. We have $`\|f\|_{\infty,2}\le2`$. For each marker $`i\ne h`$ and every $`d`$ with $`c_d(i)\ne h_d`$, the sign is $`\operatorname{sgn}(i-h)`$. Exactly one of those depths has $`c_d(i)=\bar h_d`$. Therefore

```math
\sum_{d,c\ne h_d}|f_{dc}|m_{dc}=\Sigma+m-x_h .
```

In concentration $`m-x_h`$ is bounded below by a positive constant.

### Recover the weights without knowing the exceptional marker

Fix $`s,d`$ for the next formulas. Use subscripts $`c`$ for the matrices of this row. For an array indexed by prefixes write $`H(V)`$ for $`H((V_{c_d(i)})_i)`$, and likewise for other arrays. Define

```math
\begin{aligned}
Q^-_c&=\prod_{j\lt c} Z_{dj},\qquad Q^+_c=\prod_{j\le c} Z_{dj},\\
Y&=\sum_i x_i T_{c_d(i)}^\dagger,\\
M_{sd}&=\tfrac12\sum_{\nu\in\{-,+\}} H(Q^\nu)YH(Q^\nu)^\dagger\\
&\qquad{}+H\big((\operatorname{sgn}(\bar c-c)T_{\bar c}^\dagger)_c\big),\\
(F_{sd}^\dagger)_i&=u_i(I-H(V)^\dagger V_{c_d(i)})T_{c_d(i)},\\
D^\dagger&=\frac1{rL}\sum_{s,d}M_{sd}F_{sd}^\dagger .
\end{aligned}
```

The Pauli $`Z_{dj}`$ acts on the bit for $`X_{dj}`$. The endpoint rows vanish off the path markers. All row norms are bounded uniformly on every response by $`\sum x_i\le1`$ and the fixed coefficients of $`H_0`$.

In concentration replace each selector $`H`$ in one row by its value at $`h_d`$ at cost $`O(K)`$ in operator norm. Conjugating $`T_c^\dagger`$ by the two Pauli products gives opposite signs for $`c=h_d`$ and the same sign $`\operatorname{sgn}(c-h_d)`$ otherwise. Thus $`M_{sd}`$ becomes $`\sum_{c\ne h_d}f_{dc}T_c^\dagger`$. At the other endpoint $`I-V_{h_d}^\dagger V_{h_d}=0`$. This removes every marker sharing that prefix, even if it has large total mass. The row errors after averaging cost $`O(K)`$.

### The full operator norm

For marker $`i`$ use the array $`g^{(i)}_{dc}=\mathbf1_{c=c_d(i)}`$ on $`c\ne h_d`$. Its Euclidean norm is at most $`\sqrt L`$. The ideal block of $`D^\dagger`$ is $`u_i\mathcal T(f,g^{(i)})/L`$. Its scalar sum before division by $`L`$ and multiplication by $`u_i`$ has absolute value at most

```math
1+\sum_{d:c_d(i)\ne h_d} m_{d,c_d(i)}
\le 1+\sqrt{L\Sigma}
```

by the single sibling and Cauchy–Schwarz. The lemma adds at most $`2\eta\sqrt L`$. Summing squared block norms uses $`\sum_i u_i^2\le1`$. Restoring the selectors gives

```math
\|D\|+\|N\|+\|B\|+\|G\|\le C(\sqrt S+K).
```

The definitions of $`N,B,G`$ above use only bounded extra factors. Outside concentration the four norms are bounded by a constant.

### The projected gain

For the projection onto $`y`$ set $`g_{dc}=\sum_{i:c_d(i)=c}x_i e^{\mathrm i\phi_i}`$ on $`c\ne h_d`$. Then $`\|g\|_2\le\sqrt\Sigma`$. In this sum $`i\ne h`$, so replacing $`u_i y_i/\alpha_0`$ by $`x_i e^{\mathrm i\phi_i}`$ costs $`O(\sum_{i\ne h}x_i^2)=O(K)`$ in each row by Taylor's theorem. The lemma for $`g`$, and then for the array $`m_{dc}`$ on the same coordinates, gives

```math
\begin{aligned}
D^\dagger y/\alpha_0&=\frac1L\sum_{d,c\ne h_d} f_{dc} g_{dc} I
  +O(\eta\sqrt\Sigma/L+K),\\
N&=\frac1L\sum_{d,c\ne h_d} f_{dc} m_{dc} I
  +O(\eta\sqrt\Sigma/L+K).
\end{aligned}
```

The constants are independent of $`\eta`$. Thus $`B^\dagger y`$ has the signed terms from [the phase calculation](#how-a-signed-weight-improves-both-directions), with

```math
w_i=\frac{x_i}{L}\sum_{d:c_d(i)\ne h_d}|f_{d,c_d(i)}|,\qquad
\sum_{i\ne h}w_i=\frac{\Sigma+m-x_h}{L}\ge cS .
```

The total cost of replacing $`P^\dagger y,Z^\dagger y`$ by their leading values in the compression is at most $`C\sqrt K(\sqrt S+K)`$ by the full norm estimate. Since $`\sqrt\Sigma/L\le S`$, choose $`\eta`$ sufficiently small and absorb $`C\sqrt{KS}`$ into a small multiple of $`S`$ and a fixed multiple of $`K`$. We obtain, for both signs $`s=\pm1`$,

```math
s\,b_s^\dagger\mathrm iG b_s\succeq(cS-CK)I,\qquad
\|G\|^2\le C(S+K).
```

## Implement the correction with one clean label

A clean block is the compression of a unitary to the subspace with all initialized helpers at zero, with data and borrowed work unrestricted. Known contractions use a flag dilation. Encode $`C_U`$ with its input on the root label and zero on other inputs. Test that label, apply the objective in old coordinates, and retain the path markers with attenuation $`\sqrt{p_i}`$ and tag $`U_i`$ at marker $`i`$. This uses one call. The adjoint gives the reverse block. Products such as $`C_I^\dagger C_U=\sum_i x_i U_i`$ on the root use the same port, recording failure coherently. In particular an internal factor acts on the borrowed space with the port free at the root.

The [polynomial selector](endpoint-chain.md#internal-moments-with-arbitrary-tags) is exact as a linear combination of fixed length. For detail, on a fresh Clifford bank $`\Gamma_i`$ one has

```math
\tfrac12\left\{\sum_i x_i^k U_i\otimes\Gamma_i,\ \sum_j x_j I\otimes\Gamma_j\right\}
=\sum_i x_i^{k+1}U_i\otimes I .
```

Start at $`k=1`$ and use disjoint banks when nesting this identity. Only powers through four are needed. No borrowed bit is initialized.

For $`D^\dagger`$ prepare the uniform superposition of the $`rL`$ choices $`(s,d)`$. In each branch the two terms of $`F_{sd}^\dagger`$ are endpoint rows with respective tags $`T_{c_d(i)}`$ and $`V_{c_d(i)}T_{c_d(i)}`$, with the second followed by an internal factor $`-H(V)^\dagger`$. For a row with blocks $`u_i T_i`$ build the column with tags $`T_i^\dagger`$ and take its adjoint. Thus the two column tags here are $`T_c^\dagger`$ and $`(V_c T_c)^\dagger`$. The factor $`M_{sd}`$ uses only internal sums and products. Select these operations coherently and undo the uniform preparation. At each query position use the common port, multiplexing the known gates and the enable by the label, and disabling shorter branches as needed. This costs a bounded number of calls. The prefix itself is a known function of the marker and $`d`$, so the chosen tags can be applied directly as known controlled matrices.

All coefficient sums after averaging are bounded by constants depending only on $`\beta`$. For a linear combination split and rejoin with amplitudes proportional to the square roots of absolute coefficients including the block divisors, applying the signs in the selected branches. Use the [product construction](endpoint-helpers.md#products-with-one-label) to reuse the label on success and mark failures with a fixed number of flags. These operations give a clean block for $`I-tG`$ with a fixed divisor, for any sufficiently small fixed $`t\gt0`$. By [signed amplification](endpoint-helpers.md#leakage-is-small-in-joint-norm) this implements $`e^{-tG}`$ with joint error $`O(t^2\|G\|^2)`$. Indeed the singular values of $`I-tG`$ differ from one by at most $`t^2\|G\|^2/2`$ and the amplification bounds the distance including leakage by a constant times that deviation plus the first-order Taylor remainder. The label and flags require initialized dimension $`O_\beta(L)`$.

## Insert the correction on the tree

Replace the prefix correction of the [one-chain product](endpoint-helpers.md#the-candidate-product) by $`e^{-tG}`$ at the same position. Keep its geometric cutoff $`\lambda=L^{-4}`$. The remaining construction uses $`O_\beta(1)`$ calls and $`O_\beta(\ln L)`$ initialized dimension. We recall how the [two signed tests](endpoint-helpers.md#keep-both-gains) use the estimates just proved.

In concentration on $`H`$ let $`E,\tau`$ be the geometric comparison gain parameter and its time in that proof. In the relative unitary the new factor enters as $`e^{tG}`$. In the compression of $`s\operatorname{Im}Q`$ to the critical input the linear term with the critical output maps inserted is

```math
-st\cos A_*\,b_s^\dagger\mathrm i G b_s\preceq(-ct S+CtK)I .
```

In this linear term all other changes are set to zero. The common-chain endpoint actions differ from the inserted ones by $`O(\sqrt K)`$, at cost $`O(t\sqrt K(\sqrt S+K))`$. This spends an arbitrarily small fraction of $`t S`$ plus $`O(tK)`$. The added squared norm in [the perturbation estimate](endpoint-helpers.md#close-the-exact-error-bound-on-the-initial-path) is $`O(t^2(S+K))`$. The quadratic product terms and the square completion against the fixed complementary gap use the same bound together with the existing squared norms. Thus the [full signed gap](endpoint-helpers.md#from-the-two-signed-tests-to-the-full-operator) is at least

```math
c_1K+c_2\tau E+c_3t S-C\lambda
```

after choosing $`t`$ sufficiently small. The angles remain in $`(-\pi/2,\pi/2)`$. The chord margin is at least a constant times this gap when positive, by the 1-Lipschitz bound for sine and the derivative of $`2\sin(\theta/2)`$ for $`0\le\theta\le A_*`$. The new joint implementation error $`O(t^2(S+K))`$ is absorbed by decreasing $`t`$. The other implementation errors fit the $`K,E`$ terms as in the one-chain proof.

For clarity about the other cases, $`H(U)=O(m^3)`$ on the full domain. Hence $`M_{sd}=O(m)`$, $`F_{sd}=O(\sqrt m)`$, $`B=O(m^{3/2})`$, $`Z=O(\sqrt m)`$ and $`G=O(m^2)`$. If another group concentrates, $`m\le K_j`$ for its deficit $`K_j`$ and the new cost including implementation is $`O(tm^2)`$. If no group concentrates the cost is $`O(t)`$ against a fixed gap. One can first fix the concentration neighborhood and the geometric parameters to retain those margins as in the linked proof without the prefix correction, then take $`t`$ sufficiently small for all cases and finally take the depth large. The outside groups have incoming probabilities bounded away from one, so in the other-group case $`K_j`$ has a fixed positive lower bound. In concentration on $`H`$ the gain $`t S\ge t/L`$ dominates $`L^{-4}`$. This proves the theorem, including return of the initialized and borrowed registers in joint norm.

## Fit a smaller constant multiple of the level count

Suppose $`A\ge c_0 L`$ for a fixed $`c_0\gt0`$. Split the $`L`$ levels into a fixed number $`k=O_{\beta,c_0}(1)`$ of intervals so each label fits. Keep all tables for each selected level and retain the original divisor $`rL`$ in each partial generator $`G_j`$. The extra scalar factor is the fraction of levels selected. We have $`\sum_j G_j=G`$.

The norm proof applies separately to each partial sum, with the same bound $`C(\sqrt S+K)`$, since restricting the arrays reduces their norms and the single sibling term occurs at most once. Thus the product of the amplified words on clean inputs has linear term $`-tG`$ with total error $`O_{\beta,c_0}(t^2(S+K))`$ in concentration, by expanding the ideal product and telescoping the joint errors. As $`k`$ is fixed this can be absorbed by decreasing $`t`$. Elsewhere the total cost in norm is $`O_{\beta,c_0}(t)`$ against fixed slack. The initialized register is reused without a reset. This proves the claim for that whole range.

## A short address for a larger improvement

Suppose $`A\ge n/L`$. We show that $`O_\beta(1)`$ calls suffice for improvement of order $`\min\{1,A/n\}`$. Use the same $`B,Z,W,P,N`$ and ordered sine test as above but change the column $`D`$.

Choose an integer $`d`$ a small fixed fraction of $`A`$, capped at $`n`$ and rounded down. Divide the ordered positions on $`H`$ into $`M=\lceil n/d\rceil`$ consecutive blocks of length $`d`$, padding with zero weights. A position $`i`$ is a pair $`(b_i,j_i)`$ of block and local address. We have $`M=O_\beta(L)`$ and $`1/M\asymp_\beta\min\{1,A/n\}`$.

### One compression and two comparisons

Use real orthogonal tags $`U_{s,b}`$ on borrowed space for row $`s`$ and block $`b`$. Define

```math
T_s |b,j\rangle\xi=M^{-1/2}|j\rangle U_{s,b}\xi .
```

Use zero on inactive inputs. On restricting to active inputs $`T_sT_s^\dagger\preceq I`$. This is a contraction since on all padded addresses $`T_sT_s^\dagger=I`$. By the [uniform tag estimate](endpoint-chain.md#a-uniform-tag-estimate) without the extra parenthesis, a fixed number of rows ensures

```math
\begin{aligned}
\left\|\sum_b c_b U_{s,b}\right\|&\le C\|c\|_2,\\
\left\|\operatorname{avg}_s
\sum_{b,b'}c_b e_{b'} U_{s,b}^\dagger U_{s,b'}
-(c^T e)I\right\|&\le\eta\|c\|_2\|e\|_2
\end{aligned}
```

for all complex coefficient lists at arbitrarily small fixed $`\eta\gt0`$. The plain tags follow by taking the simultaneous positive Pauli sector in that estimate. In particular $`\|T_s C_I\|\le C/\sqrt M`$ by summing squares over local addresses, where $`C_I`$ is the column of the $`u_i`$.

For the moment take the largest marker $`h`$ as known. Use the address diagonal $`S_h(j)=\operatorname{sgn}(j-j_h)`$ and the block diagonal $`R_h(i)=\operatorname{sgn}(b_i-b_h)`$ on the markers. Both are scalar on borrowed space. Set

```math
D^\dagger=C_I^\dagger\left(
\operatorname{avg}_s T_s^\dagger S_h T_s+\frac{2}{M}R_h
\right),\qquad N=D^\dagger C_I .
```

Then $`\|D\|\le C/\sqrt M`$. For $`v=y`$ or $`v=u`$ with the implicit borrowed identity, the preceding estimate applied separately at each address gives

```math
\begin{aligned}
D^\dagger v&=\frac1M\sum_i u_i v_i\,l_i I+O_\beta(\eta/M),\\
l_i&=\operatorname{sgn}(j_i-j_h)+2\operatorname{sgn}(b_i-b_h).
\end{aligned}
```

Indeed $`\sum_j\|u_{\cdot,j}\|_2\|v_{\cdot,j}\|_2\le\|u\|\|v\|`$. Crucially $`l_h=0`$ and $`1\le\operatorname{sgn}(i-h)l_i\le3`$ for every $`i\ne h`$. The factor two protects the order even when local addresses are reversed.

### Implement the column

Use the heavy-marker selector for the known address diagonals $`S_i`$. They act on the $`d`$-dimensional clean address with the data port free. The block for $`T_s`$ compresses the local address into that register, applies the tag, and selects the uniform mode of the block label on the data port. Equivalently specify its known dilation by the success contraction with port at the root. The success output is $`x\otimes T_s`$ with the compressed address occupied. Use fresh disjoint Clifford banks for the internal moments while keeping the address. Apply the selected diagonal, expand with $`T_s^\dagger`$ and contract with $`C_I^\dagger`$.

For the second summand prepare a uniform superposition of the $`M`$ block labels, independently of the data register. In branch $`b`$ first test membership in block $`b`$ and then use a single common $`C_I^\dagger`$, freeing the port. Apply one selector for the diagonals with entries $`\operatorname{sgn}(b-b_i)`$ on the branch register and reverse the uniform preparation. Each label contributes $`1/\sqrt M`$ at both preparation and recombination. The membership tests are disjoint and the selector is diagonal on the label. This gives the factor $`1/M`$ exactly. The fixed sum of rows uses a fixed selector. Successive terms of any product [reuse the same clean label](endpoint-helpers.md#products-with-one-label). The larger of $`O_\beta(d)`$ and $`O_\beta(M)`$, including a constant overhead, fits in $`A`$ for large $`n`$ by choosing the fraction for $`d`$ sufficiently small.

All selectors use the true response through internal moments. They have bounded normalization on all inputs, and their errors in concentration are $`O_\beta(K)`$. For $`S_h`$ the perturbation to $`D^\dagger`$ is $`O_\beta(K/\sqrt M)`$ using the left column estimate. In the block term it is $`O_\beta(K/M)`$ by disjoint supports. The corresponding errors in $`D^\dagger y`$ and $`N`$ are $`O_\beta(K/M)`$, using also $`\|T_s y\|\le C_\beta/\sqrt M`$. The exceptional index is never supplied.

### Gain and joint error

Use $`B^\dagger=D^\dagger/\alpha_0+.06NP^\dagger`$, $`Z^\dagger=W^\dagger+.06P^\dagger`$ and $`G=BZ^\dagger-ZB^\dagger`$ as above. In concentration $`\|G\|\le C_\beta/\sqrt M`$. Moreover

```math
B^\dagger y=\frac1M\sum_{i\ne h}l_i x_i(e^{\mathrm i\phi_i}+.06)I
+O_\beta((\eta+\sqrt K)/M).
```

Here the off-exceptional replacement costs $`O_\beta(J/M)`$ and $`\|N\|=O_\beta(1/M)`$. The same ordered sine bound gives $`s\,b_s^\dagger \mathrm iG b_s\succeq(c_\beta/M)I`$ after reducing the concentration neighborhood and choosing $`\eta`$ small, since $`m-x_h`$ is bounded below. All tags are real. The linear block with a sufficiently small fixed strength costs $`O_\beta(1)`$ calls, with joint remainder $`O_\beta(t^2/M)`$ in concentration. Thus the signed margin improves by order $`1/M`$, including at $`M=1`$. Off concentration take the strength small compared with the fixed gaps.
