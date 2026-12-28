# One Haar unitary behind every gradient step

[Repeated updates](hierarchy.md) · [Matching construction](hierarchy-upper.md) · [Independent Gaussian proof](hierarchy-gaussian.md)

Draw a single $`d`$-dimensional Haar unitary $`U`$. We construct a Hermitian reflection $`O(U)`$ that costs one controlled call to $`U`$ and one to $`U^\dagger`$. All gradient steps use that same reflection. The distribution on reflections is structured. Only $`U`$ is Haar distributed.

Fix a maximum step count $`S`$, steps $`0\lt\beta_t\le1/8`$ and a sufficiently large tree depth $`n`$. Put

```math
d=\lfloor n/(4S)\rfloor,\qquad b_j=\sum_{t=1}^j\beta_t,\qquad
\lambda=\min\{1,(b_S\sqrt{2S+1})^{-1}\},\qquad
p_j=\prod_{t=1}^j(\lambda\beta_t/2).
```

The construction and the decoding estimates below hold for **every** $`U`$. We take a Haar average only in the last step.

## Two orientations from the real part

Let $`x`$ be the first real basis vector in dimension $`d`$. Stack real and imaginary parts as $`\mathcal R(v)=(\operatorname{Re}v,\operatorname{Im}v)^T`$. Write $`U^+=U`$ and $`U^-=\bar U`$ for entrywise conjugation, using signs as labels. Take the complementary orthogonal projections

```math
P_\pm=\frac12\begin{pmatrix}1&\pm i\\ \mp i&1\end{pmatrix}.
```

Direct multiplication gives the key identity

```math
\operatorname{Re}(P_\sigma\otimes U)\mathcal R(v)
=\tfrac12\mathcal R(U^\sigma v).
```

For $`U=C+iD`$ the two real blocks before the factor $`1/2`$ have top row $`[C,\mp D]`$ and bottom row $`[\pm D,C]`$. The real part comes from the [gradient formula](model.md#the-update). The query circuit will only use direct and adjoint calls.

Use a shared initial block and two paths of $`S`$ further blocks each, all of size $`2d`$. Denote the block labels by $`|r,j\rangle`$ for $`r=\pm1`$ with $`|r,0\rangle`$ the same label on both paths. Give edge $`j`$ sign $`\sigma_{r,j}=r(-1)^{j-1}`$. Thus at any stopping time one path ends in a conjugated letter. For example the first three such products, in matrix order, are $`\bar U x`$, $`\bar U Ux`$ and $`\bar U U\bar Ux`$.

Set

```math
\begin{gathered}
A=\sum_{r=\pm1}\sum_{j=1}^S
 |r,j\rangle\langle r,j-1|\otimes P_{\sigma_{r,j}}\otimes I_d,\\
F=A^\dagger A,\quad G=AA^\dagger,\quad H=A+A^\dagger .
\end{gathered}
```

The two outgoing projections at the start sum to identity. Their cross terms in $`AA^\dagger`$ vanish because $`P_+P_-=0`$. At each internal block the incoming and outgoing projections are orthogonal. Thus $`F`$ and $`G`$ are projections, $`FG=0`$ and $`A^2=0`$. In particular $`H^2=F+G`$ is a projection. Giving both paths the same initial sign would double one input projection and break this argument.

## Two calls per reflection

On two copies of this space use the known operator

```math
B=I+(\sqrt{1-\lambda^2}-1)(F+G),\qquad
O_0=\begin{pmatrix}\lambda H&B\\ B&-\lambda H\end{pmatrix}.
```

Since $`B`$ commutes with $`H`$ and $`B^2=I-\lambda^2H^2`$, this is a Hermitian involution. On both copies let $`D_U`$ apply $`U`$ on the last index exactly in the range of $`G`$. The range flag depends only on the block and two-dimensional index. Compute it in the corresponding known basis, use one controlled call and erase the flag. The copy label is a spectator. Define

```math
O(U)=D_U O_0 D_U^\dagger
```

and extend by identity on unused basis states. External controls can be folded into the known flags. The adjoint is the same reflection. In the first copy every forward block becomes $`\lambda P_{\sigma_{r,j}}\otimes U`$ because $`D_U`$ acts trivially on $`F`$ and by $`U`$ on $`G`$. The compression to the first copy has norm at most $`\lambda`$.

## Embedding in the full tree

Start at zero angles. Identify the physical root label $`|0\rangle`$ with $`\mathcal R(x)`$ in the initial block. Along the all-left path put the two successor blocks for level one on the first $`4d`$ successive right anchors, then both blocks for level two and so on. These $`4dS\le n`$ markers are distinct weight-one binary labels. Assign all unused coordinates of the initial block and the entire second copy to distinct labels of Hamming weight at least three. There are enough for large $`n`$ since only $`O(n)`$ are required.

Suppose only the selected path angles have changed. The state lies on the root and those markers. Any split off this path with nonzero arrival has a prefix with a single right turn. Its marker column is the unchanged basis vector at a label of weight two. The objective response vanishes there. Other off-path splits have zero arrival, and unused all-left markers have zero response. This proves confinement inductively even when the auxiliary copy carries a large part of the response. Placing that copy on weight-two labels could create nonzero gradients.

Only block levels through $`j`$ can change in the first $`j`$ steps. Before step $`j`$, a fresh marker still has its original basis column and the first-copy compression couples only adjacent blocks. For a fixed path $`r`$, let $`v_j`$ denote the new state vector in its block $`j`$ just after that step, with $`v_0=\mathcal R(x)`$. The old incoming weight $`c`$ is common to the fresh markers, since all angles there were zero. Put $`t_j=\lambda\beta_j/2`$ and $`L_j\mathcal R(v)=\mathcal R(U^{\sigma_{r,j}}v)`$. The new angle vector $`u`$ and individual state entries obey

```math
u=-t_j c L_j v_{j-1},\qquad
v_{j,k}=c'_k\sin u_k .
```

Here $`c'_k`$ is the product of cosines **after** the simultaneous update over every earlier split on the physical path. It includes changed angles on either branch of the block construction. The new group receives its response only from its own predecessor. No approximation of the older, moving marker columns is needed.

## Uniform error in the root coherence

The Euclidean norm of the full angle vector after step $`j`$ is at most $`\lambda b_j`$. Indeed the selected marker columns are orthonormal in the first copy, all incoming weights have magnitude at most one and every increment outside the selected path vanishes. Thus the norm increases by at most $`\lambda\beta_j`$.

For any real vector $`w`$, telescoping gives $`|1-\prod_k\cos w_k|\le\|w\|^2/2`$. Also $`|1-\operatorname{sinc}(u_k)|\le u_k^2/6`$ with the value at zero defined by continuity. Since $`c'_k`$ excludes split $`k`$ itself, both $`|1-c|`$ and $`|1-c'_k\operatorname{sinc}(u_k)|`$ are at most $`(\lambda b_j)^2/2`$. All factors have magnitude at most one and $`L_j`$ is real orthogonal. Hence

```math
\|v_j\|\le t_j\|v_{j-1}\|,\qquad
\|v_j+t_j L_j v_{j-1}\|\le t_j\|v_{j-1}\|(\lambda b_j)^2 .
```

Take the path ending with a minus at step $`j`$ and use that path for the whole preceding recursion. Write $`Y_j=U^{\sigma_{r,j}}\cdots U^{\sigma_{r,1}}x`$ and let $`\Pi_j`$ extract that block. For the ideal output density matrix $`\rho_j^*`$, its root column on this block equals $`v_j`$ times the root amplitude. The latter differs from one by at most $`(\lambda b_j)^2/2`$. Iterating the displayed inequalities gives

```math
\begin{gathered}
\|\Pi_j\rho_j^*|0\rangle-(-1)^j p_j\mathcal R(Y_j)\|\le p_j\delta_j,\\
\delta_j=(j+1/2)(\lambda b_j)^2\le1/2 .
\end{gathered}
```

## Decoding without postselection

Let $`\rho`$ be the state after all private work is discarded and suppose $`\|\rho-\rho_j^*\|_1\le\epsilon`$. Use the contraction

```math
K=\tfrac1{\sqrt2}[\,I_d,\ iI_d\,]\Pi_j
```

and replace failure by a fixed output state. This gives a trace-preserving channel $`\mathcal D`$. On a real stacked vector the row before normalization preserves its Euclidean norm. For the actual output, $`|\langle Y_j|K(\rho-\rho_j^*)|0\rangle|\le\epsilon/2`$ because the difference is Hermitian and traceless. Positivity and $`\langle0|\rho|0\rangle\le1`$ imply

```math
\begin{aligned}
\langle Y_j|\mathcal D(\rho)|Y_j\rangle
&\ge\langle Y_j|K\rho K^\dagger|Y_j\rangle\\
&\ge|\langle Y_j|K\rho|0\rangle|^2\\
&\ge\tfrac12[\,p_j(1-\delta_j)-\epsilon\,]_+^2 .
\end{aligned}
```

Thus unhalved trace error at most $`p_j/4`$ gives unconditional fidelity at least $`p_j^2/32`$. Neither successful postselection nor a phase convention on the physical output is required.

## One draw for all prefixes

Use [Quantum Conjugation Hierarchy, Theorem A](https://github.com/GoGoKo699/Quantum-Conjugation-Hierarchy/blob/fd66326e0a3b76413b2add3d08003919caff8281/science/README.md#1-up-to-the-dimension) with one output. For an alternating word of length $`j`$ ending in conjugation there are $`j`$ runs and the exponent in that theorem is $`j+1`$. With $`Q`$ controlled forward or adjoint queries to the **same** Haar unitary, the mean fidelity is at most

```math
C_j\min\{1,\ d^{-1}+Q^{j+1}/d^j\}.
```

The theorem allows measurements, adaptivity and private work. All outcomes count. A $`q_j`$-call processor for step $`j`$ gives $`Q\le2q_j`$ after the simulation and decoding above. Taking $`j=S=s`$, a worst-case guarantee therefore forces $`q_s=\Omega_{s,\boldsymbol\beta}(n^{s/(s+1)})`$.

More generally, choose one processor per prefix **before** the draw, with no advice about $`U`$, and let $`\rho_j(U)`$ denote each physical output. Divide the mean fidelity bound by the score guaranteed on the accurate draws and sum over the prefixes. This yields

```math
\Pr_U\!\left\{\exists j\le S:\ \|\rho_j(U)-\rho_j^*(U)\|_1\le p_j/4\right\}
\le\sum_{j=1}^S\frac{32 C_j}{p_j^2}
 \left(\frac1d+\frac{(2q_j)^{j+1}}{d^j}\right).
```

If $`q_j=o(n^{j/(j+1)})`$ for each $`j`$, the probability tends to zero. All these processors then fail together with high probability on **one** objective and initial tree, also at the common tolerance $`p_S/4`$. Their outputs need not be independent. The processors may even be prefixes of a single procedure. The statement does not interchange drawing the objective and choosing the processors.

### Why a shared phase is insufficient

Another way to isolate a word uses independently chosen known phases $`z_t\in\{1,i\}`$ with equal probabilities. Expand $`\operatorname{Re}(z_j U)\cdots\operatorname{Re}(z_1 U)x`$ and average against $`\overline{\prod_t z_t^{\sigma_{r,t}}}`$ with scalar powers $`\pm1`$. Since $`\mathbb E z_t^2=0`$, the result is $`2^{-j}Y_j`$. Reusing one phase on every edge cannot separate words of equal total charge, such as the two mixed orders of length two. The complementary projections above select the word pointwise and need no phase averaging.

[Finite checks](../verification/README.md#repeated-gradient-updates) · [Independent lower bound](hierarchy-gaussian.md)
