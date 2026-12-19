# A quantum program with variable accuracy

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

In the [detached model](model.md), the builder makes all objective calls before the first input arrives. A tester can use the same updated frame $`k\ge1`$ times with arbitrary intermediate operations and a reference. Average the final states over private randomness, then take the trace norm of their difference. The processor can consume its program.

**Upper bounds.** Fix $`n\ge2`$, $`0\lt\beta\le1/8`$ and $`0\lt\epsilon\le\beta^2/10^4`$. Put $`K=k/\sqrt\epsilon`$. The following query counts suffice for joint error at most $`\epsilon`$.

| Objective access | Quantum program |
|---|---|
| Real reflection | $`O(\min\{K^2,K\sqrt n\})`$ |
| Complex Hermitian reflection without conjugate access | $`O(K\sqrt n)`$ |

See the [matching lower bounds](precision-lower.md). These bounds count queries. The finite registers and known controls below may be very large.

Write $`W=W(\theta)`$ for the old real frame, $`\psi=W|0\rangle`$, $`e_j`$ for the output column of marker $`j`$ and $`a_j`$ for the signed amplitude entering that split. We need

```math
v_j=\langle e_j|O|\psi\rangle,\quad
y_j=a_j\mathrm{Re}\,v_j,\quad U=W(\theta-\beta y).
```

We use $`\sum_j a_j^2=n`$ and $`\|y\|\le1`$. Both constructions use $`m=\lceil c k^2/\epsilon\rceil`$ for a sufficiently large constant $`c`$. They have the same processor analysis. An error of order $`m^{-1/2}`$ in the joint state can give an error of order $`m^{-1}`$ in the output channel when its component along the original program is small enough.

## A sufficient condition on the program

Let $`\Psi`$ be the normalized program and let $`J`$ append it to whatever data registers are present. The processor knows a column of operators $`C=\sum_j|j\rangle\otimes C_j`$ taking the program to a marker and the program. Put $`\kappa=9/8`$. We require $`\|C\|\le\kappa`$ on the **whole** program space. With $`\Delta=C-y\otimes I`$, the other requirements are

```math
\begin{aligned}
\|\Delta J\|,\ \|\Delta^\dagger J\| & = O(m^{-1/2}),\\
\|J^\dagger\Delta J\| & = O(m^{-1}).
\end{aligned}
\tag{1}
```

The adjoint acts on a marker input with the program appended. Its bound takes the supremum over unit marker vectors. All the bounds are in operator norm and persist under tensoring with a reference. We first prove that (1) suffices for joint trace error $`O(k^2/m)`$.

### Ordered products

Consider compatible contractions $`X_i`$ with ideal versions $`Y_i`$ acting trivially on the program. Suppose each $`E_i=X_i-Y_i`$ satisfies the three bounds in (1). Write $`X_{b:a}=X_b\cdots X_a`$, using the identity for an empty product. A single telescoping sum starting from an ideal prefix bounds the forward error on $`J`$ by $`O(s/\sqrt m)`$ for $`s`$ factors. Reversing and taking adjoints gives the same bound for the adjoint error.

To bound the component along the program, telescope a second time from the other end. The exact expansion is

```math
\begin{aligned}
X_{s:1}-Y_{s:1}
&=\sum_i Y_{s:i+1} E_i Y_{i-1:1}\\
&\quad+\sum_{i\lt j}Y_{s:j+1} E_j X_{j-1:i+1} E_i Y_{i-1:1}.
\end{aligned}
```

Sandwich this expression between $`J^\dagger`$ and $`J`$. The ideal outer factors leave $`\Psi`$ unchanged. Each single term costs $`O(1/m)`$ by the mean bound. Each pair costs at most $`\|E_j^\dagger J\|\,\|E_i J\|=O(1/m)`$ because the actual middle product is contractive. The total is $`O(s^2/m)`$ even if successive errors are correlated.

### Inserting the column into the compiler

Set $`V=C/\kappa`$, $`u=y/\kappa`$ and $`\beta'=\kappa\beta`$. The ideal scalar construction in the [one-step compiler](compiler.md) uses $`u`$ and $`\beta'`$, so the increment is still $`-\beta y`$. To specify the order of the actual factors, let $`s_j`$ be the old normalized subtree column, $`d_j`$ its depth, $`E=[e_j]`$ and $`P`$ the marker selector. The lifted blocks are

```math
\begin{aligned}
B_j &= \langle s_j|\otimes V_j,\\
R_{jk} &= \mathbf{1}_{d_k\lt d_j}\langle s_j,s_k\rangle V_k^\dagger V_j,\\
D_V &= \mathrm{diag}(V_j).
\end{aligned}
```

Each block factors into uses of $`V`$ or $`V^\dagger`$ separated by known contractions.

- For $`B`$, apply $`V`$ to produce $`j`$, then project the data against $`s_j`$ conditional on $`j`$.
- For $`R`$, retain the input label $`k`$, use $`V`$ to produce $`j`$ and multiply the pair by the masked overlap. This is a diagonal contraction on the pair of labels. Apply $`V^\dagger`$ to the old label $`k`$ and the program, retaining $`j`$. This gives the displayed order even when the entries fail to commute.
- For $`D_V`$, retain the input label and accept the new label from $`V`$ only when it matches, erasing the duplicate. This partial isometry gives a contraction.

The outer and feedback blocks of the expansion are

```math
L=[B^\dagger\ \ E],\qquad
G=\begin{bmatrix} BW\\P\end{bmatrix},\qquad
T=\begin{bmatrix} R & BE\\0&0\end{bmatrix}.
```

Known blocks act as the identity on the program. In the ideal scalar case, the compiler expands $`W+\sum_{p\ge0}LH(TH)^pG`$ in total Taylor degree. The local block is

```math
H=\begin{bmatrix} h & -f\\ f & hD_u^2\end{bmatrix},
\quad
f_j=\frac{\sin(-t\beta' u_j)}{u_j},\quad
h_j=\frac{\cos(t\beta' u_j)-1}{u_j^2}.
```

Here $`D_u=\mathrm{diag}(u_j)`$, $`f,h`$ are diagonal, the quotients use their series at zero and $`t`$ marks degree. The scalar formula follows by propagating each changed split through the old suffix. Earlier changes contribute to later incoming amplitudes through $`T`$. The depth ordering makes the feedback finite. At $`t=1`$ this gives exactly $`U`$. In the actual series replace every nonnegative power of $`D_u`$ by that power of $`D_V`$. Keep all products in their displayed order. The identity for the frame is needed only in the ideal scalar case.

Each specified contraction admits a known unitary dilation. Use fresh block work for the factors of a product and leave the program in the signal space. The block between clean work states then equals the ordered product. The circuit performs no measurement. Each elementary difference is zero or comes from $`\Delta/\kappa`$ or its adjoint tensored with identities, so the product estimates apply.

### Summing the products and reusing the program

Expand each of $`L,G,T`$ into its two block terms, each of weight one. At degree $`d\ge1`$ the two entries of the local series have total absolute weight $`2(\beta')^d/d!`$. With $`w_d`$ the total absolute weight at degree $`d`$ in the whole expansion, we have

```math
\sum_d w_d r^d\le 1+\frac{4g(r)}{1-2g(r)},
\qquad g(r)=2(e^{r\beta'}-1)
```

whenever $`2g(r)\lt1`$. For $`\beta'\le9/64`$ the bound at $`r=1`$ is below $`\alpha=\csc(\pi/14)`$, and the bound at $`r=3/2`$ is finite. Each local factor contributes at least one degree, and its degree-$`d`$ terms contain at most $`d`$ diagonal factors. A branch of total degree $`d`$ therefore has length $`O(d+1)`$. The first and second length moments weighted by the absolute coefficients are bounded uniformly.

Truncate so the omitted absolute weight is at most $`1/m`$ and pad to weight $`\alpha`$ with cancelling terms. A coherent linear combination gives the normalized block $`A`$. Summing the product estimates over the branches and including the ideal truncation error gives (1) for $`A-U\otimes I/\alpha`$. Three steps of [oblivious amplification](compiler.md) reflect only on clean work. Their clean block is

```math
A_{\mathrm{out}}=7A-56AA^\dagger A
 +112(AA^\dagger)^2A-64(AA^\dagger)^3A.
```

At the ideal block this equals $`U\otimes I`$ since $`\sin(7\arcsin(1/\alpha))=1`$. The fixed polynomial preserves the three error orders by the same product estimates.

Purify the adaptive tester and give each use fresh work, leaving previous work untouched. Projecting all work onto clean and the program back onto $`\Psi`$ at the end gives a Kraus operator $`D`$ for the visible interaction. The work projections can slide back to the ends of their respective uses. The program projection stays at the end. Thus the mean product bound on the $`k`$ clean blocks interleaved with tester isometries gives

```math
\|D-U_{\mathrm{test}}\|\le\delta=O(k^2/m),
```

where $`U_{\mathrm{test}}`$ is the ideal tester isometry. The projection is solely for the analysis. For any input density matrix, the term with $`D`$ differs from the ideal output by at most $`2\delta`$ in trace norm. The other Kraus terms are positive and their total trace is at most $`\|I-D^\dagger D\|\le2\delta`$. Discarding any remaining private registers can only reduce the error.

## Direct program for a real objective

One controlled call prepares

```math
\chi=\frac{1}{\sqrt2}
\left(|\perp\rangle+\sum_j y_j|j\rangle+|\mathrm{junk}\rangle\right).
```

Use a reference branch and a branch for $`W^\dagger OW|0\rangle`$. In the latter, give each marker its known signed attenuation $`a_j`$. Route the root and the unused amplitudes into an orthogonal sector of squared norm $`1-\|y\|^2`$ before the common factor. Reality gives the desired marker amplitudes directly.

Prepare $`\Psi=\chi^{\otimes m}`$. On the symmetric subspace set

```math
C_j=\frac{2}{m}\sum_{\ell=1}^m (|\perp\rangle\langle j|)_\ell
```

and extend by zero elsewhere. The collective sums and their adjoints preserve this subspace. In an occupation basis, moving one copy from $`j`$ to $`\perp`$ has amplitude $`\sqrt{N_j(N_\perp+1)}`$ before scaling. Hence

```math
\sum_j C_j^\dagger C_j
=\frac{4}{m^2}(N_\perp+1)\sum_j N_j
\le (1+1/m)^2 I.
```

The inequality uses $`\sum_j N_j\le m-N_\perp`$. For $`m\ge8`$ this gives $`\|C\|\le\kappa`$. Its mean on $`\Psi`$ is exactly $`y`$.

The single-copy column with entries $`|\perp\rangle\langle j|`$ has norm one. After subtracting the mean on $`\chi`$, each resulting vector has its affected copy orthogonal to $`\chi`$. Contributions from distinct copies are therefore orthogonal, with squared norm at most one each. The same argument applies to the single-copy adjoint on any fixed unit marker input. Scaling gives both fluctuations at most $`2/\sqrt m`$, proving (1) with $`m`$ objective calls.

## Joint phase program for either objective

Use $`L=m^2`$ replica qubits per marker. Write $`\sigma_{jr}=\pm1`$ for their Pauli $`Y`$ eigenvalues. Choose the eigenvectors $`(|0\rangle\pm i|1\rangle)/\sqrt2`$, so the computational vacuum has uniform positive amplitudes in this basis. Set

```math
z_j=L^{-1/2}\sum_{r=1}^L\sigma_{jr},\qquad
w_j=a_j z_j/\sqrt n,\qquad S=\|w\|^2.
```

Multiply the vacuum amplitudes by a known twice continuously differentiable function $`f(S)`$ between zero and one, equal to one up to $`2`$ and zero from $`4`$ onwards. For example, on the transition interval use $`1-10x^3+15x^4-6x^5`$ with $`x=(S-2)/2`$. Normalize to obtain $`\Phi`$. Under uniform signs, $`\mathbb E S=1`$, so $`\mathbb E f(S)^2\ge1/2`$ by Markov's inequality. This state can be prepared with known operations alone.

### Preparing the phase

Apply $`\exp(-i\sqrt m\sum_j z_j y_j)`$ on this support. The coefficient vector $`(\sqrt m\,a_jz_j)_j`$ has norm at most $`R=2\sqrt{mn}`$ there. Set the coefficients to zero outside $`S\le4`$. The [diagonal overlap construction](joint.md) retains the signs, prepares the known vector with these coefficients in the $`e_j`$ basis divided by $`R`$ and pads it in an orthogonal sector. Overlap with the unpadded $`O\psi`$ and average the block with its adjoint. This gives the real diagonal generator $`\sqrt m\sum_j z_jy_j/R`$ on the support, using a constant number of controlled calls even for complex $`O`$.

[Qubitization](../references/README.md) for time $`R`$ produces the phase to trace error at most $`\epsilon/4`$ with

```math
O(\sqrt{mn}+\log(1/\epsilon))=O(\sqrt{mn})
```

calls. A sufficiently small multiple of $`\epsilon^2`$ in block error suffices, since for a unitary target the squared clean isometry error is at most twice the block error. The preparation error is paid once by contractivity of the whole subsequent interaction.

For the rest of the proof take the ideal program $`\Psi=D\Phi`$. On $`\Phi`$ the phase agrees with the product of rotations

```math
D=\bigotimes_{j,r}\exp(-i\theta_j Y),\qquad
\theta_j=\sqrt{m/L}\,y_j.
```

The smooth filter limits the frequencies used by the oracle while keeping the initial number of computational ones small. This second property is what lets us read a column from the rotated state.

### Initial number moments

Let $`H_j`$ count computational ones in group $`j`$, $`H=\sum_j H_j`$, and define the collective lowering operators

```math
b_j=L^{-1/2}\sum_r (|0\rangle\langle1|)_{jr}.
```

Cauchy–Schwarz within each group gives $`\sum_j b_j^\dagger b_j\le H`$. The commutator is $`[b_i,b_j^\dagger]=\delta_{ij}(I-2H_j/L)`$. For a unit vector $`x`$, put $`b_x=\sum_j\overline{x_j}b_j`$. Consequently, for any vector $`\phi`$,

```math
\|b_x^\dagger\phi\|^2
\le\|b_x\phi\|^2+\|\phi\|^2
\le\langle\phi|(H+I)|\phi\rangle.
\tag{2}
```

For a single qubit $`i=(j,r)`$ the number projection $`P_i`$ is half the identity minus half the sign flip in the $`Y`$ basis. The function $`F(w)=f(\|w\|^2)`$ has gradient and Hessian bounded in norm independently of the number of markers. Indeed the Hessian is $`2f'I+4f''ww^{\mathrm{T}}`$, with derivatives supported where $`\|w\|\le2`$. A flip moves $`w`$ by length $`d_i=2|a_j|/\sqrt{nL}`$. Flips at distinct qubits give additive displacements, even in the same group. Integrating the first and mixed second derivatives over these displacements bounds the finite differences by $`O(d_i)`$ and $`O(d_i d_\ell)`$ for $`i\ne\ell`$.

The normalization of $`\Phi`$ costs at most a factor $`\sqrt2`$. By commutativity and idempotence of the projections,

```math
\langle H^2\rangle_\Phi
=\sum_i\|P_i\Phi\|^2+\sum_{i\ne\ell}\|P_iP_\ell\Phi\|^2
=O(1),
```

since $`\sum_i d_i^2=4`$. Global sign reversal leaves $`F`$ invariant. This is computational parity, so $`\langle b_j\rangle_\Phi=0`$ for every $`j`$.

### Moments after translation

Write $`c_j=\cos\theta_j`$, $`s_j=\sin\theta_j`$ and $`h_j=\sqrt L\,s_jc_j`$ in this calculation. Direct conjugation gives

```math
\begin{aligned}
D^\dagger b_jD&=c_j^2 b_j-s_j^2 b_j^\dagger+h_j(I-2H_j/L),\\
D^\dagger H_j D&=\cos(2\theta_j)H_j+h_j(b_j+b_j^\dagger)+L s_j^2I .
\end{aligned}
```

The sine remainder and $`\|y\|\le1`$ give

```math
\begin{aligned}
\|h\|&\le\sqrt m,\qquad
\|h-\sqrt m\,y\|\le 2m^{3/2}/(3L),\\
\sum_j s_j^4&\le m^2/L^2,\qquad
\left|L\sum_j s_j^2-m\|y\|^2\right|\le m^2/(3L).
\end{aligned}
```

In the first conjugation identity, the lowering column has squared norm at most $`\langle H\rangle_\Phi`$ on the initial state. By (2) the weighted raising column has squared norm at most $`\sum_j s_j^4\langle H+I\rangle_\Phi`$. The column with entries $`h_j H_j/L`$ has norm on $`\Phi`$ at most $`\|h\|\|H\Phi\|/L`$. Taking expectations eliminates both lowering and raising terms by parity. Using $`L=m^2`$ gives

```math
\begin{aligned}
\sum_j\|(b_j-\sqrt m\,y_j)\Psi\|^2&=O(1),\\
\|\langle b\rangle_\Psi-\sqrt m\,y\|&=O(m^{-1/2}).
\end{aligned}
```

For the adjoint put $`A_x=\sum_j\overline{x_j}(b_j-\sqrt m\,y_j I)`$. Centering leaves the commutator unchanged. Uniformly over unit $`x`$,

```math
\|A_x^\dagger\Psi\|^2
\le \|A_x\Psi\|^2+1
\le \sum_j\|(b_j-\sqrt m\,y_j)\Psi\|^2+1.
```

This avoids any factor equal to the number of markers.

Now sum the second conjugation identity. The diagonal number term has norm on $`\Phi`$ at most $`\|H\Phi\|`$ by simultaneous diagonalization. The linear term has norm at most $`2\|h\|\sqrt{\langle H+I\rangle_\Phi}`$ by (2). With the scalar remainder this yields

```math
\|(H-m\|y\|^2)\Psi\|=O(\sqrt m).
\tag{3}
```

### A globally bounded column

Write $`b`$ for the column with entries $`b_j`$. To enforce the norm bound on every input, define

```math
T=\lfloor\kappa^2 m\rfloor,\quad
Q=\mathbf{1}_{H\gt T},\quad Q'=\mathbf{1}_{H\ge T},\quad
C=b(I-Q)/\sqrt m .
```

The inequality $`b^\dagger b\le H`$ implies $`\|C\|^2\le T/m\le\kappa^2`$. For sufficiently large $`m`$, $`T/m`$ exceeds one by a fixed positive amount. Thus on $`x\ge T`$,

```math
1+x/m\le c_\kappa(x/m-\|y\|^2)^2
```

with a constant uniform in $`y`$. By (3) the whole weighted tail satisfies

```math
\langle(1+H/m)Q'\rangle_\Psi=O(1/m).
```

The removed forward term has squared norm at most $`\langle HQ\rangle_\Psi/m=O(1/m)`$. A raising operator increases the total count by one, hence $`Qb_x^\dagger=b_x^\dagger Q'`$. By (2),

```math
\frac{\|Qb_x^\dagger\Psi\|^2}{m}
\le\frac{\langle(H+I)Q'\rangle_\Psi}{m}=O(1/m).
```

For the mean, lowering the discarded part still leaves at least $`T`$ ones, so $`b_jQ=Q'b_jQ`$. The two projections give a small factor on each side of the matrix element.

```math
\frac{\|\langle bQ\rangle_\Psi\|}{\sqrt m}
\le\|Q'\Psi\|\,\frac{\|bQ\Psi\|}{\sqrt m}=O(1/m).
```

Combining these estimates with the translated moments proves (1) for the bounded column. All constants are independent of the marker dimension. Taking $`c`$ large enough in $`m=\lceil c k^2/\epsilon\rceil`$ leaves room for the single phase preparation error. The joint program costs $`O(K\sqrt n)`$ calls for either objective. For a real objective one can choose the cheaper of this construction and the direct $`O(K^2)`$ program.
