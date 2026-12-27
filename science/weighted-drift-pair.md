# Two reflections at a prescribed distance

[Objective drift](weighted-drift.md) · [Disjoint sign tests](weighted-fresh.md) · [Checks](../verification/verify_weighted_drift.py)

The [arbitrary-loss pair](weighted-fresh.md#open-a-formerly-empty-subtree) has operator distance $`\sqrt{3-\sin(2\beta)}`$, from the inner product of its two unit normals. To test much smaller drift, we rotate two negative eigenspaces of dimension two. We choose the first objective by a fixed point so it generates precisely the update used to construct the pair.

Use the [drift notation](weighted-drift.md#bias-below-the-cube-root-call-scale) with $`n\ge3`$ and zero initialized helpers. We prove the lower bound $`E_-`$ even for incompatible Hermitian contractions on one common pre-measurement state and with all work discarded.

## Four coordinates

Use the all-zero old tree, $`W=I`$. As in the [two-device lower bound](weighted-fresh.md), put $`m=\lfloor n/3\rfloor`$ and choose $`k,h,\ell`$ independently and uniformly from consecutive blocks of $`m`$ depths, starting at depth one. Use the leftmost markers $`e_k,e_h`$ and the marker $`e_j`$ at depth $`\ell`$ reached by going right only at $`h`$. Their labels are $`2^{n-k}`$, $`2^{n-h}`$ and $`2^{n-h}+2^{n-\ell}`$. The old incoming amplitudes are $`1,1,0`$ respectively. Given $`k,h`$, there remain $`m`$ equally likely orthogonal choices for $`e_j`$.

Choose $`0\lt t\le1`$ and write $`p=\sqrt{1-t^2}`$ locally in this section. First take all signs positive. For $`0\le K\le\beta p`$, $`0\le H\le\beta t`$, put

```math
U=R_{xh}(-H)R_{xk}(-K),\quad
s=\cos K\sin H,\quad f=(1+s^2)^{-1/2},\quad b=sf,
```

where each rotation has first column $`(\cos\theta,\sin\theta)^T`$ in the indicated plane. Put $`r=f e_k-b e_j`$, $`z=b e_k+f e_j`$. In the ordered orthonormal basis $`(x,z,r,e_h)`$ define

```math
C=\begin{pmatrix}p&-t\\t&p\end{pmatrix},\qquad
O_0=\begin{pmatrix}0&C^T\\ C&0\end{pmatrix},\qquad
Q_0=\begin{pmatrix}0&I_2\\ I_2&0\end{pmatrix}.
```

Extend both by the identity outside the four-space. Set $`O=U O_0 U^T`$ and $`Q=U Q_0 U^T`$. Both are real reflections. For any choice of $`K,H`$,

```math
\|O-Q\|=\|C-I_2\|=J(t),\qquad U^T Q U x=r.
```

In fact the distance on $`Ux`$ is also $`J(t)`$. Set $`t=d`$ when $`d\gt 0`$. For $`\delta\ge\sqrt2`$ we use $`t=1`$ and the pair is still admissible. At $`d=0`$ the bias lower bound is zero without a construction.

## The first objective generates the frame

Let $`v=Ox`$. We need $`K=\beta v_k`$, $`H=\beta v_h`$. The $`x`$ entry has no marker, and $`v_j`$ produces no step because $`a_j=0`$. Hence these are the only equations.

The coordinates of $`U^Tx`$ in the displayed basis are $`(A,D,B,C_0)`$, where

```math
A=\cos K\cos H,\qquad B=f\sin K\cos H,\qquad
D=b\sin K\cos H=sB,\qquad C_0=\sin H .
```

For $`V=O_0U^Tx`$ the four coordinates are $`(pB+tC_0,-tB+pC_0,pA-tD,tA+pD)`$. Write $`T_k=\langle e_k,V\rangle=p(fA+bC_0)-t(fD+bB)`$. It satisfies

```math
.93p\le T_k\le p .
```

Indeed $`f\ge.99`$, $`A\ge.98`$, $`B\le K\le\beta p`$, $`b\le\beta`$ and $`D\le\beta^2p`$. For the upper bound, $`fA+bC_0\le1`$ by Cauchy–Schwarz. Thus $`v_k=\cos K\,T_k-\sin K\,V_x\in[0,p]`$ since $`0\le V_x\le1`$ and $`.99\cdot.93-\beta\gt 0`$. Direct substitution of $`D=\cos K\sin H\,B`$ gives

```math
v_h=t\cos K\cos(2H)-
 \sin H\,[\sin K\,T_k+p\cos K\,B(1-\cos H)] .
```

It follows that $`v_h\le t`$ and

```math
v_h\ge t[(1-\beta^2/2)(1-2\beta^2)-\beta^2(1+\beta^2/2)]\gt .94t .
```

So $`(K,H)\mapsto\beta(v_k,v_h)`$ preserves the closed rectangle. It is a contraction. Along any line segment the derivative of $`U`$ has norm at most the Euclidean speed in $`(K,H)`$, since the two infinitesimal rotations in the three-space have orthogonal axes. The moving basis rotates by $`\arctan s`$ with $`\|\nabla s\|\le1`$. Conjugating a fixed orthogonal matrix by the product of the two basis changes therefore has derivative norm at most four times that speed. The map has Lipschitz constant at most $`4\beta\le1/2`$. This includes the degenerate rectangle at $`t=1`$, where $`K=0`$ and $`v_h=\cos(2H)`$. The unique fixed point supplies a legitimate pair.

At that point $`\sin H\le\beta v_h`$, so the subtracted term in $`v_h`$ is at most $`\beta^2v_hp^2(1+\beta^2/2)`$. Hence

```math
\begin{aligned}
\frac{s}{\beta t}
&\ge\frac{\cos^2 K\cos(2H)\operatorname{sinc}(H)}
 {1+\beta^2p^2(1+\beta^2/2)}\\
&\ge 1-\beta^2\big[(2+\beta^2/2)p^2+(13/6)t^2\big]
\ge1-13\beta^2/6 .
\end{aligned}
```

The second inequality uses $`\cos^2 K\ge1-K^2`$, $`\cos(2H)\ge1-2H^2`$, $`\operatorname{sinc}H\ge1-H^2/6`$ and $`1/(1+u)\ge1-u`$ for $`u\ge0`$.

## Test two coordinates

Choose independent uniform signs $`\tau,\omega,\lambda`$. Conjugate both objectives by the diagonal sign matrix on $`(x,e_k,e_h,e_j)`$ with entries $`(1,\tau,\omega,\lambda)`$. The resulting update is the same conjugation of $`U`$ because only splits $`k,h`$ can move. The new incoming amplitudes at $`k,j`$ are $`1,-\omega s`$. Therefore

```math
g_k=\tau f,\qquad g_j=\omega\lambda sb,\qquad
\tau g_k+\omega\lambda g_j=\sqrt{1+s^2}.
```

We extend the [orthogonalization across query times](weighted-fresh.md#separate-the-port-directions-across-time) to both negative directions at once. Fix the independent classical choices. Use a maximally mixed borrowed input of dimension $`B`$ with input isometry $`J_{\rm in}`$ and normalized squared norm $`\|M\|_B^2=\operatorname{Tr}(M^\dagger M)/B`$ at any width.

In the interaction picture, concatenate the four port insertions at slot $`u`$ into $`E_u`$ in order $`(x,k,h,j)`$. The whole call is

```math
C_u=I-2E_u(P_{\rm neg}\otimes\Pi_u)E_u^\dagger ,
```

where $`P_{\rm neg}`$ is the selected reflection's negative projector in these marker coordinates and $`\Pi_u`$ is the enabling side projection. This includes inverse and controlled calls. The two negative directions use one query.

As in the linked proof, keep the span of the input and all root insertions. For $`k,h,j`$ in order, project every insertion of that label off the previous spans, then add their joint span. Write $`\widehat E_u`$ for the modified concatenation. Its blocks are contractions with ranges orthogonal between different labels even at different times. Hence the concatenation is contractive. The previous dimension at each stage is at most $`B+3qB`$. Summing the three squared block errors using conditional uniformity gives

```math
\mathbb E\|E_u-\widehat E_u\|_B^2\le3(1+3q)/m .
```

The compressed positive factor $`\widehat E_u(P_{\rm neg}\otimes\Pi_u)\widehat E_u^\dagger`$ lies between zero and identity. Thus $`\widehat C_u`$ is contractive. Expanding the two changed factors gives $`\|C_u-\widehat C_u\|_B\le4\|E_u-\widehat E_u\|_B`$. Telescoping on $`J_{\rm in}`$ bounds the root mean square output displacement by $`4q\sqrt{3(1+3q)/m}`$.

The negative projectors transform by the same sign conjugation as the reflections. The orthogonalization is independent of signs, so the modified calls share one conjugation by signs on the three new spans. These cancel between slots and fix the input. The [disjoint-pair estimate](weighted-fresh.md#the-two-readouts-use-disjoint-pairs) now applies unchanged. The first score pairs the unsigned sector with $`k`$, the second pairs $`h`$ with $`j`$. Their sign-averaged sum is at most one, and restoring the true output costs at most four times the displacement. Average also over locations and circuit choices. Since the two test coefficients have Euclidean norm $`\sqrt2`$,

```math
\sqrt{1+s^2}-1-\sqrt2 E_n\le16q\sqrt{3(1+3q)/m}.
```

The right side vanishes for $`q=o(n^{1/3})`$. With $`t=d`$ we have $`s\ge s_0`$ and get $`\liminf E_n\ge E_-`$. If the requested bias is $`\epsilon\lt E_-`$, then $`q\ge1`$. Squaring and using $`1+3q\le4q`$ gives

```math
q^3\ge\frac{\lfloor n/3\rfloor}{3072}
 \big(\sqrt{1+s_0^2}-1-\sqrt2\epsilon\big)^2 .
```
