# Which columns does the next step identify?

[Next QBP step](next-qbp.md) · [Ordinary update](model.md#the-update) · [Gradient measurement](records.md)

Compare two real updated frames $`U,V`$ in the same chart. Denote the root by $`x`$, the prepared states by $`y=Ux,z=Vx`$ and their Jacobians by $`J,K`$. The columns of $`J`$ are $`a_j U m_j`$ with $`m_j`$ the marker ket and $`a_j`$ the signed incoming amplitude in the updated tree. Thus $`\|J\|\le1`$ and $`J^Ty=0`$. The next response is $`r_U(Q)=U^TQy`$ and the vector of half-gradients is $`J^T Qy`$. The test below varies the real reflection $`Q`$ over all calibrated choices. These statements compare ideal outputs. A lower bound on the cost of **any** implementation needs a separate [query argument](next-profile.md).

## Every column appears in the coherent response

For two updates of the same old tree let $`\alpha`$ be the largest absolute eigenangle of $`VU^T`$ and $`\delta=\angle(y,z)`$. We have $`\delta\le\alpha\le2\beta`$ since the angle path of each update has speed at most $`\beta`$ by the [generator bound](records.md#from-angle-error-to-joint-error). In particular $`\alpha+\delta\lt \pi`$. Then

```math
\boxed{\sup_{Q=Q^T=Q^{-1}}\|r_U(Q)-r_V(Q)\|_2
       =2\sin((\alpha+\delta)/2).}
```

For the two interference records divide this distance by $`\sqrt2`$. The response discrepancy lies between $`\|U-V\|`$ and $`2\|U-V\|`$. If the prepared states agree it is exactly $`\|U-V\|`$.

To see this, compare $`VU^T Q y`$ with $`Q z`$. The triangle inequality for spherical angles gives the upper bound. Take an oriented orthonormal pair $`Y`$ whose first vector is $`z`$ and in whose plane $`y`$ has angle $`\delta`$ from $`z`$. At $`\delta=0`$ complete the pair arbitrarily. Take an oriented pair $`E`$ in a plane on which $`VU^T`$ rotates by $`+\alpha`$. At $`\alpha=0`$ the claim is immediate. Rotate the basis $`E`$ within its plane so that $`Y^TE`$ is symmetric. Equality of its two off-diagonal entries is one homogeneous linear equation in the cosine and sine of the basis angle, which has a unit solution. Now exchange the columns of $`Y`$ with the corresponding columns of $`E`$. The Gram matrix is preserved, so this defines an isometry even if the columns are dependent. It squares to identity. Extend by identity on the orthogonal complement to give a real reflection $`Q`$. Then $`Qz`$ is the first column of $`E`$ and $`Qy`$ has angle $`+\delta`$ there, as required.

The complete [Hadamard outcome law](next-measurement.md#what-is-being-requested) determines $`r`$ exactly through signed parities. This injectivity alone gives no dimension-independent conversion from a small total variation error to a small Euclidean error.

## What the weighted gradients identify

For $`n\ge2`$ put

```math
D=\sup_Q\|J^TQy-K^TQz\|_2 .
```

There is a common sign $`\sigma`$ such that

```math
\|y-\sigma z\|_2\le\sqrt{24}D,\qquad
 \|J-\sigma K\|\le(1+\sqrt{24})D.
```

Conversely $`D`$ is at most the sum of those two discrepancies for either sign. For the small ordinary steps under consideration the closer sign is positive. In particular exact equality for all probes identifies the state and the signed Jacobian.

For the proof, set $`S_j=(yJ_j^T+J_j y^T)/2`$ for column $`J_j`$, and similarly $`T_j`$ for $`z,K_j`$. Since the sign of a symmetric matrix is a reflection after assigning either sign on its kernel, $`\|S_j-T_j\|_1\le D`$ in nuclear norm. Let $`\Pi_j`$ project onto the span of $`y`$ and $`U m_j`$, even if $`a_j=0`$. Then

```math
\|K_j\|_2\,\|(I-\Pi_j)z\|_2\le 2D
```

by applying the difference to $`K_j/\|K_j\|_2`$ and projecting, with the zero case automatic. Use the root split, where $`\|K_j\|_2=1`$, and a child with $`\|K_j\|_2\ge1/\sqrt2`$. The two marker directions in $`U`$ are orthogonal, so the squared distance of $`z`$ to the line through $`y`$ is at most $`4D^2+8D^2`$. The closer sign gives the claimed chord bound. Finally $`Qy`$ ranges over the entire real unit sphere by Householder reflection. Replacing $`z`$ by $`\sigma y`$ in the test costs at most $`\|y-\sigma z\|_2`$, giving the Jacobian bound. The converse follows by the triangle inequality.

## A legal three-qubit separation

Use the old signed tree with root angle $`\pi/2-d`$ and left-child angle $`\pi/2-e`$, where

```math
d=\beta/4,\qquad e=\beta\sin(d)/4 .
```

Set all other angles to zero. The three splits on the leftmost path have incoming amplitudes $`1,\sin d,\sin d\sin e`$. Write $`m_1,m_2,m_3`$ for their marker kets. For each sign take the old response in old coordinates

```math
v_\pm=-m_1/4-m_2/4\ \pm\sqrt{7/8}\,m_3 .
```

These are unit, perpendicular to $`x`$, and realized by the signed swap $`I-(x-v_\pm)(x-v_\pm)^T`$ conjugated by the old frame. The ordinary steps set the first two angles to $`\pi/2`$ exactly. They set the third angle to $`\mp t`$ with $`t=\beta\sqrt{7/8}\sin d\sin e\gt 0`$.

The first split sends all state amplitude to the right. Its derivative enters the left subtree but the second split directs that derivative away from the third split. Every split in the left subtree has zero incoming amplitude. Thus the state and **every Jacobian column** agree, as does the next half-gradient for every common probe $`Q`$. The two frames differ by $`2\sin t`$ in operator norm because they differ by a single rotation of angle $`2t`$ between common orthogonal factors. The next coherent responses can differ by exactly this much.

Perturb the two old angles and the other old splits by arbitrarily small generic amounts while retaining these response coordinates in the respective old basis. By continuity the gradient discrepancy tends to zero while the frame discrepancy tends to $`2\sin t`$. All updated incoming amplitudes can be made nonzero, since each split angle is its own old angle plus a shift depending only on ancestors. This rules out a uniform inverse estimate from gradient discrepancy to full-frame discrepancy even near nonsingular examples. The separation concerns a common next probe. Reusing two different first objectives as their own next probes would compare different functions.
