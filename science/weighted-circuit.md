# Putting the hidden weights into the data register

[Weighted gradients](weighted.md) · [Target column and measurement](weighted-repeat.md) · [Borrowed comparisons](borrowed-scaling.md)

This proves the synthesis step for the repeated objective. Fix $`\beta`$, the old-tree cutoffs and a positive synthesis tolerance. The target is the real column $`F/\sqrt D`$ in [the readout](weighted-repeat.md#one-normalized-column-and-one-measurement) with the remaining amplitude on a spare label. The circuit uses $`O(\log^2(n+2))`$ objective calls with constants depending on those choices. All helper qubits can start borrowed.

The potential extra logarithms come from using a next response inside every row of an ordered comparison. We use the full updated frame only a bounded number of times. Inside comparisons a different response, obtained by a fixed product of calls, will suffice.

## Available operations

An available skew generator has an exponential at any fixed time to any fixed accuracy on the **whole** data and borrowed space at the indicated call order. In the ideal generator the work is untouched unless a tag is explicitly specified. We use the [column and commutator identities](order.md#columns-and-their-products). For a column $`C`$ on labels orthogonal to an anchor $`a`$, write

```math
K_a(C)=C\langle a|-|a\rangle C^\dagger.
```

Fixed sums and brackets of uniformly bounded available generators are available at the largest of their call orders. This follows by applying product formulas with a fixed number of factors and then approximating those factors. The number of chains is fixed at the chosen cutoffs. All label sets, including disjoint copies for intermediate formulas, fit inside the data register for sufficiently large $`n`$ because only $`O_\xi(n^2)`$ labels are used. These are subspaces of the data port, with no input condition imposed on them.

Known conjugations relocate the anchor and column or attach known block tags on borrowed space. Known contractions of a column are allowed too. Dilate the contraction into a second set of labels by a known unitary fixing the anchor, then average the resulting generator with its conjugate by a sign flip on the unwanted output labels. This is a sum of generators, with no measurement. It covers projections, real diagonal factors and copying the *support* to a different location. It does not clone an unknown input.

## Two response columns

For any Hermitian reflection $`H`$, let $`X=xx^\dagger`$, $`P`$ a selected marker projection, $`J=I-2P`$, $`Z=I-2X`$. Then

```math
PHX+XHP=(H-JHJ-ZHZ+JZHZJ)/4.
```

Use a borrowed bit with Pauli eigenvalue $`z=\pm1`$ and apply the [four conjugates](initialization.md#four-conjugates-per-group) to $`-izH`$, with phase $`iz`$ on $`P`$. This yields $`K_x(PHx)`$ as a fixed sum. The needed elementary exponentials of the signed reflection use two controlled calls by the Hadamard sandwich. A separate bit handles this operation when the reflection itself acts on other work.

For $`v`$ take $`H=W^T O W`$. For $`r`$ take $`H=U^T O U`$. Sandwich the elementary exponential for $`O`$ by [the updated frame and its adjoint](live-construction.md#when-every-helper-is-borrowed). The fixed list of exponentials needed for $`r`$ costs $`O(\log^2(n+2))`$ in total. This route to $`r`$ is used only outside the comparison below.

For the proxy, write $`\Pi_j`$ for the projection on leaves below split $`j`$, $`w_j=W^T\Pi_j Wx`$, and

```math
K_0=\sum_j v_j(m_j w_j^T-w_j m_j^T),\quad
 U_0=W e^{-\beta K_0},\qquad r^0=U_0^T O U_0 x.
```

The [frozen-generator estimate](initialization.md#no-initialized-helpers-at-error-164) gives

```math
\|U-U_0\|\le\beta^2/(2\sqrt2),\qquad
 \|r-r^0\|_2\le\beta^2/\sqrt2 .
```

For every fixed $`\zeta\gt 0`$ the same grouping proof with sufficiently small fixed width, followed by a sufficiently fine fixed product formula, gives an actual unitary word $`\widetilde U`$ within $`\zeta`$ of $`U_0\otimes I`$ at bounded call cost. With arbitrary known gates use the exact known conjugations and one borrowed Pauli bit. The completed word preserves its two sectors. Inside each sector

```math
\widetilde H=\widetilde U^\dagger O\widetilde U,\qquad
 \widetilde r^0=\widetilde H x
```

give an exact Hermitian reflection and a possibly complex unit column with $`\|\widetilde r^0-r^0\|_2\le2\zeta`$. The signed exponential for $`\widetilde H`$ uses the word and its inverse around an exact signed exponential for $`O`$. The Pauli bit for this last exponential is distinct from the sector bit. Use the **same** proxy word for every row. Its elementary operations have bounded cost and are exact for the proxy, even in superposition of sectors.

## Incoming scalars

We need $`a'_d`$ at only a bounded number of splits $`d`$, namely the chain tops and the roots of retained terminal subtrees. Let $`U_{\lt d}`$ change only strict ancestors of $`d`$, by their ordinary shifts. Let $`s_d`$ be the old unit state propagated from that split, and $`c_d=W^T s_d`$. Then

```math
a'_d=\langle c_d,W^T U_{\lt d} x\rangle.
```

This holds because the split and all its descendants are left at their old settings, while the signed amplitude reaching it depends only on its ancestors.

Both $`c_d`$ and the action of $`W^T U_{\lt d}`$ are confined to the root and strict ancestor markers, with the relative unitary acting as identity on the complement. Indeed moving each changed rotation back through the old prefix couples its fresh marker to a vector on the root and earlier ancestors. The [live construction](live-construction.md#reduce-the-tree-to-a-bounded-number-of-chains) applies with all other shift entries zero. To see the masking explicitly, select just the ancestor markers in the four conjugates, keeping the same old incoming vectors. Deleting entries reduces the response mass, leaves the grouping error bound unchanged and restricts the chain formulas by setting the deleted tangents to zero. Thus the masked relative unitary is available at the same call order.

Conjugate the known skew coupling from a spare anchor to $`x`$ by this relative unitary, which fixes the spare anchor in the ideal calculation. Project its resulting column onto $`c_d`$ and relocate to another spare label. This makes a two-label skew coupling of strength $`a'_d`$. Commuting it with a column on the destination anchor multiplies that column by $`a'_d`$ and moves the anchor. This step handles unknown signed weights even where an old incoming amplitude vanishes.

## Ordered columns at one comparison cost

Within each chain we need columns of the form

```math
C_i=u_i\sum_{j\lt i}d_j v_j^2,\qquad
 d_j=\beta^2 a_j^2,\qquad
 u_i=v_i\ \text{or}\ \widetilde r_i^0 .
```

We also need $`u_i d_i v_i^2`$ for $`u=v`$, obtained by subtracting strict from weak prefixes. The following proof charges the comparisons without a fresh initialized register and without multiplying two growing call counts.

Use separate recipient and source slots indexed from zero, with respective keys $`2i`$ and $`2j+1`$. Then a positive key difference means $`j\lt i`$. Swap even and odd roles for $`j\le i`$. Pad to a power of two and put $`z=(u,v)/\sqrt2`$ in key order, with zero padding. Its norm is at most one per sector. We first make available the skew matrix

```math
S(z)_{ab}=\operatorname{sgn}(a-b) z_a\overline{z_b}.
```

Use [first-differing-bit rows](borrowed-scaling.md#read-the-first-differing-bit) on the keys. For row $`s`$ let $`b_a`$ be its chosen bit and $`p_a`$ the preceding prefix. With the fixed orthogonal tags $`T_{s,p}`$ of that construction take

```math
R_s(a,b)= z_a\overline{z_b}\,(b_a-b_b)T_{s,p_a}T_{s,p_b}^T.
```

The [interval estimates](borrowed-scaling.md#one-choice-of-matrices-works-for-all-responses) and [product estimate](borrowed-scaling.md#from-two-coefficients-to-a-unitary-product) apply unchanged. For a fixed sector, simultaneous conjugation by the diagonal phases of $`z`$ reduces all these matrices and $`S(z)`$ to the real case with entries $`|z_a|`$. This conjugation is only for the estimate. The uniform table works in both sectors without knowing $`z`$.

In detail, for key length $`l`$, take $`N=c l^2`$ rows, $`d=c l`$ cycles and repeat the product $`R`$ times at row time $`h=t/(Rd)`$. The ideal product error is $`O_c(t^2/(Rc))+10|t|/\sqrt c`$ by [the scale choice](borrowed-scaling.md#choose-the-scales-before-seeing-the-response). For each bit class $`b=0,1`$ build a column with entries $`z_a T_{s,p_a}`$ on that class. Its skew generator is a sum of the two relocated, tagged four-conjugate expressions above, scaled by $`1/\sqrt2`$. Their elementary exponentials have bounded cost. The commutator of the class-zero and class-one generators with common anchor is $`R_s`$ and has no anchor block since their supports are disjoint. Use the [short-row formula](live-construction.md#when-every-helper-is-borrowed) to error $`O(h^2)`$ at constant cost. Its total error is $`O(RNh^2)=O(t^2/(Rc))`$. Choose $`c`$ and then $`R`$ large fixed integers. This proves availability of $`S(z)`$ in $`O(l^2)`$ calls.

Subtract the conjugate by a sign on the entire source space and divide by two. This isolates the rectangular block from sources to recipients and its negative adjoint. Multiply by two to undo the normalization of $`z`$. The block entries are now $`\operatorname{sgn}(2i-2j-1)u_i v_j`$ in the strict case. The unsigned block $`u_i v_j`$ with its negative adjoint comes directly from the two disjoint columns by a bracket. Half the sum gives a skew bridge with block $`M_{ij}=1_{j\lt i}u_i v_j`$. Commuting that bridge with the skew column on sources having entries $`d_j v_j`$ gives $`K_a(C)`$ on recipients, because the bridge sends the source column to $`C`$ and kills the spare anchor $`a`$.

Only now compare the proxy to $`r^0`$. The resulting ideal prefix column differs by at most $`2\zeta\beta^2`$ in each sector since the prefix multipliers have modulus at most $`\beta^2`$. In particular there is no per-row proxy error to sum. The tag work is returned in the comparison estimate, and the sector comparison is uniform in operator norm. This permits any fixed accuracy for the real target column.

## Normalize without learning the norm

Combine the prefix columns with the response columns, scalar couplings and known diagonal factors as in [the formulas for $`h,b`$](weighted-repeat.md#two-nearby-vectors). This gives $`K_a(F)`$ for an unused anchor $`a`$, including the known reference entry. All remaining sums and brackets have fixed size at fixed cutoffs. To prepare the normalized target, first move the supplied input $`x`$ to $`a`$ by a known permutation. Put $`s=\|F\|_2^2`$. The desired operation on this input is

```math
e^{\phi(s)K_a(F)}a=\sqrt{1-s/D}\,a+F/\sqrt D,\qquad
 \phi(s)=\frac{\arcsin\sqrt{s/D}}{\sqrt s}.
```

Use a real polynomial uniformly approximating the continuous function $`\phi`$ on $`[1,D]`$. The commutator of the same column from two different anchors gives a bridge of strength $`F^\dagger F=s`$. Another bracket multiplies the column by $`s`$. Repetition and linear combinations therefore implement the polynomial times $`K_a(F)`$ without estimating any scalar. The exponential error from this polynomial approximation is at most $`\sqrt D`$ times its uniform error.

Choose the cutoffs, polynomial degree and outer product formulas first. Then choose the accuracies of the frame simulations, comparison products and proxy so the fixed outer list meets the requested joint error. The comparison rows use the bounded word throughout. Every ideal operation returns borrowed work, or is part of a product with a joint return estimate. This proves the claimed call order for all sufficiently large $`n`$, with no initialized helper or output flag. The final [bounded readout](weighted-repeat.md#one-normalized-column-and-one-measurement) uses only the terminal POVM allowed by the model.
