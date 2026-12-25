# Below the threshold with only borrowed qubits

[Live threshold](threshold.md) · [Lower bound at equality](endpoint.md) · [Finite checks](../verification/verify_scaling.py)

**A circuit with no initialized helpers.** For $`0\lt \beta\le1/8`$, live error $`\beta^2/4\lt \epsilon_*`$ is achievable on every old tree with $`O_\beta(\log^2(n+1))`$ controlled calls. Only $`\log_2\log_2(n+1)+O_\beta(1)`$ borrowed qubits are needed. All estimates use joint operator norm. Known gates are unrestricted.

The [live model](threshold.md#the-sharp-infimum) allows controlled calls to the unknown real reflection, with a circuit fixed before the objective is chosen. The bound holds for the whole frame, including literal phase and return of arbitrary entangled work. The [matching lower bound](live-law.md) proves this call order optimal at $`\beta^2/4`$, even with unlimited borrowing. The [general construction](live-construction.md) handles every fixed positive error strictly below the threshold. At equality a [different construction](endpoint-rate.md) attains the optimal order $`\Theta_\beta(\log\log n)`$ with unrestricted borrowing.

The idea is to retain the first effect of order, the commutator. A borrowed register lets us compare marker positions in a sum. We also have to control what happens when the comparisons run one after another.

For the [threshold](threshold.md) comparison put $`z_*=z(\beta)`$ and $`F(z)=\pi/2+\arctan z`$. Then choosing $`b=0`$ in the scalar maximum gives $`z_* F(z_*)\ge\beta^2/4`$. Since $`F(.14\beta^2)\lt 1.58`$, we have $`z_*\gt .14\beta^2`$ and $`\epsilon_*=2z_*/\sqrt{1+z_*^2}\gt \beta^2/4`$.

## Keep only a fixed number of chains

In the [old frame](model.md) set $`H=W^TOW`$, $`\rho_j=m_j^THx`$ for the real reflection $`O`$, root $`x`$ and fresh markers $`m_j`$. Then $`\sum_j\rho_j^2\le1`$. Factoring out $`W`$ leaves the ordered exponentials of $`\beta\rho_j(v_jm_j^T-m_jv_j^T)`$, where $`v_j=W^T\Pi_j Wx`$ and $`\Pi_j`$ selects descendant leaves. Indeed those leaves receive the incoming amplitude times the propagated left anchor. Pulling it back gives a vector on the root and earlier markers.

Label nodes by $`\lfloor\|v_j\|^2/w\rfloor`$ for $`w`$ between $`w_0/2`$ and $`w_0`$, avoiding positive label ties as in the [grouping argument](initialization.md#group-markers-with-similar-incoming-vectors). Discard label zero and merge adjacent equal positive labels. Child labels sum to at most the parent label, so each group is a chain. After contraction a subtree of positive label $`l`$ has at most $`2l-1`$ groups by induction. A sole surviving child has strictly smaller label. With two children use the sum bound. Process groups consecutively, parents first, as incomparable splits commute. Replace each vector by its group top, or zero if discarded. Nested projections give vector error $`\le\sqrt w`$.

Scale all generators by $`s\in[0,1]`$. For a prefix product $`V`$, the derivative $`V^TV'`$ sums the generators conjugated by preceding prefixes, which fix each fresh marker. The pulled-back vectors differ by at most $`\sqrt w+e(s)`$, where $`e`$ is the largest prefix error. The lower rows are distinct and a real skew norm is at most its Frobenius norm divided by $`\sqrt2`$. Differentiating one prefix times the other's inverse yields $`e(t)\le\int_0^t\beta(\sqrt w+e(s))\,ds`$. Choose $`w_0`$ small enough that $`e(1)\le(e^\beta-1)\sqrt w\lt .01\beta^2`$.

## Keep the pairwise commutators

In one group write $`v_{\rm top}=\gamma u/\beta`$ with $`u`$ unit and $`0\lt \gamma\le\beta`$. Put $`\theta_i=\gamma\rho_i`$, $`g=\|\theta\|`$, $`A_i=\theta_i(um_i^T-m_i u^T)`$, $`A=\sum_i A_i`$. Replace the product by $`e^Ae^B`$ with

```math
\begin{aligned}
B=\tfrac12\sum_{i\gt j}[A_i,A_j]=-\tfrac{\gamma^2}2 S,\\
 S_{ij}=\operatorname{sgn}(i-j)\rho_i\rho_j
\end{aligned}
```

on markers. Both expansions through degree two equal $`I+A+A^2/2+B`$. Every scaled prefix within this chain satisfies $`\|V^{(k)}\|\le k!g^k`$ by induction. The distinct rows give $`\|(V^TV')^{(j)}\|\le j!g^{j+1}`$ from order $`j`$ of earlier prefixes. Apply Leibniz to $`V'=V(V^TV')`$. Each of $`j+1`$ terms at derivative order $`j+1`$ costs at most $`j!g^{j+1}`$. Thus the true remainder is at most $`g^3`$.

For the replacement use $`\|A\|=g`$, $`\|B\|\le g^2/2`$ and expand

```math
\begin{aligned}
e^Ae^B&=e^A+B+(e^A-I)B\\
&\quad+e^A(e^B-I-B).
\end{aligned}
```

The remainder is at most $`g^3/6+g^3/2+g^4/8`$ by unitarity. Summing both costs gives at most $`1.7\beta^3`$ since $`\sum g^2\le\beta^2`$.

## Read the first differing bit

In each chain index its markers locally from zero with $`L=\lceil\log_2 n\rceil`$ bits, most significant first, using $`L=1`$ if necessary. Cycle through these levels $`d=cL`$ times, for a fixed positive integer $`c`$. Each of the $`N=dL`$ rows $`s`$ has its own bit $`b_i`$ and preceding prefix $`p_i`$ for marker $`i`$. Assign an independent uniform orthogonal matrix $`U_{s,p}`$ of size $`D=2^\ell`$ to each row and prefix. They act on the same $`\ell`$ borrowed qubits. Put

```math
\begin{aligned}
M_s(i,j)=(b_i-b_j)U_{s,p_i}U_{s,p_j}^T,\\
 (R_s)_{ij}=\rho_i\rho_j M_s(i,j).
\end{aligned}
```

Each real skew $`R_s`$ has norm at most one by bounding its blocks by $`|\rho_i\rho_j|`$. For each pair, the first differing bit contributes $`\operatorname{sgn}(i-j)I`$ exactly once per cycle if $`i\ne j`$. Earlier bits contribute zero. Later nonzero terms are uniform orthogonal matrices, with either sign. Thus $`\sum_s\mathbb E R_s=d S\otimes I`$.

## One choice of matrices works for all responses

For a uniform orthogonal $`U`$ and real unit vectors $`a,b`$, the variable $`a^TUb`$ has odd moments zero and even moments

```math
\mathbb E(a^TUb)^{2k}=\frac{1\cdot3\cdots(2k-1)}{D(D+2)\cdots(D+2k-2)}.
```

This follows by writing a standard Gaussian as its independent radius and direction and dividing their coordinate and radial moments, obtained by integration by parts. The exponential series gives moment generating function at most $`e^{t^2/(2D)}`$ at real $`t`$.

Consequently if centered matrix increments $`Y_s`$ have conditional scalar moment generating functions bounded by $`e^{t^2K^2/(2D)}`$ for every such pair, then for $`m`$ increments

```math
\begin{aligned}
\Pr\Big\{\Big\|\sum_sY_s\Big\|\gt 10K\sqrt m\Big\}\\
{}\le 2\cdot9^{2D}e^{-25D/2}.
\end{aligned}
```

Iterate conditional expectations and optimize the exponential tail at $`5K\sqrt m`$ in either sign. A maximal $`1/4`$-separated subset of the real unit sphere is a net of size $`\le9^D`$ by disjoint balls of radius $`1/8`$. Testing both vectors on it loses at most half the norm.

Apply this with $`K=1`$ to $`M_s(i,j)-\mathbb E M_s(i,j)`$ on every contiguous interval and pair. The failure probability per test decreases exponentially in $`D`$. For the full interval the resulting bound gives

```math
\Big\|d^{-1}\sum_s R_s-S\otimes I\Big\|\le 10\sqrt N/d=10/\sqrt c .
```

Indeed for any matrix $`T`$ with $`\|T_{ij}\|\le u|\rho_i\rho_j|`$ on its blocks, the triangle inequality gives $`\|(Ty)_i\|\le u|\rho_i|\sum_j|\rho_j|\|y_j\|`$. Hence $`\|T\|\le u\sum_i\rho_i^2\le u`$ by Cauchy–Schwarz. This argument works for arbitrary joint inputs on data and borrowed space.

## The order within the product also matters

On an interval $`J`$ of $`m`$ rows, at most $`1+m/L`$ terms per pair have nonzero mean. Since $`m\le cL^2`$, the preceding estimates give

```math
\begin{aligned}
\Big\|\sum_{s\in J} M_s(i,j)\Big\|\le K_c\sqrt m,\\
 K_c=11+\sqrt c .
\end{aligned}
```

We also need the ordered second term. Fix $`J,i,k,j`$ and set $`H_t=\sum_{s\in J,\,s\lt t}M_s(i,k)`$. Replace $`H_t`$ by zero whenever $`\|H_t\|\gt K_c\sqrt m`$. This decision uses only earlier rows. For the resulting $`\widetilde H_t`$, the increments

```math
\widetilde H_t\big(M_t(k,j)-\mathbb E M_t(k,j)\big),\qquad t\in J,
```

satisfy the conditional estimate with $`K=K_c\sqrt m`$ by independence of the current row. Their sum has norm at most $`10K_c m`$ except with the same failure bound. There are $`O(n^3 N^2)`$ tests of both kinds combined, counting intervals, pairs and triples. As $`2\ln 9\lt 25/2`$, a power of two $`D=O_c(\log(n+1))`$ suffices for a union bound below one. Fix a successful choice. Then no truncation occurs. The mean terms add at most $`K_c\sqrt m(1+m/L)`$, giving

```math
\Big\|\sum_{s\lt t,\ s,t\in J} M_s(i,k) M_t(k,j)\Big\|\le K_c^2 m.
```

Use the same table of tags on $`n`$ local indices for every chain by padding unused weights with zeros. The random choice proves existence. The circuit uses the chosen matrices deterministically. All tests involve only known matrices. The same tail proof works for non-strict failure events. One may therefore search classically for a strict solution among a dense set of orthogonal matrices.

## From two coefficients to a unitary product

For $`P_J(h)=\prod_{s\in J}e^{hR_s}`$ with smaller indices on the left, write its quadratic Taylor polynomial as $`Q_J=I+hF_J+h^2G_J`$. We have

```math
\begin{aligned}
\|F_J\|\le K_c\sqrt m,\\
 G_J=\tfrac12\sum_{s\in J}R_s^2+\sum_{s\lt t,\ s,t\in J}R_sR_t,\\
 \|G_J\|\le(K_c^2+1/2)m.
\end{aligned}
```

Indeed the double sum has blocks bounded by $`O_c(m)|\rho_i\rho_j|\sum_k\rho_k^2`$ by the triple estimate. These bounds hold simultaneously for every $`\rho`$.

For $`z=|h|\sqrt m`$ sufficiently small depending only on $`c`$, $`\|P_J-Q_J\|\le C_c z^3`$. To prove it, bisect into nearly equal intervals $`A,B`$. Multiplication gives $`\|Q_AQ_B-Q_J\|=O_c(z^3)`$ from degrees three and four. By unitarity of $`P_B`$,

```math
\begin{aligned}
\|P_AP_B-Q_AQ_B\|\\
{}\le\|P_A-Q_A\|+\|Q_A\|\|P_B-Q_B\|,
\end{aligned}
```

where $`\|Q_A\|\le1.05`$ by reducing the allowed $`z`$. Their cubed scales sum to at most $`.74 z^3`$ since both length fractions lie in $`[1/3,2/3]`$. As $`1.05(.74)\lt 1`$, a fixed $`C_c`$ closes induction, starting with the scalar exponential remainder for one row.

## Choose the scales before seeing the response

For any fixed real time $`t`$, use the whole interval with $`h=t/(rd)`$ and repeat its product $`r`$ times. Since $`|h|\sqrt N=|t|/(r\sqrt c)`$, the preceding expansion gives

```math
\begin{aligned}
\Big\|P_{[1,N]}(h)^r-e^{tS}\otimes I\Big\| \\
{}\le O_c\big(t^2/(rc)\big)+10|t|/\sqrt c.
\end{aligned}
```

Indeed each product and $`e^{h\sum R_s}`$ differ from $`I+h\sum R_s`$ by $`O_c(h^2N)`$. Telescope and use the Lipschitz bound for exponentials of skew matrices. Choose $`c`$, then $`r`$, large constants at the desired fixed tolerance, uniformly for $`t=-\gamma^2/2`$.

## Pay a constant number of calls per row

For bit $`b=0,1`$ let $`C_b=\sum_{i:b_i=b}\rho_i |m_i\rangle\otimes U_{s,p_i}`$ and $`K_b=C_b\langle u|-|u\rangle C_b^\dagger`$. Disjoint marker sets give $`R_s=[K_0,K_1]`$ with zero anchor block. Untagged columns on the entire chain also give $`A`$ after scaling by $`-\gamma`$.

The [four conjugates](initialization.md#four-conjugates-per-group) express each column generator as a sum of four skew terms with exactly accessible exponentials. For the selected marker projector $`P`$, put $`X=xx^T`$, $`D_0=I-2P`$, $`Z=I-2X`$. Then

```math
\begin{aligned}
4(PHX+XHP)&=H-D_0HD_0\\
&\quad-ZHZ+D_0ZHZD_0.
\end{aligned}
```

Use $`H\otimes Z_h`$ with a separate borrowed Pauli $`Z_h`$. In sector $`\zeta=\pm1`$ conjugating by phase $`\mathrm i\zeta`$ on $`P`$ turns $`-\mathrm i\zeta(PHX+XHP)`$ into $`PHX-XHP`$. Move $`x`$ to $`u`$ fixing this chain’s markers and attach the tags. For $`e^{\mathrm i tH\otimes Z_h}`$ sandwich $`e^{\mathrm i tZ_h}`$ between two controlled $`H`$ calls with control in the Hadamard basis. The control flips exactly in the negative eigenspace.

## Make the local errors summable

Set $`a=\sqrt{|h|}`$. Use $`e^{aK_0}e^{aK_1}e^{-aK_0}e^{-aK_1}`$ with each column exponential split into forward and reverse half steps. Symmetry cancels degree two in each split logarithm. Multiplication gives a word $`F`$ with $`\log F(a)=a^2R_s+O(a^3)`$. For $`k=3,4`$ successively replace the current word by

```math
\begin{aligned}
&F(pa)^2F(qa)^{-1},\\
&q=2^{1/k}p,\qquad 2p^2-q^2=1.
\end{aligned}
```

Leading terms commute, so mixed commutators start above degree $`k`$ and the degree-$`k`$ error cancels by $`2p^k=q^k`$. Taylor remainders are uniform by bounded norms and fixed word lengths. Invert for negative $`h`$. Thus $`O(1)`$ calls give $`O(|h|^{5/2})`$ error per row, totaling $`O_{c,t}(L^{-1/2}r^{-3/2})`$ over $`rN`$ rows. Increase $`r`$ as needed. For $`e^A`$ repeat the symmetric split to fixed accuracy.

Reserve $`.02\beta^2`$ total simulation error across the bounded number of groups. Restoring $`W`$ gives error at most $`(.03+1.7\beta)\beta^2\lt \beta^2/4`$. Each group uses $`O_\beta(N)`$ calls. All groups reuse the same $`\log_2 D`$ borrowed qubits and one control.
