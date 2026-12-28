# Following a prescribed training trajectory

[Science guide](README.md) · [Project](../README.md) · [Sources](../references/README.md)

Use the [model](model.md) with one fixed real reflection and $`0\lt \beta\le1/8`$. The objective remains available throughout the simulation. Unlike [reusing a program](reuse.md), each iteration recomputes its response at the new point.

**Trajectory theorem.** Fix $`0\lt \beta\le1/8`$. For $`T_0`$ prescribed updates at sufficiently small fixed error, the worst-case objective cost is exponential in $`T_0`$. The upper bound implements the complete frame and the lower bound already holds for a state. The bases of these exponentials have not been matched in general.

A complementary [fixed-step-count result](hierarchy.md) lets the tree depth grow and uses a complex reflection without conjugate access. Its lower bound comes from alternating products hidden in the iterates. The instability below already occurs with a real reflection at fixed depth.

## The obstruction in one qubit

Use $`O_x=R(x)\mathrm{diag}(1,-1)`$ and start at $`\theta_0=0`$. The objective is $`\cos(2\theta-x)`$. Set $`u_t=\theta_t-x/2`$. The update is

```math
u_{t+1}=f(u_t)=u_t+\beta\sin(2u_t).
```

For $`x=0`$ the angle stays at zero. Fix $`0\lt c\lt \pi/8`$ and take $`u_0=f^{-T_0}(c)`$ on the increasing branch between zero and $`c`$, with $`x=-2u_0`$. The final angle is $`c-u_0`$. On this interval $`f(u)\ge(1+\beta)u`$. For $`\lambda=1+2\beta`$, the logarithm of $`f(u)/(\lambda u)`$ is $`O_\beta(u^2)`$ and its sum along the orbit stays bounded by the backward geometric estimate. Thus $`u_0=\Theta_{\beta,c}(\lambda^{-T_0})`$. The two objectives differ by at most $`2u_0`$ in operator norm. Replacing calls one at a time bounds the output trace distance (half the trace norm) by $`2q u_0`$ after $`q`$ calls. A constant target separation forces $`\Omega_\beta(\lambda^{T_0})`$ calls.

For this one-parameter family the exponential base is tight at fixed error. The product $`O_x Z`$ is a rotation with a known eigenbasis. Phase estimation determines $`x`$ modulo $`2\pi`$ to $`O(\epsilon/\lambda^{T_0})`$ with constant high probability using $`O(\lambda^{T_0}/\epsilon)`$ calls. Iterating the scalar recursion with that value incurs at most $`(\lambda^{T_0}+1)|\delta x|/2`$ angle error, with the nearest periodic representative. This gives the matching fixed-accuracy state bound, allowing a constant failure probability as small as the fixed error requires.

## Why an exponential upper bound can be uniform in the number of controls

For every interval $`I`$ of depths, including the empty one, implement the zero-work block of $`W(\mathbf{1}_I\theta_t)`$, preserving $`I`$ coherently. At a new step, use [the one-step construction](compiler.md) with the *masked* old tree but increments given by the *full* old gradient masked to $`I`$. The unmasked frame is available as one interval. A prefix gives each signed incoming amplitude. A suffix intersected with $`I`$ supplies each required subtree. This closes the recursion without an oracle for the new angles.

Let $`w_d`$ be the sum of absolute scalar weights at degree $`d`$ before amplification. All other factors are block contractions. For $`r=3/2`$ the majorant from [the one-step construction](compiler.md) gives

```math
\sum_d w_d r^d\le 1+\frac{4h(r)}{1-2h(r)}\lt\infty,\qquad
h(r)=2(e^{\beta r}-1).
```

To target block error $`\delta\lt 1`$, at degree $`d`$ ask the preceding step for block error $`\delta_d=\delta e^{bd}/K_0`$, with $`b=\log(r)/2`$ and large numerical $`K_0`$. Omit terms with $`\delta_d\ge1`$. Each branch has at most $`c_0(d+1)`$ earlier calls and fresh-work block products. Telescoping bounds its error by $`c_0(d+1)\delta_d`$, also covering omissions. The amplification polynomial has a constant operator Lipschitz bound by telescoping its finitely many products of the block and its adjoint. Since $`\sum_d w_d(d+1)e^{bd}`$ is bounded, $`K_0`$ can absorb the whole error multiplier. Only the final output needs a leakage guarantee.

Pad coherently selected branches to the longest query list, routing registers to a common port and enabling each primitive type conditionally. Nonquery control logic can be expensive. If $`Q_t`$ counts calls to both the objective and the original interval-controlled frame, $`Q_0=1`$ and

```math
Q_t(\delta)\le C\max_{d:\delta_d\lt 1}(d+1)Q_{t-1}(\delta_d).
```

On any maximizing path, $`b\sum_i d_i \lt \log(1/\delta)+T_0\log K_0`$. Apply the arithmetic-geometric mean inequality to $`\prod_i(d_i+1)`$. Taking $`\delta=\epsilon^2/2`$ gives the clean-isometry upper bound

```math
Q_{T_0}\le\left[C'\left(1+\frac{\log(1/\epsilon)}{T_0}\right)\right]^{T_0}.
```

Indeed a unitary with zero-work block within $`\delta`$ of a unitary target has clean-isometry error at most $`\sqrt{2\delta}`$. For the matching one-angle bound, coherent phase estimation can also control a calculated rotation and then be reversed. Demand failure probability $`O(\epsilon^2)`$ and an $`O(\epsilon)`$ good-event angular error. Before uncomputing the estimate, the squared vector error is at most the squared good error plus four times the bad probability. This costs only a constant additional factor for fixed precision.

The recursion counts every invocation afresh. It establishes neither an efficient controller synthesis nor a lower bound on finding a good minimum by other means.

**Interpretation.** The hard pair starts near an unstable stationary point. For $`\beta=1/8`$ and $`c=1/4`$, at 128 steps the objective angles differ by about $`2\times10^{-13}`$ while the final state trace distance (half trace norm) is about 0.247. No optimality of this trajectory as a solver is assumed. Deciding which stability promises permit long, inexpensive trajectories remains open. For the weaker goal of reaching a score, see the [growing single-reflection example](score.md#a-growing-number-of-steps).
