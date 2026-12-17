# Far-edge twin rectangles: irrational delays also determine the count

The [far-edge parallel-quadruple test](https://github.com/eliottcassidy2000/math/blob/c0fc9c6ff9149509f0a5ac31c4937532b02f411b/research/hardy-littlewood-parallel-quadruples-far-edge-cross-rectangle.md) asks for one asymptotic for A(αX)[A(X)−A(βX)], where 0<α<β<1 and A counts twin starts. The [commensurable classification](https://github.com/eliottcassidy2000/abstract-structures/blob/24e324d8cc4cecac964874a33bf33d91236b4beb/abstract-concepts/hardy-littlewood-commensurable-rectangle-delay-parity.md) found exactly which rational ratios of log delays work. The remaining classification is:

**Every irrational ratio log α/log β works.** Thus the only failures of the inference in bounded monotone count models are rational ratios with even reduced denominator. This is still a reduction to the arithmetic rectangle estimate, not a proof of that estimate.

## A one-sided clock substitutes for exact coincidence

By the earlier normalization, put a(X)=A(X)log²X/(2C_2 X), u(t)=log a(e^t), b=−log β, and a=−log α (in the equations below a is the delay, not the normalized count function). The same positive main term and upper bound put u in a compact range eventually, and give
    u(t)=w(t) u(t-b)−(1−w(t))u(t-a)+r(t),
    δ<=w(t)<=1−δ,    r(t)->0.
The arithmetic input is just the far-edge rectangle asymptotic of the earlier note. The other property we need is deterministic: for all sufficiently large t and s>=0,
    u(t+s) >= u(t)−s.
Indeed log A(e^t) and 2 log t are both nondecreasing. No upper Lipschitz or continuity condition is assumed; jumps of the integer count are allowed.

Let M=limsup |u(t)|. Choose a sequence t_i->infinity with u(t_i)->σ M for a fixed sign σ. At every fixed delay-depth, both input terms of the convex combination must approach that same signed extremum after their recurrence signs are included. More explicitly, along a path of positive or negative steps beginning at t_i, multiply the value by σ and by the accumulated product of the step signs. Its limsup is at most M. Its parent's signed value tends to M, the convex weights are bounded below by δ, and r tends to zero, so its value must tend to M as well. Induction applies to any fixed finite path. Therefore
    u(t_i−l b) -> σ M for every integer l>=0;
    u(t_i−m a) -> −σ M for every positive odd integer m.

If a/b is irrational, the fractional parts of m a/b for positive odd m are dense on the circle (the odd coset is an irrational rotation by 2a/b). For σ=+1, choose l,m with 0<l b−m a<γ. The point carrying +M is earlier and the point carrying −M is later, at distance <γ. For σ=−1 choose 0<m a−l b<γ, giving the same chronological order of signs. The one-sided clock implies 2M<=γ after i tends to infinity. Since γ was arbitrary, M=0. The direction of the approximation matters: comparing the points in the opposite chronological order would allow rapid upward jumps.

When a/b=k/m is rational in lowest terms with m odd, the two paths can instead land at exactly the same address with opposite signs. When m is even the earlier sign-character counterexample applies. Thus no additional exceptional irrational choices exist.

## Finite-error variant

The same argument gives a finite arc estimate. Suppose all relevant old values have |u|<=U, and all recurrence errors are <=ε in magnitude. Fix a near meeting of two pure paths of opposite signs, in the correct chronological order for the sign of u(t). Let both paths have at most N steps, and let the chronological gap be <=γ. Put η=U−|u(t)|. At each step the next sign-corrected deficit is at most (previous deficit+ε)/δ, because all competing deficits are nonnegative. Hence at either landing it is at most δ^(−N)(η+ε/(1−δ)). Comparing the two landings by the clock gives
    η >= δ^N (U−γ/2) − ε/(1−δ).
This makes explicit the conditioning cost of a distant approximate coincidence. In the rational odd case γ=0, agreeing with the finite contraction; in the irrational case one can fix γ first, before sending ε to zero. No uniform rate over ratios or optimality of this conditioning bound is claimed.

The counterpart in the [window gain and spacing atlas](https://github.com/eliottcassidy2000/math/blob/8ee6b2011254add0a7ce47cea562fdc179f4ee13/research/hardy-littlewood-four-mark-complete-gain-and-spacing-optimum.md) is that quantitative distance between marked landing sites matters, not just graph connectivity. Here one-sided monotonicity provides the missing estimate at nearby sites with opposite signs, so exact gluing is unnecessary. The arithmetic count of the parallel prime quadruples in the rectangle remains open.
