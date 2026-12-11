# The optimal joint cost of a sparse prefix and a long activation gap

2026-12-11. In the independent prime-activation model of [the exact hazard note](kaczynski_erdos50_activation_exact_hazard_and_finite_slack_dimension_20261211.md), requiring the preceding prefix to be typical misses an order-one saving. Tilt the prefix downward and let the gap be marginally less rare; the optimum has an Euler-constant factor.

Use q_p=a(t_p)/p, t_p=log log p, with the regularity and order of a in the previous note. Define the discounted selected prefix and the residual gap by

    U(t)=Σ_(t_p≤t) B_p exp(t_p−t),        G(t)=min_(selected t_p>t)(t_p−t).

Assume D(t)=log t/a(t)−log a(t)→d with d real. Almost surely,

    liminf_(t→∞) U(t) e^(−G(t)) = exp(γ−1−d),                 (1)
    dim_H μ ≤ min{1, exp(γ−1−d)}.                            (2)

Here γ is Euler's constant and dim_H μ means the infimum dimension of a full-measure set for the law of the model's log-totient sum. In particular at d=0 we obtain dim_H μ≤0.65522…; the typical-prefix gap argument gave only the trivial bound 1 there. Equation (1) is sharp for the displayed one-gap observable. It is not a dimension lower bound or a theorem about the actual totient distribution.

## Lower cost construction

A fresh discounted prefix X_t=Σ_(t−2log j<t_p≤t) B_p exp(t_p−t), at t=t_j=4j log(j+2), has scaled log moment-generating function

    a(t)^(-1) log E exp(θ X_t) → F(θ)=∫₀¹ (exp(θ u)−1) du/u.

The same convergence holds for the first two θ-derivatives on compact real θ-intervals. Expand the Bernoulli product to first order (the quadratic probabilities sum to o(1) on the fresh block), and apply weighted Mertens summation. The integrand decays exponentially into the past, so a(t−v)/a(t)→1 for the part that survives. Fix s>0, put c=F'(−s)=(1−e^(-s))/s and I(c)=−sc−F(−s). Tilt by exp(−s X_t) and its normalizing constant. Under that probability, the mean is (c+o(1))a(t), variance O(a(t)), and for each small ε>0 the event |X_t/a(t)−c|<ε has original probability at least exp[−a(t)(I(c)+2sε+o(1))]. This follows by switching back on the event, whose tilted probability tends to one.

Take independent following blank bands of length

    L_j=log t_j/a(t_j)−I(c)−3(s+1)ε.

For large j this is positive. Their probabilities are (1+o(1))t_j^(-1) exp[a(t_j)(I(c)+3(s+1)ε)] since the integrated hazard is constant-rate to o(1) on that length. These bands and the fresh preceding blocks are disjoint across j. The joint prefix-and-blank event has probability ≫1/t_j, with divergent sum. The still earlier prefix is negligible after multiplying by exp(−2log j), by the exponential bound in the earlier note. Thus almost surely along infinitely many j the complete prefix-and-gap cost is at most

    (c+ε+o(1)) exp[I(c)+3(s+1)ε−D(t_j)].

For the dimension claim, the same events give the ball lower bounds from the earlier note, replacing the normalized code cost a(t_j) by (c+ε+o(1))a(t_j). Namely selected marks cost at most their sum of log p, inactivity costs O(A(t_j)), and the tail beyond the blank contributes within 1/Q_j with probability tending to one and eventually almost surely for the realized sample. Therefore the lower local dimension obeys this same upper bound. Take countably many ε→0, then s→∞. Since

    −F(−s)=log s+γ+E₁(s),     E₁(s)=∫_s^∞ e^(-v)dv/v,
    log c+I(c)=log(1−e^(-s))−(1−e^(-s))+γ+E₁(s)→γ−1,

we obtain the upper sides of (1) and (2).

## No smaller asymptotic observed one-gap cost

Between successive activations U(t)e^(−G(t)) is constant, so it suffices to look at activation starts, with the selected prime at t contributing 1 to U(t). Conditional on selection at t, the strictly past prefix and the future gap are independent. For u=U(t)≤a(t)^3, the probability G(t)≥log(u/r), for fixed r>0, is at most (r/u)^(a(t)) exp(o(1)) when u≥r. For u<r the latter bound is ≥1 up to a vanishing guard, so the same upper bound holds. This uses only variation of a and weighted Mertens over lengths O(log a), uniformly. For u>a(t)^3 the gap must be at least log(a(t)^3/r), giving an upper bound exp(−(3+o(1))a(t)log a(t)), summable over selected starts. 
    
We claim the uniform conditional negative moment bound, with a=a(t),

    E[U(t)^(-a) | activation at t] ≤ a^(-a)exp[(1−γ+o(1))a].

For 0<s≤a² the log Laplace transform of the past is at most −a Ein(s)+o(a), with Ein(s)=−F(−s). To see the uniformity, keep just the last 10 log a units of past in the Bernoulli log product and use log(1−x)≤−x. Weighted Mertens and slow variation replace their intensity by a, with integrated error o(a) uniformly because the integrand 1−exp(−s e^(−v)) is bounded and monotone in v. The dropped continuous integral is at most s a^(−10), uniformly. The activated prime contributes the separate factor e^(-s). In the Gamma formula for the negative moment, integrate s^(a−1) times this Laplace bound divided by Γ(a). On [e^(−a),a²], use Ein(s)≥log s+γ; the integral before Γ(a) is ≤exp(−γa+o(a))∫_(e^(−a))^(a²) e^(-s) ds/s = exp(−γa+o(a)). The smaller-s interval contributes at most e^(−a²)/a; the larger-s interval is negligible from the activated prime's e^(-s) alone. Stirling gives the claim.

If r<exp(γ−1−d), the conditional probability of U(t)e^(−G(t))≤r is therefore ≪t^(−1) exp(−η a(t)) for some η>0, since a(log a)=log t−aD(t). Both this bound and the large-u contribution are summable against activation probabilities q_p by Mertens in t. Borel–Cantelli and a countable increasing sequence of r prove the matching lower inequality in (1). At d=0 this is a genuine order-one improvement even though the extra extreme-gap length in the exact hazard frontier is only o(1) in physical time.
