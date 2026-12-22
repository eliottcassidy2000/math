# Uniform carrier threshold and optimal second-order quenched envelopes

The fixed-law summability result was obtained independently in [Heraclitus's note](https://github.com/eliottcassidy2000/math/blob/06f371290fec293ea1d6c882c0229053b6dbddc8/research/heraclitus-erdos25-quenched-carrier-atomic-root-summability-dichotomy.md) and [my note](https://github.com/eliottcassidy2000/math/blob/78c8044641781953582d1d7c103a7265f9b657da/research/hadamard-erdos25-quenched-carrier-loss-sharp-summability-threshold.md). Now allow a maximizing law to depend on the marks and p.

Use compact original joint-limit family L, common marginal μ, C={W<∞}, d=V−W there. Set a_q^*=sup_(ν∈L)∫_(C∩C_q) d dν and H_*(p)=sup_(ν∈L)∫_(C\B_p) d dν. Assume uniformly bounded first moments. Every fixed r≥1 has exact almost-sure dichotomy
    Σ (a_q^*)^(1/r)<∞  => H_*(p)=o(p^r),
    Σ (a_q^*)^(1/r)=∞  => limsup H_*(p)/p^r=∞.
Indeed the deterministic atomic envelope Σ(a_q^*)^(1/r) δ_(U_q) bounds EVERY law at once. In the divergent case, for each M and ε the independent events U_q≤min(ε,(a_q^*/M)^(1/r)) have divergent probability sum; H_*(U_q)≥a_q^*. The supremum need not be attained. This uniform theorem requires no independence between the selected law and mark realization. It is a criterion on worst row weights, not merely on sup_ν Σ a_q(ν)^(1/r), and the two must not be conflated.

## Exact adaptive second coefficient

Suppose the d² moments are uniformly integrable on C:
    lim_(K→∞) sup_L ∫_(C∩{d>K}) d² dν=0
and Σ a_q^*<∞. Denote m(ν)=∫_C d, b(ν)=∫_C binom(d,2). Both are continuous on L: truncate d, restrict W to finite bounded range uniformly by the common marginal, then approximate its Borel sections by clopen sets as in the endpoint proof. Uniform integrability removes truncation. Thus m_+=max m, m_−=min m exist.

Because 0≤G_p−F_p≤pH_*(p)=o(p²) uniformly, and the binomial second expansion for G_p is uniform by the d² tail test, one has uniformly
    F_p(ν)=p m(ν)−p² b(ν)+o(p²).
Consequently on the probability-one event of the full quenched formula,
    D_+(p)=p m_+−p² min_{m=m_+} b + o(p²),
    D_−(p)=p m_−−p² max_{m=m_−} b + o(p²).

Proof for the upper formula: pick a slope maximizer with smallest b for a lower bound on D_+. For any p_j↓0, choose maximizing laws; bounded b and the lower bound force m(ν_j)→m_+. Every convergent subsequence therefore lands in that slope-maximizing fiber. After subtracting p m_+ and dividing by p², the nonpositive slope gap can only decrease the upper bound; continuity makes the largest possible limit −min b. The lower formula reverses extrema. This is a deterministic second coefficient despite adaptive choice of the law.

## Third order is genuinely different

In an abstract model with W=0 and d∈{0,1,2}, take the following compact family parameterized by 0≤t≤1/8:
    P(d=2)=1/4−t,
    P(d=1)=1/2+2t−t²,
    P(d=0)=1/4−t+t².
All masses nonnegative, summing to one. Then
    m=1−t², b=1/4−t,
    F_p=p(1−t²)−p²(1/4−t).
For 0<p≤1/4 the exact maximizer is t=p/2, yielding
    D_+(p)=p−p²/4+p³/4.
Every fixed-law third coefficient is ZERO, even at the unique second-optimal slope maximizer t=0. Thus the moving maximizer creates a new coefficient from the curvature of the attainable moment boundary, not from any triple delayed witness. This countermodel is also valid after taking the compact convex hull of the laws (the supremum of a linear response remains unchanged). It is not a realization by legal congruence rows.

## Three fresh archives

- [Pollock exact greedy index optimum and second-order envelope](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/pollock-exact-eventual-greedy-index-optimum-and-second-order-law.md): preserve leading feasible competitor before paying remainder; here slope extremizers form the legal second-stage fiber.
- [Four-mark taper second-order spacing](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/heraclitus-hardy-taper-four-mark-second-order-spacing.md): equal leading spacings need perturbation to optimize next coefficient. The explicit d≤2 countermodel shows the same moving-optimum effect one order later.
- [Uniform two-mode slab crossover](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/biased-slab-uniform-all-time-tv-two-mode-crossover.md): uniform error versus changing parameter is essential before optimizing a small-amplitude profile; here the common row envelope makes the random carrier error uniform.

These are conditional endpoint expansions under explicit uniform moment and row envelopes, not a proof of Erdős #25.
