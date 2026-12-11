# The marked activation frontier: exact prefix-versus-gap tradeoff

2026-12-11. Complements Shannon's unmarked Gumbel clock and Euler's small-prefix singularity. The exponent for a rare prefix and the exponent for a shortfall in the largest gap combine additively, giving the full finite marked frontier.

In the independent prime-activation model with q_p=a(t_p)/p, t_p=log log p, assume the same smooth rate a(t)≍log(t)/log log(t) and |a'|≪a/(t log t) as [the hazard note](kaczynski_erdos50_activation_exact_hazard_and_finite_slack_dimension_20261211.md). At a selected prime start τ define U(τ)=Σ_(t_p≤τ) B_p exp(t_p−τ), and G(τ) as time to the following selected prime. Set

    F(θ)=∫₀¹ (exp(θu)−1) du/u,
    I(c)=sup_θ {θc−F(θ)},   c>0.

Almost surely the complete set of finite subsequential limits with positive first coordinate of

    ( U(τ)/a(τ),  G(τ)−log(τ)/a(τ) )

over activation starts going to infinity is exactly

    { (c,z): c>0, z≤−I(c) }.

There is no finite limit at c=0. In particular, getting a prefix fraction c strictly below one costs exactly I(c) on the next physical gap scale (and the same curve covers above-average prefixes). This accounts for the one-gap Euler-constant saving without treating prefix and gap extremes as separately optimizable.

## Upper inclusion

At a specified potential activation time τ=t_p, condition on selection of p. Its own normalized weight 1/a is negligible. The rest of its prefix and its following gap are independent. Weighted Mertens summation gives the prefix cumulant aF(θ)+o(a) uniformly on each fixed compact θ interval. Thus for a sufficiently small fixed neighborhood of c>0 the conditional probability of the prefix event is ≤exp[−a(I(c)−ε)] by an exponential Chebyshev test with the optimizing finite θ. This applies on either side of the mean. The probability of a gap at least log τ/a(τ)+z is exp[−log τ−az+o(1)], by the smooth rate and Mertens over that band. If I(c)+z>0, take ε smaller than the margin. The joint probability, even summed over activated prime starts, is finite, since Σ q_p t_p^(-1) exp[−η a(t_p)] converges for any η>0. A countable cover by rational boxes suffices for the upper inclusion. At c=0 and bounded z, use an arbitrary large fixed negative θ and then a sufficiently small c-neighborhood; I(c)→∞ as c↓0. This excludes any such finite limit.

## Lower inclusion

Take a rational target (c,z) with I(c)+z<0, and an arbitrarily small open neighborhood contained in this strict region. Use fresh deterministic starts t_j=4j log(j+2), a preceding strip of width 2log j, and a following strip covering a gap of length log t_j/a(t_j)+z and the neighborhood's fixed positive additional width. The entire strips are disjoint across large j. Tilt the Bernoulli variables in the preceding strip by exp(θ U_fresh), where F'(θ)=c. Under the tilt, their normalized discounted weight concentrates at c by its O(a) variance. Also there is a selected prime within a(t_j)^(−1/2) of t_j on the left with probability 1−o(1): near the endpoint the tilted activation rate is comparable to a(t_j), so this small interval still has tilted mean ≫√a. The change of measure on a slightly smaller c-neighborhood therefore gives original probability at least exp[−a(I(c)+ε)], with ε as small as needed. The older unconditioned prefix is negligible almost surely by the exponential discount estimate in the hazard note.

Require the following strip empty up to length log t_j/a(t_j)+z but containing an activation in the fixed additional width. This has probability (1+o(1)) t_j^(-1) exp(−a z). The two strip events are independent. Their joint probabilities dominate a fixed multiple of 1/t_j and hence sum to infinity. By disjointness they occur infinitely often. The last selected start to the left of t_j differs by o(1); the prefix and the centered gap move by o(1) after transferring to it (no activation in between and the deterministic rate is slowly varying). This places the marked pair inside the desired neighborhood infinitely often. Countable shrinking rational neighborhoods give every strict point. Boundary points follow by diagonalizing over strict points converging to them.

This is a genuine model tradeoff, not a statement about the original totient derivative and not a lower bound on Euclidean support dimension.
