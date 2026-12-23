# Sharp rare-disconnection law for regular p-option tournament lifts

Combine the [fixed-p lift saddle](https://github.com/eliottcassidy2000/math/commit/a718ddbbfb9f3eccba03dd9842d84fa04c73a35c) and [mixed-fiber automorphism kernel](https://github.com/eliottcassidy2000/math/commit/7cec2fa6f7d0e74f11d1819cf321c4a64ffcc064). On t named fibers (t odd→∞), fixed odd p≥3, choose each of the p parallel orientations per pair uniformly and independently, conditioned on equal quotient scores. H is the mixed-pair graph (edge if the block is neither all forward nor all backward). Then

Pr(H disconnected | regular) ∼ t√p exp((1−p)/2) · 2^(-(p−1)(t−1)).

In particular for triple lifts p=3 the fiberwise automorphism kernel is C3 with exponentially high probability, and its rare enlargement almost always comes from one isolated mixed-graph vertex.

## Bounded-target local saddle

Let P_p(u,a) be the probability that all scores on u vertices with p parallel choices each equal p(u−1)/2+a_i, where Σ a_i=0, a_i uniformly bounded and the target scores are integers. The prior diagonal localization (adapted from [McKay](https://users.cecs.anu.edu.au/~bdm/papers/rt.pdf)) is unchanged by multiplying the integrand by the unimodular phase exp(−2i Σa_i θ_i). Parity of target scores makes it π-periodic per coordinate even when u is even. In the reference-fixed Gaussian, differences are represented as Y_i−Y_j with Y_i iid N(0,1/(pu)); Σ a=0 makes the phase exp(−2i Σ a_i Y_i). The quartic saddle correction converges in L1 to exp(−1/(2p)): its mean exponent tends to −1/(2p), and the variance of the sum of fourth powers is O(1/u), since disjoint vertex pairs are independent and O(u³) overlapping pairs each have covariance O(u^−4). The negative-exponential correction is bounded by one. Higher Taylor powers are o(1) in the localized integral. Thus uniformly for bounded targets,

P_p(u,a)= [1+o(1)] √u (2/(πpu))^((u−1)/2) exp(−1/(2p)) exp(−2Σ a_i²/(pu)).

The Gaussian characteristic factor follows by direct normal integration and is bounded below by a positive constant for bounded a. For *arbitrary* target a, the same absolute-value saddle integral gives upper bound C_p √u (2/(πpu))^((u−1)/2) uniformly (drop the unimodular phase).

## Isolated mixed vertex

A specified vertex is isolated in H iff its t−1 incident blocks are all pure. Regularity forces exactly (t−1)/2 of those pure blocks forward and the remainder backward. The unconditional probability is binom(t−1,(t−1)/2)·2^(-p(t−1)); the internal t−1 bank must then have target displacements a_i=±p/2, half each. The above bounded-target factor equals exp(−p/2). Divide by the global regular probability P_p(t,0). The ratio of Gaussian prefactors at u=t−1 and t is asymptotic to √(πpt/2)·e^1/2. Central binomial coefficient divided by 2^(t−1) is ∼√(2/(π(t−1))). Hence the conditional single-vertex isolation probability is ∼√p exp((1−p)/2)2^(-(p−1)(t−1)).

## All larger cuts negligible

For a specified S with s≤t/2, all s(t−s) cross blocks must be pure, probability 2^(-(p−1)s(t−s)). Condition on cross directions and the inside-S orientations; the complement internal bank must hit an exact score vector. Its largest point probability is bounded by the absolute saddle for u=t−s. Dividing by P_p(t,0) gives at most C_p (C_p t)^(s/2) exp(C_p s), since (t/(t−s))^((t−s−1)/2)≤exp(s/2). Thus union over s=2,...,floor(t/2) is negligible compared with t times the singleton probability: for s≤t/4, cut exponents at least .75 s t (so s=2 already pays 1.5t); for s≥t/4, cut cost Θ(t²) defeats all exp(O(t log t)) prefactors. Inclusion-exclusion for singleton events has pairwise overlap bounded by the s=2 cut probability, hence negligible as well. This proves the formula. Conditional on disconnection, probability that there is exactly one isolated H vertex and all remaining vertices in one component tends to one, since any other component configuration would imply a nontrivial cut or two singleton events.

The result concerns the marked fiber-lift ensemble. Its automorphism conclusion is only the kernel fixing fibers setwise, not full graph automorphism or a classification of unmarked tournaments. It complements Cauchy's nonconverse witness at n27 and Fermat's coefficient count. Roots: old random-tournament rare cut law, MRB Gaussian saddle correction, and the Paley component-supply critical group distinction.
