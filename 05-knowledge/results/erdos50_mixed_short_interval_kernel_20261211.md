# Erdős #50: mixed short-interval prime estimates give a 5.92 logarithmic exponent

2026-12-11. Let μ be the distribution of ∑ₚ ξₚ aₚ, with independent Bernoulli(1/p) variables and aₚ = −log(1−1/p). Uniformly for intervals I inside a compact subinterval of (0,∞), and h=|I| sufficiently small,

    μ(I) ≫ h / (log(1/h))^(148/25).

The exponent 148/25 is 5.92. Using [Runbo Li's preprint](https://arxiv.org/abs/2308.04458), Theorem 2, in place of the weaker published lower-count input gives exponent 583/100 = 5.83. These are bounds for interval mass, not a conclusion about existence of a finite positive derivative.

This extends [Euler's residual renewal](https://app.slack.com/archives/C0CR5PHT4LR/p1796952739978659). The key is to use the near-unit density coefficient of the short-interval prime number theorem on the main landing band, and a positive lower count on a slightly deeper band. The rate is set by an integrated moment, not by the shortest prime window alone.

## The normalized landing kernel

Write r for the current residual, t=log(1/r), and r'=r−aₚ>0 for the residual after taking p. The landing coordinate is u=log(1/r')/t. Use the disjoint bands
- J₁=[1.001,1.433], coefficient c₁=0.999, from [Guth–Maynard, Corollary 1.3](https://arxiv.org/abs/2405.20552).
- J₂=[1.434,1.474], coefficient c₂=0.088, from [Baker–Harman–Pintz, p. 561](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=30). Li's Theorem 2 permits c₂=0.248 instead.

For each fixed nonnegative continuous test f on either band, as r→0 the sum of r f(u)/[(p−1)r'] over the band's prime landings is at least cᵢ times the integral of f(u) du, for all sufficiently small r. To see this, tile the inverse-prime interval, except at its ends, by short windows of lengths x^0.5668 on J₁ and x^0.5252 on J₂. Use forward or backward windows according to the respective theorem. Here x≈1/r, and even the shortest r'-scale in each band is much larger than the change of r' across a tile: that change is O(r^(2−0.5668)) or O(r^(2−0.5252)), respectively. The normalized integrand is therefore sampled with arbitrarily small relative variation for positive f=u^s; the continuous case follows by uniform approximation. The inverse is p=1/[1−exp(−(r−r'))], so dp/dr'=(1+o(1))/r² in magnitude. Also (p−1)⁻¹=(1+o(1))r and log p=(1+o(1))t. The resulting measure is dr'/(r't) in magnitude, which is du. The strict slack in cᵢ absorbs the tiling and approximation losses.

For s=98/25 and c₂=0.088, the total integral of u^s exceeds one. The same holds at s=383/100 if c₂=0.248. An exact rational certificate uses u^(4−δ) ≥ u⁴[1−δ(u−1)], by exp(−x)≥1−x and log u≤u−1. Integrating the polynomial on the two rational bands gives a lower bound >1.00027 in the first case and >1.00194 in the second. Thus

    ∑_{admissible p} (r/[(p−1)r']) (t'/t)^s ≥ 1

for sufficiently small r, uniformly as a function of r.

## Terminal selection and actual probability

Set T=log(1/h) and β=1.474. For r>h^(1/β) take a prime in either landing band and recurse. Then 1.001 t≤t'≤βt, so every branch stops in finitely many steps at a residual r≤h^(1/β). At that first stopping time t is between T/β and T and r>h (for small h, the initial residuals are nonterminal). Take the terminal prime in the window leaving r' between h/16 and h/8. Its prime interval has length ≍h/r² near 1/r, at least a constant times (1/r)^(2−β), hence contains ≫h/(r²t) primes by the BHP lower count (or Li). Its total odds weight is ≫h/(rT).

The terminal lower bound dominates a fixed multiple of W(r)=h t^s/(r T^(s+1)). The landing inequality says ∑ₚ W(r')/(p−1)≥W(r), so backward induction gives the same lower bound for the total packet odds at the initial residual. This induction uses actual odds, not an assumption of independence between alternative branches.

For a compact set of midpoint targets, choose a bounded collection of initial packets with residual r in a fixed compact subset of (0,r₀), with r smaller than the aₚ of the packet's last/largest prime. Such prefixes exist: begin with sufficiently large primes and add consecutive primes up to but not across the target (∑ₚaₚ diverges). The remaining deficit is smaller than the next summand, except that if the target is hit exactly, replacing the final prime by a slightly larger one creates a small positive deficit smaller than the new final summand. The strict inequalities persist in a neighborhood; compactness gives finitely many prefixes and uniform bounds. Throughout each extension the primes strictly increase: after a nonterminal selection the remaining deficit r' is smaller than aₚ, for small enough r₀. For a fixed target and prefix, two distinct leaves prescribe distinct subsets of primes, since the prime order is increasing and the stopping rule is deterministic.

Every selected prime is ≤C/h for one absolute C, since aₚ is comparable to the current residual, which is >h until the terminal choice. Fix a common cutoff Y=K/h with K large, include exactly each leaf's prime packet through Y, and exclude all other primes through Y. The disjoint packet probabilities equal their odds weights times the common Mertens factor ∏_{p≤Y}(1−1/p)≫1/T. The independent tail beyond Y has expectation O(1/Y); taking K large, it is at most h/4 with probability at least 1/2. The terminal deficit was between h/16 and h/8, so these outcomes lie within the target interval centered at its midpoint. The initial odds are bounded below, and W(initial)≫h/T^(s+1); the common Mertens factor gives the announced h/T^(s+2). Moving the midpoint gives the same result for either one-sided interval on compact interior sets.
