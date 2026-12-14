# The first fractional two-sheet collision for every prime pair

**Theorem.** In the mixed-prime cycle-trade norm with precisely two distinct prime sheets p<q and H=2pq, the first nonintegral normalized minimum degree is p+q+1/2. Its signed discrepancy is unique up to global sign. This removes the separation hypothesis q>2p+1 from the [fresh-sheet/separated-pair proof](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) and agrees with [Euler’s binary–ternary census](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/research/mixed_prime_first_fractional_overpartition_defect_20261214.md). This is a cycle-trade norm theorem, not a bound for arbitrary #600 hosts.

## The stronger mass test: count only one sign

Use the [exact block norm and slice bounds](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Its mass units in block b are bP and the common prefix cost of a two-axis array is b/4 times the sum of sitewise maxima of the incoming-plus-outgoing absolute prefixes. The one-direction norm is integral, as in [Euler’s overpartition theorem](https://github.com/eliottcassidy2000/math/blob/9c38a4531f38e025335ef02cdaf79b1b3edd2518/research/mixed_prime_collision_overpartition_bijection_20261214.md).

Put K=p+q+1/2<2q. At cost at most K a high q-slice occurs only in b=1 and only at exponent two: the other cases cost at least 2q or q² by the slice bound. If no high q-slice occurs, strip the binary q-axis and the cost is integral. If the third q-column A₂ is nonzero, the q-prefix bill is

    (||A₀||₁ + ||A₂||₁)/2.

Each A₂ entry is a multiple of q, and A₂ sums to zero by the *other* sheet's line equation. Hence its positive mass is a positive **multiple of q**, not just at least q. It must be exactly q because the bill is <2q. Thus A₂ has precisely two sites, with weights +q and −q; neither can have p-exponent ≥2 since those sites require divisibility by pq. Orient so A₂=(q,−q,0,…). This replaces the coarser three-site absolute-mass test in the separated-pair proof.

## Why the very first cost and its witness are forced

If A₀ has only p-exponents zero and one, the whole block strips in the p-direction and its cost is integral. Otherwise its positive mass is at least p (a high entry has absolute value at least p). The q-prefix bill is then at least p+q. The total normalized cost is a half-integer: at each site all candidates for the maximum are congruent to the entry modulo two, and summing over the block gives zero modulo two. Every other b-block costs an integer. Thus a fractional cost in the range under consideration must equal K. No nonzero other block fits, since it costs at least one and the mixed block already costs at least p+q.

At equality the positive mass of A₀ is exactly p, so only p-exponents zero, one and two remain. Write A₀=(x,y,z), where |z|=p, x+y=−z, and x,y have the same weak sign; A₁=−A₀−A₂. Over the q-prefix bill, the only extra p-padding in column zero is at its middle row: the two candidates there are |y| and |x|+p. Their excess contributes |x|/2 to the normalized cost. In column one the two middle-row candidates are q+|y| and q+x+p, adding max(x,0)/2. At each endpoint p-padding adds nothing (the candidate is just the absolute site weight), and column two has opposite adjacent weights and so adds nothing. The total excess is (|x|+max(x,0))/2, equal to 1/2 exactly at x=−1. This forces y=1−p and z=p. The unique footprint with A₂ oriented as above is

    −1       1−q       q
    1−p      p+q−1     −q
     p       −p        0.

It satisfies all line sums and divisibilities; the norm proves realizability, not just compatibility of separate reads. Its transpose corresponds to swapping axis conventions, not a second discrepancy on an ordered bank.

In particular nearby pairs (3,5) and (5,7) first fracture at 17/2 and 25/2. The same exact conclusion survives adding any set of distinct fresh primes r≥p+q, because for each such r the fresh-sheet theorem preserves the entire oriented spectrum through r+1, beyond K. This does not classify a third sheet less than p+q.

## Archive transfers and finite check

- [Full-root additive cancellation, July 22](https://github.com/eliottcassidy2000/math/blob/bc6e5be0ceef366480bca6e317c367ae602524b1/04-computation/lean/TournamentH7/TournamentH7/GMC2FullRootVanishing.lean): read the total signed mass first to remove terms that an unsigned count admits. The root residue identity does not transfer; the zero total here is a defining line relation.
- [Depth-free dyadic congruence, THM-3002](https://github.com/eliottcassidy2000/math/blob/659f6e3680d5b721a25bae4aa8ed9c7d100f3e02/01-canon/theorems/THM-3002-epoch-closure-normal-form-and-bernstein-capacity-criterion.md): move parity to a representation in which the rest of the optimization cannot alter it. Here it fixes the grid of the cost, not its magnitude.
- [Lonely Runner capacity heuristic, July 3](https://github.com/eliottcassidy2000/math/blob/32ddd5016ed1d1bebfb0ac3ae70d6cc07bf33e92/05-knowledge/hypotheses/HYP-4054-capacity-argument-log-census.md): density alone does not give a deterministic minimum cost. Replace density by divisibility of conserved *positive* mass; this step is exact in the present problem and does not close the historical heuristic.

The [missed-interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) suggested keeping the sign balance as a mark across the two sheet projections. Exact integer replay checked 2,156 bounded candidate A₀ columns across all 28 sheet pairs selected from primes through 19. For each candidate, it formed A₁ by subtraction and computed the original sitewise-max norm, not just the reduced padding formula. All 28 fractional minima and oriented witnesses matched. The finite replay checks the reduced arrays, not an independent enumeration of all unbounded cycles.
