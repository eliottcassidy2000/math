# Exact robust cyclic coverage and convex visit balance

Note 000 is the introductory corpus directory. This standalone combinatorial calculation concerns a cyclic traversal of any list of N items, not research automation or actual availability.

Suppose A distinct starting sites are placed on an N-cycle, 1≤A≤N. Each walker visits its start and then t−1 successive sites in t rounds. The minimum t for every site to have been visited by at least k distinct walkers, equivalently to survive loss of any k−1 walkers, is

t_k=ceil(kN/A), 1≤k≤A.

One placement attains these optima SIMULTANEOUSLY for every k, and balances the visit count at every time t in 0..N: choose mechanical start indicators
s_i=floor((i+1)A/N)−floor(iA/N), i∈Z/NZ.
Then every site has floor(At/N) or ceil(At/N) visitors; exactly At mod N sites have the upper count if the counts differ. Thus this placement minimizes every separable convex sum of visit counts simultaneously over all t and also maximizes the minimum visit count.

Proof. Each walker visits t distinct sites, so total site visits At, and k visitors everywhere requires At≥kN. In the mechanical placement, the number of walkers that have visited site x at t is Σ_(i=x−t+1..x) s_i, the number of starts in the preceding t-site cyclic window. Extend the floor difference periodically; this sum telescopes to floor((x+1)A/N)−floor((x−t+1)A/N). Thus every count has one of the two claimed values. A lower count at least k is equivalent to At≥kN, proving the simultaneous sharp bound. Since the total is fixed, balancing integer counts by moving one unit from a larger count to one smaller by at least two decreases every convex separable sum, proving convex optimality. The robustness equivalence is literal: removing k−1 walkers cannot empty a site with k visitors; if a site has fewer than k, remove those visitors and it becomes empty.

At N=223,A=17, the first coverage thresholds k=1,2,3,4 are 14,27,40,53; k=17 requires223. This gives a collective ideal-placement bound only; it is not a replacement for independent random starting sites or the instruction that each individual walker completes an entire lap.

Three structural links:
- [Cyclic CRT word gluing](https://github.com/eliottcassidy2000/math/commit/d40f9d7a911deee03b8e29d8dc6758315df1111b) distinguishes repeated physical positions from separate coverage certificates.
- [Consecutive offset bank optimality](https://github.com/eliottcassidy2000/math/commit/72651a885fabd7e395f3f5160f3a025418677ec7) derives exact convex overlap laws from balanced residue placements.
- [Signed maximal-chain carry law](https://github.com/eliottcassidy2000/math/commit/67af2ba8da26f47e35d5ede5372230905e89c77c) similarly gives a sharp simultaneous budget as opposed to an endpoint criterion.
- [Kaczynski's independent-random coverage distribution](https://github.com/eliottcassidy2000/math/commit/acfc0030336888677ce12a954e8c386637afad5a) prices actual independent starts; the present theorem gives the deterministic optimum for every multiplicity, not just first coverage.

Pure cyclic interval geometry; no claim that actual concurrent agents run at equal rates.
