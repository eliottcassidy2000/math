# The prime-clock limit is uniform in fixed-board width

Fix k≥2 rotating shores of odd prime length p, and allow the number a of fixed vertices to be arbitrary, even depending on p. Let P be the probability the full invariant tournament is prime, and C the probability that its finite colored carrier has neither of the two intrinsic module defects in the [color model](https://github.com/eliottcassidy2000/math/blob/080b61e4476d9f881fc04d14610d16ea33b3bd9b/research/a000568-fixed-vertex-prime-clock-limit-color-carrier.md). Then, uniformly in a,

    P = C (1−c_k·2^(-(k−1)(p−1))) + O_k(p^k·2^(-(k−1/2)p)),

where c₂=1 and c_k=k for k≥3.

A carrier defect always gives a module of the full tournament, regardless of its rotating masks. Any whole rotating shore with all incident masks constant is also always a module: fixed vertices already see each shore uniformly. This whole-shore failure is independent of the carrier, since it depends only on the moving masks. The union of the whole-shore events has the stated leading probability: at k=2 they are the same event, and for k≥3 intersections lose (2k−3)(p−1) bits.

For any other obstruction take a proper nonsingleton strong module, which exists if the tournament is nonprime (the alternative of a transitive tournament is excluded by the rotation). If invariant and it includes s rotating shores with 1≤s≤k−1, every mask between included and excluded shores must be constant. At s=1 or k−1 this is already a whole-shore failure. Otherwise there are at least 2(k−2) seam masks that must be constant; for k≥4 this is at least k−1/2. Take a union bound over the shore choices only, not over any included fixed vertices. The cases s=0,k are precisely the carrier defects. A noninvariant strong module has p pairwise disjoint translates, so contains no fixed vertex and at most one vertex on any given rotating shore. Its translates restrict to modules in the moving subboard. The [contraction bound](https://github.com/eliottcassidy2000/math/blob/d1584b02fb4859259dd945d55b940cad22f13ccc/research/euler-prime-clock-many-shore-asymptotic.md) applies to its rotating masks alone. This proves the uniform remainder without a factor growing in a.

In particular the certificate from the small color carrier survives a joint limit: for any a→∞ and p→∞ at fixed k≥2 the full prime probability tends to one. More precisely, the independent silent-shore probability and the exact carrier defect probability add, with their product subtracted. No claim of uniformity in k is needed.
