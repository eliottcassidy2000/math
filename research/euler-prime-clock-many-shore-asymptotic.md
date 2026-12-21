# One silent shore dominates the failure of primality for synchronized clocks

Fix k≥3. Choose uniformly a tournament invariant under the simultaneous rotation of k disjoint p-cycles, p an odd prime. As p grows, its probability of not being prime is

    k·2^(-(k−1)(p−1)) + O_k(p^k·2^(-(k−1/2)p)).

This complements the [exact two-clock formula](https://github.com/eliottcassidy2000/math/blob/2d33bff4471c8c8f30a137c2af460ea57d83f6bf/research/euler-prime-tournament-two-rotating-cycles.md) and the [aggregate inverse for all multiplicities](https://github.com/eliottcassidy2000/math/blob/f9a0f9bdace313ac083ac5d3266f64762b86a275/research/a000568-prime-root-p-cycle-compositional-inverse.md).

There are e(k)=k(p−1)/2+p·binom(k,2) free bits: one skew pattern per shore and one arbitrary length-p mask per seam. A specified whole shore is a module precisely when every incident mask is constant. This loses (k−1)(p−1) bits. The intersection of two such events loses (2k−3)(p−1). Thus their union gives the displayed leading term with error O_k(2^(-(k−1/2)p)).

For the rest, a nonprime tournament here must have a proper nonsingleton strong module, since it cannot be transitive. If invariant under the rotation, its support is a union of s shores. For each external shore the s masks must all be constant with the same sense, so the loss is (sp−1)(k−s). The case s=k−1 already forces the complementary shore to be a module. For 2≤s≤k−2, s(k−s)≥2(k−2)≥k−1/2, so the finitely many remaining unions fit the error.

If the strong module is not invariant, all p distinct translates are disjoint. It contains at most one vertex in each shore, since otherwise two of the translates overlap on that shore. It selects r≥2 shores and aligns a phase on each, with at most binom(k,r)p^(r−1) alignments. Contract each of the p module blocks. The quotient has k−r+1 rotating shores and the original tournament is determined by that quotient plus the single orientation on the r internal vertices, copied by the rotation. For a prescribed alignment the number of free bits is at most e(k−r+1)+binom(r,2). The difference from e(k) is at least (k−1/2)p−O_k(1): the coefficient of p is smallest at r=2, where it equals k−1/2. Sum over r. This proves the stated error bound.

So the leading loss is no longer about two synchronized shores sharing the same internal pattern. A shore goes silent when all its cross-phase masks become constant. Transverse aligned modules still exist, but their probability is smaller by at least a half-p exponential factor, up to a polynomial in p. This is an asymptotic in p for fixed k, not a uniform claim for growing k.
