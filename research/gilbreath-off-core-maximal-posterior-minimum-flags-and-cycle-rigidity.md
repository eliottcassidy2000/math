# Maximal off-core selection bias forces a cycle at minimum read cost

The [cycle construction](https://github.com/eliottcassidy2000/abstract-structures/blob/9cd958ff232ff47bcd2698eb1b18465a8c379079/concepts/guarded-computation/off-core-crt-read-cycle-sharp-binomial-failure.md) uses k cleared outside flags to condition k retained flags into an equal mixture of all-clear and none-clear. The matched-binomial underestimate is 2^(k−1). Here is a converse that does not restrict how many outside sites any one prime can hit.

Assume that each retained site is controlled by its own distinct designated prime, and that phase choices before conditioning have full support on a Cartesian product of legal residues. Other primes may be present. An observation is a conjunction of named outside cleared or uncleared flags. Suppose there are two permitted phase tuples A and B after conditioning, with retained patterns all-clear and none-clear. For every prime allow its A and B residues only (if equal, leave it fixed). Orient the resulting binary coordinates so A is all ones and B all zeros.

1. **Subcube lower bound.** With r cleared flags the restricted posterior support contains a retained subcube of dimension at least max(0,k−r) adjacent to each extreme. In particular if the retained support is precisely the two extremes and k≥2, at least k cleared flags are necessary.
2. **Equality classification.** If support is precisely the two extremes and there are exactly k cleared flags, then on this two-residue box the k effective observations are exactly implications arranged in a single directed cycle on the k retained coordinates. This holds in the presence of arbitrarily many auxiliary primes and arbitrarily many uncleared reads.
3. **Selection-probability price.** For independent prior retained marginals p_i, the event E of a posterior supported only on both extremes with all-clear mass λ∈(0,1) has probability at most min(∏p_i/λ, ∏(1−p_i)/(1−λ)). In the equal mixture with one winning residue at each retained prime of a_i legal residues (a_i≥2), this is at most 2/∏a_i. The literal cycle attains it.

## Proof

An outside cleared flag is an OR of prime-local hits. On the restricted box it is a Boolean clause (possibly constant true), since for a given prime a site can be hit at A only, B only, both, or neither. An uncleared flag merely removes hitting residues separately at each prime; since A and B both obey it, it imposes no further constraints on the box.

For the first bound, from each nontrivial clause keep one literal witnessing truth at A. Fix those at most r coordinates, including any auxiliary ones; vary every other retained coordinate freely. Every resulting assignment still satisfies every observed flag. Apply the same argument at B.

For equality, from A flip just retained coordinate i. Its retained outcome is mixed, so some clause must become false. That clause must have exactly one positive literal and it must be i. One clause cannot witness this for two different i. With only k clauses they all have this property. From B flip just coordinate i. The symmetric argument makes the same clauses have exactly one negative literal, with each retained coordinate used once in that role. Thus the clauses are of the form (x_i OR NOT x_j) with the i and the j each a permutation of the retained coordinates. The resulting permutation cycles force one common bit per cycle; precisely two retained patterns requires one cycle. This reasoning applies on the two-extreme box, not to irrelevant residues outside it.

Finally λ Pr(E) cannot exceed the prior probability that all retained sites clear, and (1−λ)Pr(E) cannot exceed the prior probability none clear. Independence gives the displayed bound, and the two matching residue tuples in the cycle attain it in the equal case. Adaptive selection of the off-core queries does not evade the converse on any fixed observing transcript: conditioning on a specified branch imposes exactly its stated flags.

These are resource and rigidity results for conditional CRT counting. They say neither that maximal bias is typical nor that the cap-83 prime-gap row realizes arbitrary cycles.
