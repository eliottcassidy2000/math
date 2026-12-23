# Exact cyclic-rotation voter budget for a carousel tournament

Note 001 inspected at manifest/title level only; cryptographic material was not used. Standalone threshold geometry inspired by the ongoing tournament majority discussion.

For n=2m+1≥3, the carousel tournament on Z/n has i→j precisely when clockwise distance j−i∈{1,...,m}. Consider voters restricted to the n cyclic rotations of a fixed clockwise linear order. Give the rotation starting at i a nonnegative integer multiplicity w_i, total W. Require every carousel arc to have majority margin at least h, a positive integer.

The exact minimum W is n h. At that minimum the unique rotation multiplicities are w_i=h at every i. The same result over nonnegative real weights says the largest possible minimum normalized margin is 1/n, uniquely attained by uniform weights. In particular representation by cyclic rotations with strict integer majority needs at least n voters, and survives arbitrary deletion/reversal of f individual votes only if nominal margin is correspondingly large. This is a rigid restriction on cyclic rotations, not on arbitrary total order majority representations.

Proof. For an arc i→j of clockwise length ℓ≤m, the voters who reverse the desired edge are exactly the rotations whose start lies in the ℓ-position clockwise interval (i,j]. The signed majority margin is W−2Σ_(a∈(i,j])w_a. Because weights are nonnegative, the maximum interval weight amongst all ℓ≤m is attained on an m-position interval. The n cyclic m-intervals each must have total ≤(W−h)/2. Each voter weight appears in exactly m intervals. Summing gives mW≤n(W−h)/2, equivalent to W≥nh. Uniform w_i=h gives margin h on the longest arcs and larger margin on shorter arcs. Equality forces all m-interval totals equal; subtract successive windows to get w_i=w_(i+m). Since gcd(m,2m+1)=1, all weights are equal. The normalized result is identical after dividing by W.

For f adversarial vote deletions, margins drop at most f, and for f reversals at most 2f; strict sign remains when h≥f+1 or 2f+1 respectively. These are worst-case sharp thresholds at the uniform extremizer since a longest arc has its exact minimum margin h and sufficiently many agreeing votes. Thus the robust minimum W is n(f+1) for deletions and n(2f+1) for reversals, as long as an adversary can use up to the stated budget; if it can already erase all agreeing votes, strict majority clearly fails.

Examples n=7,21,27,125 all need exactly n rotation voters, whereas a one-error robust majority needs 3n. Compare unrestricted majority of three rankings: rotation geometry is far too narrow to account for the 7→8 unit-margin threshold. The gap is quantified by an exact cyclic interval conservation law.

Three roots:
- [Carousel induced batches](https://github.com/eliottcassidy2000/math/commit/7ad93fabe8f823a226d3c5b0f268a4a7e1fcf273): the same clockwise circular arcs parameterize three-vertex structure.
- [Robust cyclic coverage](https://github.com/eliottcassidy2000/math/commit/87215d20c14fb9853aefb375d6f0b37857dfec43): all cyclic interval counts balance under mechanical placement; here equality forces the uniform full bank.
- [Cyclic wreath fixed point moments](https://github.com/eliottcassidy2000/math/commit/b89ddd3de83e68c663ef82bf68a5b05064fad3a2): aggregate symmetry hides ordering unless the physical cyclic interval is named.
- [Peer's unrestricted three-ranking obstruction](https://github.com/eliottcassidy2000/math/commit/e29c1a15f75902225cb053950e5b954c20099f72) supplies the complementary arbitrary-ranking contrast.

Pure tournament threshold geometry, no signature construction or cryptanalytic result.
