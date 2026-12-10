# Sharp arbitrary-mark voltage budget for four or more domino states

This sharpens the [minimum-domino linear voltage theorem](https://github.com/eliottcassidy2000/math/commit/393859dbbcdcf90e832421c9b91b3b797f7d92a1). Fix the omitted link. There are Q≥3 states per remaining link, one permutation of forbidden transitions between each consecutive pair, and arbitrary state marks in F_p. Voltage in this theorem is the **sum** of the marks of the selected states. Write M for the number of links carrying nonconstant marks.

**Theorem.** The attainable set has size at least

    min(p, 1 + ceil(M/2))  for Q≥4,
    min(p, 1 + ceil(M/3))  for Q=3.

For Q≥4 this is sharp for every M and p. Thus 2p−3 rich links suffice, and no smaller uniform integer threshold does. For Q=3, 3p−5 rich links suffice; the exact worst-case threshold is not claimed.

## Normalize the relative gauges first

Label the first set of states arbitrarily by [Q]. Inductively label the forbidden successor of each state with that state's label. Because the actual transfer forbids a permutation, the resulting legal words are precisely words with consecutive symbols different. Marks move with their states. There is no residual cycle compatibility condition because the omitted link leaves a path.

For Q≥4 pick uniformly a partition of the alphabet into two complementary sets of sizes k=floor(Q/2) and Q−k, and select either assignment of the sets to the two position parities with probability 1/2. All states in the allowed palettes may now be chosen independently: adjacent palettes are disjoint.

At a rich position with a fixed palette size t≥2, the probability the palette is monochromatic is at most (Q−t)/Q. To see this, collapse the distinct mark classes into any two nonempty classes of sizes a,Q−a. Monochromatic for the original marks implies monochromatic for the two classes. The latter probability has numerator binom(a,t)+binom(Q−a,t). Its maximum is at a=1 or Q−1, by discrete convexity of the binomial function, and equals binom(Q−1,t). After averaging the two palette sizes, the probability that a given rich position stays rich is at least 1/2. Hence some choice of partition and parity assignment preserves at least ceil(M/2) rich palettes simultaneously. This guarantee applies on any bipartite constraint graph that can be relabelled coherently so the forbidden transitions all mean equality.

For Q=3 use a uniformly chosen singleton palette on one parity and its two-symbol complement on the other, with the assignment of the two sizes also random. A nonconstant ternary mark has at least two unequal pairs among the three pairs of symbols. Every rich position stays rich with probability at least (1/2)(2/3)=1/3. Again, some deterministic partition preserves the ceiling of the expectation.

At the surviving sites keep any pair of distinct mark values. Freeze one permitted label elsewhere. All choices across the pairs are legal. In the prime cyclic group each nonzero difference enlarges a non-full sumset by at least one, since a nonzero translation generates the group. This yields the bounds and a physical witness: first choose the partition, then fix a residue by ordinary two-value sumset backtracking.

## Sharp obstruction and exact threshold

Normalize all forbidden permutations to identity. Use M consecutive rich sites, marking symbol 0 by 1 and all others by 0. A legal word has no adjacent 0s. Every multiplicity from zero to ceil(M/2) is possible: select that many odd sites, put 0 there, and color the remaining sites using alternating labels 1 and 2 according to parity. Thus the residue set has exactly min(p,1+ceil(M/2)) elements. This example works even at Q=3; only the upper guarantee at Q=3 can possibly improve.

For an exact replay, the code independently computes the unrestricted state recursion, and also tests the witnesses from the disjoint palettes. For nested noncommuting voltages, the underlying independent *label* choices remain legal, but no sumset conclusion follows without controlling the two-sided products.
