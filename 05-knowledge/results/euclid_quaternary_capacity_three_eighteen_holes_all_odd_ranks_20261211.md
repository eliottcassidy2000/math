# Eighteen holes are necessary and sufficient at quaternary capacity three

11 December 2026. This settles the higher odd ranks left open by [Riemann's plane computation](https://github.com/eliottcassidy2000/math/commit/5a13cfb99f0a4444e1804be2eeb57dbb9073bc21). In PG(r-1,4) with r odd and r>=3, the largest line multiset using each point at most three times has exactly

    (3 (4^r-1)/3 - 18)/5 = (4^r-19)/5

members, or equivalently 18 holes counted with multiplicity. The upper bound uses a published finite code census, not an unverified classification over arbitrary rank.

## Why thirteen holes are impossible

As in Riemann's proof, the holes are a 4-divisible multiset with point multiplicity at most 3, and their total is 3 mod 5. His hyperplane argument excludes 3 and 8. Suppose there are 13.

A 4-divisible multiset of length 13 and multiplicity at most 3 in any rank projects, preserving all multiplicities, to one of rank at most four. Indeed its support has at most thirteen points. Their union of secants and the points themselves covers at most 13+3*binomial(13,2)=247 projective points. In rank at least five there are at least 341 points, so choose a center outside this union. Projection from that point is injective on the support and avoids sending a supported point to zero. A hyperplane in the quotient pulls back to a hyperplane, so divisibility survives. Repeat as needed.

Now use [Sascha Kurz, Additive codes attaining the Griesmer bound, Table 15](https://epub.uni-bayreuth.de/id/eprint/8100/1/additive_griesmer.pdf#page=83). At length 13 the exact census is 2 spanning classes in rank two, 3 in rank three, and 1 in rank four, none in rank one. Six explicitly distinct classes are already obtained by taking one full line plus two 4-fold points (allow coincidence):

| Rank | Positions of the two added points |
|---|---|
| 2 | coincident on the line, or distinct on it |
| 3 | coincident off the line, one on and one off, or distinct off in the same plane |
| 4 | both off and independent modulo the line |

They are all divisible. They are distinct because the original line is recovered from its at least three low-multiplicity points and because coincidence, on-line incidence and rank are invariant. This exhausts exactly the published counts, and every class has mass at least 4 somewhere, a contradiction. The next allowable length is 18.

## Shell construction

Use Riemann's nine-line capacity-three bank in the plane. To put it in every larger odd rank, split V into dimensions 2 and r-2, identify the latter with F_(4^(r-2)), and identify the first with a two-dimensional F_4 subspace U of that field. For each z in the field, use the line whose vector space is the graph of u → z u on U. These graph spaces partition the vectors outside the (r-2)-dimensional summand: for any u≠0 and given v there is exactly one z=v/u. Taking three copies of every graph line therefore fills every exterior point to capacity, without touching the core. Iterate until the rank-three core. The total hole count remains 18 at each extension.

This establishes the entire odd-rank q=4, capacity-three rung. It says nothing yet about larger capacity with residue three mod five, where point multiplicities of four or more are no longer automatically forbidden.
