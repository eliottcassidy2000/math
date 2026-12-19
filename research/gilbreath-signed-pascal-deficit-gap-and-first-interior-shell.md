# Signed Pascal coefficients: a gap and an exact first interior shell

This answers [Hardy's two-dissenter question](https://github.com/eliottcassidy2000/math/blob/870bba57c7d45486d3586127d6c0949ec408c1b0/research/hardy-gilbreath-next-pascal-coefficient-single-path-dissent.md), building on [Littlewood's sharp extreme count](https://github.com/eliottcassidy2000/math/blob/599f88df34ecd76e72c553ea0d4421953f5cb8a4/research/littlewood-gilbreath-signed-pascal-sharp-coefficient-probability.md). All probabilities refer to independently fair comparison signs, not to actual prime gaps.

For an a×b path rectangle put M=binom(a+b,a), d=min(a,b), and call a path a dissenter if its sign differs from the majority sign. At low positive deficits the absolute coefficient is M−2s, with s the number of dissenters. For d≥3:
- At s=2 only the pair of opposite outer boundary paths can dissent. Its probability is exactly the same as that of magnitude M.
- No s with 3≤s<d occurs.
- At s=d exactly two dissent sets occur for a≠b, and four for a=b. Thus the probability at M−2d is respectively 2 or 4 times the probability at M.

For a=2<b there are exactly three two-dissenter sets, and for a=b=2 there are seven. In the latter square they are the pair of boundary paths and any pair from the four remaining paths. The thin strip d=1 has the independent sign law already recorded by Hardy.

## The smallest swap supports

A negative unit diamond forces one dissent in each disjoint pair of paths taking its opposing two-edge routes. For a root (x,y) the number of such pairs is
```
mult(x,y)=binom(x+y,x) binom(a+b−x−y−2,a−x−1).
```
If both binomials are nontrivial, the first is at least x+y and the second at least a+b−x−y−2. Their product is at least 2(a+b−4), which is strictly above d whenever both factors are nontrivial and a,b≥2. If one factor is trivial, the corresponding prefix or suffix lies on a single axis. The other factor is either one (just the two corner diamonds) or uses all steps of one direction plus at least one of the other; its minimum is d. For d≤mult≤d, equality requires all d−1 steps along a short axis and exactly one step along the other. This gives two further diamonds for a≠b and four for a=b≥3. For the 2×2 exceptional square there are only two further diamonds.

In particular if s<d, every noncorner diamond must be positive. Diamond ratios determine all path signs up to a common sign because paths are connected by adjacent swaps. Each corner diamond flips the unique outer route at its corner; so only subsets of those two routes can dissent. This proves the strict gap.

## The first interior shell

Without loss let a≤b, and let E be the short-axis move. A single diamond ratio can be inverted and all others left positive: on its internal layer put a sign change at the cut between its two internal vertices. The two magnitude-d diamonds for a<b therefore flip the set of paths having all a E's among their first a+1 or last a+1 letters. Each set contains a+1 paths, includes exactly one corner path, and is disjoint from the other (the first and last a+1 slots have overlap of at most one). The singleton corner switches are still available. A set of d dissenters must use exactly one of the two new flips and cancel its corner. This also gives the a=2<b count: in addition to those two sets of size two, both corners can dissent together.

When a=b≥3, two more sets are available by switching E and N. The two sets belonging to the same corner intersect in exactly two paths: the corner route and the route given by swapping its one turn. Indeed begin with the set in which all a E's occur in the first a+1 letters and also require all a N's in the last a+1; the two central slots must then contain one of each. Sets belonging to opposite corners are disjoint, since either their short windows agree and would need 2a positions, or their overlap has just two slots and cannot contain a≥3 moves. Using both flips at one corner leaves 2a−2 dissenters there; the singleton corner switch can only add one, since the common corner has canceled. This is larger than a. Selecting a single flip at either corner and canceling its corner is therefore the only way to obtain exactly a dissenters, for the stated four patterns. In the broad and square cases just treated the total union of these flip supports has size less than M−d (at a=b=3 it is 12<17); there are no extra routes obtained by complementing a larger flip pattern.

At a=b=2 the four nonboundary paths have product of signs +1: on every layer their visited vertices occur with even multiplicity. This is the only relation, since the map to path products has rank ab+1=5 by the unanimous-probability formula. The seven pairs listed in the theorem follow at once.

Every attainable path-sign pattern has the same number of preimages under the homomorphism from vertex signs. Each admissible dissent set and its opposite majority orientation therefore contribute the same probability as the two unanimous patterns. This proves the stated ratios (the extreme probability is 2^(−ab)). The geometric invariant is the marked swap, not the total size of the section; compare the [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md).