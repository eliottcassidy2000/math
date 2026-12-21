# Fixed one-lie edge reads for the hidden slab coordinate, at every order

Build on [Littlewood's six-coordinate read bank](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) and the [arithmetic readout distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/arithmetic-cut-rank-versus-parity-shadow.md). The coordinate atlas is given, as in the six-coordinate problem. This is not reconstruction from an unlabeled graph.

Let n=2m be the number of full hypersimplex coordinates, with one hidden (deleted in the visible metric). An edge exchanges two coordinate names. Its squared length is 1 iff the deleted name is in that pair and 2 otherwise. Thus it is a two-name membership query. Opposite edges give the same pair; even after identifying them each pair has binom(n−2,m−1)/2 distinct physical copies for m≥3, obtained by choosing the other m−1 entries up to complement. In the optional signed-query model all answers may also be globally inverted; for even m this is a metric reporting convention, not a global reversal symmetry of the triangle register.

**Exact fixed budget after one arbitrary wrong read:** for every even n≥8, both the unsigned and signed models take
```
ceil((6n−1)/5)
```
reads. The unsigned formula also holds at n=6 (seven reads); the signed six-coordinate case instead needs nine. The construction uses no duplicate logical pairs or repeated physical edges.

## Lower bound works even with arbitrarily many physical copies

Let q be the number of reads. Represent the chosen pairs as a multigraph. Different names u,v have incidence-word distance d_u+d_v−2m_uv, where m_uv is the edge multiplicity. Distance at least three is necessary; in the signed model we additionally need distance at most q−3.

- A zero-degree name requires every other degree to be at least three, already giving q≥3(n−1)/2.
- If all degrees are at least two, the x degree-two names are independent. Their 2x edges go into the other n−x names, whose sum of degrees is at least 3(n−x) as well. Hence q≥max(2x,(3n−x)/2)≥6n/5.
- There can be only one degree-one name, and its neighbor has degree at least four. With x degree-two names, the remaining n−x−1 names have degree sum at least both 2x+1 and 3(n−x−1)+1. Thus q≥max(2x+1,(3n−x−1)/2)≥(6n−1)/5.

## Fixed banks attain it

Use the following five base sizes and append disjoint K_(2,3) blocks (five names, six reads) as needed:
```
5: K_(2,3).
6: K_(2,3) plus a leaf attached to a degree-three name.
7: K_(3,4) minus a matching of size three.
8: Five degree-two names joined to pairs of three high names,
   with pair choices ab, ab, ac, ac, bc.
9: Four high names a,b,c,d with one edge ab;
   five degree-two names joined to high pairs ac, ac, bd, bd, cd.
```
Repeated high pair choices refer to different degree-two names and yield distinct simple edges. Each degree-two name has only degree-three-or-four neighbors, and any single leaf has a degree-four neighbor. These facts give distance at least three within and across blocks. All degrees are at most four, with at most one degree-four name in the bank, so all distances are at most seven. Hence the signed upper bound holds as soon as q≥10, in particular at every n≥8. (The displayed seven-name bank has maximum distance six and also works in the abstract query problem.)

## Why eight signed reads fail at six, without an enumeration

If a signed eight-read bank existed, same-degree-parity names would be at distance exactly four and opposite parities at distance three or five, as in the parity reduction discussed in the slab thread. Sum the five distances from a name of degree d: the result is 2d+16. Its deviation from 20 is therefore 2d−4, a sum of signs over the opposite parity class. If all names have one parity this forces every degree to be two, contradicting total degree 16. Otherwise the odd class has size two or four.

If it has size two, the four even degrees are all two and the two odd degrees are at most three, still a contradiction. If it has size four, the odd degrees are 1 or 3, the even degrees are 0, 2, or 4, and there cannot be two degree-one names. With four odd degrees of three, the four names must induce all six edges (their distances are four), exhausting their degrees. The two even names cannot obtain total degree four from each other without giving identical incidence words. In the last case the odd degrees are (3,3,3,1) and the even degrees (4,2). The leaf must join the degree-four name, which must also meet the degree-two name. But each degree-three name must meet the degree-four one to bring their distance down from seven to at most five. This needs five edges at a degree-four name. Thus eight is impossible; [Littlewood's nine-read construction](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) attains nine.
