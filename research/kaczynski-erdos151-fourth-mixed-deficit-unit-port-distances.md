# The fourth mixed deficit unit is forced
2026-12-22. Combine [Hadamard's unconditional four-square ladder exclusion](https://github.com/eliottcassidy2000/math/blob/d33078dbbf23829d8cdd97329598d4ca510fe417/research/hadamard-erdos151-unconditional-four-square-ladder-and-coupled-deficit.md) and [the independently established third deficit unit](https://github.com/eliottcassidy2000/math/blob/f605ff4c2b98e587f390fecba3526389fdcb0756/research/erdos151-square-cluster-third-deficit-unit.md). In the fully pinched setting, let a=2s+2−v be a square cluster's vertex-volume defect and i its pentagon vertex-incidences. Previous work gives a+i−2≥3. The next three equality profiles (a,i)=(2,3),(1,4),(0,5) are all impossible by *port distances alone*. Consequently **a+i−2≥4**, and N≤2S+5T−4c−Y.

## (2,3)
At i=3 no pentagon lies entirely inside K. The no-ladder closure therefore gives exactly the same nine types, and a=2 singles out (v,m,s)=(8,11,4), with edge list
  01,12,23,03,05,45,34,26,46,57,67.
Its only ports (internal degree-two vertices) are 1 and 7, at graph distance three. The sole contacting pentagon must use a length-two path inside K (every shared vertex uses at least one common edge by cubic degree); its endpoints must be ports. There is no such length-two path.

## (1,4)
Again i<5 forbids internal pentagons and a=1 singles out the (7,9,3) corner-of-cube type:
  01,12,23,03,05,45,34,26,46.
Its three ports 1,5,6 are all in the same bipartite class. A four-incidence pentagon would have a length-three path inside K between two ports, impossible by parity. If the incidences split 2+2, each pentagon must share an edge joining two ports; none of these three ports is adjacent to another. These exhaust all partitions because a pentagon meeting K must share an edge and contributes at least two incidences.

## (0,5)
A volume-tight cluster is an open ladder by the zero-defect classification: each added square contributes two new vertices; cubic degree forces extension only along an end rung. The unconditional ladder exclusion bounds it to one, two or three squares (and the other agents' singleton/double exclusions further restrict this to the triple, though they are not needed here).

There are just two possible incidence partitions: 2+3, or one pentagon entirely on the five cluster vertices.
- For the three-square ladder, no two ports admit a length-two path; hence 3-incidence contact is impossible. For the two-square ladder same-rail endpoints do have a length-two path, so consider the 2+3 case explicitly: the three-incidence pentagon uses two same-rail ports, and the two-incidence pentagon uses an end rung. This case is not eliminated by port distances alone. Instead use [Littlewood's independent singleton/double-square exclusion](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2), as identified by Hadamard, to restrict all volume-tight clusters to the three-square ladder. For the triple ladder the 2+3 case is then ruled out.
- An internal pentagon would need an edge not belonging to the square cluster, since the ladder itself is bipartite. Such a chord must connect its degree-two ports at opposite ends. In the triple ladder, same-rail joining makes an additional square, contradicting the maximal cluster. Opposite-rail joining closes a length-four path, but there are FOUR distinct such paths, one for each choice of rung where the rail changes. Each produces a pentagon on five cluster vertices. Thus even one such chord forces at least twenty incidences, not five.

This excludes (0,5) under the independently proved singleton/double veto. The argument does not assume the exterior of the cluster has odd girth greater than five.

## New joint ledger
Since a+i−2≥4 at each cluster, the exact identity from the mixed-cover theorem yields N≤2S+5T−4c−Y. Moreover with D=Σa and δ=2S+5T−N, Hadamard's coupled identity becomes
  2δ = (D+I−6c) + (I+2Y) + D + 2c.
Using the independent private-site inequality I+2Y≥3T gives 2δ≥3T+D+2c. These are necessary all-order bounds. The next equality candidates for the local fourth-unit bound have (a,i)=(0,6),(1,5),(2,4),(3,3).
