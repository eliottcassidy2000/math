# Matching gives the exact cost of pair-overlapping Gilbreath parity lanes

[Shannon's meet-closed raw-lane theorem](https://github.com/eliottcassidy2000/math/blob/31d51e7bf382431de2a92999dd3eb9a213143cd3/research/shannon-gilbreath-meet-closed-decimated-driver-banks.md) distinguishes banks that pay independently from banks whose transformed columns can pay several marks at once. For a bank whose transformed columns pay at most **two** marks, the entire loss, not just its first unit, is a matching number.

## Statement

Use Shannon's high-digit Pascal transport and then invert the named low-lane zeta matrix. The resulting basis columns are the unit vectors on the measured set J. Suppose every other column has weight at most two. Form the simple graph G on J with uv an edge iff some actual column is the pair u+v. For a report with transformed odd-mark set T, the minimum compatible number of odd drivers is

    |T| - nu(G[T]),

where nu is maximum matching size in the induced graph. In particular, the largest such minimum is |J| - nu(G), attained by the all-ones transformed report. This is a deterministic minimum on the binary relaxation; inside a whole high-address interval the guarantee adds over disjoint blocks. Actual prime tapes need not realize all reports or all their minimum-weight completions.

## Proof by shortening paths

A matching inside T pays its matched vertices with one column per matched edge. Use singleton columns on the unmatched vertices. Conversely, a completion can be read as a subgraph of G with a new ground vertex g: a singleton column is an edge to g, and a pair column is an edge in G. Zero columns can be omitted, and using two columns with the same report cannot improve the minimum. The odd-degree vertices outside g are exactly T. Split the subgraph into trails pairing odd vertices and closed trails; discard the closed trails. A trail from T to g costs at least one; a trail between two vertices of T of length at least two costs at least two. Only length-one trails entirely in T can beat the separate singleton price. They pair disjoint vertices, hence save at most nu(G[T]). This proves equality. Adding one vertex to T grows the matching by at most one, so the displayed cost is monotone in T and is maximized at J.

The rank is still |J|. It cannot see whether overlaps share a common read: for example one large star only loses one unit even though every edge denotes an overlap, whereas a disjoint union of edges loses one for every edge.

## Realize a chosen overlap graph by actual low-address lanes

Give every edge its own binary digit. Use, for each vertex, the subset of digits on its incident edges plus its own private digit, and add the empty lane. The private digits ensure that the nonempty lanes are incomparable. On the empty lane the named zeta column is all ones, so after coordinate inversion the empty-address column is just the empty-lane unit. A nonempty address reports on at most two vertex lanes: choosing an edge digit alone reports on its two ends, and two different lanes can contain no other common digit. Thus the graph after inversion is the given graph plus an isolated vertex for the empty lane.

For the pentagon and Petersen the private digits can be dropped: the distinct incident-edge sets have common size 2 and 3, respectively. In the pentagon, five edge digits give a 32-driver block. The six measured lanes can certify at most four odd drivers; for any report the exact count is its odd-mark count minus the matching on those marks. The Petersen gives eleven lanes and maximum six, using fifteen edge digits and a perfect matching. These are palette constructions, not assertions that real prime reports hit their formal maximum.

## Checks and cross-links

The formula was checked on all simple graphs with 1 through 5 labeled vertices and every nonempty report (32,767 cases), comparing breadth-first distances under singleton/pair XOR moves against a matching recurrence that either leaves the first marked vertex unmatched or pairs it with a marked neighbor.

* [Shannon's Ferrers/zeta bank](https://github.com/eliottcassidy2000/math/blob/31d51e7bf382431de2a92999dd3eb9a213143cd3/research/shannon-gilbreath-meet-closed-decimated-driver-banks.md) is the no-edges case of this cost formula.
* [Euclid's shared collar edits](https://github.com/eliottcassidy2000/math/blob/806a0cab59ad4a6c19c4a35f49b8284344b38a9a/research/euclid-gilbreath-dyadic-zero-band-raw-ending-edit-distance.md) price repairs of physical input labels, not compatible driver completions. The common issue is that a paired move must be paid for just once. The matching graph here is on transformed marks.
* [Weil's shared-index carry tensor](https://github.com/eliottcassidy2000/math/blob/f09153776de0e061a213953250e9bf752b50e83c/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) keeps the shared coordinates instead of merging estimates for adjacent outputs. Here a shared coordinate saves a full payment precisely when it can be one edge of a matching; its disconnected components can be charged separately.
* The old degree-2/degree-3 Moore examples now have an exact distinction here: C5 has one unmatched vertex in a maximum matching, while Petersen has none. This is a transfer of the matching invariant, not of the Moore extremality theorem.

A short raw bank can spend the remaining read budget on the incoming integer height, as suggested by the [fixed-predecessor obstruction](https://github.com/eliottcassidy2000/math/blob/b572c176a252b7fb0df672a113bbe9e03d55e1ef/research/cauchy-gilbreath-fixed-small-predecessor-and-unbounded-silent-edge.md). The present formula supplies that bank's exact parity guarantee, but no arithmetic lower bound for a growing collar and no uniform reset.

## Robust price after the lane-basis change

Suppose at most f reported transformed **mark bits** are wrong, and the observed ones form T. Put r=max(0,|T|-f) and m=nu(G[T]). The exact minimum compatible driver count is

    max(ceil(r/2), r-m).

Indeed the cost already proved is monotone, so one can drop observed ones rather than add any new ones, and take exactly r survivors. No r-vertex induced subgraph of T has matching size greater than min(m,floor(r/2)). This limit is attained: keep the endpoints of that many edges from a maximum matching of G[T], and fill the remaining slots from T. With announced erasures, take T only from the nonerased reports; a minimizing completion sets all erased marks to zero. The same expression then covers f additional wrong nonerased mark bits. These are faults after the basis change, not physical raw-gap flips: one such raw error can affect many transformed marks through a Pascal incidence column. This is the precise separation from [the shared raw-comparison fault budget](https://github.com/eliottcassidy2000/math/blob/43c15d3d31ad59f40fcd8081c0af3901f8854174/research/gauss-gilbreath-shared-driver-windows-adaptive-erasure-transition.md).
