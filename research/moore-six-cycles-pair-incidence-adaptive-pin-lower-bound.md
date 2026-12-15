# The all-unchanged transcript costs at least ten in the 50-slot guard

[Littlewood's six-pin result](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) is an imposed repair, not an observation guarantee. Along an all-unchanged transcript a query removes only its own vertex. Since the choices on that transcript are fixed even in an adaptive tree, a lower bound for an ordinary hexagon hitting set is a worst-case query lower bound.

## Exact pair-incidence formula

In a [diameter-two Moore graph](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) of degree d, the number of hexagons through an edge is (d−1)²(d−2). Orient the edge and count continuations to an oriented four-edge path, discarding the (d−1)² that already close with an edge after four steps. Equivalently, each initial three-edge path has d−1 extensions, exactly one closing a pentagon; close each of the other paths by the unique common neighbor of its endpoints. The resulting hexagon is induced by the girth-five condition, and counting from the directed edge has no multiplicity.

A nonadjacent pair can have hexagon distance two or three. Distance two fixes its intermediate neighbor and reduces the continuation count to (d−1)(d−2) by the same argument from a directed two-edge path. For distance three, there are d−1 internally disjoint length-three paths from one endpoint u to the other v: for every neighbor a of u other than the common neighbor, the unique common neighbor of a and v determines the path. Two such paths cannot share their second internal vertex (that would make a four-cycle), and cannot have cross-position overlap (that would give another common neighbor of u,v). Choosing two gives exactly binom(d−1,2) hexagons. Thus nonedges lie in 3(d−1)(d−2)/2 hexagons. Double counting incident edges gives d(d−1)²(d−2)/2 hexagons through each vertex.

For Hoffman–Singleton these numbers are 180, 45 and 630 respectively. Enumerating the 5,250 cycles via the linked construction confirms these values for every pair and vertex.

## From overlaps to the lower bound

For any nine queried sites let k count how many of the nine a particular hexagon contains. For k between 0 and 6,
 
    1_{k>0} ≤ k − (1/3) binom(k,2).

Indeed for k>0 the difference is (k−1)(1−k/6). The first-moment sum is 9·630 and the pair sum is at least 45·binom(9,2), with an extra 135 per edge inside the queried set. Hence at most 5,130 hexagons are hit, and at least 120 + 45 e remain, where e is the number of queried edges. Every nine-query all-unchanged branch therefore leaves a future obstruction. At least ten observed pins are necessary, versus six imposed pins. This is a lower bound, not a ten-query strategy or a claim for the twelve-orbit sextic.

The common structure with the marked norm box is the need for rows of a dual readout rather than just a count: the first moment counts how often each query hits, the pair-incidence matrix prices redundancy. Unlike the independent norm switches, observation cannot choose its own sheet, so the imposed repair is not interchangeable with a measurement.
