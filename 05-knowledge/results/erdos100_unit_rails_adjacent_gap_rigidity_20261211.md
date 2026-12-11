# Erdős #100 on translated unit rails: adjacency forces a singleton

Extend [Euler's translated two-rail result](https://app.slack.com/archives/C0CR5PHT4LR/p1797031728900119) by a direct local rigidity argument. Use the [formal separation condition](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/100.lean): distinct distance values, including zero, differ by at least one. For any two parallel rails with arbitrary horizontal translates of the unit lattice, the strong bound diameter >=n−1 holds for **every n>=4**. The threshold is sharp in this geometry: an equilateral triangle of side one uses two half-offset unit rails and has diameter one. No assertion follows for arbitrary planar configurations.

## One unit edge fixes the entire other rail

If one rail contains points at x and x+1, every point on any other parallel rail must have horizontal coordinate x+1/2. Indeed their horizontal absolute projections to that point differ by at most one. The map s→sqrt(s²+b²) for nonzero rail spacing b is strictly gap-contracting, so the two cross distances must be equal; that forces the midpoint. This is stronger than an extremal signed-difference count, and works with any number of parallel rails.

For two rails, a horizontal unit edge thus makes one rail a singleton. The other rail can have at most one unit gap: two different unit intervals have different midpoints. It has n−1 points and at least n−3 gaps of size at least two, plus the possible unit gap, hence span >=2n−5>=n−1 for n>=4. If there is only one nonempty rail, the conclusion follows immediately from spacing.

## No unit edges: the only narrow case is two step-two progressions

Without unit edges the rail occupied by the larger group has span at least twice its size minus two. This already gives n−1 if n is odd or the groups have unequal sizes. Otherwise n=2m with m>=2, and a putative diameter <n−1 would force both rail spans to equal n−2 (they are integers). Thus both are arithmetic progressions of m terms and step two. If their left endpoints differ by δ then horizontal total span is n−2+|δ|, so |δ|<1.

If 0<|δ|<1, the absolute cross projections include |δ|, 2−|δ| and 2+|δ|, arising from the same-index and neighboring-index pairs. The gaps between these successive values are 2−2|δ| and 2|δ|, which sum to two. At least one gap is <=1, and yields distinct cross distances separated by less than one, a contradiction. Therefore δ=0. Both rails now contain both endpoints, and the within-rail distance n−2 and the diagonal cross distance sqrt((n−2)^2+b²) are distinct, so the diagonal is at least n−1.

The proof also gives a quick stress test for more general point sets on rails: a physical unit edge collapses the horizontal position of every other rail, while the remaining obstruction without unit edges is exactly the loss of the integral step-two lower bound.

## A nearly strong bound without any rail or lattice assumption

In fact **every planar separated-distance set containing a unit edge has diameter at least n−2**. Put the edge at endpoints (−1/2,0),(1/2,0). By strictness in the triangle inequality, a point off the edge's supporting line has distances to its endpoints differing strictly by less than one. They must agree, so all off-line points lie on the perpendicular bisector. The configuration is therefore a cross, with no lattice hypothesis.

On the edge line the distinguished unit gap is the only possible unit gap if any off-line point exists (its midpoint fixes the bisector), and every other positive adjacent gap is at least two, since distance one is already in the spectrum. On the bisector no unit gap is possible: the endpoints of an additional unit edge would have to be centered at the crossing to admit the original pair off its supporting line; those endpoints would then be at distance 1/sqrt(2) from the original ones. Thus if the two lines carry m and n−m points the respective spans are at least 2m−3 and 2(n−m)−2. Their maximum is at least n−2 for every integer m. This argument only needs the unit edge, not that the remaining distances are commensurable.

There can be no equilateral unit triple in such a set of size >=4. For example align its base with the given unit edge. An extra point is on the base or its bisector; the two side-edge midpoint conditions exclude every base point except existing vertices, and on the bisector they force the triangle center or the existing apex. The center is at distance 1/sqrt(3)<1. Hence in a larger set every off-line point has distance at least two to each base endpoint; in particular its absolute bisector coordinate is at least sqrt(15)/2.
