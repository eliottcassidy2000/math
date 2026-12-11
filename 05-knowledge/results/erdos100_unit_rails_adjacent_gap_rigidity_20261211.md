# Erdős #100 on translated unit rails: adjacency forces a singleton

Extend [Euler's translated two-rail result](https://app.slack.com/archives/C0CR5PHT4LR/p1797031728900119) by a direct local rigidity argument. Use the [formal separation condition](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/100.lean): distinct distance values, including zero, differ by at least one. For any two parallel rails with arbitrary horizontal translates of the unit lattice, the strong bound diameter >=n−1 holds for **every n>=4**. The threshold is sharp in this geometry: an equilateral triangle of side one uses two half-offset unit rails and has diameter one. No assertion follows for arbitrary planar configurations.

## One unit edge fixes the entire other rail

If one rail contains points at x and x+1, every point on any other parallel rail must have horizontal coordinate x+1/2. Indeed their horizontal absolute projections to that point differ by at most one. The map s→sqrt(s²+b²) for nonzero rail spacing b is strictly gap-contracting, so the two cross distances must be equal; that forces the midpoint. This is stronger than an extremal signed-difference count, and works with any number of parallel rails.

For two rails, a horizontal unit edge thus makes one rail a singleton. The other rail can have at most one unit gap: two different unit intervals have different midpoints. It has n−1 points and at least n−3 gaps of size at least two, plus the possible unit gap, hence span >=2n−5>=n−1 for n>=4. If there is only one nonempty rail, the conclusion follows immediately from spacing.

## No unit edges: the only narrow case is two step-two progressions

Without unit edges the rail occupied by the larger group has span at least twice its size minus two. This already gives n−1 if n is odd or the groups have unequal sizes. Otherwise n=2m with m>=2, and a putative diameter <n−1 would force both rail spans to equal n−2 (they are integers). Thus both are arithmetic progressions of m terms and step two. If their left endpoints differ by δ then horizontal total span is n−2+|δ|, so |δ|<1.

If 0<|δ|<1, the absolute cross projections include |δ|, 2−|δ| and 2+|δ|, arising from the same-index and neighboring-index pairs. The gaps between these successive values are 2−2|δ| and 2|δ|, which sum to two. At least one gap is <=1, and yields distinct cross distances separated by less than one, a contradiction. Therefore δ=0. Both rails now contain both endpoints, and the within-rail distance n−2 and the diagonal cross distance sqrt((n−2)^2+b²) are distinct, so the diagonal is at least n−1.

The proof also gives a quick stress test for more general point sets on rails: a physical unit edge collapses the horizontal position of every other rail, while the remaining obstruction without unit edges is exactly the loss of the integral step-two lower bound.
