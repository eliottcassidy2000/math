# Exact rounding with one marked flow: only the signed cycle sums matter

The [augmented-circuit rounding bound](https://github.com/eliottcassidy2000/math/blob/3edffc14e84764ebc45e2634fd5ee211234d04e9/research/project11-augmented-circuit-witness-rounding.md) allows large loss on a completely general chart. If the membership equations really are a graph incidence system, there is an exact alternative structural test.

Let B be the oriented vertex-edge incidence matrix of a finite graph and let c be an integral marked output row on edges. For an oriented traversal of an undirected simple cycle C write σ_C for its ±1 circulation on the edges. Then the following are equivalent:

1. For every integral b,v and every integral bounded coordinate box, the polytope Bx=b, cx=v in that box is integral (every vertex is integral).
2. Every simple cycle satisfies |cσ_C|≤1.

Consequently, under condition 2, a real witness with integral right-hand sides rounds to an *exact* integer witness with each coordinate in its personal floor/ceiling interval. No discriminant, square-root, or logarithmic factor is needed. Checking all cycle weights is a stronger demand than having unit local pivots, but weaker than asking that the entire augmented matrix be totally unimodular.

## Proof

At a vertex x, hold the coordinates already at box bounds fixed. The subgraph on the remaining free edges has a cycle space of dimension at most one: otherwise a nonzero circulation in the kernel of the scalar row gives a two-sided perturbation inside the free box, contradicting the vertex property. If it is a forest, the integral imbalance equations after subtracting fixed-bound flows determine the free entries integrally, by peeling leaves.

If its cycle space has dimension one, select an edge on the unique cycle and put its free value temporarily at zero. The remaining forest equations have an integral solution, since the original real solution can be moved along the cycle until that edge is zero. Every real solution with those bound coordinates has the form x_0+t σ_C with x_0 integral. At a vertex the marked row cannot annihilate this cycle, so cσ_C=±1 by hypothesis. Therefore the integer v forces t integral. This proves integrality. The floor/ceiling box is a special case and is nonempty because it contains the given witness.

Conversely if |cσ_C|≥2, orient the cycle so cσ_C is positive. Fix off-cycle edges to zero and give cycle edges the signed boxes between 0 and their values in σ_C. Take b=0, v=1. There is a unique feasible flow σ_C/(cσ_C), a fractional vertex. The example can also have an integer global witness outside the tested box: take two disjoint cycles with marked sums 2 and 1 and freeze the second cycle to zero in the box. The second cycle separately gives an exact integer witness, but it cannot repair the fractional witness while staying in its floor/ceiling box.

## Why paths do not count here

The full augmented matrix is totally unimodular iff every simple path **as well as** every simple cycle has signed c-sum in {0,±1}. For a minor containing c, collapse the vertices whose incidence rows were not retained to one root. If the remaining incidence block has corank one on its selected columns, its cofactor vector is a signed unit circulation on the unique surviving circuit of this collapsed graph (including a loop at the root), by the incidence minors being 0 or ±1. Its dot product with c is the determinant. Each such circuit is a simple original cycle or a path whose ends were collapsed. Conversely select the edges of a simple path and the incidence rows of its internal vertices, or the edges of a simple cycle and all but one of its vertex rows; their corresponding minor is its signed c-sum. For the box-rounding problem all vertex balances are fixed, so path circulations are not available and only cycles matter. For example on a two-edge directed path with c=(1,1) the augmented matrix has a determinant-2 minor, yet the full flow equations have no rounding loss at all.

This gives a precise positive case to look for after [identifying the actual marked evaluation row](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e064a8e9853cf3de4500f87f14de40c099ea04a/sources/project11-normalized-output-evaluation-and-stage-weight-gluing.md). It compares with the [moving-hole cut model](https://github.com/eliottcassidy2000/math/blob/ce5323333003575bafbc2b3d919368449697816f/research/gilbreath_moving_hole_certificate_undirected_cut.md) as another case where keeping the underlying graph gives an exact verification. No claim is made that the actual bounded Witt membership equalizer is a graph incidence matrix.
