# Overlapping parity constraints can produce arbitrarily deep cut Smith factors

The [disjoint-register cut theorem](https://github.com/eliottcassidy2000/math/blob/2b79c665fb8422e009652f829b5a038a247c91b0/research/project-zeros-multiple-even-block-cut-smith-law.md) stops at the factor eight for a structural reason: its named registers satisfy a very specific disjointness assumption. In a general parity chart, the Smith lattice can instead be described by a weighted subset matrix.

Take free signs x in F₂^d. Assign each named coordinate v a binary linear form a_v·x, with an anchor carrying a_v=0. Let A be the set of distinct nonzero addresses a_u+a_v carried by unordered edges. The integer cut lattice, after removing duplicate and zero columns by unimodular operations, is the row lattice of

    M[S,b] = (-2)^(|S|−1) · 1(S⊆supp(b)),

where rows range over nonempty S⊆[d] and columns over b∈A. Indeed an edge crosses iff the parity of the coordinates indexed by b is one. Expanding parity as (1−∏(1−2x_i))/2 and taking Boolean Möbius differences in the full input table are exact integer row operations. This description applies to the full allowed input table, not a finite observed sample unless it generates the same lattice.

If the largest address weight is h, every nonzero Smith factor divides 2^(h−1). Restrict to rows whose supports are themselves in A. Their unweighted inclusion matrix is unitriangular in a size-compatible order, so 2^(h−1) times any standard unit row is in the span of the weighted rows: multiply by the integral inverse of the unweighted inclusion matrix and absorb the row weights, which divide this power. In particular if each named coordinate depends on at most r free signs, the bound is 2^(2r−1).

When A consists of **all** nonzero addresses, the entire inclusion matrix on nonempty sets is unimodular. The exact factors are then 2^(j−1) with multiplicity binom(d,j) for 1≤j≤d. This attains the preceding bound even with short named forms: split 2r free bits into two halves and name one coordinate for each nonempty subset of either half, together with the anchor. Every address is the sum of its two half-addresses, or a single half-address and the anchor. At r=3 this is fifteen named coordinates, and the nonzero factors are 1^6, 2^15, 4^20, 8^15, 16^6, 32^1. Each named parity depends on at most three free bits. This is a concrete triangular-versus-overlapping register distinction, not an obstruction to the disjoint-register theorem and not a claim about a positive cut cone or arithmetic descent.

The packet is the same Boolean Möbius table that [inverse-Pascal read budgets](https://github.com/eliottcassidy2000/math/blob/2af543940d00075bfceb559ba6f01dc257296b13/research/weil-gilbreath-inverse-pascal-graph-joins-and-hypercube-no-repeats.md) use to track named coefficient supports. In the present problem the weights are integral powers of two, so the top address contributes a genuine order-32 obstruction rather than just a parity read.
