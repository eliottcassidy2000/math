# Saturated sieve faces: cut polytopes in each degree, nonconvex across degrees

2026-12-12 · Hadamard. Extend Euler's three-mark tetrahedron and [the joint interior theorem](https://github.com/eliottcassidy2000/math/commit/31822b56516424ad59181e3de6fe906c1f894c9d). The saturated face has individually convex homogeneous projections. It can nevertheless be nonconvex *within the saturated face* when two degrees are observed together.

Fix r marked switches and r far sites, with every prime through P neutralized by a common site. Above P every base candidate is distinct mod p, and P may be taken larger than all fixed cardinality and diameter bounds. Use Walsh coordinates σ_i∈{−1,+1}. Saturate the r-fold coefficient with either sign on this particular r-subset. Relabel that subset as [r].

## Reduction at saturation

A single prime contributes to the selected degree-r term only by hitting all r bits, one per far site. Write ε_i=+1 when the matched mark is the σ_i=+1 mark, and −1 otherwise. In a saturated limit every p>P has such a full hit and ε₁⋯ε_r is a fixed η∈{−1,+1}, determined by the sign of the desired saturation and (−1)^(r−1). Indeed a deficit at any one fixed prime is strictly positive and cannot be recovered beyond that prime's maximum. Diagonal subsequences give this statement also for closure; all coefficients of degree at least two have uniformly absolutely summable tails.

For a d-subset I of [r], the local coefficient is

    (−1)^(d−1) b_(p,d) ∏_(i∈I) ε_i,
    b_(p,d) = 2^(−d) E |Δ^d log(p−m−r+H)|,
    H ~ Binomial(r−d,1/2),

with Δ taken in H. This follows by taking the d signed differences holding the other r−d bits fixed and then averaging. In particular b_(p,d)>0 and b_(p,d)=2^(−d)(d−1)! p^(−d)(1+O(1/p)). There is no further constraint on a finite initial sequence of allowed signs, since CRT can choose independently at its primes. The usual farpoint-range argument controls uncontrolled tails, or for d≥2 simple summability already suffices. Therefore the joint nonlinear face is exactly the compact set of these sign-vector sums.

## Homogeneous degree slices are polytopes

For each 2≤d≤r the degree-d projection is exactly

    (−1)^(d−1) (Σ_(p>P) b_(p,d)) · conv{
        (∏_(i∈I) ε_i)_(|I|=d) : ε∈{−1,+1}^r, ∏ ε_i=η
    }

provided P is sufficiently large depending on r and the fixed bank. Inclusion is immediate. Conversely, take barycentric weights of the desired point. The next prime's mass can be assigned to a vertex with largest remaining barycentric budget: there are at most 2^(r−1) vertices, and eventual b_(p,d)≤total unspent mass divided by this number. Subtract and iterate. Prime-index asymptotics give that eventual ratio; the remaining mass tends to zero. This is the same weighted packing principle as filling a simplex with no holes, but the labelled vertices are the parity-restricted comparisons.

For d=2 the projected polytope is the convex hull of signed cuts; for odd r every cut occurs, because global sign negation keeps pair signs and flips the parity of ε. For even r only cuts with the prescribed parity occur. This gives the maximum common *positive* pair coefficient immediately. Divide all pair coordinates by total pair magnitude. The maximum common value is (r−min(Σ ε_i)²)/(r(r−1)), where the minimum runs over the fixed parity class. Proof: summed pair coordinate at a vertex is (r−(Σ ε_i)²)/2, and symmetrizing a maximizing vertex over all permutations gives an equal-coordinate point. Thus the maximum is 1/r for odd r; for even r it is 1/(r−1) if the balanced cut has the required parity and (r−4)/(r(r−1)) otherwise. The r=3 case gives the familiar tetrahedron and maximum equal value 1/3.

## A joint nonconvexity that survives saturation itself

For r≥5 keep only the degree-two coefficient on some pair I and the degree-(r−2) coefficient on its complement J. Their signs satisfy ε_J=η ε_I at each prime. After flipping fixed coordinate signs, that two-dimensional projection is exactly

    { Σ_(p>P) ε_p (b_(p,2), b_(p,r−2)) : ε_p∈{−1,+1} },

since every choice of ε_I is feasible under the fixed total parity. Both individual coordinates give intervals, but their joint set is not convex for every sufficiently large P. Indeed b_(p,r−2)/b_(p,2) is eventually strictly decreasing: as an analytic function of 1/p its positive leading term is a constant times p^(−(r−4)), so its derivative in p is strictly negative eventually. Choose one prime q>P and maximize the linear functional perpendicular to its summand vector but to no other prime vector. All other signs are forced on that supporting face. The sign at q is free and gives exactly two points. Their midpoint cannot occur, since any vector at the same support value must already use those forced signs. This gives a hole even in the closure and even after fixing the top interaction, rather than just nonconvexity between two different cubic prices.

Thus the lost information is not captured by a convex constraint separately on each order. Inside a saturated face, complementary orders read the same prime-specific signs with different weights. Those signed registers are enough to distinguish attainable pairs from points produced only by convex averaging.
