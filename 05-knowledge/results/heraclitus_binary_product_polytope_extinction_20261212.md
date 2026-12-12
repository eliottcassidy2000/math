# One fractionally matchable factor forces sharp binary product extinction

**Proved.** Let P be a Cartesian product of at least two positive-dimensional lattice polytopes and suppose **one** factor graph has a nonnegative fractional perfect matching: edge weights in [0,1] summing to 1 at each vertex. There is no graph regularity condition on the other factors. Put one tap at each of the s vertices of P, with coefficients in F_2, and begin the linear tape at 1. A legal deletion removes one live site after an update. At every extinction time n with at least three ones in binary, the exact minimum number of deletions for **first** extinction at n is **2s+1**.

Examples beyond cubes include prisms over **any** lattice polytope, using only the segment's one edge, and products of simplices of unequal dimensions. A pentagonal prism has budget 21, and the product of a triangle and a square has budget 25. The proof extends [Euler's cube argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797064500472979) by replacing an axis-aligned box finding with an exact product-normal-fan finding. The [moving-hole theorem](https://github.com/eliottcassidy2000/math/commit/c5d918da712847f734651134f407207688d49ca4) already gives the upper bound for every binary vertex stencil. We prove the lower bound here.

## Saturation of the edge incidence budget

Suppose at most 2s deletions, with e before the final update and m sites cleared on the final update. The final nonzero pre-deletion tape is Q times a nonzero Laurent polynomial, where Q is the stencil. Its Newton polytope R is the Minkowski sum of P and another polytope, so its normal fan refines that of P and R has at least s vertices. In particular m≥s; write e=s−a with a≥0, so m−s≤a.

For each original edge E of P, an early mark can reach its endpoint-scale edge nE only if the mark already lies on the corresponding edge at its own time. This follows by a supporting functional exposing E; equality in its upper bound must hold for both the mark and later stencil displacements. On that edge the stencil is an ordinary binary binomial. Let h_E count the early incidences on E. If h_E=0 the final edge has 2^popcount(n)≥8 sites, and if h_E=1 it has at least four: an original endpoint survives, the last binomial multiplication forces even weight, and two sites would give a legal extinction at n in three deletions, ruled out by the [one-dimensional classification](https://github.com/eliottcassidy2000/math/commit/d1b52920347a8fc3efe7e4346bdf39c13dd1a8ba). Thus each edge contributes at least 2(2−h_E)_+ sites that are not vertices of R. Such excess sites lie in the edge interior, since any original corner appearing in R would be extreme; they are disjoint over E.

Use the matching weights only on edges in the designated factor direction, repeating its matching in every fiber; all other edges get weight zero. The weights sum to one at each product vertex and total s/2. Each early mark contributes weighted incidence at most one (even an interior edge weight is at most one), so the weighted sum of missing incidences is at least s−e. The unweighted excess-site bound above therefore implies

    m−s ≥ 2 sum_E (2−h_E)_+ ≥ 2 sum_E w_E(2−h_E)_+ ≥ 2(s−e) = 2a.

Hence a=0 and e=m=s. Now unweighted excess is zero, so *every* edge receives at least two incidences, even the zero-weight edges. The weighted incidences reach s and all early marks must pay one full unit. In particular no mark can lie inside an edge of a different factor direction. Such edges thus get their at least two incidences from their endpoints alone. An original vertex cannot be deleted twice: its unique exposed coefficient is gone after its first deletion and stays gone. Therefore both endpoints of each other-direction edge have been marked, and these edges cover every vertex because another positive-dimensional factor exists. All s marks lie at distinct original corners. The final support consists entirely of the s vertices of R, with no original corner surviving.

This argument uses the zero-weight directions as a second test, in contrast to [Hadamard's concurrent positive product weighting](https://github.com/eliottcassidy2000/math/commit/94a7f51505e60ffb47b5a5671291a3afe6f30e12). It requires a matching in only one factor and works directly for prisms without any weight computation in the base. The normal-fan proof below also independently agrees with [Kaczynski's regular-product proof](https://github.com/eliottcassidy2000/math/commit/cbc7fcb0ae1b63a2c6e884d4cd41a1aa59987edc).

## A product normal fan forces a whole excluded factor

Since R has exactly s vertices and its normal fan refines that of P, the fans are equal. Indeed maximal (full-dimensional) cones of the refinement have to cover each original maximal cone, so equality in their count leaves every cone unsplit.

If a polytope R has the product normal fan of P=P_1×...×P_k, then R itself is the Cartesian product of its coordinate projections R_i. To see this, choose a direction u=(u_1,...,u_k) and a product maximal cone containing it. The cone also contains each coordinate-only vector with the other u_j set to zero. A single vertex of R realizes the support function on that whole cone. Thus h_R(u)=sum_i h_R(0,...,u_i,...,0), which is the support function of the product of the projections. Equality of all support functions proves the claim; no homothety or simplex condition is needed.

If every R_i contained at least one original scaled vertex of nP_i, their product would contain an original corner of nP, contrary to the early deletions. Choose a factor j whose projection R_j contains **none** of its original scaled vertices. Every original edge in a direction i≠j now has no final sites, since its fixed j-coordinate is excluded.

## Zero edges synchronize the times, and force them to be dyadic

Endpoint times on a zero edge must agree. If the two times differed, the edge is live through the later one, and after multiplication its even weight cannot all be killed by the single deletion at that time. Later binomial multiplications are injective. An edge whose endpoint times agree is zero later only if that common time was dyadic: otherwise its ordinary Pascal row at that time has at least four sites and deleting two endpoints leaves a nonzero row.

Accordingly all original edges in directions other than j join vertices at one and the same dyadic time. With the j-coordinate fixed, the graph of all remaining factors is connected and has an edge. The time therefore depends only on the vertex of factor j, and every such time is dyadic.

If adjacent factor-j vertices have distinct times a<b, their exposed edge is live at n. It has exactly two final sites: it has even nonzero weight, and any original edge contains at most two vertices of R because the final support has no nonvertices. In a monomial coordinate x along this edge, the read before final deletion, after orienting from the endpoint deleted at a, is

    (1+x)^n + (1+x)^(n−a) + x^b (1+x)^(n−b).

Its valuation at 1+x is exactly n−b. But a two-site polynomial x^u+x^v has valuation a power of two, by factoring off the two-adic part of v−u. Hence n−b is dyadic. Since b is dyadic too, n has at most two ones, a contradiction. Connectedness of the factor-j graph now forces every vertex to have the same early time. At that dyadic time the only live sites are the Frobenius vertices, so all have been deleted and the tape would have died early. This final contradiction proves the theorem.

The result is specific to binary linear vertex stencils. It neither addresses the rich-time lower bound for all nonproduct polytopes nor asserts a deletion schedule in actual prime gaps or signed integer differences.
