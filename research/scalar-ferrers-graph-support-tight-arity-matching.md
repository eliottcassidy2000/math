# When a Ferrers gcd is one product: matching the local optima

Specialize the [arbitrary-product recovery formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41aa5fbe656299504861c0fdaf3e4705f7d641ce/notes/scalar-ferrers-arbitrary-product-recovery-and-primewise-joins.md) to a simplex and supports consisting of vertices and edges of a graph G. Work at an addressed simplex point u with positive coordinates u_i on J, all singleton marks retained, and set T=Σ_(i∈J)u_i. Use the graph induced by J. A cover allows singleton blocks. The fewest blocks for covering a vertex set S by induced edges and singletons is |S|−ν(G[S]), where ν denotes maximum matching size. The matching gives the upper bound; for the lower bound a minimum cover has no redundant singleton or edge, and each edge component must be a star (an edge with both endpoints having other chosen incident edges is redundant). Choosing one edge per star gives a matching of the size saved by the cover.

## Exact arity threshold per prime

At arity k a support L containing i is eligible exactly when
```
1+|J\L|−ν(G[J\L]) ≤ k.
```
Thus each prime chooses the heaviest eligible singleton or incident edge (weight Σu_j on that support), and its gcd exponent is T minus that weight. This is a polynomial-time matching formula, with no enumeration of covers.

## Exact criterion for one product at stable arity

At arbitrary arity the heaviest support containing i is an incident edge ij for which u_j is largest among i's neighbors, or the singleton if i is isolated. An individual product equals the stable gcd coefficient if and only if the nonisolated vertices admit a **perfect matching of mutually heaviest edges**. Here “mutually heaviest” means j attains i's maximum neighbor weight and i attains j's. Singletons on isolated vertices are mandatory.

Indeed normalize every joining factor to the restriction of u to its support; this cannot increase its exponents. If a product already attains the gcd, normalization retains that equality. A coordinate covered by two factors pays strictly more than its minimum, because every extra factor containing it adds at least one p_i-digit. Upon partitioning the support, each factor must be locally heaviest at every vertex it covers. This is precisely the matching condition. Conversely such a matching and the isolated singletons give one product attaining the gcd.

For a unit point this reduces to a perfect matching on the graph after dropping isolated vertices. For a weighted K₄, take u=(1,2,3,4): the only mutual heaviest edge is between the two heaviest vertices. To reach the gcd each low-weight vertex needs the weight-four neighbor, so no one product works, even with unlimited arity and all six edges present. Exactly **three** products are needed: covers with edge 14, edge 24, and edge 34, each completed by the complementary edge; no product can attain the minima for two of coordinates 1,2,3 since their required edges all use 4. This gives the sharp three-product example.

The two-address dictionary separates counting how many marks one cover can fill from requiring the same integer product to fill them. The distinct-prime gcd can delegate its valuations separately; an individual product has to pay once in a common matching. This is a scalar model comparison, not a projective lift.
