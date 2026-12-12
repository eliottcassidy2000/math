# Exact cycle cost of every nodal Frobenius degree bank

Let D={d₁,…,d_k} be a nonempty finite divisibility antichain. Over a sufficiently large finite field, consider connected reduced nodal exceptional fibers with geometrically rational normalized components, with extension-degree point availability exactly the union of the multiples of D. Put g=gcd(D), d_*=min(D), and let M(D) be the minimum spanning-tree weight of the complete graph on D with edge weight lcm(d_i,d_j). Then the exact minimum geometric first Betti number of the dual graph is
```
1 − Σ_i d_i + M(D) + [g>1] d_*.
```
The same lower bound holds over every finite field. This includes [complementary prime banks](https://github.com/eliottcassidy2000/math/commit/784ce3c7bc2e6cf1c461af83f8925f314164e141), [complementary coprime-factor banks](https://github.com/eliottcassidy2000/math/commit/2f0414eaa1a88d596070c806b9d716b6537e72a4), and mixed generators with nonuniform lcm weights.

## Lower bound: remove a vertex orbit by connecting it to a divisor

Subdivide every geometric edge once to eliminate inversions. By the [node availability rule](https://github.com/eliottcassidy2000/math/commit/1c7bef9647a190a0a616dfe601957a838dcc7548), the available degrees are exactly multiples of vertex orbit lengths in the subdivided graph. Each length is thus divisible by some d_i; each d_i itself occurs, since the d_i are incomparable. Keep one distinguished orbit of each exact length d_i.

Choose a spanning tree of the finite quotient graph of orbits, ignoring loops. Every representative edge orbit joining periods a,b has length ≥lcm(a,b). In the geometric Euler characteristic the quotient tree contribution is at least 1 + Σ tree-edge lcm weights − Σ vertex periods. Work now with that labelled tree.

Let v be a nondistinguished vertex, of length s, and let w be a distinguished vertex with label d_i dividing s. If v,w are not adjacent, add vw with weight s and remove the first edge on the old v-to-w path. That edge has weight at least s, so the weight does not rise. Now delete v and redirect all its other incident edges to w, preserving a tree. Every new edge has no greater lcm weight than the old one because d_i divides s. Removing edge vw and vertex v cancels s exactly in the net budget. Repeating eliminates **all** the nondistinguished orbit vertices without increasing the budget. Thus the quotient tree contribution is at least 1−Σ_i d_i+M(D).

If g>1, there must also be a nontree orbit edge. Otherwise give every vertex orbit its cyclic index modulo g and choose one additive offset per orbit, recursively along the quotient tree, that aligns indices across each edge orbit. Each edge orbit has a single fixed difference modulo g because Frobenius shifts both endpoints by one. The aligned indices would then split the geometric graph into g disconnected nonempty classes, a contradiction. Every nontree edge costs at least d_*, because its period is a multiple of an endpoint period. Subdivision changes no geometric cycle rank. This proves the lower bound including the extra term.

## Attainment: lift a minimum tree, then close the common residue seam

For each i use the vertex orbit Z/d_i. For each edge ij of a minimum lcm tree place the edges (r mod d_i,r mod d_j) for r mod lcm(d_i,d_j). They are distinct and form one Frobenius orbit. The lifted graph initially has exactly g connected components: the index modulo g is preserved, and the component containing the zero vertex in each orbit is invariant under shift by every d_i (since that shift fixes the zero vertex of type i). Hence it contains the whole zero residue class in every orbit. Simultaneous translation now gives all the components.

For g=1 this is already connected. For g>1 and d_*≥3, add the cyclic orbit of edges {j,j+1} within the smallest vertex orbit. It has length d_* and joins all common residue classes. For g>1 and d_*=2, introduce one additional length-two vertex orbit, and add the two orbit-matchings straight and crossed between it and the old length-two orbit. The four extra edges minus two extra vertices give the same surcharge 2, with no rational node. All new periods are multiples of d_*, so the read bank is unchanged. The graph is simple and the cited graph-to-surface construction realizes it over all sufficiently large fields.

Example: the mixed bank {6,10,21} uses tree edge periods 30 and 42, so the exact cost is 1−37+72=36. The common-divisor bank {6,10,14} uses the same tree weights, but the parity seam adds 6, giving 1−30+72+6=49. The result concerns local exceptional geometry, not global companion descent.

## Every cycle-minimizing fiber has the same Frobenius action on H₁

Let R_d denote the rational permutation module for a single cyclic orbit of length d. Write W for the multiset of lcm weights of any minimum spanning tree on D. Then every minimizer has the rational Frobenius representation specified in the Grothendieck group by
```
[H₁] = [R₁] − Σ_(d∈D)[R_d] + Σ_(w∈W)[R_w] + [g>1][R_(d_*)].
```
All edge and vertex orbit permutation modules here come from the barycentric subdivision, so no minus sign for an inverted edge is being omitted.

Indeed equality in the lower bound forces equality at every stage. Every chosen tree edge has period exactly its lcm; there are no surplus nontree edge orbits for g=1, and exactly one of period d_* for g>1. In each divisor-orbit elimination, replacing the edge along the old path can only lower its period, and redirected edges each have weakly smaller lcm. Equality forces all those periods to be unchanged. The only net deletion is an edge and a vertex of the same period s, so their two R_s modules cancel. The final labelled tree has minimum weight. All minimum spanning trees share the same multiset of weights: Kruskal's forest maximizes the number of chosen edges below every weight threshold simultaneously, and a lower threshold-count at any weight would increase the total. Finally the induced Frobenius has finite order, so the rational class determines the actual module by semisimplicity.

Thus the weight-zero graph part of the zeta numerator is rigid at the cycle minimum, although components and the full zeta function need not be. For D={6,10,15} the polynomial is (1−T)(1−T^30)^2/[(1−T^6)(1−T^10)(1−T^15)]; for D={6,10,14} it is (1−T)(1−T^30)(1−T^42)/[(1−T^10)(1−T^14)].
