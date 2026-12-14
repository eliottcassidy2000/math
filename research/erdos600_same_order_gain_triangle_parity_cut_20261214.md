# Triangle parity cuts force a same-order gain for Erdős #600

A degree-free structural route on the actual graphs, complementary to [partial packet clearing](https://github.com/eliottcassidy2000/math/blob/3ffd10749b2fa2137c49c8550d52f412f441daf1/research/erdos600_partial_packet_clone_min_cut_20261214.md) and [local landing cuts](https://github.com/eliottcassidy2000/math/blob/7ed0d77b59bef1f653d7727762ea86b551cfffee/research/erdos600_diameter_two_progression_cube_page_reservoir_20261214.md).

**Theorem.** Let G be an n-vertex regular cap-one graph with e>0 edges. Mark a nonempty vertex set L of size k<n/2 such that every old triangle meets L in an even number of vertices. Then a cap-two graph on the same n vertices has at least
```
e + ceil( e k(n-3)(n-2k) / [2n(n-k)(n-k-1)] )
```
edges. No remote center, nonzero degree imbalance, or single legal insertion is required. In particular the gain is Ω(e/n) for any such set, and Ω(e) when both k/n and 1/2−k/n are bounded below. For a regular cap-one extremizer with a bounded cap gap, this excludes any such parity mark for every sufficiently large n with growing average degree. It is not established that extremizers must have the mark.

## Clear exactly the affected triangles and clone back to the old size

Every cap-one triangle owns its three edges. Keep all triangles disjoint from L and discard the others. This gives a cap-one host H on B=V\L, including isolated sites. Duplicate exactly k vertices of B and blow up its edges with the corresponding complete bipartite pairs. Every resulting edge gains its pages only from the one old third vertex, now of multiplicity one or two. Thus it has at least one and at most two pages; the order returns to n. This move uses only the packet condition, not a geometric or distance assumption.

The regular degree d gives dk/2 incidences of vertices in L with triangles. Every affected triangle has two such incidences, so their count is dk/4. Hence e(H)=e−3dk/4=e(2n−3k)/(2n). With a uniformly random k-subset of B, the expected multiplicity of an edge is exactly
```
1+2k/(n-k)+k(k-1)/[(n-k)(n-k-1)]
 = (n²−n−2k)/[(n−k)(n−k−1)].
```
Multiply by e(H) and subtract e. The difference has numerator e k(n−3)(n−2k), as asserted. The paving of the packet parity and the fixed-cardinality second moment are both exact. Conditional expectation also produces a deterministic chosen k-subset if desired.

For arbitrary G, write D_L for the total degree on L and T_i for the number of old triangles meeting L in i vertices. The same construction multiplies
```
e(H)= e − 3D_L/4 − 3(T_1−T_3)/2
```
by the very same factor. Thus the criterion has a quantitative antiloss version: the odd triangles with exactly one marked vertex cost, while triangles entirely within L reduce the incidence charge. For k approximately beta n and degree-mass share alpha=D_L/(2e), a fixed positive margin in (3/2)[alpha+(T_1−T_3)/e] < 2beta−beta² suffices for a proportional same-order gain. This can also use approximate even cuts.

## Code consequence and an explicit obstruction host that still gains

The even marks are the binary kernel of the triangle-by-vertex incidence matrix. If its dimension exceeds log2(2n), it necessarily has a nonzero word of weight <n/2. Indeed, if all pairwise distances of the code were at least n/2, map its words to unit sign vectors in R^n. Pairwise inner products lie in [-1,0]. For the Gram matrix of M words, the sum of squared entries is at most 2M (use x²<=−x off the diagonal and nonnegativity of the squared sum of all vectors); it is at least M²/n by rank. Thus M<=2n. In particular a regular near-extremizer with small gap and growing degree must have this kernel dimension at most log2(2n).

For a literal example take the doily on the 15 nonzero vectors in F_2^4, with x~y when distinct and symplectically orthogonal. It is 6-regular, and the unique third vertex on xy is x+y. The quadratic form q(x)=x_1 x_2+x_3 x_4 has the chosen symplectic polarization; its six ones give an even mark, since q(x+y)=q(x)+q(y) on old edges. The formula gives at least five additional edges at cap two on 15 vertices. The statement persists for every tensor power: the projection of a triangle is a triangle in each factor and the first-coordinate quadratic mark has k/n=2/5. The same-order gain is asymptotically at least e/9. This is a factor-parity mechanism for these hosts, not a statement that tensor powers are extremizers.

The reusable mark is an even cut of the **triangle incidence** graph, not a bipartite cut of its pair graph. Triangle parity fixes the discarded-packet count; negative dependence in the fixed-size clone sample supplies the exact correction at k=n/2.
