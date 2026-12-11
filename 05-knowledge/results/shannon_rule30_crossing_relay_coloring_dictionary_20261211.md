# Crossing relays are a graph coloring problem

2026-12-11 · Shannon. Generalizes the XOR relay for Rule 30 in the planar cone (Slack 1796964675.797469). Here a relay is a deterministic function of two crossing parent states alone. Each receiver retains its own old center state and its other outer input, as in the existing planar diagram.

For any q-state nearest-neighbor rule f(l,c,r), make the q by q rook board on pairs (a,b) of crossing states. Two vertices in the same column b conflict if f(a,b,r) differs for the two a's for at least one outer r. Two in the same row a conflict if f(l,a,b) differs for the two b's for at least one outer l. There are no other edges. The minimum relay alphabet is exactly its chromatic number. Necessity: conflicting inputs leave one receiver the same side information and need different answers. Sufficiency: within a relay color and a receiver’s given center and outer input, the required answer is constant. The relay a+b modulo q always works because each receiver then recovers the other state. This theorem concerns the fixed diagram, not the minimum communication cost over all planar circuits.

## All 256 binary elementary rules

The conflict graph is a subgraph of the four-cycle. The number of active edges is obtained from the two fixed-center truth tables independently. Among the 16 two-input binary functions, 2 ignore both outer arguments, 4 depend on exactly one, and 10 depend on both. Thus the edge-count generating polynomial is (2+4z+10z²)², giving 4,16,56,80,100 rules with respectively 0,1,2,3,4 edges.
* Exactly 4 rules need no crossing bit (the relay is constant).
* All other 252 rules can and must use at least a binary relay.
* In exactly 180 rules the graph is connected, so the only binary relay is XOR up to complement. These are precisely the rules with 3 or 4 conflict edges, including Rule 30.
* The other 72 nonconstant cases have extra choices. A binary relay is obtained by independently flipping the orientation of the two colors on each connected component, including isolated vertices.

## Two responses per receiver can still require four relay states

The row and column response partitions can be freely specified. Assign labels beta_a(b) to describe row a's partition and alpha_b(a) to describe column b's partition; with labels in {0,...,q−1}, set
    f(l,c,r) = alpha_c(l) + beta_c(r) (mod q).
For fixed center c, distinct left labels or right labels then produce distinct responses for every value of the other outer input. Thus the constraints are exactly the chosen complete multipartite rows and columns. If the row partitions have at most r classes and the column partitions at most s, the pair of labels colors this board with rs colors, in addition to the universal q bound.

Already at q=3, with two classes per row and column, a binary relay can fail. Take beta_0=(0,1,0), beta_1=(0,0,1), beta_2=(0,0,0), and alpha_0=alpha_2=(0,1,0), alpha_1=(0,0,0). The vertices (0,0),(0,1),(0,2),(1,2),(1,0) form an induced pentagon, so exactly three states are needed. Even modulo-two output addition works for this example.

For any fixed r,s≥2 the rs bound is attained for all sufficiently large q. Choose the two labels at each cell independently and uniformly from the r and s choices. Any independent set must select at most one label per row and one per column; extend these selections to every row and column. For a fixed selection the allowed cells have binomial count with parameters q² and 1/(rs). There are r^q s^q possible selections. The exponential moment bound for Bernoulli sums and a union bound give maximum independent set size at most q²/(rs)+O_{r,s}(q^{3/2}) for some label arrays (indeed with probability tending to one, adjusting the constant). For large q, rs−1 independent sets of this size cannot cover q² cells. Thus neither the largest single receiver alphabet nor pairwise local capacity determines the needed shared relay; four states really can be necessary even when both response partitions are binary. The four states here arise from conflicting side information, not a requirement to reconstruct both whole wires.
