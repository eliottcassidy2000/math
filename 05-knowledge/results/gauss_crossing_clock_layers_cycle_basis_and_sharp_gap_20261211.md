# Crossing clock layers at cut distance two: exact equality and unbounded extra cost

This addresses the first crossing case after the [prime-layer cut criterion](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) and [Euler's exact laminar budget](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796990196308159). A report is one simple edge. A required layer is a set of clocks of size at least 3, whose induced report graph must be connected and bridgeless. Cut distance two protects against one erased report. No edge outside all required layers is useful.

Suppose the L layers have a join tree: for every clock its occurrence nodes in the tree are connected. Assume edge separators are nonempty and each layer has at least one private clock (present in no other layer). Let N be the number of clocks.

**The minimum report budget is at least N+L-1. Equality holds exactly when there is a simple spanning cycle in each layer such that the cycles on either side of every tree edge induce the same path on their common separator.** A path of one vertex is allowed. In particular, when all separators have size one or two, equality can be tested separately at each layer. Form its graph of required edges (the two-element separators). It must be a disjoint union of paths and isolated vertices, or one spanning cycle.

For two crossing layers this gives the exact answer and all optimal shapes. If the intersection is one clock, the optimum is two cycles meeting at one vertex. If the intersection has at least two clocks, the optimum is a theta graph whose common branch is a spanning path on the intersection. The two other branches traverse the respective exclusive clocks. If the layers are disjoint the optima are simply disjoint cycles. Thus crossing is not in itself an obstruction to exact sharing.

## Three short steps of proof

1. The union graph of a feasible bank is connected by the nonempty tree overlaps. In each layer choose a cycle through its private clock. There is such a cycle because incident edges are not bridges. Every chosen cycle has a private edge belonging to no other chosen cycle. The L cycle vectors are independent over F_2, yielding E-N+1>=L.

2. At equality the chosen cycles are a basis. Any cycle lying entirely in layer i cannot use any basis cycle j!=i, since the latter contributes an uncancellable private edge outside i. Thus each layer's induced graph has cycle rank exactly one, and connectedness without bridges makes it exactly a simple spanning cycle.

3. For any vertex or chosen edge, the set of layers containing it is a subtree, using the join-tree assumption for both endpoints of an edge. Hence
```
N = sum_i |S_i| - sum_(ij in tree) |S_i ∩ S_j|,
E = sum_i E(S_i) - sum_(ij in tree) E(S_i ∩ S_j).
```
For cycles, a proper nonempty separator induces a disjoint union of paths and isolated vertices (no separator can be an entire layer by privateness). Therefore its vertex count minus its edge count is at least one, with equality precisely for a single path. This proves necessity. Conversely take the union of compatible cycles. Any edge contributed in a distant layer which is also present on two vertices of a given layer lies in all intervening separators; agreement on adjacent separators propagates that edge to the given cycle. So the union induces exactly the chosen cycle on each layer and pays N+L-1.

With one- and two-clock separators, compatibility is exactly the inclusion of the required distinct edges. A spanning cycle extends any linear forest on the complete vertex set (including isolated vertices), and cannot contain degree three or a smaller cycle. Hence the claimed local test. Another sufficient case permits larger separators: if the distinct separator sets form a laminar family, choose a total order of all clocks making each separator an interval, then cycle through each layer in its induced order. The induced paths agree in the inherited order.

## A sharp unbounded excess on a star of crossing separators

Take a central layer {v,w,u_1,...,u_k}, with k>=2, and k leaf layers {v,u_i,x_i}. The x_i are distinct new clocks; w is private to the center. These are valid prime layers, for example by using one distinct prime per layer and giving each clock the product of its incident primes. Each leaf necessarily pays its triangle, forcing every spoke vu_i in the center and using two reports with its private x_i. The exact total is
```
3k + ceil((k+2)/2),
```
an excess of ceil((k-2)/2) over N+L-1=3k+2. Indeed in the center the deficits at the k spokes' leaves and at w sum to k+2, so at least ceil((k+2)/2) edges must be added to the k forced spokes. Connect w to two distinct u_i, pair the remaining u_i by new edges, and if one is left over join it to one already treated. Every edge is on a cycle and the graph is connected. The center and leaves therefore all satisfy the cut test with equality in the bound.

For k=2,3,4,5 an independent exhaustive scan of all 67,728 possible center graphs with their spokes fixed gives total budgets 8,12,15,19. This is a crossing-layer result for D=2 and simple reports. It does not claim the corresponding criterion for D>=3.
