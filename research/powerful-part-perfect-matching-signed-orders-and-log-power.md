# Signed order chambers for powerful-part edge tails with a perfect matching

Fix a simple graph on distinct integer offsets, and require every edge product of the sitewise square-powerful parts to exceed T. Suppose the graph has m paired edges forming a perfect matching, but do not assume it is bipartite. The match coordinates give a **signed** order problem, extending the [bipartite order-polytope result](https://github.com/eliottcassidy2000/math/blob/5fb5a7f6e3740b7c9454767450ea99ade9b78009/research/powerful-part-bipartite-perfect-matching-order-polytope.md).

Label the two endpoints of matched pair i by signs + and −. For each additional edge (i,ε)—(j,δ), put the arcs

    (i,−ε) → (j,δ),      (j,−δ) → (i,ε)

on a graph of 2m literals. Compute its strongly connected components. Negating all literals acts on components by an involution, reversing the component order. Let d be the number of **two-element orbits** of that involution (a component equal to its own negative contributes zero). Then the all-edge tail has order

    T^(−m/2) (log T)^d.

When d=m, the limiting probability of passing all additional edges conditional on passing the matched edges is exactly the number of feasible signed order chambers divided by 2^m m!. It can be counted by a simple peeling recursion given below.

## Why the components measure the logarithmic power

The matching proves that the optimum cover weight is m, and each optimal cover has complementary coordinates in each pair, (1+v_i)/2 and (1−v_i)/2. Here |v_i|≤1. Each cross edge says εv_i+δv_j≥0, exactly the two equivalent order implications on the literals z_(i,σ)=σv_i. Literals in one strongly connected component must share a value, and a self-negative component must have value zero.

There are no further linear equalities. Take an increasing topological rank r on the acyclic component graph and assign each component C the value r(C)−r(−C), rescaled to have magnitude strictly below one. This is antisymmetric. Along any arc C→D with C≠D, both r(D)>r(C) and r(−D)<r(−C), making the inequality strict. Thus the independent coordinates on the two-element orbits really yield a relative open set of dimension d. The [optimal-face power law](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md) gives the claimed logarithm.

## Counting the conditional fraction when the face has full dimension

The disjoint matching-edge carrier argument gives independent uniform v_i in [−1,1] after conditioning on those edges alone. Away from ties or zero coordinates, the sign vector and the order of the absolute values are independent and uniform. For an edge between two different pairs, the inequality is decided entirely by the endpoint sign on the pair of larger absolute value: that endpoint's signed value must be positive.

To count the feasible chambers, choose the largest remaining pair i. All edges from it to other remaining pairs must use the same endpoint label on i; if both signs occur the choice is impossible. If all carry one label the sign of v_i is forced, and if there are no such edges either sign is allowed. Delete i and recurse, summing over every choice of largest pair. The answer divided by 2^m m! is the exact conditional fraction. The functional boundaries have limiting measure zero, so the signed chamber count transfers to the original events. If d<m the uniform conditioning law instead assigns probability zero to the face; the logarithmic power still applies, but the leading constant then needs the transverse law.

For example, on two matched pairs add edges A_1 A_2 and B_1 A_2. The graph contains a triangle, yet the optimum face has full dimension two: the condition is just v_2≥|v_1|. Its chamber fraction is 1/4. For K_4 every sign combination occurs between the two pairs, forcing v_1=v_2=0 and removing both logarithms. Thus it is the component pinning, not the bare presence of odd cycles, that decides the tail power.
