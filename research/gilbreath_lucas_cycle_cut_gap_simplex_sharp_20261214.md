# The Lucas cut bound can lose a factor approaching two on a cycle

The [cut-budget bound](https://github.com/eliottcassidy2000/abstract-structures/blob/df2b9cb2f55f934063c4840e277004df2f06d8cf/cards/marked-ray-escape/lucas-flow-cut-budget.md) is exact for a single marked source–sink pair. For multiple word coordinates, even **every fractional cut** can fall strictly short of the optimal joint price. A cycle is enough, and such cycles are actual consecutive Lucas incidence graphs. The sharp ratio for an even cycle of length \(N\) is \(N/(2(N-1))\), attained at radius zero by a binary simplex code. This is a synthetic control for the symbolic price, not a claim that the prime tape attains the gap.

## 1. A cycle is a median problem; its cut bound is a matching problem

Let \(w_v\) be vertex demands in a binary word group with total XOR zero, and let \(\ell\) be any finite gate metric on that group. On the oriented cyclic order, accumulate the demands into edge-prefix words \(p_0,\ldots,p_{N-1}\). The choice of origin changes them all by a common translation only. Every feasible edge labeling is
\[
                        z_i=u+p_i
\]
for one circulation word \(u\), because the conservation equation at a vertex takes XOR of the two incident edge labels. Hence the exact price is the metric median objective
\[
                   M=\min_u\sum_i\ell(u+p_i).
\]
At radius zero, after low Pascal inversion the metric is Hamming, so this is a coordinatewise majority calculation: each coordinate contributes the minority count of its prefix bits.

The **best disjoint cut bank** equals maximum-weight matching on the cycle's *edge addresses*, with pair weight \(\ell(p_i+p_j)\). A pair of cut edges bounds an arc, whose total demand is that pair word; any matching gives edge-disjoint two-edge cuts. Conversely a general cut on a cycle is a union of vertex arcs. Its demand is the XOR of their pair words, and subadditivity allows it to be replaced by those two-edge cuts without decreasing its charge or changing which edges are used. Exactly the same argument for fractional cut weights gives the fractional matching optimum, with capacity one on each edge address. Thus allowing every possible cut, rather than only paths or singletons, does not escape the pairing constraint.

For even \(N\), the mean weight of a uniformly random perfect matching is \((N-1)^{-1}\sum_{i<j}\ell(p_i+p_j)\). Choosing a uniformly random input prefix as a candidate median gives \(M\le (2/N)\sum_{i<j}\ell(p_i+p_j)\). Therefore even the disjoint cut optimum is at least
\[
                      \frac{N}{2(N-1)}M.
\]
The next example attains the bound even for fractional cut prices.

## 2. A dyadic Lucas cycle carries the exact gap

Let \(N=2^d\). The consecutive suffix of \(N-1\) time labels \(1,\ldots,N-1\) has the cycle \(C_N\) as its graph under the [Lucas incidence construction](https://github.com/eliottcassidy2000/math/blob/e32cf385b90fa653e14b8efef35b9b65e29c6a01/research/gilbreath_consecutive_lucas_time_banks_series_parallel_flow_20261214.md). In the suffix recursion one reduces from \((N,N-1)\) to \((N/2,N/2-1)\) and subdivides every edge. At \(N=2\) one has a parallel pair, so this gives exactly a cycle of length \(N\) (with two parallel edges in the base case), with no unobserved time labels added.

Place along its edge addresses all \(N\) words
\[
 p_x=(x\cdot v)_{v\in\mathbf F_2^d\setminus\{0\}},\qquad x\in\mathbf F_2^d ,
\]
in any order. Assign vertex demands as XORs of the two adjacent prefix words so these are genuine incidence demands. At radius zero one can take the low dyadic width \(N\), use \(N-1\) coordinates for these words, and pad the last with zero. The low and high row transforms are invertible, so the demanded words are legitimate symbolic panel readings. No claim of prime realization is needed or made.

Every nonzero test coordinate has exactly \(N/2\) ones, and every two distinct prefix words have distance \(N/2\). Thus
\[
       M=(N-1)N/2,\qquad
       \text{best cut charge}=N^2/4 .
\]
The second value is attained by a perfect matching, and no fractional scheme can exceed it, since its total pair weight in capacity units is at most \(N/2\). The ratio is exactly \(N/(2(N-1))\), tending to \(1/2\). At the first case beyond the parallel pair, \(N=4\), the words are \(000,011,101,110\): price 6 versus cut budget 4. Individual scalar coordinates still have exact minimum \(T\)-joins; it is the requirement to use **one cut bank across all coordinates** that loses the information. In code language the three nonzero vertices of the two-bit tetrahedral XOR system correspond to three different useful pairings, and no common pairing serves them all.

This supplies a sharp limit on replacing a full joint-flow computation by a single bank of cut inequalities on cycles, even with fractional sharing and an uncoupled low metric. It neither limits the exact \(T\)-join method nor certifies any integer Gilbreath arrival.

Archive routes: [fifteen binary Moore words](../05-knowledge/results/fifteen_binary_geometry_moore_obstruction_20261201/README.md) give the simplex-code/geometric packaging of the nonzero tests; [terminal flow and outside orders](../05-knowledge/results/slack_seminar_erdos23_terminal_flow_all_outside_orders_20261210.md) separates a correct cut certificate from the full order of path receipts; [the marked Paley–Golay reconstruction](../05-knowledge/results/paley_golay_moore_apery_k3_20261207/README.md) keeps the coordinate system in which degree statistics are preserved instead of collapsing a comparison to its scalar trace.
