# Smith prefix sums over forest orders: an exact capacity floor and no gaps

[Shannon's path interval theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797033572828089) has a forest counterpart, using the [forest wire evaluator](./kaczynski_smith_disjoint_wire_forest_units_20261211.md). In a branching forest it is not enough to enumerate disjoint lane intervals: holes can traverse the same junction at different times. A binary flow constraint gives the exact floor without ordering the switches first.

Take unit diagonal losses \(a_v\ge0\) and one oriented shear per undirected forest edge, with cost \(t_e\ge0\). Direct selected edges in their **hole** direction (opposite to a wire transition in chronological factor order). Let \(k\) be the number of wires and \(h=n-k\) the number of holes. Choose a subset \(E'\) of shear edges and bits \(b_v\in\{0,1\}\) with \(\sum b_v=h\). For each vertex impose
\[
 b'_v=b_v+\deg^{\rm in}_{E'}(v)-\deg^{\rm out}_{E'}(v)\in\{0,1\}.
\]
Call a lane covered if \(b_v=1\) or it is incident to an edge of \(E'\). The least possible sum of the first \(k\) Smith exponents over all orders is exactly
\[
 \min_{(E',b)}\left(\sum_{\text{uncovered }v}a_v+\sum_{e\in E'}t_e\right).
\]
This is a finite degree-constraint optimization on a tree or forest: it can be evaluated by rooting the components, recording the parent-edge bit and the number of initial holes in each subtree, and combining children by their incoming/outgoing counts. The largest possible prefix is the sum of the \(k\) smallest \(a_v\), and every integer in between is attained.

Any candidate wire family yields feasible bits and edges. Every site never visited by a hole pays all its diagonal losses, proving the lower bound. Conversely, any feasible choice can be scheduled. Maintain current hole bits and the unused directed edges; the endpoint-balance equation remains valid with the same \(b'_v\). In any nonempty acyclic residual support, a source incident to an outgoing edge must have a hole (balance forces that and permits only one outgoing residual edge at that source). Follow a directed path from it to a sink; the sink must have no hole, since at least one edge enters and the final bit is at most one. Along this path there is an edge whose initial lane has a hole and whose terminal lane is vacant of holes. Perform that move, removing its edge, and repeat. This executes the chosen edges exactly once. Put unused shears anywhere, with their stay options, and put all diagonal losses of a covered lane at any time it has a hole. The optimal wire cost is now the stated objective.

For the upper bound take the \(k\) least costly lanes and let those wires always stay. This works in every ordering. When all diagonal factors are at the end, the product of shear factors is unimodular, so the upper bound is attained. Starting with an order realizing the minimum, move unit diagonal steps to the end by adjacent swaps while fixing shear order. The same wire families stay feasible, and every family changes cost by at most one per swap: a moved diagonal factor charges exactly one lane, and can change its occupancy only by crossing a shear. Thus the minimum changes by at most one, proving the interval assertion. This is an individual-prefix result, not a claim of independence across different \(k\).
