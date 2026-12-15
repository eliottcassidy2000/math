# All palette sizes are tractable for totally unimodular signed mark sharing

The [degree-two mark incidence result](https://github.com/eliottcassidy2000/math/blob/b067347f8f84952276fee7061ff2cd4dbfa26a71/research/project11-signed-mark-sharing-two-color-matching-three-color-hardness.md) admits any signed unit incidence for two colors but has a three-color hardness example. A different structural restriction works for **every** palette size, even with arbitrarily many nonzeros in a column: the signed tagged coefficient matrix A is totally unimodular (every square subdeterminant is 0, +1 or −1).

Let T=A1 be the full signed tag totals. A color class C contributes A1_C. The exact minimum number of retained copies for positive integer row caps B_i is
```
max(1, max_i ceil(|T_i|/B_i)).
```
The 1 is for a nonempty equal-mark class. A zero cap requires T_i=0 and then puts no constraint on this formula. In fact, for any k≥1 we can split the marks into k classes, letting classes be empty, so that every color's signed coefficient at row i is either floor(T_i/k) or ceil(T_i/k). At each row this is the best possible simultaneous balancing. Both signs and nonuniform caps are allowed.

## Peel one balanced class, without breaking the remaining budget

For the first class solve the bounded linear program
```
0 ≤ x ≤ 1,
floor(T/k) ≤ A x ≤ ceil(T/k).
```
It is feasible at x=1/k. Its constraint matrix stacks A, −A and signed identity rows and is still totally unimodular: opposite duplicate rows give zero determinants, and unit rows can be expanded out. Integral right sides therefore give an integral vertex by the [Hoffman–Kruskal theorem](https://sites.math.washington.edu/~thomas/teaching/m514_web/50YearsIP.pdf#page=65), or directly by Cramer's rule on independent tight rows. Select the columns where the vertex is one. The remaining matrix is a submatrix and stays totally unimodular.

For a row write T_i=k a+r with a=floor(T_i/k) and 0≤r<k, even if T_i is negative. The chosen class uses a+ε with ε∈{0,1} and ε=0 when r=0. The residual is (k−1)a+r−ε with 0≤r−ε≤k−1. Therefore balancing the remaining k−1 colors never requires a value outside the original permitted pair. Iterate. The sum-of-caps lower bound gives the displayed exact optimum. The algorithm needs at most k integral-vertex LPs, and k can be clipped at the number of marks, since a singleton split fits every positive cap.

The first LP can also pin selected marks in or out, or optimize a linear cost for that one named class. Any resulting integral **balanced** class extends to the remaining palette. Lexicographic costs over the balanced partitions can therefore be optimized by iterative peeling. This is not an assertion about a constrained simultaneous LP with several preassigned colors, nor about optimizing over all merely cap-feasible (possibly unbalanced) partitions.

## A direct flow class for comparison

If each mark occurs in at most two tag rows, test whether row sign switches make opposite incidence signs at every two-row mark. This is a system of binary parity equations on the tag graph, solved by traversal. After switching, A is a directed graph incidence matrix with possible single entries, hence totally unimodular. For example, each column in a square submatrix has at most two entries; expand a column with one entry, or if every column has both entries, the row sum is zero. This allows nonbipartite tag graphs with appropriately opposed signs. In the all-positive case the switch is exactly bipartiteness, so the cited cubic edge-coloring hardness is not contradicted.

There is also a completely combinatorial implementation in the directed case. Pair incoming with outgoing edges at each tag, breaking the edge set into directed cycles and directed trails. A whole monochromatic cycle contributes zero; each trail charges only its two endpoints. At each tag all unmatched ends have the same sign. Thus the trail-end graph is bipartite, between net sources and net sinks. Split every endpoint vertex of degree D into groups of k incidences and at most one remainder group. A proper k-edge-coloring of the resulting bipartite multigraph balances each endpoint's original count to floor(D/k) or ceil(D/k). Restore each trail's color to all its edges. This gives the same balance without solving an LP.

This tests the isolated signed tagged coefficient check. It neither certifies that the released abc or Roth coefficient matrices are totally unimodular nor pays for their selector envelopes or stage slack.
