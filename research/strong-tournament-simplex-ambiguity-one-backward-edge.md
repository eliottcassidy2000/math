# One backward edge amplifies simplex metric ambiguity in strong tournaments

A [cyclic order-27 pair](https://github.com/eliottcassidy2000/math/blob/533b20bc2533a200b68ce733cd228a52a18f943f/research/circulant-27-interleaved-metric-fibers-exact-hamiltonian-path-separation.md) from the marked frieze/simplex thread has the same labelled simplex metric and different Hamiltonian path counts. Here is a transfer that maintains strong connectivity and amplifies the ambiguity. The pair is used as a base certificate, not recomputed here.

**Result.** For every positive k, one labelled metric on 27k+2 vertices has at least 4^k distinct labelled strongly connected tournament lifts with the same labelled scores. Among them there are at least k+1 distinct directed Hamiltonian cycle counts, and at least ceil((k+1)/2) distinct Hamiltonian path counts. For all sufficiently large k, there are at least k+1 distinct path counts as well. No claim is made that the examples at 27k+2 vertices are regular or circulant.

## The marked strong join

Let A,B be the order-27 regular cyclic pair with masks 34 and 2054. Their common labelled metric has skew sign matrices with A²=B²: for the column model I+S the Gram is I−S², and regularity centres the Gram on the all-ones complement, so equality of squared distances implies equality of Grams. All four choices A,B,−A,−B are distinct and satisfy the same equation.

Put k labelled copies on successive blocks in the linear order u, T1, ..., Tk, v, where u,v are singleton blocks. Direct all interblock edges forwards except for v→u. The directed route u→x→v→u for every interior x proves strong connectivity, regardless of the internal edges.

Write S=D+C, where D consists of the diagonal blocks and C of the interblock arcs. Since each block is regular, D annihilates each block-constant vector; C maps into block-constant vectors and annihilates vectors whose sums on all blocks vanish. Thus DC=CD=0 and S²=D²+C². Swapping any internal choice preserves the full labelled Gram and all scores. There are 4^k distinct lifts on this fixed partition.

## The cycle and path receipts

For a tournament T let P(T) count Hamiltonian paths, and let Q(T) count ordered pairs of directed lists partitioning its vertices, with each list a Hamiltonian path on its own vertex set and empty lists allowed. Then, counting directed cycles modulo rotation,
```
Hamiltonian cycles = product_i P(T_i)
Hamiltonian paths  = product_i P(T_i) + product_i Q(T_i).
```
Every Hamiltonian cycle must traverse v→u since a return between distinct blocks is otherwise impossible; cut at this compulsory edge. The resulting path goes from u to v, with exactly one contiguous visit to each block. Every Hamiltonian path avoiding v→u has the same structure. For a Hamiltonian path using v→u, split it at that edge. The first part ends at v and the second starts at u. Each visits the interior blocks in increasing order, skipping any block with empty list on its side, so their choices are exactly the independent ordered two-list partitions counted by Q. This is a bijection even if one side has no interior vertices.

With i copies of A and k−i copies of B, the cycle count is P(A)^i P(B)^(k−i). The two P values are 417644659117900492821 and 417588798754445014413, so all k+1 counts differ. In particular the extreme cycle-count ratio is (P(A)/P(B))^k, and the gap is not bounded by a constant factor as order grows.

The path count, as a function of real i, is the sum of two positive exponentials, one with nonzero exponent. Its second derivative is strictly positive, so each horizontal line intersects the graph in at most two points. That already gives ceil((k+1)/2) distinct values. To see eventual strict monotonicity, note that Q(T)≥2P(T), using the two choices for the empty list. If Q(A)=Q(B), the Q-product is constant and the P-product strictly monotone. Otherwise, the Q-product is at least 2^k times the P-product at every i, and the successive difference of each is its product times a fixed nonzero factor (P(A)/P(B)−1 or Q(A)/Q(B)−1). For sufficiently large k the sign is therefore always the Q-factor's sign. No numerical value of either Q is needed.

## Scope

This translates local failure of metric recovery into a robust failure for strong tournaments, with only one backward edge between modules. It gives neither new prime path counts nor a construction for the unrestricted Chan–Pak attainability problem. A natural next test is whether a regular join can keep comparable counting control; the marked edge used here deliberately breaks regularity. The setup reuses the [marked score/frieze simplex atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/m3c-marked-score-frieze-and-tournament-simplex.md), but the observable being transported here is an oriented path count, not the determinant chart.
