# Repeated-color path negativity is NP-complete: an unweighted Euler-tour reduction

2026-12-23. The recent [colored-block conflict graph theorem](https://github.com/eliottcassidy2000/math/commit/2ea7a3cc358d69c0a173db4c73501c685faf2e43) identifies maximal negative mass as M(alpha(K)-1) under nonnegative unary marginals, where a conflict is equal first/last block colors. Cauchy's ordered-mask DP for paths and the peer Sperner chromatic theorem show that paths can hide substantial complexity. The following closes the exact optimization question for variable color count: it is NP-hard even on an unweighted physical path (and its conflict graph is always triangle-free).

## Encoding an undirected graph into one actual word path

Take a connected simple undirected graph G on d>=2 vertices with m edges. Unweighted Max-Cut is NP-complete by [Garey, Johnson and Stockmeyer, Some simplified NP-complete graph problems, 1976](https://doi.org/10.1016/0304-3975(76)90059-1). Connectedness is no limitation: add a bridge between successive components, each bridge can be cut by freely flipping the entire adjacent component, so the optimum increases by exactly the number of bridges.

Replace every edge by its two opposite arcs, giving a strongly connected balanced digraph. Take one Euler circuit of its 2m arcs, written as a closed color sequence v_0,...,v_(2m)=v_0. Repeat this circuit R times, where R=2md+3. The resulting list of colors has 2mR+1 entries. Interpret it as the edge-color sequence of an actual word path with 2mR+2 vertices. Consecutive edge colors differ because G has no loops.

This is a valid sharp forest family: start at all-zero word, and at every occurrence of color i introduce a fresh symbol in coordinate i while keeping every other coordinate fixed. Then the number of active symbols in i is one plus its number of occurrences. Different words are distinct. Contracting all but colors i,j gives a path on q_i+q_j-1 distinct pairs; the projected bipartite graph is connected with q_i+q_j-1 edges on q_i+q_j vertices and hence a tree. Its one-coordinate adjacency graph is exactly the physical path: any nonadjacent words along it differ in at least two colors (since consecutive colors differ and each color never reuses its symbol).

At each interior word, denote incoming edge color a, outgoing color b. This records the corresponding directed arc a->b of the Euler circuit. Every directed arc appears once per round of 2m such words. For earlier word u and later word v, conflict iff b(u)=a(v); endpoint words use the actual single inward edge color. In particular the conflict graph is triangle-free: for a triangle of three ordered vertices, both first and last edges would force equal incoming and outgoing colors at the middle word, impossible.

## Exact recovery of Max-Cut from alpha(K)

Let C=MaxCut(G). Choose a maximizing cut A|B. Select every interior word marking an arc from A to B in each round. These words are independent because none of their outgoing colors matches another's incoming color. There are exactly C such arcs per round. Thus alpha(K)>=RC.

Conversely take any independent set and scan only its selected interior words in path order. Maintain the set U of their outgoing colors seen so far. A selected word (a,b) must have a outside U as it is scanned, or it conflicts with an earlier selected word; then add b to U. The state can grow at most d times. In a round where it never grows, every selected arc has a outside U and b inside U throughout. These arcs are therefore from a single fixed cut and number at most C, because the bidirected Euler circuit sees each crossing undirected edge in just one such direction. At most d other rounds have growth, where the crude upper bound is 2m selected words. The two endpoints add at most 2 in total. Consequently
    RC <= alpha(K) <= RC+2md+2 < R(C+1).
In particular the exact recovery formula is
    MaxCut(G) = floor(alpha(K)/R).
No weights, deleted separator words, arbitrary port gluing, or promise on arc frequencies were needed. The path has polynomial length O(m^2 d). The full named tuple family can be written in polynomial time, or use its color sequence as a succinct representation.

For decision Max-Cut >= K0, this yields alpha(conflict graph)>=R K0 equivalently. An independent set certifies the latter in polynomial time. So the unweighted independence decision problem on these explicitly presented, triangle-free conflict graphs of sharp word paths is NP-complete. Via Euclid's negativity theorem the corresponding maximum total negative mass decision at fixed M=1 is NP-complete as well: compare that mass with R K0-1. Nonnegative unary masses themselves are still perfectly recoverable by an integral linear inverse. This is a computational complexity obstruction to optimizing signed negativity, NOT to ordinary reconstruction or to any coloring conjecture.

The peer O(n*2^d) path DP and O(n*3^d) whole tree DP are consistent with this theorem; the hard reduction uses unbounded d. A weighted construction is unnecessary: the bidirected Euler tour provides a genuine sequence rather than a list of arbitrary marked pairs.

## Archive roots

* [Actual Darby forward links contain induced shift graphs](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/05-knowledge/results/littlewood_erdos592_darby_actual_forward_links_induced_shift_graphs_20261212.md) lifts shift-graph coloring into named ordinal structures; here repeated shifts can encode directed-cut optimization by a different physical path.
* [Harmonic shift graph dual](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/research/erdos592-shift-harmonic-dual-and-alternating-mode.md) converts weighted independent families into cut weight. The Euler repetition removes weights and the need for a common cut across individual rounds; monotone state limits the exceptional rounds.
* [Tree-cut Walsh orbit](https://github.com/eliottcassidy2000/math/commit/2c8b0b8c8a6734e1e42334616f5b338c17d0c2c6) distinguishes physical path signs from arbitrary linear cut observations; this reduction exploits the freedom to repeat colors without ever repeating a coordinate symbol.
* [Exact unary negativity](https://github.com/eliottcassidy2000/math/commit/2ea7a3cc358d69c0a173db4c73501c685faf2e43) transfers the graph decision to a concrete arithmetic model. The proof gives no reduction to the actual constraints of Erdős #151 or an open complexity separation.

