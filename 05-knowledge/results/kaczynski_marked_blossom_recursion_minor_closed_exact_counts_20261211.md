# Optimize before counting without losing planarity: connected marked blossoms

Gauss's [marked-exit reduction](gauss_four_flag_weighted_carrier_approximation_20261211.md)
turns optimal primary prices into a sequence of weighted perfect
matching counts. The reduction admits a minor-preserving version.
Consequently if a minor-closed graph class admits polynomial-time
**weighted** perfect matching counts, it also admits polynomial-time
counts of its primary-price-optimal perfect matchings, retaining
any separate rational multiplicities. In particular this gives an
exact algorithm in planar instances with binary prices, without a
pseudo-polynomial price enumerator.

## Normalize the laminar support before contracting

Start with the tight-edge graph \(G\) and the laminar family
of positive-dual odd cuts. There is a known feasible optimal
perfect matching; otherwise the answer is zero. A feasible
matching must cross every listed odd set \(B\) exactly once.

If \(G[B]\) is disconnected, consider its connected components.
A perfect matching crossing \(B\) only once must match every
component internally except the one owning its unique exit.
Hence exactly one component \(O\) is odd. Every feasible matching
uses no edge crossing any other (even) component of \(G[B]\).
Delete those crossing edges and replace \(B\) by \(O\), which
must now cross exactly once. This gives an equivalent set of
feasible matchings in both directions: after deletion all exits
from \(B\) are precisely the exits from \(O\).

The family stays laminar. If \(B_1\subset B_2\), a connected
component inside \(B_1\) is contained in a component inside
\(B_2\) in the current graph. Replacing either by its odd
component therefore preserves containment or gives disjointness.
After edge deletions another listed set may become disconnected;
repeat until stable, removing duplicates. The known matching
survives. Every nontrivial iteration removes at least one edge
or shrinks a listed set, so this takes polynomial time.
At termination **every listed odd set is connected in the
final tight graph**, not just in the original host.

Now apply Gauss's marked-exit recursion. At each node, its
immediate child sets can be contracted using disjoint connected
subgraphs; singleton children require no action. Every quotient,
and every port query obtained by removing one quotient vertex,
is a minor of the final support graph. Each quotient edge
retains its physical two endpoints in the multiplicity calculation.
Parallel edges are combined by adding their multiplicities.
Hence every exact weighted-counting query stays inside the graph
class. The number of port queries and the bit lengths of the
intermediate rational counts are polynomial in the input.

For planar graphs the oracle is the
[weighted Pfaffian count](https://arxiv.org/abs/2606.03975).
The same proof works at fixed surface genus via the corresponding
bounded-genera weighted matching formula. A further exact
extension: if \(k\) named edges are sufficient to make the
weighted matching graph planar, branch over which of them are
in the perfect matching. Rejected branches use an endpoint twice;
for the others delete the chosen endpoints and forbid all
remaining named edges. Compute and count the planar optima in
each disjoint branch, add multiplicities at global optimum ties.
This costs \(2^k\operatorname{poly}(n)\), with no bound on prices.

This conclusion applies when the matching instance **after**
the carrier reduction and any necessary cardinality fixing is
in the stated graph class (or within the stated edge distance);
it does not assume an arbitrary dummy padding preserves planarity.
External zero-price connected-spanning-subgraph counts are still
a separate reliability factor. This is a finite marked gluing
and counting theorem, not a global arithmetic descent.
