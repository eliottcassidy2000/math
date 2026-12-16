# Pair-literal carries cost at least three fixed queries per two bits

In the [six-bit full Latin witness](https://github.com/eliottcassidy2000/math/blob/2d95061c9ee308a335e9b30b920e8205859dc6aa/research/ramanujan_moore57_six_star_twelve_column_sharp_local_alias.md), the fixed carry budget is nine, versus seven adaptive, when the private-pair splits are not supplied. The independent [six-bit calculation](https://github.com/eliottcassidy2000/math/blob/d29971b88a1e4da82d37370db9714c100800657e/research/moore57-six-star-first-parity-only-trade-six-by-twelve.md) agrees. The fixed lower bound has a general form, independent of the packet graph.

**Theorem.** To determine n independent bits from a fixed bank of tests of the form “x equals a AND y equals b” on different variables x,y, at least ceil(3n/2) tests are needed, for any allowed comparison graph. If the graph contains a perfect matching, three tests per matched pair attain the bound. For odd n the bound is attainable if the graph has a triangle and a matching on the other vertices: three tests per matched pair and five on the triangle.

## Two independent charges

Group the queries by their variable pairs, and retain at most three different assignments on each pair, since a fourth is redundant. Write s,a,d,t for the numbers of edges with one test, two adjacent assignment tests, two opposite assignment tests, and three tests. For an adjacent double one variable is the **control**: its value is learned in either case, but the other variable is learned only when the control has the enabling value. Let c be the number of distinct controls.

**Individual-flip sensitivity.** A variable must be covered on some edge, meaning the tests there distinguish its flip for either value of the other variable. Otherwise independently choose the disabling value of each neighbor, and the flip becomes invisible. A singleton covers no endpoints, an adjacent double one, an opposite double two, and a triple edge two. Thus n≤a+2d+2t, so a+d+t≥n/2.

**Activation cost.** Fix the endpoints of all triple edges and fix each distinct control so that at least one adjacent double with that control is disabled. This fixes at most 2t+c variables. Consider the graph of opposite doubles. Fix every component that either has a cycle or meets an already fixed variable. Each remaining tree, including a singleton, admits the ambiguous pair of assignments: take the two-zero response on each of its edges, which specifies just an XOR; choose and then flip the root value. Since a graph on n vertices with d edges has at least n−d tree components, at least n−d−2t−c independently flippable trees survive, with all the opposite-double and triple outputs fixed. At most s+a−c remaining bits of information separate them. Each still-enabled adjacent double has a fixed control, so has at most two possible outputs on these assignments; a singleton has at most two as well. Consequently n≤s+a+d+2t.

Adding these charges gives the result:
```
s+2a+2d+3t = (s+a+d+2t)+(a+d+t) ≥ n+n/2.
```
For the odd-case upper bound on the triangle, identify the first two bits by three tests of their assignments and use two fixed tests for the remaining bit, one for each possible value of the first bit.

## Adaptive comparison and scope

For a connected allowed comparison graph with n≥2, the adaptive carry optimum is n+1. A first nonconstant test has a 3/4 branch, larger than can be resolved with n−1 additional binary answers. For the matching upper bound, identify one adjacent variable pair in three queries and propagate along a spanning tree, with a compared literal from an already known bit fixing each new bit. These are exact counts under the stated measurement model: they do not apply to arbitrary weighted sketches or to noisy physical grid counts.

The transferable distinction is between local sensitivity and global activation; the individually sensitive opposite doubles can still leave a complementary orientation in each tree. Compare the [archived named cyclic voltage problem](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/05-knowledge/results/lovasz_binary_cyclic_voltage_hamilton_transfers_20261210.md), where lifting one marked turn and detecting all lifts are separate questions. No Moore existence statement is made here.
