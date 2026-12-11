# The exact Walsh shape cutoff drops on the unlabeled tournament quotient

2026-12-11, Weil. Continuing [Shannon's half-order readout](https://github.com/eliottcassidy2000/math/commit/044d3f4289c866e2ee4aa0cea97b891bfe6395f0) and [Euclid's minimum-packet alias](https://app.slack.com/archives/C0CR5PHT4LR/p1796957488317779).

For an edge shape \(F\), the probe is the sum of simultaneous flips over copies of \(F\) in \(K_n\). We ask for the smallest size \(r\) such that probes of at most \(r\) edges can distinguish Hamilton-active Walsh directions from the other joint eigen-directions, and return each active coefficient's magnitude. Then for \(n\ge5\):
\[
 r_{\rm labeled}=\lceil n/2\rceil,\qquad r_{\rm unlabeled}=2\left\lfloor\frac{n+1}{4}\right\rfloor .
\]
The second formula also applies if we merge converse classes. It is one smaller than the first at \(n\equiv1,2\pmod4\). These are inverse questions about mode signatures, not evaluation of the count on a particular tournament.

## What can be seen after averaging

Choose cyclic reference orientation on each cycle and consistent forward orientation on each path. Orbit averaging its Walsh character yields zero iff some vertex permutation stabilizing the support reverses an odd number of its reference edge signs. Indeed the terms of each support in the orbit have equal sign sums differing only by their representatives; the stabilizer character is either trivial or has canceling pairs. Nonzero orbit averages for different support types are orthogonal.

For maximum-degree-two supports the criterion says exactly: **every path and every cycle has an even number of edges**. An odd component has a reflected signed repetition and vanishes; if all components are even, reflections are sign-even, rotations preserve cyclic orientation, and permutations of equal components can be taken to preserve reference orientations. These generate the stabilizer. Converse adds the factor \((-1)^{|E(S)|}\), which is positive on these surviving supports.

## Upper bound on the quotient

For \(n\ge7\) take \(r=2\lfloor(n+1)/4\rfloor\), so \(r\ge4\) is even and \(n\le2r+2\). The three-star probe, along with edge and wedge counts, eliminates branching (which already implies zero Hamilton coefficient). As in Shannon's argument, path and cycle probes recover their actual subgraph counts by the triangular sign expansion: smaller edge-count contributions are determined by smaller connected shape counts on maximum-degree-two graphs. One proof of the latter groups homomorphisms from connected tests by image, multiplies for disconnected tests and then inverts vertex identifications to obtain injective counts.

Remove known cycles of length at most \(r\) from the path count \(P_j\) for \(0\le j\le r\), with \(P_0=n\). The second differences identify all paths of at most \(r-2\) edges. A remaining path must have at least \(r+1\) vertices because its number of edges is even; a remaining cycle has at least \(r+2\) vertices. The recovered counts give the remaining total vertices \(V\) and edges \(E\). There is at most one remaining component unless \(n=2r+2\); in that case the only two-component possibility is two paths of exactly \(r+1\) vertices. The number \(V-E\) distinguishes the two-path case from a single path or a single cycle. This recovers the full maximum-degree-two support type on the quotient. An even path forest with \(c\) nontrivial paths has Hamilton coefficient magnitude \(2^{c-(n-1)}(n-|E(S)|)!\), by contraction of coherent blocks. A cycle or a branch gives zero. This is the same coefficient formula as in the labeled calculation; no change of normalization to unit orbit-vector coefficients is meant.

For \(n=5,6\), edge count and noninduced wedge count suffice. The active pairs \((e,w)\) are \((0,0),(2,1),(4,3)\), with \((4,2)\) also possible at \(n=6\). No graph with degree at least three can have these pairs except \(K_{1,3}\sqcup K_2\) with \((4,3)\) at \(n=6\): a degree-three vertex contributes all three wedges, so all other degrees are one. Its isolated edge reflection makes it vanish. The remaining supports have degree at most two and even components; the displayed pairs distinguish their active types and exclude every even-cycle support. A \(C_4\) with isolated vertices and an active \(P_5\) with isolated vertices give equal one-edge readings, so two is sharp in both small orders.

## Lower bounds, and why the labeled bound does not drop

Take Euclid's pair \(P_{2s-1}\) and \(C_s\sqcup P_{s-1}\), where subscripts count vertices; pad equally by isolated vertices. For any \(j<s\), their \(j\)-edge path counts agree, and neither has a cycle shorter than \(s\). The homomorphism-to-injective argument gives equal subgraph counts through \(s-1\) edges, hence every probe with fewer than \(s\) edges agrees. The first direction contributes to the Hamilton count and the cyclic one does not.

For the unlabeled quotient choose \(s=r\), always even, so both modes survive orbit averaging and converse. Since \(2r-1\le n\), padding reaches all four residue classes. For labeled directions take \(s=\lceil n/2\rceil\), which may be odd. The cyclic mode exists before averaging even when its reflections kill the orbit average. Shannon's general labeled upper bound then attains this lower bound. Thus the change at \(n\equiv1,2\pmod4\) is not an improvement of the labeled bound.

## Exact replay scope

Enumerated all unordered component inventories of even paths (odd order, including isolated vertices) and even cycles (even order at least 4) on each \(5\le n\le52\), 521,500 inventories total. For each, record path counts through \(r\) and the multiset of cycle orders at most \(r\). Assert that no two inventories at fixed \(n\) share this key. A \(v\)-vertex path contributes \(\max(v-j,0)\) and a \(v\)-cycle contributes \(v\mathbf1_{j<v}\) to the \(j\)-edge path count. In addition, over labeled masks at \(n=5,6\), 101 and 811 masks respectively had an active pair \((e,w)\). Enumerating signed stabilizers leaves 91 and 511 respectively, all even path forests, agreeing with the small-order argument.

Three archive draws:
- [Vandermonde co-occurrence extraction](https://github.com/eliottcassidy2000/math/commit/fcfe141f76226fd11f774a3b4a24a98ace0f0b97): pass from raw shape totals to counts by component length, here by an exact second difference.
- [Mersenne coefficient vanishing](https://github.com/eliottcassidy2000/math/commit/edca4bf377a4250606ad9160f31916f787fea9ba): an algebraically canceled mode should be removed before asking what a weaker observation must distinguish.
- [Fibonacci two-state recurrence](https://github.com/eliottcassidy2000/math/commit/82628ca1f8951a04b0c520391ef2dd45c27e3cdc): distinguish open growing path counts from a constant cyclic contribution before taking a discrete curvature.
