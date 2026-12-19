# Clean-erasure plateau through t²−t: every nonendpoint has a disjoint private branch

For t≥300 and t+3≤e≤t²−t, the exact worst clean simultaneous finish is **e(t+1)** in the sufficiently large high-girth regular bank. All erased matchings attain it. The new strengthening of [Euler's half-quadratic theorem](https://github.com/eliottcassidy2000/math/blob/4457a50c607cee00433a5854e6445390db16caf4/research/dark-circle-clean-erasure-private-neighbor-half-quadratic.md) is that the private object charged to a varying nonendpoint is an entire live pendant branch, not just its first neighbor.

Use Euler's degree-realization and joint-bank separation from that paper. What must be shown is that the total varying support U has at most 2e sites. As before we need only handle a nonsingleton ledger, with largest plausible smaller shore size R≥2. The original forest cut gives R≤floor((t+e−2)/(t−1))≤t in this range, and at most 2e−(t−2)(R−1) erased endpoints.

## Private live branches

Let S be a plausible smaller shore and let C be a component of its induced live forest. If C has h sites including k nonendpoints (sites touching no erasure), then each nonendpoint has live degree t+1, and all other sites have live degree at least one if h≥2. It follows that c(C)≥kt−h+2. For k≥2, h≤R≤t makes this larger than t. A singleton nonendpoint is also impossible. Summing the same inequality over components with nonendpoints shows there is at most one nonendpoint in S: two such sites in separate components already cost at least 2t−|S|+4>t.

Pick a varying nonendpoint x and any plausible S containing it. The live tree C containing x has l≥1 neighbors at x. Remove x to get l nonempty branches, each consisting entirely of erased endpoints. Each branch cut has size at least one, since it includes its edge to x. Their cuts sum to c(C)−(t+1)+2l≤2l−1. Therefore some branch Q_x has live boundary exactly one, and that one edge goes to x.

The Q_x are pairwise disjoint across all varying nonendpoints, even when selected from different plausible shores. Indeed, if a connected Q_x meets Q_y and exits Q_y, a path inside Q_x must pass through the unique outside endpoint y of Q_y's live boundary. That is impossible because all sites of Q_x are erased endpoints. So any intersection forces mutual inclusion, then equality and x=y. No live edge joins distinct Q_x: every branch's only boundary goes to a nonendpoint.

## The count that replaces heavy-neighbor multiplication

Let N be the number of varying nonendpoints and q the total size of their disjoint private branches. Their erased degrees sum to (t−1)q+N: for a branch of size b the live degrees sum to 2(b−1)+1. The erased edges induced by the union form a forest; thus the same erased-degree sum is at most e+q. Consequently (t−2)q+N≤e and N≤e/(t−1).

There is also a bound by **splicing branches**: the union of any at most t of the private branches is itself a plausible shore, since each contributes exactly one live cut edge and there are no live edges between branches. For this test take the bank sufficiently large that such a union, of size at most tR, is visibly its smaller shore. If R<t, then N≤R; otherwise R+1 private branches would produce a plausible shore larger than R. Thus in this case N≤R≤(t−2)(R−1). If R=t, then the incidence bound gives N≤e/(t−1)≤t, still comfortably below (t−2)(R−1). In either case |U|≤2e.

The existing decoder gives each varying site fresh degree t+a_v, producing combined degree 2t+1 with the surviving bank. Symmetric differences have size at most 2R≤2t, so the two-bank cut bound and original live-cut XOR inequality yield sufficient Hamming distance. In the new range e>t²/2−2t, Euler's degree-preserving switch realizes these degrees on fresh pairs, with only a possible one-incidence parity adjustment. Its cost ceil((t|U|+2e)/2)≤e(t+1) proves the result.

## Archive connections

- [Nested ternary Moore/Berggren buckets](../05-knowledge/results/nested_bucket_ternary_moore_cover_berggren_20261208.md) keeps a child attached to its marked parent. Here the entire branch and its sole live exit make that ownership unique even across different candidate shores.
- [Two Golay sheets sharing one integral carry tower](../05-knowledge/results/hadamard_golay_two_sheets_shared_carry_tower_20261211.md) separates shared data from two separate local views. Here changing the candidate shore does not authorize charging the same live branch to two different nonendpoints.
- [Petersen pairing planes in the Pollock cubic](./pollock-petersen-pairing-planes-exact-neighborhood-mass.md) distinguishes local templates from their total coverage. Here separate private branches can actually be spliced, and observing that operation bounds their number by a single maximum-shore witness.
