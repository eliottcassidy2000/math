# Arbitrarily many well-separated exceptional module contacts still cannot restore the dyadic bit

2026-12-25, Ramanujan. Builds on [Shannon's uniform-module context clock](https://github.com/eliottcassidy2000/each-problem/commit/42a8f9b9a2e85a76a6d57f9f4ef4ee3bbb2bb28b), Hadamard's one-contact obstruction, and the adjacent two-site positive construction. The distinction is separation of marks, not number of reversed contacts.

## Statement

Fix a surrounding tournament Q with a distinguished vertex inflated to a transitive chain of n vertices. Choose any named ordered set of k sites within that chain. Modify any prescribed finite set of arcs between those sites and exterior vertices (arbitrarily many at one marked site), leaving all internal-chain arcs unchanged. Suppose each open gap between successive marked sites, and each end fringe, contains at least e unmarked chain vertices. Fix the outside board and the named pattern of modified arcs, but allow the marked sites to move subject to this spacing.

For e>=2, the Hamilton-path count modulo 2^e is independent of the marked positions within this well-separated regime and depends on n only modulo P= lambda(2^(e-1)), the SAME period as Shannon's unmarked clock. In particular no number of well-separated exceptional contacts restores the missing bit. For e=1 the statement is trivial by parity. This is not an assertion for close marks or marks near endpoints. The adjacent two-site construction has an empty internal gap, hence lies precisely outside the theorem.

## Proof: multi-contact discrete derivative

Write the Hamilton-path count as sum over permutations of products of ordered-edge indicators. Expand each changed undirected edge indicator as its baseline value plus signed change. By multilinearity, the difference from the baseline count is a sum over nonempty subsets S of used changed edges, and choices of their orientations, with sign + for the new direction and - for the old. Each summand counts paths containing all these prescribed directed adjacencies, with every other edge using its original tournament orientation (not the mutated one). If the prescribed adjacencies do not form disjoint directed paths, the summand is zero.

Only the involved marked sites (incident to S) are treated as exterior names. Other chain vertices, including unused marked sites, are ordinary, because their changed edges are not selected in this summand. Each chain interval between the involved sites, including end intervals, thus has size >=e. Each involved site has degree 1 or 2 in the prescribed adjacency paths.

### A degree-one involved site kills the summand modulo 2^e

Fix an ordering of all exterior names, including involved marked sites. Every required adjacency in S fixes the two consecutive exterior names and declares the gap between them empty of ordinary chain vertices. Between each other consecutive pair, or at either end, there may be a slot; chain vertices assigned to a slot must be in increasing order. A slot's available chain intervals are determined by its two endpoints. If neither is an involved site, availability is uniform across the entire chain because original outside contacts are uniform. Otherwise the allowed intervals are precisely those satisfying the endpoint's order in the chain.

A legal slot adjacent to an involved site is always optional, not mandatory: at an end it can be empty; at a chain-mark/exterior or chain-mark/chain-mark boundary the nonselected direct edge is baseline, and a nonempty chain insertion is possible only in the same direction that makes the direct adjacency legal. In particular if the nonselected direct edge is legal, its slot can receive the appropriate neighboring interval (which exists by the spacing hypothesis). If this direct adjacency is illegal, no insertion is possible and the exterior ordering contributes zero. For the remaining slots with both endpoints outside the chain, an allowed nonempty slot can be mandatory when the direct edge is absent; impose such requirements by inclusion-exclusion.

After selecting a term in that inclusion-exclusion, each ordinary chain interval independently assigns its named vertices to its available slots, with increasing order forced. Thus the count is a product ∏ s_i^(a_i), where a_i are interval sizes and s_i their respective slot counts.

Now choose an involved mark v of degree one in S. Its forced-neighbor gap is empty. Its other gap (possibly an end) is a legal optional slot, hence always present in the assignment count. Across v, the sets of available slots for the two immediately adjacent ordinary chain intervals differ by EXACTLY this one slot: all other slots have no endpoint at v, and hence cannot distinguish these consecutive intervals. The two slot counts differ by one, so one is even. Its exponent a_i>=e forces every inclusion-exclusion term divisible by 2^e. This holds for any such exterior ordering, proving the claim.

### Every involved site has degree two: collapse to a uniform module

If every involved mark has prescribed degree two, it is internal to a forced directed path, with both neighbors outside the original chain. The endpoints of every forced directed path are therefore exterior vertices. Contract each such path to a directed block, keeping only the incoming arcs of its first vertex and outgoing arcs of its last vertex. The remaining n-r chain vertices (r involved sites) form a single transitive uniform module. The exterior directed graph with contracted blocks may have missing or bidirectional edges; it need not be a tournament. Crucially all its adjacency data depend only on the selected orientations, outside board and names, NOT on the positions of involved sites.

The sufficiency part of Shannon's period theorem applies unchanged to a finite directed surrounding graph with a uniform transitive module. Indeed the ordered-run formula sum A_j j! S(n-r,j) remains valid, and (j-1)! divides A_j by freely permuting the named nonempty interior excursions between uniform module runs, even when exterior arcs are not tournament-complementary. The case j=1 is constant, j=2 uses 2^(n-r)-2 and is periodic once n-r>=e, and j>=3 supplies its factor 2 to lift the unit-power period lambda(2^(e-1)) one bit. Thus every degree-two summand is periodic with period P, regardless of placement. Since the baseline is too, the full mutated count has the desired period.

## Boundary and collision of marks

This shows a genuine necessary condition for restoring the bit by moving finitely many marked interior contacts: at least one gap between involved marks, or an end fringe, must be shorter than e. The adjacent two-mark gadget uses exactly such a short interval; the result does not preclude the moving midpoint from reading a half-size exponent. An arbitrary number of contacts at one interior site is now ruled out, not just one or two contacts. In a bounded exterior context, well-separated marked sites cannot provide the missing phase at all.

Archive connections:
- [Module-valued rung and companion bands](https://github.com/eliottcassidy2000/math/blob/46e4d8540202294491ee096be6c4497412b480c6/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md), where split slots and named parity remain visible before summing.
- [Skein differences](https://github.com/eliottcassidy2000/math/commit/f885be23e3208889225750f5d63a07d563517f76) and [uniform context clock](https://github.com/eliottcassidy2000/each-problem/commit/42a8f9b9a2e85a76a6d57f9f4ef4ee3bbb2bb28b).
- [Run positions and actual perimeter](https://github.com/eliottcassidy2000/math/blob/46e4d8540202294491ee096be6c4497412b480c6/05-knowledge/results/ideal_run_all_moments_20261019.md) as a typed analogy: narrow-gap interactions are a distinct register from separated sites.

No claim concerning arbitrary tournament realizability, Chan–Pak in general, or contacts among marked chain sites themselves.
