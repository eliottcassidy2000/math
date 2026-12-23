# Cap ten: every fourteen-face K6 block is removable

23 Dec 2026. Closes the six-omission rung after the [15-face theorem](https://github.com/eliottcassidy2000/math/commit/7f50c88deb507a31b009792fe6d00f02043c839c) by implementing the [costed boundary relation compiler](https://github.com/eliottcassidy2000/math/commit/5219494ddcd3d3f934a1cf3e669cb4cd9d6d6bf0) and a native bitset verifier. Exact result, not a statistical or asymptotic test.

**Theorem.** In an inclusion-minimal nonselector palette of maximum allowed-triangle vertex incidence ten, no six-site induced block has exactly FOURTEEN allowed triangles. Consequently every minimal nonselector at cap ten other than the known K6-minus-one obstruction has at most THIRTEEN allowed faces on each six-set. This is a structural result beyond the sharp uniform cap nine; full cap-ten-minus-K6 and unrestricted Erdős 151 remain open.

## Structural preliminaries

There are six omitted faces, so a site's residual number of possible exterior triangles is r_i, its omitted incidence, at most six. The exact B/C mark decomposition and cross-pair codegree constraints are as in the sixteen- and fifteen-face theorems.

New concern: a site of residual six could have a hostile pure C-only exterior link. In a minimal nonselector this is impossible if the site has no B triangle: the inner link has 10-6=4 edges in components wholly separate from the outer C link. Delete its internal link-component triangles and reinsert by their universally extensible signed link (at most four edges). This contradicts minimality. For r<=5, a pure C-only site is universally extendable independently and can be omitted from the boundary atlas. Thus the latter uses the trivial zero-cost record, while a site of r=6 must have a nonempty B mark profile. This does not assume the exterior 6-edge graph is itself colorable.

For each site retain the Pareto bank of pairs (R,c), where R is the projected relation on its named B spokes and c is actual C-page cost. Every actual relation contains a bank relation of no larger cost, because we only delete a record dominated in both inclusion and cost. Choose one such more restrictive record for each site. Exterior labels shared between different sites may specialize boundary colors; treating those colors independently only enlarges the test family.

If any missing face has no saturated vertex under the reduced costs, then add that face and invoke the exactly proved 15-face B/C extension atlas. The new chart's residuals drop by one at the three vertices. The representative actual C graph and sign word fit those lower residuals; the 15-face proof is universal over their independent signs. The 15-face result does not assume a minimal counterexample for its boundary replay. Any omitted pure C-only components of the original chart can be added independently later. Thus the saturated-site cover test is valid even when the chosen record costs less than the actual C graph.

## Exhaustive result

There are 94 unlabeled six-omission shapes on six vertices. The orbit census and local relation banks are exact, including all named relative mark labels. Enumerate B multisets; a partial sorted degree profile must be the submultiset of some locally supported complete profile (the prefix pruning is necessary by the local exhaustive bank). For each viable mark multiset, enumerate all physical B-spoke assignments once, retain precisely those admitting an interior-selector pin completion, and index by a bitset. Each C record is now a mask on the same assignment bank.

During the recursive test of one local record per inside vertex:
1. If even all potentially saturated remaining sites cannot cover every omission, the 15-face theorem completes the branch.
2. If the current surviving assignment mask meets the intersection of every possible relation at every remaining row, one common assignment solves the entire subtree.
3. Otherwise choose the next record and intersect. At a full saturated tuple an empty intersection would be a failure.

The verified union of all 94 shape replays, retaining one completed record per shape, produced:
- 673,922 viable B patterns;
- 62,617 immediate non-saturated pattern skips;
- 2,685,687 certified universal subtrees;
- 1,751,661 prefix nodes;
- zero full hostile leaves (zero failed charts);
- at most 12 B-spoke bits.

Eleven shapes used an additional symmetry pass: 380,963 noncanonical multiset patterns skipped under actual automorphisms of the omitted six-face hypergraph. For clarity the symmetry is solely S6 relabeling preserving the omitted set, not a symmetry inferred from degree vectors. Each omitted-set automorphism preserves the interior selector projections, residual caps, and all mark incidence; lexicographic canonicalization of the sorted mark-graph masks therefore preserves exactly the extension test. Other shapes used the full indexed bitset replay. Matching full JS/C++ records were compared on overlapping runs.

### Published reproducible evidence

- [94-line combined output](https://github.com/eliottcassidy2000/math/commit/14eeea0bf811efe4a58d5d8c696409ff146972ed); SHA-256 of native combined JSONL before upload: e87d25144d54334c71bccbbcd93bfdcedc172711a3760e0a3f9ff9b985450c26.
- [Resumable standalone JS verifier](https://github.com/eliottcassidy2000/math/commit/67a1dd7fda22a98b3d109fcd375b0080158e63bb), with start/end indices; this enumerates all patterns (without symmetry). It independently completed the first 45 shapes and agrees with the corresponding native full records.
- [Native C++ bitset verifier](https://github.com/eliottcassidy2000/math/commit/a8834e62c9540a353841effb563a89ec1f7e05ad).
- [Omission automorphism C++ verifier](https://github.com/eliottcassidy2000/math/blob/main/04-computation/hadamard-erdos151-residual-six-symmetry-bitset-replay-20261223.cpp).
  [Indexed version](https://github.com/eliottcassidy2000/math/commit/c7f078cdc9cac0eaffbad0fc1a7542f7affbcb88) adds a cache of allowed next-degree masks; it changes no transition condition.
- [Local relation bank data](https://github.com/eliottcassidy2000/math/commit/38610ae45b91555ade92aa22923f9e2ebb83462), [94 orbit representatives](https://github.com/eliottcassidy2000/math/commit/58f419d7c50be61bcbd2fe832a91a67f84). The bank can be generated independently by the finite C-graph enumeration in the costed relation compiler or JS verifier. Each line contains r, base-seven encoded ordered B degree profile, number of records, followed by (relation mask,C cost) pairs. The native code expects these two data files under the short input names shown at its top; substitute paths or copy them as local replay inputs.

Each possible physical crossing configuration is a specialization of the enumerated B multiset and independent C relation choices. The exact completion leaves no room for a minimal obstruction containing this fourteen-face block. Delete all triangles incident to its six inside sites, select the exterior by minimality, then choose the computed compatible inside selector and cross spokes. Contradiction.

The proof uses the previous 15-face theorem only when at least one actual omitted face can be added without exceeding the cap; the saturation-cover reduction is a genuine recursive dense-block mechanism rather than an assumption of the target conclusion. The next rung is thirteen allowed faces.
