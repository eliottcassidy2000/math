# Exact mirror-orbit expansion of blue tournament path counts

The seminar's mod-16 blue/self-converse reader is the first truncation that sees interactions between mirror orbits. The exact all-order reader is a signed constraint graph. A connected interaction component contributes one bit, but only if none of its cycles has inconsistent parity. This proves an exact all-order identity, not a universal selector for Chan–Pak.

## Mirror expansion

Fix an involutory anti-automorphism \(\tau\) of a tournament. It acts on directed odd cycles by applying \(\tau\) to the vertices and reversing their cyclic order. Choose one named representative in every two-element orbit and label its partner by the opposite bit. Consider a **configuration** of marked cycle orbits: skip, select a fixed cycle, select one member of a mirror pair without choosing its bit, or select both. Call the number of cycles selected \(k\), counting the last case twice.

The fixed and doubled selections have known supports. Reject intersecting supports, including intersecting mirrors in a doubled choice. Reject any single choice incompatible with these fixed supports: their union is \(\tau\)-invariant, so its intersection test either rejects both bits or rejects neither. On the singly selected orbit pairs build a signed graph:
* Neither same-bit nor opposite-bit choices work: reject.
* Only same-bit choices work: add an equality edge.
* Only opposite-bit choices work: add an inequality edge.
* Both work: no edge.

A choice works exactly when the two selected cycles are vertex-disjoint. These are all possibilities because applying \(\tau\) complements both bits and preserves disjointness. A configuration survives if and only if the fixed-support test passes and every cycle of the signed graph has even inequality parity. Write \(c\) for the number of connected components of this graph, including isolated single choices.

The exact Hamilton count is
\[
 \operatorname{ham}(T)=\sum_{\text{surviving configurations}}2^{k+c}.
\]
More generally the odd-cycle packing enumerator \(G_T(x,y)\) gets \(2^c x^k y^{n-v}\) from each surviving configuration, where \(v\) is the sum of the selected cycle lengths. Thus every slot-cover evaluation in the stated packing dictionary uses the *same* signed graph.

To prove it, choose a bit at one vertex per component. The signs force every other bit along a spanning forest. A nontree edge is consistent precisely when its fundamental cycle has even inequality parity. Hence the disjoint cycle selections in that fiber number exactly \(2^c\). Sum their weights \(2^k\), by the [Rédei–Berge odd-cycle formula](https://arxiv.org/html/2412.10572v3), or their weights \(x^k y^{n-v}\) for the packing polynomial. This also gives a literal enumeration algorithm without enumerating both branches once each component is forced.

The test is independent of how representatives are chosen: flipping one representative switches the signs at that vertex, leaves all cycle products unchanged, and leaves \(k,c\) unchanged. Modulo \(2^d\), discard every term of degree \(k+c\ge d\). Thus the data needed at each precision are precisely marked surviving configurations up to that degree, not a census of all paths.

## An explicit mod-32 truncation

Use the unique fixed tournament vertex if one exists (and none if the order is even). Every mirror-fixed odd cycle contains the fixed vertex, so such cycles cannot be selected two at a time. Let \(q,i,j,P,K\) have the seminar definitions: fixed cycles, intersecting and disjoint mirror pairs, two-element orbits of disjoint two-cycle collections, and fixed cycles accompanied by one outside disjoint mirror pair. Then
\[
 H\equiv 1+2q+4i+8(j+P+K)+16(C+D+E+F)\pmod {32}.
\]
The four new counts have no orientation multiplicities:
* \(C\): one fixed cycle and two single pairs; the supports pass, and the two singles are linked by exactly one permissible XOR relation.
* \(D\): three single pairs with a connected, consistent constraint graph.
* \(E\): one doubled pair and one single pair; the support test passes.
* \(F\): two doubled pairs with mutually disjoint supports.

Indeed the part up to two selected cycles is unchanged from the preceding formula, except that the existing \(8P\) term is read as an integer, not just by its parity. At three cycles, the fixed-cycle-plus-double collections contribute \(8K\); a fixed cycle with two singles or three singles contributes below 32 exactly when their signed graph is connected; a double and a single contributes 16. At four cycles only the two doubled pairs have \(c=0\). Larger selections are automatically zero mod 32. In the absence of a fixed vertex all fixed-cycle terms simply vanish.

## Long signed circuits are physically available

The signed constraint graph on a **marked subset** of singly selected cycle orbits can be any finite simple signed graph \(F\), even with the representatives all directed triangles when \(\Delta(F)\le3\). For each edge put two vertices in a mirror pair. At its two endpoints use the same member of that pair to enforce inequality, and opposite members to enforce equality. For each vertex of \(F\), add private mirror pairs until its representative has odd length at least three, choosing one vertex from each needed pair. Orient those vertices around a directed cycle, and impose the reversed directions on its mirror. Different prescribed cycles from different orbits share at most one vertex, and partners inside each orbit are disjoint, so no arc has two incompatible prescriptions. Orient the remaining arc orbits arbitrarily subject to \(\tau\); a pair exchanged by \(\tau\) permits either orientation and every remaining arc orbit is consistent.

For a chordless signed circuit of length \(m\), alter one sign. All proper induced marked subconfigurations are switching-equivalent, since they are forests, but the full marked contribution changes from \(2^{m+1}\) to zero or the reverse. This gives arbitrarily late marked bits that cannot be reconstructed from bounded-size overlap tests. It is a statement about the selected cycle orbits, not control of all the other cycles in the completed tournament.

## Replay

The companion replay compares the exact formula with a subset-endpoint Hamilton dynamic program for all 4,692 labeled presentations of orders 3–7 under the fixed reversal. Over those presentations it checks 112,134 occupied configurations and their predicted assignment counts. The realizability construction above applies at arbitrary order, independently of these finite checks.

## Small concrete fixtures

The first fully crossed marked triple occurs on eight vertices (none in the exhaustive orders 3–7). With reversal `i ↦ 7−i`, mask 56 of the replay's upper-triangle variable order has these three cycle pairs: `(0,4,3) ↔ (3,7,4)`, `(0,5,2) ↔ (2,7,5)`, `(0,6,1) ↔ (1,7,6)`. Each pair of orbits works with opposite choices, but all three together cannot. This is a compact general clique gadget: add a central mirror pair and one distinct mirror pair per orbit, using that pair with either central vertex. Two choices from different orbits are disjoint exactly when they use different centers.

A separate additional replay of 26,323 presentations at orders 8 and 9 found masks 1058 and 1322 at order 9, with equal `(q,i,j,P,K)=(24,133,4,54,2)` and counts 1077 and 1093. This independently witnesses the added bit in the unmarked count. Order 9 is the first possible size for this particular failure: through eight vertices two disjoint cycles are the most one can pack, and the earlier data count those exactly.
