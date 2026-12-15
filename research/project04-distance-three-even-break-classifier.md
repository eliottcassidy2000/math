# The even two-break test for distance-three Newton banks

Use \(C_g\) with a matching of non-cycle pairs, perfect for even \(g\) and leaving one marked singleton for odd \(g\). A pair detects a signed vector in \(\{0,1,-1\}^g\) if the sum of its two entries is nonzero. The singleton detects if its entry is nonzero. The [known odd criterion](https://github.com/eliottcassidy2000/math/commit/503624d2798c9fbdd1cd56ce0966b41a05f6c1c2) has an exact even analogue:

1. Every proper consecutive interval avoiding the singleton (all intervals in even order) has a crossing chord or an internal chord of even separation along the interval. A disconnected support has at least four cycle detections. A single interval has two, and only its alternating signing lacks a third cycle detection. This proves necessity and sufficiency for proper supports.
2. At full support call a same-sign cycle edge a break. On either arc of a chord, it detects iff the path length minus the number of breaks on the path is even. In even order, require at least three detecting chords with *zero* breaks, and at least one with *each two-edge break set*. In odd order the singleton detects, and one tests each one-edge break set for a detecting chord. Each specified break set is realizable, because its cardinality has the same parity as the cycle order. Larger ones already supply three detections.

These tests recognize any matching in polynomial time. The [replay](project04-distance-three-matching-classifier-replay.js) matches direct signed-profile enumeration for every matching at sizes 5 through 10. In fixed labeled cyclic order, with the singleton fixed at zero for odd order, (candidates, valid) are (1,0), (4,0), (5,2), (31,0), (36,20), (293,35).

## Short-chord construction

For odd \(g\ge7\) remove zero from the offset-two Hamilton cycle and pair consecutive names on the resulting path. Every chord has a short two-edge arc. At \(g=7\), the arcs from 2 to 4 and from 6 to 1 are edge-disjoint; at larger odd order take 2 to 4 and 6 to 8. One break cannot lie in both, so a chord detects.

For \(g\equiv0\bmod4,\ g\ge12\), pair consecutive names separately in the even and odd offset-two cycles. For \(g\equiv2\bmod4,\ g\ge10\), pair zero to \(g/2\); remove these two endpoints from their respective offset-two cycles, then pair consecutive names on each resulting path. All but the initial chord are short.

In every case, a proper interval avoiding the singleton and without crossing chords is a union of pairs. Its size is at least four, since adjacent names are never paired. Thus it has a short chord. Its two-edge arc is internal unless precisely one name lies outside the interval. At even order, that exceptional interval has odd size and is not a union of pairs. At odd order the sole excluded name must be the singleton; at most one short chord wraps through it, so another short chord detects.

In even order with zero breaks, all short chords detect. With two breaks, at most four short chords can fail because each cycle edge lies on at most two short paths. This settles every even order in the construction except 10. At 10 the short chords are 24,68,13,79 and the long one is 05. Killing all four short chords forces the two breaks to be (2,3) and (7,8), the two respective overlaps of their short paths. The 0-to-5 path has length 5 and one break, so 05 detects.

The lists reach the established optimal rank and address count wherever constructed. This concerns whole native histogram reports, not global arithmetic descent.
